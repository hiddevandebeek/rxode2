// Block form of the one-step transposes for the order-1 model z = (x, dx/deta):
// n plain states, then nb - 1 blocks of n first-order sensitivities.  J(z) is block
// lower triangular, every diagonal block equals f_x and block k >= 1 depends on x and
// block k only, so J^T u needs only the first n columns of J (n x n for f_x, n x n for
// each coupling C_k) and a block (set k, block) whose costate is zero stays zero.
#ifndef RK4S_BLK_H
#define RK4S_BLK_H
#include <vector>
#include <algorithm>
#include <string>
#include <cmath>
#include <cstddef>
#include "../inst/include/rxMemAlloc.h"

// The stack compiles at -O2, which does not vectorize before gcc 12.  The loops below are plain double loops (no reduction is
// reordered, no contraction without FMA hardware flags): vectorized they give the scalar results.
#pragma GCC push_options
#pragma GCC optimize("O3")

extern int rxAdjBlkN, rxAdjBlkNb;   // set at model load (rxData.cpp); 0 = not a block layout
extern int rxAdjBlkSg;   // 1: the last block is the Laplace sigma block (rx_sg_<x>), which also reads every other block

struct rk4sBlkLay {
  int n = 0, nb = 0;
  bool on() const { return n > 0 && nb > 1; }
};
static inline rk4sBlkLay rk4sBlkDetect(int nBase, bool sparse = false, bool sgOk = false) {
  rk4sBlkLay l;
  if (rxAdjBlkSg && !(sparse && sgOk)) return l;   // the sigma block's cross couplings: the sparse explicit sweep only
  // n = 2 stays dense: the block bookkeeping costs more than the n^2 products it saves
  // (the companion-only route reads the pattern and shares its value slots: n = 2 is cheap there too)
  if (rxAdjBlkN >= (sparse ? 2 : 3) && rxAdjBlkNb > 1 && rxAdjBlkN * rxAdjBlkNb == nBase) { l.n = rxAdjBlkN; l.nb = rxAdjBlkNb; }
  return l;
}
// the Laplace sigma block (rx_sg_<x>, after the nb blocks of n states): its rows read x, its own block and every
// sensitivity block
static inline int rk4sBlkSgTail(const std::vector<std::string> &st, int n, int nb) {
  if ((int)st.size() < n * (nb + 1)) return 0;
  for (int i = 0; i < n; i++) if (st[n * nb + i] != "rx_sg_" + st[i]) return 0;
  return 1;
}
// the model's state names -> (n, nb): leading plain states, then whole blocks named
// rx__sens_<x>_BY_<p>__ or rx_as_<x>_<p> (same <p> through a block)
static inline void rk4sBlkLayoutFromNames(const std::vector<std::string> &st, int &nOut, int &nbOut, int &sgOut) {
  nOut = nbOut = sgOut = 0;
  const int ns = (int)st.size();
  auto isSens = [](const std::string &s) { return s.rfind("rx__sens_", 0) == 0 || s.rfind("rx_as_", 0) == 0; };
  int n = 0;
  while (n < ns && !isSens(st[n])) n++;
  if (n == 0 || n == ns) return;
  auto suffix = [&](const std::string &s, const std::string &x, std::string &suf) {
    std::string a = "rx__sens_" + x + "_BY_", b = "rx_as_" + x + "_";
    if (s.rfind(a, 0) == 0) { suf = "A" + s.substr(a.size()); return true; }
    if (s.rfind(b, 0) == 0) { suf = "B" + s.substr(b.size()); return true; }
    return false;
  };
  int nb = 1;
  for (int b0 = n; b0 + n <= ns; b0 += n, nb++) {
    std::string suf0;
    bool ok = true;
    for (int i = 0; i < n && ok; i++) {
      std::string suf;
      ok = suffix(st[b0 + i], st[i], suf);
      if (ok) { if (i == 0) suf0 = suf; else ok = suf == suf0; }
    }
    if (!ok) break;
  }
  if (nb < 2) return;
  sgOut = rk4sBlkSgTail(st, n, nb);
  nOut = n; nbOut = nb + sgOut;
}

// the dense nBase x nBase Jacobian j (row-major) has the block form: every diagonal block is
// f_x (to round-off) and the blocks right of the first block column, off the diagonal, are zero
static inline bool rk4sBlkCheck(const rk4sBlkLay &l, int nBase, const double *j) {
  const int n = l.n;
  for (int r = 0; r < l.nb; ++r) {
    for (int c = 1; c < l.nb; ++c) {
      for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) {
        const double v = j[(size_t)(r * n + a) * nBase + c * n + b];
        if (r == c) {
          const double w = j[(size_t)a * nBase + b];
          if (std::fabs(v - w) > 1e-9 * (1.0 + std::fabs(w))) return false;
        } else if (v != 0.0) return false;
      }
    }
  }
  return true;
}
// whether any / every one of the nb flags is set
static inline bool rk4sBlkAny(const char *act, int nb) {
  for (int b = 0; b < nb; ++b) if (act[b]) return true;
  return false;
}
static inline bool rk4sBlkAll(const char *act, int nb) {
  for (int b = 0; b < nb; ++b) if (!act[b]) return false;
  return true;
}
// scratch + the batched explicit-RK transpose of one step for S sets
struct rk4sBlkScratch {
  std::vector<double> abar, Ybar, kbar;
  std::vector<double> cY, cKB, cAB;   // compact active-block work of rk4sBlkStepAct
  std::vector<int> cIdx;
  std::vector<const double *> cJv;
  std::vector<char> act;
};
// abar (nBase) = J^T kb, blocks flagged in act; fc = first n columns of J (nBase x n row-major)
static inline void rk4sBlkJT(int n, int nb, const double *fc, const double *kb, const char *act, double *abar) {
  for (int j = 0; j < n * nb; ++j) abar[j] = 0.0;
  for (int r = 0; r < nb; ++r) {
    if (!act[r]) continue;
    for (int ii = 0; ii < n; ++ii) {
      const double v = kb[r * n + ii];
      const double *row = fc + (size_t)(r * n + ii) * n;
      for (int j = 0; j < n; ++j) abar[j] += row[j] * v;
    }
    if (r >= 1) {
      double *ab = abar + r * n;
      for (int ii = 0; ii < n; ++ii) {
        const double v = kb[r * n + ii];
        const double *row = fc + (size_t)ii * n;
        for (int j = 0; j < n; ++j) ab[j] += row[j] * v;
      }
    }
  }
}

// Entries of F_X's first n columns and of F_p that are exactly zero at every stage of every
// step of this subject (structural zeros of the generated model, lhs constants) need no work:
// lists of the others.  Diagonal copies of f_x are applied to every active block.
struct rk4sBlkPat {
  int n = 0, nb = 0, np = 0;
  std::vector<char> fc, fp;                     // nonzero seen
  std::vector<int> fxA, fxJ, cpRow, cpJ, cpB, fpRow, fpP, fpB;
  void init(const rk4sBlkLay &l, int np_) { n = l.n; nb = l.nb; np = np_; rxMemAssign(adjointSweep, fc, (size_t)n * nb * n, 0); rxMemAssign(adjointSweep, fp, (size_t)n * nb * np, 0); }
  void add(const double *fcv, const double *fpv) {
    for (size_t i = 0; i < fc.size(); ++i) if (fcv[i] != 0.0) fc[i] = 1;
    for (size_t i = 0; i < fp.size(); ++i) if (fpv[i] != 0.0) fp[i] = 1;
  }
  void finish() {
    fxA.clear(); fxJ.clear(); cpRow.clear(); cpJ.clear(); cpB.clear(); fpRow.clear(); fpP.clear(); fpB.clear();
    for (int a = 0; a < n * nb; ++a) for (int j = 0; j < n; ++j) if (fc[(size_t)a * n + j]) {
      if (a < n) { fxA.push_back(a); fxJ.push_back(j); } else { cpRow.push_back(a); cpJ.push_back(j); cpB.push_back(a / n); }
    }
    for (int a = 0; a < n * nb; ++a) for (int p = 0; p < np; ++p) if (fp[(size_t)a * np + p]) { fpRow.push_back(a); fpP.push_back(p); fpB.push_back(a / n); }
  }
};
// abar = J^T kb over the active blocks; mu += F_p^T kb
static inline void rk4sBlkApply(const rk4sBlkPat &P, const double *fc, const double *fp, const double *kb,
                                const char *act, double *abar, double *mu) {
  const int n = P.n, nb = P.nb, nBase = n * nb;
  for (int j = 0; j < nBase; ++j) abar[j] = 0.0;
  const size_t nfx = P.fxA.size();
  for (size_t t = 0; t < nfx; ++t) {
    const int a = P.fxA[t], j = P.fxJ[t]; const double v = fc[(size_t)a * n + j];
    for (int b = 0; b < nb; ++b) if (act[b]) abar[b * n + j] += v * kb[b * n + a];
  }
  const size_t ncp = P.cpRow.size();
  for (size_t t = 0; t < ncp; ++t) {
    const int a = P.cpRow[t], j = P.cpJ[t];
    if (act[P.cpB[t]]) abar[j] += fc[(size_t)a * n + j] * kb[a];
  }
  const size_t nfp = P.fpRow.size();
  for (size_t t = 0; t < nfp; ++t) {
    const int a = P.fpRow[t];
    if (act[P.fpB[t]]) mu[P.fpP[t]] += fp[(size_t)a * P.np + P.fpP[t]] * kb[a];
  }
}

// The same pattern read from a Jacobian companion's sparse rows (the one-step engines on a companion-only
// expansion): entries of J's first n columns and of F_p as slots into the companion's value vector Jv (the
// slot is shared by equal entries, so the diagonal blocks equal f_x by construction).  No dense matrix is
// built and no block check runs per step: rk4sSpBlkPattern (end of lsoda_adjoint.cpp) checks the structure once.
struct rk4sSpPat {
  int n = 0, nb = 0, np = 0, nJ = 0;
  std::vector<int> fxA, fxJ, fxK, cpRow, cpJ, cpK, cpB, fpRow, fpP, fpK, fpB;
  // row a's entries are cpRS[a] .. cpRS[a + 1] of the cp lists (fpRS: of the fp lists); rows ascend
  std::vector<int> cpRS, fpRS;
  // F_p of the blocks >= 1 by parameter: block r, parameter p has the entries fqS[r * np + p] .. fqS[r * np + p + 1]
  // of fqA (row within the block) and fqK (value slot), rows ascending
  std::vector<int> fqS, fqA, fqK;
  // diagonal-block entries of blocks >= 1 that sit in another slot than block 0's equal entry (dgK[i] against dgK0[i]):
  // the sweep uses block 0's slot for every block, so the values are compared when the stage Jacobians are read
  std::vector<int> dgK, dgK0;
  // the sigma block (the last one, Laplace model) also reads the blocks 1 .. nb - 2: its entries (row, column
  // within the block, slot, block read), rows ascending; sgBlk[c]: block c is read
  std::vector<int> sgRow, sgJ, sgK, sgB;
  std::vector<char> sgBlk;
  bool sg() const { return !sgRow.empty(); }
};
// y[j] = c * x[j] and y[j] += c * x[j] on disjoint arrays (restrict: the loops vectorize; the products and sums are the
// scalar loop's, one rounding each)
static inline void rk4sScaleTo(double *__restrict y, double c, const double *__restrict x, int n) {
  for (int j = 0; j < n; ++j) y[j] = c * x[j];
}
static inline void rk4sAxpyTo(double *__restrict y, const double *__restrict x, double c, int n) {
  for (int j = 0; j < n; ++j) y[j] += c * x[j];
}
static inline bool rk4sSpDiagEq(const rk4sSpPat &P, const double *Jv) {
  for (size_t i = 0; i < P.dgK.size(); ++i) {
    const double v = Jv[P.dgK[i]], w = Jv[P.dgK0[i]];
    if (v != w && std::fabs(v - w) > 1e-9 * (1.0 + std::fabs(w))) return false;
  }
  return true;
}
// the companion's second-derivative entries (stiff methods): dJ/dtheta entry q = (i*nB + u)*np + p, dJ/dy entry
// q = (i*nB + u)*nB + r, each with its slot k in the companion's second-derivative values (nH of them)
struct rk4sSpTen { int nH = 0; std::vector<int> jpQ, jpK, jyQ, jyK; };
// the sigma costate feeds the blocks it reads: they are active with it
static inline void rk4sSgAct(const rk4sSpPat &P, char *ac, bool on) {
  if (on && P.sg() && ac[P.nb - 1]) for (int b = 1; b < P.nb - 1; ++b) if (P.sgBlk[b]) ac[b] = 1;
}
// abar = J^T kb over the active blocks; mu += F_p^T kb  (same order of terms as rk4sBlkApply)
static inline void rk4sBlkApplyJ(const rk4sSpPat &P, const double *Jv, const double *kb,
                                 const char *act, double *abar, double *mu) {
  const int n = P.n, nb = P.nb, nBase = n * nb;
  for (int j = 0; j < nBase; ++j) abar[j] = 0.0;
  const size_t nfx = P.fxA.size();
  for (size_t t = 0; t < nfx; ++t) {
    const int a = P.fxA[t], j = P.fxJ[t]; const double v = Jv[P.fxK[t]];
    for (int b = 0; b < nb; ++b) if (act[b]) abar[b * n + j] += v * kb[b * n + a];
  }
  const size_t ncp = P.cpRow.size();
  for (size_t t = 0; t < ncp; ++t) {
    if (act[P.cpB[t]]) abar[P.cpJ[t]] += Jv[P.cpK[t]] * kb[P.cpRow[t]];
  }
  for (size_t t = 0; t < P.sgRow.size(); ++t) {
    if (act[P.nb - 1] && act[P.sgB[t]]) abar[P.sgB[t] * n + P.sgJ[t]] += Jv[P.sgK[t]] * kb[P.sgRow[t]];
  }
  const size_t nfp = P.fpRow.size();
  for (size_t t = 0; t < nfp; ++t) {
    if (act[P.fpB[t]]) mu[P.fpP[t]] += Jv[P.fpK[t]] * kb[P.fpRow[t]];
  }
}

// Lane form of one explicit-RK step transposed for S sets on the companion's value vectors.  The block-0 vectors of
// the active sets are the first lanes (lane ai is the ai-th active set; MU, np x A2, holds their F_p^T kb sums, set ai
// at p * A2 + ai).  The vectors of blocks >= 1 are linear and autonomous (J_x only), so the active (set, block)
// vectors that are proportional to each other are one class, one lane swept once, after the block-0 lanes (the FOCEI
// sets: every Hessian-row set carries the same vector in its block, so those q vectors are one; the full set's
// blocks join it only where they are multiples of it).  A member (set, block r, class a, factor c) is c times its
// class's vector: its coupling into its set's block 0 (C_r^T) and its F_p^T sum are those of the class's lane,
// scaled by c, and the vector written back is c times the class's.  State j of lane q is at j * L2 + q (L2 = A2 +
// number of classes), so one entry of J reads its value once for all lanes.  Equal vectors have c = 1 and are
// bit-identical to their class's; proportional ones differ by rounding only (the test is rk4sLaneTol).  F_p^T is
// formed once per step over the stages, so its sums differ from the single-set pass by rounding only.
struct rk4sLaneScr {
  std::vector<double> Y, Y0, KB, AB, MU;   // KB: the stage kb of every stage (stage i at i * m)
  struct Mem { int r, cls, ai; double c; };   // a member: block r of the active set ai is c times class cls's vector
  std::vector<Mem> mem;                       // ordered by block
  std::vector<int> setOf, clsSet, clsBlk;   // set of each block-0 lane; (set, block) holding each class's vector
  std::vector<int> gOff;                    // the start of each block's members in mem
  std::vector<double> clsNorm;
  std::vector<char> clsEx;   // a class of one vector that no other joins (a block that the sigma block feeds)
  std::vector<int> sgOf;     // by active set: the member holding its sigma block, or -1
};
static const double rk4sLaneTol = 1e-14;   // proportional: max |v - c ref| <= tol max |v|
// the lanes of the active flags act (S x nb, block 0 of an active set is on): setOf, classes and members filled; the
// number of lanes returned, A the number of active sets
// the class of the vector v of block r of set k among the classes so far (a new one when none fits): its factor in c
static inline int rk4sLaneClass(int n, int r, int k, const double *v, std::vector<double> *const *lamS, rk4sLaneScr &w,
                                double &c, bool ex) {
  double vmax = 0.0;
  for (int j = 0; j < n; ++j) vmax = std::max(vmax, std::fabs(v[j]));
  for (int q = 0; q < (int)w.clsSet.size() && !ex; ++q) {
    if (w.clsEx[q]) continue;
    const double *ref = lamS[w.clsSet[q]]->data() + (size_t)w.clsBlk[q] * n;
    double d = 0.0, dev = 0.0;
    for (int j = 0; j < n; ++j) d += v[j] * ref[j];
    const double cq = d / w.clsNorm[q];
    for (int j = 0; j < n; ++j) dev = std::max(dev, std::fabs(v[j] - cq * ref[j]));
    if (dev <= rk4sLaneTol * vmax) { c = cq; return q; }
  }
  double d = 0.0;
  for (int j = 0; j < n; ++j) d += v[j] * v[j];
  w.clsSet.push_back(k); w.clsBlk.push_back(r); w.clsNorm.push_back(d); w.clsEx.push_back(ex);
  c = 1.0;
  return (int)w.clsSet.size() - 1;
}
// whether block r of set k is fed by its set's sigma costate: those vectors are no multiples of the others
static inline bool rk4sSgAllow(bool ok) { return ok && rxAdjBlkSg; }
// no pattern: n = 2 stays dense, so does the sigma block
static inline bool rk4sSpDense(int n) { return n < 3 || rxAdjBlkSg; }
static inline bool rk4sLaneExcl(const rk4sSpPat &P, const char *act, int k, int r) {
  return P.sg() && r < P.nb - 1 && P.sgBlk[r] && act[(size_t)k * P.nb + P.nb - 1];
}
static inline int rk4sLaneBuild(int S, int nb, int n, const char *act, std::vector<double> *const *lamS,
                                rk4sLaneScr &w, int &A, const rk4sSpPat &P) {
  w.setOf.clear(); w.mem.clear(); w.clsSet.clear(); w.clsBlk.clear(); w.clsNorm.clear(); w.clsEx.clear();
  std::vector<int> &ai = w.gOff;   // (index among the active sets; the block starts below)
  rxMemAssign(adjointSweep, ai, (size_t)S, -1);
  A = 0;
  for (int k = 0; k < S; ++k) if (act[(size_t)k * nb]) { ai[k] = A++; w.setOf.push_back(k); }
  for (int r = 1; r < nb; ++r) for (int k = 0; k < S; ++k) {
    if (!act[(size_t)k * nb + r]) continue;
    double c = 1.0;
    const int a = rk4sLaneClass(n, r, k, lamS[k]->data() + (size_t)r * n, lamS, w, c, rk4sLaneExcl(P, act, k, r));
    w.mem.push_back({r, a, ai[k], c});
  }
  w.gOff.clear();   // the members of block r (they are in block order): mem[gOff[r]] .. mem[gOff[r + 1]]
  for (int r = 0, i = 0; r <= nb; ++r) {
    while (i < (int)w.mem.size() && w.mem[i].r < r) ++i;
    w.gOff.push_back(i);
  }
  w.sgOf.assign((size_t)A, -1);
  if (P.sg()) for (int i = 0; i < (int)w.mem.size(); ++i) if (w.mem[i].r == nb - 1) w.sgOf[w.mem[i].ai] = i;
  return A + (int)w.clsSet.size();
}
// KB = (Y0 ? hb * Y0 : KB) + the first nt terms c[q] * p[q] over m values, each value summed left to right
// (the order of the pushes)
static inline void rk4sAddTerms(double *__restrict KB, int m, int nt, const double *c, const double *const *p,
                                const double *Y0 = NULL, double hb = 0.0) {
#define RK4S_T0 double t = Y0 != NULL ? hb * Y0[j] : KB[j]
  switch (nt) {
  case 4:
    for (int j = 0; j < m; ++j) {
      RK4S_T0; t += c[0] * p[0][j]; t += c[1] * p[1][j]; t += c[2] * p[2][j]; t += c[3] * p[3][j]; KB[j] = t;
    }
    break;
  case 3:
    for (int j = 0; j < m; ++j) { RK4S_T0; t += c[0] * p[0][j]; t += c[1] * p[1][j]; t += c[2] * p[2][j]; KB[j] = t; }
    break;
  case 2: for (int j = 0; j < m; ++j) { RK4S_T0; t += c[0] * p[0][j]; t += c[1] * p[1][j]; KB[j] = t; } break;
  case 1: for (int j = 0; j < m; ++j) { RK4S_T0; t += c[0] * p[0][j]; KB[j] = t; } break;
  default: if (Y0 != NULL) for (int j = 0; j < m; ++j) KB[j] = hb * Y0[j]; break;
  }
#undef RK4S_T0
}
// stage kb: h b_i Y0 + sum_{l>i} h A[l][i] abar_l over m values (the order of the pushes into the earlier stages)
static inline void rk4sLaneKb(int sN, int i, const double *A, const double *b, double h, int m,
                              const double *__restrict Y0, const double *AB, double *__restrict KB) {
  const double hb = h * b[i];
  double c[4]; const double *p[4]; int nt = 0;
  const double *y0 = Y0;   // the first group starts from h b_i Y0
  for (int l = sN - 1; l > i; --l) {
    const double a = A[(size_t)l * sN + i];
    if (a == 0.0) continue;
    c[nt] = h * a; p[nt] = AB + (size_t)l * m;
    if (++nt == 4) { rk4sAddTerms(KB, m, nt, c, p, y0, hb); y0 = NULL; nt = 0; }
  }
  if (nt > 0 || y0 != NULL) rk4sAddTerms(KB, m, nt, c, p, y0, hb);
}
// ab[row rj(t)][0..cnt) += jv[rk(t)] * kb[row ra(t)][0..cnt) for the nt entries, rows of kb at stride sk and of ab at
// sa (LT > 0: cnt is a compile-time constant)
template <int LT>
static inline void rk4sLaneRun(int nt, const int *ra, const int *rj, const int *rk, const double *jv,
                               const double *__restrict kb, int sk, double *__restrict ab, int sa, int cnt) {
  const int L = LT > 0 ? LT : cnt;
  for (int t = 0; t < nt; ++t) {
    const double v = jv[rk[t]];
    double *__restrict d = ab + (size_t)rj[t] * sa;
    const double *__restrict sr = kb + (size_t)ra[t] * sk;
    for (int q = 0; q < L; ++q) d[q] += v * sr[q];
  }
}
typedef void (*rk4sLaneRunFn)(int, const int *, const int *, const int *, const double *, const double *, int,
                              double *, int, int);
#define RK4S_LR(L) rk4sLaneRun<L>
static inline void rk4sLaneRunAny(int nt, const int *ra, const int *rj, const int *rk, const double *jv,
                                  const double *kb, int sk, double *ab, int sa, int cnt) {
  static const rk4sLaneRunFn fn[33] = {
    RK4S_LR(0), RK4S_LR(1), RK4S_LR(2), RK4S_LR(3), RK4S_LR(4), RK4S_LR(5), RK4S_LR(6), RK4S_LR(7), RK4S_LR(8),
    RK4S_LR(9), RK4S_LR(10), RK4S_LR(11), RK4S_LR(12), RK4S_LR(13), RK4S_LR(14), RK4S_LR(15), RK4S_LR(16),
    RK4S_LR(17), RK4S_LR(18), RK4S_LR(19), RK4S_LR(20), RK4S_LR(21), RK4S_LR(22), RK4S_LR(23), RK4S_LR(24),
    RK4S_LR(25), RK4S_LR(26), RK4S_LR(27), RK4S_LR(28), RK4S_LR(29), RK4S_LR(30), RK4S_LR(31), RK4S_LR(32)};
  fn[cnt >= 1 && cnt <= 32 ? cnt : 0](nt, ra, rj, rk, jv, kb, sk, ab, sa, cnt);
}
#undef RK4S_LR
// the entries of J_x and the coupling of one stage over all lanes: ab += J_x^T kb.  The coupling goes by entry for
// each block: a member's class lane (kb at lane A2 + class) times C_r, with the member's factor, into the block-0 lane
// of the member's set
// the members of one block, up to NU at a time: NU > 0 a compile-time count
template <int NU>
static inline void rk4sLaneCpl(const rk4sSpPat &P, int L2, int A2, int r, const double *jv, const rk4sLaneScr::Mem *mb,
                               int nm, const double *__restrict kb, double *__restrict ab) {
  const int n = P.n, NN = NU > 0 ? NU : nm;
  int ai[8], cl[8]; double cc[8];
  for (int u = 0; u < NN; ++u) { ai[u] = mb[u].ai; cl[u] = A2 + mb[u].cls; cc[u] = mb[u].c; }
  const int *cpJ = P.cpJ.data(), *cpK = P.cpK.data(), *cpRow = P.cpRow.data(), *cpRS = P.cpRS.data();
  for (int e = cpRS[r * n]; e < cpRS[(r + 1) * n]; ++e) {
    const double v = jv[cpK[e]];
    double *__restrict d = ab + (size_t)cpJ[e] * L2;
    const double *sr = kb + (size_t)(cpRow[e] - r * n) * L2;
    for (int u = 0; u < NN; ++u) d[ai[u]] += (v * cc[u]) * sr[cl[u]];
  }
}
// the sigma block's reads of the blocks 1 .. nb - 2 (after the diagonal entries of those blocks, as in the dense
// order): a read block that is a class of its own gets its set's sigma vector
static inline void rk4sLaneSg(const rk4sSpPat &P, int L2, int A2, const double *jv, const rk4sLaneScr &w,
                              const double *__restrict kb, double *__restrict ab) {
  const int n = P.n, r0 = (P.nb - 1) * n;
  for (size_t e = 0; e < P.sgRow.size(); ++e) {
    const double v = jv[P.sgK[e]];
    const int c = P.sgB[e];
    for (int u = w.gOff[c]; u < w.gOff[c + 1]; ++u) {
      const rk4sLaneScr::Mem &m = w.mem[u];
      if (!w.clsEx[m.cls] || w.sgOf[m.ai] < 0) continue;
      const rk4sLaneScr::Mem &g = w.mem[w.sgOf[m.ai]];
      ab[(size_t)P.sgJ[e] * L2 + A2 + m.cls] += (v * g.c) * kb[(size_t)(P.sgRow[e] - r0) * L2 + A2 + g.cls];
    }
  }
}
static inline void rk4sLaneJx(const rk4sSpPat &P, int L2, int A2, const double *jv, const rk4sLaneScr &w,
                              const double *__restrict kb, double *__restrict ab) {
  rk4sLaneRunAny((int)P.fxA.size(), P.fxA.data(), P.fxJ.data(), P.fxK.data(), jv, kb, L2, ab, L2, L2);
  for (int r = 1; r < P.nb; ++r) {
    const rk4sLaneScr::Mem *mb = w.mem.data() + w.gOff[r];
    const int nm = w.gOff[r + 1] - w.gOff[r];
    switch (nm) {
    case 0: break;
    case 1: rk4sLaneCpl<1>(P, L2, A2, r, jv, mb, nm, kb, ab); break;
    case 2: rk4sLaneCpl<2>(P, L2, A2, r, jv, mb, nm, kb, ab); break;
    case 3: rk4sLaneCpl<3>(P, L2, A2, r, jv, mb, nm, kb, ab); break;
    default:
      for (int u0 = 0; u0 < nm; u0 += 8) rk4sLaneCpl<0>(P, L2, A2, r, jv, mb + u0, nm - u0 < 8 ? nm - u0 : 8, kb, ab);
    }
  }
  if (P.sg()) rk4sLaneSg(P, L2, A2, jv, w, kb, ab);
}
// mu += F_p^T kb of every stage of a step (KBA: stage i's kb at i * m; Jv[i]: its companion values).  F_p only
// feeds mu, so it is formed after the stage recursion: each entry's indices are read once for all stages and
// lanes.  Block 0's lanes are the sets in order (contiguous in MU); the other blocks go by parameter, two lanes at a
// time, the sums kept in registers over the entries and stages (stage sN - 1 first).
template <int LT>
static inline void rk4sLaneFp0(const rk4sSpPat &P, int sN, int L2, int A2, int m, const double *const *Jv,
                               const double *KBA, double *mu) {
  const int nb0 = P.fpRS[P.n], L = LT > 0 ? LT : A2;
  const int *fpRow = P.fpRow.data(), *fpP = P.fpP.data(), *fpK = P.fpK.data();
  for (int t = 0; t < nb0; ++t) {
    double *__restrict d = mu + (size_t)fpP[t] * A2;
    const double *__restrict sr = KBA + (size_t)fpRow[t] * L2;
    const int k = fpK[t];
    for (int i = sN - 1; i >= 0; --i) {
      const double v = Jv[i][k];
      for (int q = 0; q < L; ++q) d[q] += v * sr[(size_t)i * m + q];
    }
  }
}
typedef void (*rk4sLaneFp0Fn)(const rk4sSpPat &, int, int, int, int, const double *const *, const double *, double *);
#define RK4S_F0(L) rk4sLaneFp0<L>
template <int NU>
static inline void rk4sLaneFpMem(const rk4sSpPat &P, int sN, int L2, int A2, int m, const double *const *Jv,
                                 const rk4sLaneScr::Mem *mb, int nm, int r, const double *KBA, double *mu) {
  const int np = P.np, NN = NU > 0 ? NU : nm;
  const int *fqS = P.fqS.data(), *fqA = P.fqA.data(), *fqK = P.fqK.data();
  int ai[8], cl[8]; double cc[8];
  for (int u = 0; u < NN; ++u) { ai[u] = mb[u].ai; cl[u] = A2 + mb[u].cls; cc[u] = mb[u].c; }
  for (int p = 0; p < np; ++p) {
    double f[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    for (int t = fqS[(size_t)r * np + p]; t < fqS[(size_t)r * np + p + 1]; ++t) {
      const int k = fqK[t];
      const double *sr = KBA + (size_t)fqA[t] * L2;
      for (int i = sN - 1; i >= 0; --i) {
        const double v = Jv[i][k];
        for (int u = 0; u < NN; ++u) f[u] += v * sr[(size_t)i * m + cl[u]];
      }
    }
    for (int u = 0; u < NN; ++u) mu[(size_t)p * A2 + ai[u]] += cc[u] * f[u];
  }
}
static inline void rk4sLaneFpBlk(const rk4sSpPat &P, int sN, int L2, int A2, int m, const double *const *Jv,
                                 const rk4sLaneScr::Mem *mb, int nm, int r, const double *KBA, double *mu) {
  switch (nm) {
  case 1: rk4sLaneFpMem<1>(P, sN, L2, A2, m, Jv, mb, nm, r, KBA, mu); break;
  case 2: rk4sLaneFpMem<2>(P, sN, L2, A2, m, Jv, mb, nm, r, KBA, mu); break;
  case 3: rk4sLaneFpMem<3>(P, sN, L2, A2, m, Jv, mb, nm, r, KBA, mu); break;
  default:
    for (int u0 = 0; u0 < nm; u0 += 8)
      rk4sLaneFpMem<0>(P, sN, L2, A2, m, Jv, mb + u0, nm - u0 < 8 ? nm - u0 : 8, r, KBA, mu);
  }
}
static inline void rk4sLaneFp(const rk4sSpPat &P, int sN, int L2, int A2, int m, const double *const *Jv,
                              const rk4sLaneScr &w, const double *KBA, double *mu) {
  static const rk4sLaneFp0Fn fn[17] = {
    RK4S_F0(0), RK4S_F0(1), RK4S_F0(2), RK4S_F0(3), RK4S_F0(4), RK4S_F0(5), RK4S_F0(6), RK4S_F0(7), RK4S_F0(8),
    RK4S_F0(9), RK4S_F0(10), RK4S_F0(11), RK4S_F0(12), RK4S_F0(13), RK4S_F0(14), RK4S_F0(15), RK4S_F0(16)};
  fn[A2 >= 1 && A2 <= 16 ? A2 : 0](P, sN, L2, A2, m, Jv, KBA, mu);
  for (int r = 1; r < P.nb; ++r)
    if (w.gOff[r + 1] > w.gOff[r])
      rk4sLaneFpBlk(P, sN, L2, A2, m, Jv, w.mem.data() + w.gOff[r], w.gOff[r + 1] - w.gOff[r], r, KBA, mu);
}
#undef RK4S_F0
// the costates of the lanes and the quadratures of the active sets into Y and MU (toLanes) or back out
static inline void rk4sLaneMove(const rk4sSpPat &P, int L2, int A2, const rk4sLaneScr &w,
                                std::vector<double> *const *lamS, std::vector<double> *const *muS, double *Y,
                                double *MU, bool toLanes) {
  const int n = P.n, np = P.np;
  for (int ai = 0; ai < A2; ++ai) {
    double *lam = lamS[w.setOf[ai]]->data();
    for (int j = 0; j < n; ++j) {
      if (toLanes) Y[(size_t)j * L2 + ai] = lam[j]; else lam[j] = Y[(size_t)j * L2 + ai];
    }
  }
  for (int a = 0; a < (int)w.clsSet.size(); ++a) {   // a class's lane is its first member's vector
    const double *lam = lamS[w.clsSet[a]]->data() + (size_t)w.clsBlk[a] * n;
    if (toLanes) for (int j = 0; j < n; ++j) Y[(size_t)j * L2 + A2 + a] = lam[j];
  }
  if (!toLanes) for (const rk4sLaneScr::Mem &x : w.mem) {
    double *lam = lamS[w.setOf[x.ai]]->data() + (size_t)x.r * n;
    for (int j = 0; j < n; ++j) lam[j] = x.c * Y[(size_t)j * L2 + A2 + x.cls];
  }
  for (int ai = 0; ai < A2; ++ai) {
    double *mu = muS[w.setOf[ai]]->data();
    for (int p = 0; p < np; ++p) {
      if (toLanes) MU[(size_t)p * A2 + ai] = mu[p]; else mu[p] = MU[(size_t)p * A2 + ai];
    }
  }
}
// One step for the S sets (lam, mu per set; act: S x nb flags, block 0 on for every set that takes part); the sets
// that do not take part are left as they are.  Jv[i]: stage i's companion values.
static inline void rk4sLaneStep(const rk4sSpPat &P, int sN, const double *A, const double *b, double h,
                                const double *const *Jv, int S, const char *act, std::vector<double> *const *lamS,
                                std::vector<double> *const *muS, rk4sLaneScr &w) {
  int NA = 0;
  const int L = rk4sLaneBuild(S, P.nb, P.n, act, lamS, w, NA, P), L2 = L, A2 = NA, m = P.n * L2;
  rxMemAssign(adjointSweep, w.Y, (size_t)m, 0.0); rxMemResize(adjointSweep, w.KB, (size_t)sN * m);
  rxMemResize(adjointSweep, w.Y0, (size_t)m); rxMemResize(adjointSweep, w.AB, (size_t)sN * m);
  rxMemAssign(adjointSweep, w.MU, (size_t)P.np * A2, 0.0);
  rk4sLaneMove(P, L2, A2, w, lamS, muS, w.Y.data(), w.MU.data(), true);
  for (int j = 0; j < m; ++j) w.Y0[j] = w.Y[j];
  for (int i = sN - 1; i >= 0; --i) {
    double *kbi = w.KB.data() + (size_t)i * m;
    rk4sLaneKb(sN, i, A, b, h, m, w.Y0.data(), w.AB.data(), kbi);
    double *abi = w.AB.data() + (size_t)i * m;
    for (int j = 0; j < m; ++j) abi[j] = 0.0;
    rk4sLaneJx(P, L2, A2, Jv[i], w, kbi, abi);
    for (int j = 0; j < m; ++j) w.Y[j] += abi[j];
  }
  rk4sLaneFp(P, sN, L2, A2, m, Jv, w, w.KB.data(), w.MU.data());
  rk4sLaneMove(P, L2, A2, w, lamS, muS, w.Y.data(), w.MU.data(), false);
}

// W^T x = b for nc right-hand sides at once: row i of B at B + i*ldb, columns 0..nc-1 (dgetrs's steps; row swaps, unit lower,
// upper; each column sees the operations luSolveT does)
static inline void rk4sLuSolveTMulti(const double *W, int n, const int *piv, double *B, int ldb, int nc) {
  for (int i = 0; i < n; ++i) {
    const int ip = piv[i] - 1;
    if (ip != i) { double *x = B + (size_t)i * ldb, *y = B + (size_t)ip * ldb; for (int q = 0; q < nc; ++q) { const double t = x[q]; x[q] = y[q]; y[q] = t; } }
  }
  for (int k = 0; k < n; ++k) {
    const double *c = W + (size_t)k * n, *bk = B + (size_t)k * ldb;
    for (int i = k + 1; i < n; ++i) { const double f = c[i]; double *bi = B + (size_t)i * ldb; for (int q = 0; q < nc; ++q) bi[q] -= bk[q] * f; }
  }
  for (int k = n - 1; k >= 0; --k) {
    const double *c = W + (size_t)k * n; double *bk = B + (size_t)k * ldb;
    const double d = c[k];
    for (int q = 0; q < nc; ++q) bk[q] /= d;
    for (int i = 0; i < k; ++i) { const double f = c[i]; double *bi = B + (size_t)i * ldb; for (int q = 0; q < nc; ++q) bi[q] -= bk[q] * f; }
  }
}
// dst += a * src over the active blocks (flat when all are active)
static inline void rk4sBlkAxpy(double *__restrict dst, const double *__restrict src, double a, int n, int nb, const char *act, bool all) {
  if (all) { const int m = n * nb; for (int j = 0; j < m; ++j) dst[j] += a * src[j]; return; }
  for (int r = 0; r < nb; ++r) if (act[r]) for (int j = r * n; j < (r + 1) * n; ++j) dst[j] += a * src[j];
}
#pragma GCC pop_options
#endif
