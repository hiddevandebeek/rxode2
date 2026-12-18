// The solver-independent pair accumulator of the exact outer Hessian sweep (lsAdjPr): row[pair (a, b)] += sc W_a' M W_b.
// Included after adjSeed.h by lsoda_adjoint.cpp (the Nordsieck sweep) and read by the one-step engines of rk4s.cpp
// through the rk4sSp* bridge, so every solver forms its pair rows with the same code.
#ifndef RXODE2_ADJPAIR_H
#define RXODE2_ADJPAIR_H
// ---- pair quadratures ----------------------------------------------------------
// The second-order tangent of the solve along directions (a, b) obeys the step recursion of a parameter tangent
// with the forcing g_ab = D2F[W_a, W_b] at the step's state, W_d = (the recorded tangent states of d, e_par[d]):
// its contraction with a set's seeds is the set's quadrature of g_ab, accumulated wherever F_p is.  g_ab for all
// pairs comes from the companion's second-derivative states (one call per step, shared by the sets); the outputs'
// D2G[W_a, W_b] at the observations and the initial values' second derivatives are the same contraction.
struct lsAdjPr {
  bool on = false, gOn = false;   // gOn: the output gradients [e3, e4) form the sets' covers from output seeds
  int nSeed = 0;   // outputs with seeds (the first nOut also have second derivatives)
  int eM[5] = {0, 0, 0, 0, 0};   // [eM[k], eM[k + 1]): the rows of the dosing modifiers of kind k (f, lag, rate, dur)
  int eF0 = 0, eF1 = 0, eL1 = 0;   // (the bioavailability rows [eF0, eF1), the lag rows [eF1, eL1))
  int nB = 0, nVar = 0, nDir = 0, npr = 0, nOut = 0, e1 = 0, e2 = 0, e3 = 0, e4 = 0;
  // entries: [0, e1) equations, [e1, e2) outputs, [e2, e3) initial values, [e3, e4) the outputs' gradients (row, state)
  const int *h2 = NULL, *tan = NULL;
  std::vector<int> dOff, dList, vOff, vList;   // the directions with a tangent in variable v; the variables of d
  std::vector<double> W, M, WT, PT, acc;   // W[d][v]; WT, PT by variable (v * ndp + d), ndp = nDir rounded up to even
  // the table of the equation entries by cell (u, r): the cell and the companion slot of each entry, the next row's
  // first entry; setW's (W slot, y index) pairs and the gather of W into WT; the terms of PT's rows (by cell) and the
  // variables the cells touch, with each direction's list of them
  std::vector<int> eCell, eH, eNx, sDst, sSrc, gDst, gSrc, tRow, tOff, tC, tS, vLU, vOU, rOff, rEnd;
  std::vector<char> spS, rSp;   // sources with few directions (terms add per direction); the runs of a row's terms
  int nC = 0, ndp = 0;
  void (lsAdjPr::*fRows)() = NULL;   // rowsP and pairs for the width ndp
  void (lsAdjPr::*fPairs)(double *, double) = NULL;
  // the entry ranges e1..e4 (the dose rows past e4 are lsAdjSp's)
  void ranges(const rk4sAdjSt &A) {
    e4 = (int)(A.h2.size() / 4);
    while (e4 > 0 && h2[4 * (e4 - 1)] >= RXADJ_DROW) --e4;
    eM[0] = e4;
    for (int k = 0; k < 4; ++k)
      for (eM[k + 1] = eM[k]; eM[k + 1] < (int)(A.h2.size() / 4) && h2[4 * eM[k + 1]] >= RXADJ_MROW &&
                              h2[4 * eM[k + 1]] < RXADJ_MROW + (k + 1) * RXADJ_MSTEP; ++eM[k + 1]) {}
    eF0 = eM[0]; eF1 = eM[1]; eL1 = eM[2];
    for (e1 = 0; e1 < e4 && h2[4 * e1] < A.h2Nb; ++e1) {}
    for (e2 = e1; e2 < e4 && h2[4 * e2] < A.h2Nb + nOut; ++e2) {}
    for (e3 = e2; e3 < e4 && h2[4 * e3] < 2 * A.h2Nb + nOut; ++e3) {}
  }
  // rows in order; variables in range
  bool rowsOk(const rk4sAdjSt &A, int np) const {
    for (int e = 0; e < e4; ++e) {
      const int *q = h2 + 4 * e;
      if (q[1] < 0 || q[2] < q[1] || q[0] >= 2 * A.h2Nb + nOut + A.pairNOut || (e > 0 && q[0] < q[-4])) return false;
      if (e < e3 ? q[2] >= nVar : q[1] >= nB + np) return false;
    }
    return true;
  }
  // whether direction d has a tangent in variable v
  bool hasTan(const rk4sAdjSt &A, int d, int v) const {
    return v < nB ? tan[(size_t)d * nB + v] >= 0 : A.pairPar[d] == v - nB;
  }
  // dList/dOff: the directions with a tangent in each variable; vList/vOff: the variables of each direction
  void dirLists(const rk4sAdjSt &A) {
    rxMemAssign(adjointSweep, dOff, nVar + 1, 0);
    for (int v = 0; v < nVar; ++v) {
      for (int d = 0; d < nDir; ++d) if (hasTan(A, d, v)) dList.push_back(d);
      dOff[v + 1] = (int)dList.size();
    }
    rxMemAssign(adjointSweep, vOff, nDir + 1, 0);
    for (int d = 0; d < nDir; ++d) {
      for (int v = 0; v < nVar; ++v) if (hasTan(A, d, v)) vList.push_back(v);
      vOff[d + 1] = (int)vList.size();
    }
  }
  // the pair directions apply: a supported dependence and every tangent a recorded state
  static bool pairOk(const rk4sAdjSt &A, int nRec) {
    if (A.pairNDir <= 0 || A.h2Nb <= 0 || !(A.h2Dep == 0 || A.h2Dep == 2 || A.h2Dep == 3)) return false;
    for (int t : A.pairTan) if (t >= nRec) return false;
    return true;
  }
  bool init(bool spOn, int spNb, int spNp, int nRec) {
    const rk4sAdjSt &A = rk4sAdj();
    if (!spOn || A.pairNBase != spNb || A.h2Nb < 0 || A.h2Nb > spNb) return false;
    nB = spNb; nVar = nB + A.h2Nh; nOut = A.h2NOut;
    if (nOut > A.pairNOut) return false;   // (the seeds may cover further, gradient-only outputs)
    nSeed = A.pairNOut;
    h2 = A.h2.data(); tan = A.pairTan.data();
    ranges(A);
    if (!rowsOk(A, spNp)) return false;
    bool prOk = pairOk(A, nRec);
    gOn = A.pairSeedCover && (prOk || A.pairNDir <= 0);
    if (!prOk) return false;
    nDir = A.pairNDir; npr = rk4sPairN(nDir);
    dirLists(A);
    rxMemAssign(adjointSweep, W, (size_t)nDir * nVar, 1.0);
    ndp = (nDir + 1) & ~1;
    rxMemAssign(adjointSweep, acc, (size_t)ndp, 0.0);
    rxMemAssign(adjointSweep, WT, (size_t)nVar * ndp, 0.0); rxMemAssign(adjointSweep, PT, (size_t)nVar * ndp, 0.0);
    buildTables(A);
    return on = true;
  }
  // the per-call tables of quad (once): cells in order of first appearance, the variable lists
  void buildTables(const rk4sAdjSt &A) {
    const int nE = (int)(A.h2.size() / 4);
    std::vector<int> id((size_t)nVar * nVar, -1), cU, cR;
    rxMemAssign(adjointSweep, eCell, (size_t)nE, 0); rxMemAssign(adjointSweep, eH, (size_t)nE, 0);
    rxMemAssign(adjointSweep, eNx, (size_t)nE, 0);
    for (int e = 0; e < nE; ++e) {
      int u = h2[4 * e + 1], r = h2[4 * e + 2];
      if (u < 0 || u >= nVar || r < 0 || r >= nVar) u = r = 0;   // (an entry no quadrature reads)
      int &c = id[(size_t)u * nVar + r];
      if (c < 0) { c = (int)cU.size(); cU.push_back(u); cR.push_back(r); }
      eCell[e] = c; eH[e] = h2[4 * e + 3];
    }
    for (int e = nE - 1; e >= 0; --e) eNx[e] = (e + 1 < nE && h2[4 * e + 4] == h2[4 * e]) ? eNx[e + 1] : e + 1;
    nC = (int)cU.size();
    rxMemAssign(adjointSweep, M, (size_t)nC, 0.0);
    termTables(cU, cR);
    dirTables();
    pickWidth();
  }
  // the terms of each variable's row of PT in the order of the cells: PT[u] += m WT[r], PT[r] += m WT[u]
  void termTables(const std::vector<int> &cU, const std::vector<int> &cR) {
    std::vector<std::vector<int> > tm((size_t)nVar), ts((size_t)nVar);
    for (int c = 0; c < nC; ++c) {
      tm[cU[c]].push_back(c); ts[cU[c]].push_back(cR[c]);
      if (cU[c] != cR[c]) { tm[cR[c]].push_back(c); ts[cR[c]].push_back(cU[c]); }
    }
    tRow.clear(); rxMemAssign(adjointSweep, tOff, 1, 0); tC.clear(); tS.clear();
    for (int v = 0; v < nVar; ++v) {
      if (tm[v].empty()) continue;
      tRow.push_back(v);
      tC.insert(tC.end(), tm[v].begin(), tm[v].end()); tS.insert(tS.end(), ts[v].begin(), ts[v].end());
      tOff.push_back((int)tC.size());
    }
    termRuns();
  }
  // a source with a tangent in at most a quarter of the directions (the parameter variables: one) adds m WT[s][d] for
  // those only; the terms of a row in order, in runs of the same kind (the dense runs keep PT's row in registers)
  void termRuns() {
    rxMemAssign(adjointSweep, spS, (size_t)nVar, 0);
    for (int v = 0; v < nVar; ++v) spS[v] = 4 * (dOff[v + 1] - dOff[v]) <= ndp;
    rxMemAssign(adjointSweep, rOff, 1, 0); rEnd.clear(); rSp.clear();
    for (size_t i = 0; i < tRow.size(); ++i) {
      for (int q = tOff[i]; q < tOff[i + 1]; ++q) {
        if (q > tOff[i] && spS[tS[q]] == spS[tS[q - 1]]) continue;
        if (q > tOff[i]) rEnd.push_back(q);
        rSp.push_back(spS[tS[q]]);
      }
      rEnd.push_back(tOff[i + 1]); rOff.push_back((int)rEnd.size());
    }
  }
  // setW's and the gather's index pairs; the directions' tangent variables that a cell touches
  void dirTables() {
    std::vector<char> in((size_t)nVar, 0);
    for (int v : tRow) in[v] = 1;
    sDst.clear(); sSrc.clear(); gDst.clear(); gSrc.clear(); vLU.clear();
    rxMemAssign(adjointSweep, vOU, (size_t)nDir + 1, 0);
    for (int d = 0; d < nDir; ++d) {
      for (int x = vOff[d]; x < vOff[d + 1]; ++x) {
        const int v = vList[x];
        if (v >= nB) { WT[(size_t)v * ndp + d] = 1.0; }
        else {
          sDst.push_back(d * nVar + v); sSrc.push_back(tan[(size_t)d * nB + v]);
          gDst.push_back(v * ndp + d); gSrc.push_back(d * nVar + v);
        }
        if (in[v]) vLU.push_back(v);
      }
      vOU[d + 1] = (int)vLU.size();
    }
  }
  // the loops over the directions run at the compile-time width where there is one, two doubles to a register
  typedef double V2 __attribute__((vector_size(16)));
  static V2 ld2(const double *p) { V2 v; memcpy(&v, p, sizeof(V2)); return v; }
  static void st2(double *p, V2 v) { memcpy(p, &v, sizeof(V2)); }
  // the terms [q, qe) of one row run, added to the registers a
  template <int N> void denseRun(V2 *a, int &q, int qe) {
    for (; q < qe; ++q) {
      const double m = M[tC[q]]; const double *w1 = &WT[(size_t)tS[q] * N];
      if (N >= 8 && m == 0.0) continue;   // (a narrow row costs less than the branch)
      for (int j = 0; j < N / 2; ++j) a[j] += m * ld2(w1 + 2 * j);
    }
  }
  template <int N> void sparseRun(V2 *a, int &q, int qe) {
    double buf[N];
    for (int j = 0; j < N / 2; ++j) st2(buf + 2 * j, a[j]);
    for (; q < qe; ++q) if (M[tC[q]] != 0.0) addSparse(buf, M[tC[q]], tS[q], N);
    for (int j = 0; j < N / 2; ++j) a[j] = ld2(buf + 2 * j);
  }
  template <int N> void rowsPN() {
    for (size_t x = 0; x < gDst.size(); ++x) WT[gDst[x]] = W[gSrc[x]];
    for (size_t i = 0; i < tRow.size(); ++i) {
      V2 a[N / 2];
      for (int j = 0; j < N / 2; ++j) a[j] = V2{0.0, 0.0};
      int q = tOff[i];
      for (int ru = rOff[i]; ru < rOff[i + 1]; ++ru) {
        if (rSp[ru]) sparseRun<N>(a, q, rEnd[ru]);
        else denseRun<N>(a, q, rEnd[ru]);
      }
      for (int j = 0; j < N / 2; ++j) st2(&PT[(size_t)tRow[i] * N + 2 * j], a[j]);
    }
  }
  // buf[d] += m WT[s][d] over the directions with a tangent in s
  void addSparse(double *buf, double m, int s, int nd) {
    const double *w1 = &WT[(size_t)s * nd];
    for (int x = dOff[s]; x < dOff[s + 1]; ++x) buf[dList[x]] += m * w1[dList[x]];
  }
  template <int N> void pairsN(double *row, double sc) {
    double ac[N];
    for (int a = 0, k = 0; a < nDir; ++a) {
      V2 s[N / 2];
      for (int j = 0; j < N / 2; ++j) s[j] = V2{0.0, 0.0};
      for (int x = vOU[a]; x < vOU[a + 1]; ++x) {
        const double wa = WT[(size_t)vLU[x] * N + a]; const double *pv = &PT[(size_t)vLU[x] * N];
        for (int j = 0; j < N / 2; ++j) s[j] += wa * ld2(pv + 2 * j);
      }
      for (int j = 0; j < N / 2; ++j) st2(ac + 2 * j, s[j]);
      for (int b2 = a; b2 < nDir; ++b2, ++k) row[k] += sc * ac[b2];
    }
  }
  // any width: the same sums, one direction at a time
  void rowsPG() {
    const int nd = ndp; double *a = acc.data();
    for (size_t x = 0; x < gDst.size(); ++x) WT[gDst[x]] = W[gSrc[x]];
    for (size_t i = 0; i < tRow.size(); ++i) {
      for (int d = 0; d < nd; ++d) a[d] = 0.0;
      for (int q = tOff[i]; q < tOff[i + 1]; ++q) {
        const double m = M[tC[q]];
        if (m == 0.0) continue;
        if (spS[tS[q]]) { addSparse(a, m, tS[q], nd); continue; }
        const double *w1 = &WT[(size_t)tS[q] * nd];
        for (int d = 0; d < nd; d += 2) st2(a + d, ld2(a + d) + m * ld2(w1 + d));
      }
      for (int d = 0; d < nd; ++d) PT[(size_t)tRow[i] * nd + d] = a[d];
    }
  }
  void pairsG(double *row, double sc) {
    const int nd = ndp; double *ac = acc.data();
    for (int a = 0, k = 0; a < nDir; ++a) {
      const int b0 = a & ~1;
      for (int b2 = b0; b2 < nd; ++b2) ac[b2] = 0.0;
      for (int x = vOU[a]; x < vOU[a + 1]; ++x) {
        const double wa = WT[(size_t)vLU[x] * nd + a]; const double *pv = &PT[(size_t)vLU[x] * nd];
        for (int b2 = b0; b2 < nd; b2 += 2) st2(ac + b2, ld2(ac + b2) + wa * ld2(pv + b2));
      }
      for (int b2 = a; b2 < nDir; ++b2, ++k) row[k] += sc * ac[b2];
    }
  }
  void pickWidth() {
    typedef void (lsAdjPr::*RF)();
    typedef void (lsAdjPr::*PF)(double *, double);
    const RF rf[9] = {&lsAdjPr::rowsPG, &lsAdjPr::rowsPN<2>, &lsAdjPr::rowsPN<4>, &lsAdjPr::rowsPN<6>,
                      &lsAdjPr::rowsPN<8>, &lsAdjPr::rowsPN<10>, &lsAdjPr::rowsPN<12>, &lsAdjPr::rowsPN<14>,
                      &lsAdjPr::rowsPN<16>};
    const PF pf[9] = {&lsAdjPr::pairsG, &lsAdjPr::pairsN<2>, &lsAdjPr::pairsN<4>, &lsAdjPr::pairsN<6>,
                      &lsAdjPr::pairsN<8>, &lsAdjPr::pairsN<10>, &lsAdjPr::pairsN<12>, &lsAdjPr::pairsN<14>,
                      &lsAdjPr::pairsN<16>};
    const int k = ndp <= 16 ? ndp / 2 : 0;
    fRows = rf[k]; fPairs = pf[k];
  }
  // the tangents at the state y: W[d][v] (the parameter components stay 1 where they are set)
  void setW(const double *y) {
    for (size_t x = 0; x < sDst.size(); ++x) W[sDst[x]] = y[sSrc[x]];
  }
  // the same for several weight sets: the entries [ea, eb) contracted with the directions once, G[r * npr + pair] for
  // the r-th row that has entries, gRow[r] (less row0); a set's row then gains sum_r w(gRow[r]) G[r]
  std::vector<double> G; std::vector<int> gRow;
  void contract(int ea, int eb, int row0, const double *H) {
    gRow.clear();
    int at = -1; double *g = NULL;
    if (G.size() < (size_t)npr * nB) rxMemAssign(adjointSweep, G, (size_t)npr * nB, 0.0);
    for (int e = ea; e < eb; ++e) {
      const int *q = h2 + 4 * e, u = q[1], r = q[2];
      const double T = H[q[3]];
      if (T == 0.0) continue;
      if (q[0] != at) {
        at = q[0]; g = &G[gRow.size() * npr]; gRow.push_back(at - row0);
        for (int k = 0; k < npr; ++k) g[k] = 0.0;
      }
      for (int xa = dOff[u]; xa < dOff[u + 1]; ++xa) {
        const int da = dList[xa]; const double ta = T * W[(size_t)da * nVar + u];
        for (int xb = (u == r ? xa : dOff[r]); xb < dOff[r + 1]; ++xb) {
          const int db = dList[xb]; const double v = ta * W[(size_t)db * nVar + r];
          g[da <= db ? rk4sPairK(da, db, nDir) : rk4sPairK(db, da, nDir)] += (u != r && da == db) ? 2.0 * v : v;
        }
      }
    }
  }
  // row[pair (a, b)] += sc * W_a' M W_b, M = sum_i w(i - row0) D2(row i) over the entries [ea, eb) (H: the companion's
  // states at the point of setW): the rows are contracted with w first, then the directions
  // M[cell] = sum over the entries [ea, eb) of w(row) * H(entry)
  template <class Wf> void cells(Wf &&w, int ea, int eb, int row0, const double *H) {
    std::fill(M.begin(), M.end(), 0.0);
    for (int e = ea, en; e < eb; e = en) {
      en = std::min(eNx[e], eb);
      const double wi = w(h2[4 * e] - row0);
      if (wi == 0.0) continue;
      for (; e < en; ++e) M[eCell[e]] += wi * H[eH[e]];
    }
  }
  // row[pair (a, b)] += sc * W_a' M W_b, M = sum_i w(i - row0) D2(row i) over the entries [ea, eb) (H: the companion's
  // states at the point of setW): the rows are contracted with w first, then the directions
  template <class Wf> void quad(double *row, double sc, Wf &&w, int ea, int eb, int row0, const double *H) {
    cells(w, ea, eb, row0, H);
    (this->*fRows)();
    (this->*fPairs)(row, sc);
  }
};

#endif
