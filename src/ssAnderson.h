// Anderson acceleration of the steady-state one-cycle map u -> P(u)
// (rxControl(ssMethod = "anderson"), nlmixr2/rxode2#1762).
//
// Anderson DG (1965). Iterative procedures for nonlinear integral equations.
// J ACM 12(4):547-560. doi:10.1145/321296.321305
// Walker HF, Ni P (2011). Anderson acceleration for fixed-point iterations.
// SIAM J Numer Anal 49(4):1715-1735. doi:10.1137/10078356X (the depth-m
// least-squares form solved by QR used here)
//
// Forward-sensitivity states are solved as columns.  Over one cycle a column
// S (the states' derivatives to one parameter, or one pair or triple of them)
// goes to Phi S + b: Phi = dP/dx is the same matrix for every parameter and
// every order, and b depends on the lower orders only.  This is exact at any
// model state x, for nonlinear models too.  So once the lower orders repeat
// themselves, two cycles of any column give a pair (dS, Phi dS) that serves
// all columns, and each column is one linear solve with I - Phi, order by
// order.  The model states are the column of order 0, whose pairs are exact
// for linear kinetics and secants otherwise; they are fitted to their own
// pairs alone, as in a model without sensitivities.
//
// States whose ssAtol or ssRtol is not finite (tte() cumulative hazards,
// output sinks) take no part: they keep P(u).
#ifndef __RXODE2_SS_ANDERSON_H__
#define __RXODE2_SS_ANDERSON_H__

#include <vector>
#include <cmath>
#include <algorithm>

// history depth of the accelerator
#define RXSS_ANDERSON_DEPTH 5
// AA steps without cutting the smallest residual by RXSS_ANDERSON_PROGRESS
// before falling back to plain iteration (no periodic steady state, or one
// AA cannot reach)
#define RXSS_ANDERSON_STALL 20
#define RXSS_ANDERSON_PROGRESS 0.9
// a residual this many times the smallest one restarts the history
#define RXSS_ANDERSON_RESTART 10.0
// restarts before falling back to plain iteration
#define RXSS_ANDERSON_MAXRESTART 3
// divergence ceiling: an AA step longer than this many plain steps
// (a carryover ratio above 1 - 1/RXSS_ANDERSON_MAXRATIO, or none below 1 as
// with dosing above the elimination capacity) is rejected as a restart, and
// AA falls back once its iterate moves farther than this many first
// residuals.  It is lowered to 0.1/ssRtol: a state that only grows passes
// the relative test once it has moved 1/ssRtol of its (constant) residual.
// (Sensitivity states have higher ceilings and their own check, below.)
#define RXSS_ANDERSON_MAXRATIO 1e4
// A forward-sensitivity state of order d is a derivative of the order d-1
// steady state, so its distance to the fixed point can reach the order d+1
// power of a model state's (a double pole of the carryover for a first
// derivative: dose/(k^2 ii) against dose/(k ii)).  Its ceiling is
// RXSS_ANDERSON_MAXRATIO^(1 + d), d up to RXSS_ANDERSON_NCLASS - 1; the
// states of the model keep RXSS_ANDERSON_MAXRATIO.
#define RXSS_ANDERSON_NCLASS 4
// Those ceilings pass 0.1/ssRtol, so a sensitivity is also accepted only when
// its cycle residual, in units of the first accelerated cycle's tolerance, is
// at most one or has fallen to this share of the largest one seen: neither
// is relative to the value the accelerator moved the state to
#define RXSS_ANDERSON_SHRINK 0.01
// and, above RXSS_ANDERSON_FLOOR units, differs from the change of the cycle
// before by more than RXSS_ANDERSON_SAME of itself: a sensitivity that
// converges cuts or flips its change, one that grows repeats it.  Both hold
// for RXSS_ANDERSON_NSETTLED cycles in a row, as the last of a transient can
// hide the growth in one
#define RXSS_ANDERSON_SAME 0.9
#define RXSS_ANDERSON_FLOOR 0.1
#define RXSS_ANDERSON_NSETTLED 2
// a column is held (hold()) once its change is this share of the tolerance,
// or below RXSS_ANDERSON_NOISE of it and for the second time not smaller than
// the cycle before: that is the solver's noise, as its steps change with the
// columns still moving
#define RXSS_ANDERSON_HOLD 1e-3
#define RXSS_ANDERSON_NOISE 0.03

class rxSsAnderson {
public:
  bool on = false;
  // the last cycle's input came from an AA step (not plain iteration)
  bool mixed = false;
  // AA gave up: the caller restarts plain iteration from start()
  bool fellBack = false;

  // lay: per state its order, then per state its row (the model state it is
  // a derivative of), then its column (rxSensLayDepth()); NULL without
  // sensitivities
  void init(int neq, const double *ssAtol, const double *ssRtol,
            const int *lay = NULL) {
    on = false;
    mixed = false;
    fellBack = false;
    nStep = 0; settledAt = -2; nSettled = 0;
    idx.clear();
    cls.clear();
    colOf.clear();
    nr = neq;
    nc = lay == NULL ? 1 : 1 + *(std::max_element)(lay + 2*neq, lay + 3*neq);
    rxMemAssign(fixed, at, (size_t)nc*nr, -1);
    rxMemAssign(fixed, order, nc, 0);
    for (int k = 0; k < neq; k++) {
      if (std::isfinite(ssAtol[k]) && std::isfinite(ssRtol[k])) {
        int c = lay == NULL ? 0 : lay[2*neq + k];
        at[(size_t)c*nr + (lay == NULL ? k : lay[neq + k])] = (int)idx.size();
        idx.push_back(k);
        if (lay != NULL) order[c] = (std::min)(lay[k], RXSS_ANDERSON_NCLASS - 1);
        cls.push_back(order[c]);
        colOf.push_back(c);
      }
    }
    na = (int)idx.size();
    if (na == 0) return;
    rxMemAssign(fixed, fMax, na, 0.0);
    maxRatio = RXSS_ANDERSON_MAXRATIO;
    for (int j = 0; j < na; j++) {
      if (ssRtol[idx[j]] > 0.0 && 0.1/ssRtol[idx[j]] < maxRatio) {
        maxRatio = 0.1/ssRtol[idx[j]];
      }
    }
    ceilRatio[0] = maxRatio;
    for (int c = 1; c < RXSS_ANDERSON_NCLASS; c++) ceilRatio[c] = ceilRatio[c - 1]*maxRatio;
    m = RXSS_ANDERSON_DEPTH;
    dF.assign((size_t)m*na, 0.0);
    dG.assign((size_t)m*na, 0.0);
    rxMemAssign(fixed, dTol, (size_t)m*na, 0.0);
    fPrev.assign(na, 0.0);
    gPrev.assign(na, 0.0);
    rxMemAssign(fixed, clear, (size_t)m*nc, 0.0);
    rxMemAssign(fixed, nOk, nc, 0);
    rxMemAssign(fixed, isHeld, nc, 0);
    polished = false;
    rxMemAssign(fixed, nFlat, nc, 0);
    rxMemAssign(fixed, holdAt, nc, 0.0);
    gLast.assign(neq, 0.0);
    xPrev.assign(neq, 0.0);
    x0.assign(neq, 0.0);
    w.assign(na, 0.0);
    nHist = 0; head = 0; havePrev = false; haveX = false;
    std::fill(bestAt, bestAt + RXSS_ANDERSON_NCLASS, INFINITY);
    stall = 0; restarts = 0; top = 0;
    nAll = neq;
    on = true;
  }

  // the input x of this cycle is settled: it moved by less than the
  // steady-state tolerance from the previous cycle's input.  Before the first
  // accelerated step the inputs are plain iterates, which the residual test
  // alone judges, as with ssMethod = "iterate"
  bool settled(const double *x, const double *yp,
               const double *ssAtol, const double *ssRtol) {
    if (!haveX) return true;
    for (int c = 0; c < nc; c++) {
      if (!held(c) && !contracted(c, x, yp)) return false;
    }
    for (int k = nAll; k--;) {
      if (ssRtol[k]*fabs(x[k]) + ssAtol[k] <= fabs(x[k] - xPrev[k])) return false;
    }
    if (nc == 1) return true;
    nSettled = settledAt == nStep - 1 ? nSettled + 1 : 1;
    settledAt = nStep;
    return nSettled >= RXSS_ANDERSON_NSETTLED;
  }

  // the last true cycle output P(x)
  const double *last() const { return gLast.data(); }

  // the input of the first accelerated cycle, where plain iteration
  // restarts after a fall back
  const double *start() const { return x0.data(); }

  // give up (eg. the dose budget is spent without converging); returns true
  // when AA was running, so the caller restarts plain iteration at start()
  bool giveUp() {
    if (!on || !haveX) return false;
    fallBack();
    return true;
  }

  // x is this cycle's input and g = P(x) its output (in yp); overwrite yp
  // with the next input.  Returns false once AA has fallen back to plain
  // iteration (fellBack; yp is then left as g).
  bool step(double *yp, const double *x,
            const double *ssAtol, const double *ssRtol) {
    if (!on) return false;
    nStep++;
    if (!haveX) std::copy(x, x + nAll, x0.begin());
    else hold(x, yp, ssAtol, ssRtol);
    std::vector<char> moved = inputMoved(x);
    std::copy(x, x + nAll, xPrev.begin());
    haveX = true;
    std::copy(yp, yp + nAll, gLast.begin());
    mixed = false;
    std::vector<double> f(na), g(na);
    if (!residual(yp, x, ssAtol, ssRtol, f, g)) return fallBack();
    if (!havePrev) {
      for (int c = 0; c < RXSS_ANDERSON_NCLASS; c++) r0c[c] = rc[c];
    } else if (!travelOk(x)) {
      // total travel ceiling
      return fallBack();
    }
    pushHistory(f, g, moved, ssAtol, ssRtol);
    int pr = progress(solveLevel());
    if (pr < 0) return fallBack();
    // diverging: drop the history and take a plain step
    if (pr > 0) return restart();
    return accelerate(yp, x, f, g);
  }

private:
  // the next input: the columns up to the order top solved, the held ones
  // repeated, the others P(x)
  bool accelerate(double *yp, const double *x, const std::vector<double> &f,
                  std::vector<double> &g) {
    std::vector<double> xn = g;
    bool any = false;
    for (int c = 0; c < nc; c++) {
      if (order[c] <= top && !held(c) && extrapolate(c, f, xn)) any = true;
    }
    for (int j = 0; j < na; j++) {
      if (held(colOf[j])) yp[idx[j]] = g[j] = xn[j] = x[idx[j]];
    }
    if (!any) return true;
    // past the divergence ceiling: take the plain step instead
    if (!stepOk(xn, g)) return restart();
    applyStep(yp, g, xn);
    return true;
  }

  // the one-cycle change |P(x) - x| of a sensitivity's column c has really
  // shrunk: it is not only small beside a value the accelerator extrapolated
  // to (RXSS_ANDERSON_SHRINK)
  bool contracted(int c, const double *x, const double *yp) const {
    if (order[c] == 0) return true;
    for (int j = 0; j < na; j++) {
      if (colOf[j] != c) continue;
      double f = yp[idx[j]] - x[idx[j]];
      double r = fabs(f)*w[j];
      if (r <= RXSS_ANDERSON_FLOOR) continue;
      if (!(r <= 1.0 || r <= RXSS_ANDERSON_SHRINK*fMax[j])) return false;
      // (growth left over once a larger transient has died out)
      if (havePrev && fabs(f - fPrev[j]) <= RXSS_ANDERSON_SAME*fabs(f)) return false;
    }
    return true;
  }

  // A column is held once its lower orders are and its change has nothing left
  // to solve for (RXSS_ANDERSON_HOLD, RXSS_ANDERSON_NOISE).  Its input is then
  // repeated, so the columns above it see a constant b.  It is released when
  // its change grows again or a lower order is released
  bool held(int c) const { return isHeld[c] != 0; }
  void release(int c) {
    isHeld[c] = 0;
    nOk[c] = nFlat[c] = 0;
  }
  void hold(const double *x, const double *yp,
            const double *ssAtol, const double *ssRtol) {
    if (nc == 1) return;
    // once all are held the solver's steps no longer change: what was noise
    // before is solved for, once
    if (!polished && std::count(isHeld.begin(), isHeld.end(), 1) == nc) {
      polished = true;
      for (int c = 0; c < nc; c++) if (holdAt[c] > RXSS_ANDERSON_HOLD) release(c);
    }
    bool lower = true; // all lower orders are held
    for (int o = 0; o < RXSS_ANDERSON_NCLASS; o++) {
      bool all = lower;
      for (int c = 0; c < nc; c++) {
        if (order[c] != o) continue;
        if (lower) holdColumn(c, x, yp, ssAtol, ssRtol);
        else release(c);
        all = all && held(c);
      }
      lower = all;
    }
  }
  void holdColumn(int c, const double *x, const double *yp,
                  const double *ssAtol, const double *ssRtol) {
    double chg = 0.0, old = 0.0; // this and the last cycle's change
    for (int j = 0; j < na; j++) {
      if (colOf[j] != c) continue;
      int k = idx[j];
      double tol = ssRtol[k]*fabs(yp[k]) + ssAtol[k];
      chg = (std::max)(chg, fabs(yp[k] - x[k])/tol);
      old = (std::max)(old, fabs(fPrev[j])/tol);
    }
    if (held(c)) {
      if (chg > 2.0*holdAt[c]) isHeld[c] = 0;
      return;
    }
    holdAt[c] = (std::max)(chg, RXSS_ANDERSON_HOLD);
    nOk[c] = chg < 1.0 && contracted(c, x, yp) ? nOk[c] + 1 : 0;
    if (nOk[c] < (c == 0 ? 1 : RXSS_ANDERSON_NSETTLED)) return;
    if (chg < RXSS_ANDERSON_NOISE && chg > RXSS_ANDERSON_PROGRESS*old) nFlat[c]++;
    isHeld[c] = chg <= RXSS_ANDERSON_HOLD || (chg < RXSS_ANDERSON_NOISE && nFlat[c] >= 2);
    if (held(c)) stall = 0; // a column solved is progress
  }

  // per column, whether its input differs from the last cycle's
  std::vector<char> inputMoved(const double *x) const {
    std::vector<char> ret(nc, 0);
    for (int j = 0; j < na; j++) {
      if (x[idx[j]] != xPrev[idx[j]]) ret[colOf[j]] = 1;
    }
    return ret;
  }

  bool fallBack() {
    on = false;
    mixed = false;
    fellBack = true;
    return false;
  }

  // drop the history and take a plain step; too many restarts fall back
  bool restart() {
    if (++restarts > RXSS_ANDERSON_MAXRESTART) return fallBack();
    nHist = 0; head = 0;
    return true;
  }

  // the residual f = g - x of the accelerated states and its weighted norm
  // per class; false when it is not finite
  bool residual(const double *yp, const double *x,
                const double *ssAtol, const double *ssRtol,
                std::vector<double> &f, std::vector<double> &g) {
    for (int c = 0; c < RXSS_ANDERSON_NCLASS; c++) rc[c] = now[c] = 0.0;
    for (int j = 0; j < na; j++) {
      int k = idx[j];
      g[j] = yp[k];
      f[j] = yp[k] - x[k];
      if (!std::isfinite(g[j]) || !std::isfinite(f[j])) return false;
      // weights are fixed at the first step, so a state that only grows
      // (no steady state) cannot shrink its own residual
      if (!havePrev) w[j] = 1.0/(ssRtol[k]*fabs(g[j]) + ssAtol[k]);
      double d = f[j]*w[j];
      if (fabs(d) > fMax[j]) fMax[j] = fabs(d);
      rc[cls[j]] += d*d;
      double dn = f[j]/(ssRtol[k]*fabs(g[j]) + ssAtol[k]);
      if (!held(colOf[j])) now[cls[j]] = (std::max)(now[cls[j]], fabs(dn));
    }
    for (int c = 0; c < RXSS_ANDERSON_NCLASS; c++) rc[c] = sqrt(rc[c]);
    return true;
  }

  // the weighted distance of x from the first accelerated input is within
  // the ceiling of each class of states
  bool travelOk(const double *x) const {
    double t[RXSS_ANDERSON_NCLASS] = {0.0};
    for (int j = 0; j < na; j++) {
      double d = (x[idx[j]] - x0[idx[j]])*w[j];
      t[cls[j]] += d*d;
    }
    return withinCeilings(t, r0c);
  }

  // the accelerated step xn - g is within the ceiling of each class of
  // states, in units of the class's residual
  bool stepOk(const std::vector<double> &a, const std::vector<double> &b) const {
    double t[RXSS_ANDERSON_NCLASS] = {0.0};
    for (int j = 0; j < na; j++) {
      double d = (a[j] - b[j])*w[j];
      t[cls[j]] += d*d;
    }
    return withinCeilings(t, rc);
  }

  // class c is bounded by the residual of the classes up to c (a derivative
  // is driven by the lower orders, so its own residual may cross zero while
  // the model states are still far from the fixed point), and by at least
  // one tolerance unit (orders above 0 only)
  bool withinCeilings(const double *t, const double *res) const {
    double s = 0.0;
    for (int c = 0; c < RXSS_ANDERSON_NCLASS; c++) {
      s += res[c]*res[c];
      double lim = ceilRatio[c]*sqrt(s);
      if (c > 0 && lim < 1.0) lim = 1.0;
      if (!(sqrt(t[c]) <= lim)) return false;
    }
    return true;
  }

  // clear: per column, its largest change of the residual in units of the
  // steady-state tolerance dTol; 0 when the pair says nothing about Phi (its
  // own input repeated, or b changed with a lower order's).  Next to
  // sensitivities a cycle without a clear pair does not displace an older one
  void pushHistory(const std::vector<double> &f, const std::vector<double> &g,
                   const std::vector<char> &moved,
                   const double *ssAtol, const double *ssRtol) {
    if (havePrev) {
      int low = RXSS_ANDERSON_NCLASS;
      for (int c = 0; c < nc; c++) if (moved[c]) low = (std::min)(low, order[c]);
      double *cl = &clear[(size_t)head*nc];
      std::fill(cl, cl + nc, 0.0);
      double *df = &dF[(size_t)head*na];
      double *dg = &dG[(size_t)head*na];
      for (int j = 0; j < na; j++) {
        df[j] = f[j] - fPrev[j];
        dg[j] = g[j] - gPrev[j];
        int c = colOf[j], k = idx[j];
        double tol = dTol[(size_t)head*na + j] = ssRtol[k]*fabs(g[j]) + ssAtol[k];
        if (moved[c] && order[c] <= low) cl[c] = (std::max)(cl[c], fabs(df[j])/tol);
      }
      if (nc == 1 || *(std::max_element)(cl, cl + nc) > RXSS_ANDERSON_FLOOR) {
        head = (head + 1) % m;
        if (nHist < m) nHist++;
      }
    }
    std::copy(f.begin(), f.end(), fPrev.begin());
    std::copy(g.begin(), g.end(), gPrev.begin());
    havePrev = true;
  }

  // top is the lowest order that is not within the tolerance: the columns up
  // to it are accelerated, those above it take the plain step (their b still
  // moves).  Returns the residual of that order
  double solveLevel() {
    for (top = 0; top < RXSS_ANDERSON_NCLASS - 1; top++) if (now[top] > 1.0) break;
    if (nc == 1) top = 0;
    return rc[top];
  }

  // -1 to fall back (stalled), 1 to restart (diverging), 0 to accelerate;
  // r is compared with the smallest one of the same top order
  int progress(double r) {
    double &best = bestAt[top];
    if (r < RXSS_ANDERSON_PROGRESS*best) {
      best = r;
      stall = 0;
    } else if (++stall > RXSS_ANDERSON_STALL) {
      return -1;
    }
    return (nc == 1 && r > RXSS_ANDERSON_RESTART*best) ? 1 : 0;
  }

  // a pair of cycles of one column: t is its place in the ring buffers
  struct pairT { int t, c; double clear; };

  // the pairs column c is fitted to.  The model states have their own, newest
  // first.  A sensitivity has those of all the sensitivities, which are
  // exact, then the model states'; the clearest first, as the changes of a
  // settled column are round-off
  std::vector<pairT> pairsFor(int c) const {
    std::vector<pairT> ret;
    for (int h = 0; h < nHist; h++) {
      int t = (head - 1 - h + 2*m) % m;
      for (int p = 0; p < (c == 0 ? 1 : nc); p++) {
        if (nc == 1 || clear[(size_t)t*nc + p] > 0.0) ret.push_back({t, p, 0.0});
      }
    }
    if (nc == 1) return ret;
    for (pairT &p : ret) p.clear = pairClear(c, p);
    if (c == 0) return ret;
    std::stable_sort(ret.begin(), ret.end(), [](const pairT &a, const pairT &b) {
      return (a.c > 0) != (b.c > 0) ? a.c > 0 : a.clear > b.clear;
    });
    return ret;
  }

  // a pair's change over its own steady-state tolerance, in the weights of
  // column c: a state small in c can be mostly the pair's round-off
  double pairClear(int c, const pairT &p) const {
    double df = 0.0, tol = 0.0;
    for (int i = 0; i < nr; i++) {
      double wi = rowWeight(c, i);
      df = (std::max)(df, fabs(pairRow(dF, p, i))*wi);
      tol = (std::max)(tol, pairRow(dTol, p, i)*wi);
    }
    return df/tol;
  }

  // weight of row i in the fit of column c (a sensitivity state that a pruned
  // column lacks is zero and stays so: the model state's weight)
  double rowWeight(int c, int i) const {
    int j = at[(size_t)c*nr + i];
    if (j < 0) j = at[i];
    return j < 0 ? 0.0 : w[j];
  }

  // row i of a pair's column in the ring buffer d
  double pairRow(const std::vector<double> &d, const pairT &p, int i) const {
    int j = at[(size_t)p.c*nr + i];
    return j < 0 ? 0.0 : d[(size_t)p.t*na + j];
  }

  // modified Gram-Schmidt of the weighted residual differences in the order
  // of the pairs, so a (nearly) dependent one dropped is a later one; on
  // return pr holds the pairs kept.  R has np rows
  void orthogonalize(int c, std::vector<double> &Q, std::vector<double> &R,
                     std::vector<pairT> &pr) const {
    const int np = (int)pr.size();
    int k = 0;
    for (int t = 0; t < np && (nc == 1 || k < nr); t++) {
      double *q = &Q[(size_t)k*nr];
      double n0 = 0.0;
      for (int i = 0; i < nr; i++) {
        q[i] = pairRow(dF, pr[t], i)*rowWeight(c, i);
        n0 += q[i]*q[i];
      }
      n0 = sqrt(n0);
      for (int p = 0; p < k; p++) {
        const double *qp = &Q[(size_t)p*nr];
        double d = 0.0;
        for (int i = 0; i < nr; i++) d += qp[i]*q[i];
        R[(size_t)p*np + k] = d;
        for (int i = 0; i < nr; i++) q[i] -= d*qp[i];
      }
      double nn = 0.0;
      for (int i = 0; i < nr; i++) nn += q[i]*q[i];
      nn = sqrt(nn);
      // (next to sensitivities what is left must stand out of the tolerance)
      double cut = nc == 1 ? 1e-10 : 1.0/pr[t].clear;
      if (!(nn > cut*n0) || !(n0 > 0.0)) continue;
      for (int i = 0; i < nr; i++) q[i] /= nn;
      R[(size_t)k*np + k] = nn;
      pr[k++] = pr[t];
    }
    pr.erase(pr.begin() + k, pr.end());
  }

  // weighted least squares min ||W(f - dF gamma)|| for column c, then
  // xn = g - dG gamma (xn holds g); false when no pair is left (take the
  // plain step)
  bool extrapolate(int c, const std::vector<double> &f, std::vector<double> &xn) const {
    std::vector<pairT> pr = pairsFor(c);
    const int np = (int)pr.size();
    std::vector<double> Q((size_t)np*nr), R((size_t)np*np, 0.0);
    orthogonalize(c, Q, R, pr);
    const int k = (int)pr.size();
    if (k == 0) return false;
    const int *a = &at[(size_t)c*nr];
    std::vector<double> gam(k, 0.0);
    for (int p = 0; p < k; p++) {
      const double *qp = &Q[(size_t)p*nr];
      double d = 0.0;
      for (int i = 0; i < nr; i++) if (a[i] >= 0) d += qp[i]*f[a[i]]*w[a[i]];
      gam[p] = d;
    }
    for (int p = k; p--;) {
      for (int s = p + 1; s < k; s++) gam[p] -= R[(size_t)p*np + s]*gam[s];
      gam[p] /= R[(size_t)p*np + p];
    }
    for (int p = 0; p < k; p++) {
      for (int i = 0; i < nr; i++) if (a[i] >= 0) xn[a[i]] -= gam[p]*pairRow(dG, pr[p], i);
    }
    return true;
  }

  // write the accelerated input, shortening the model states' step so a
  // non-negative one stays non-negative (a sensitivity has no such bound)
  void applyStep(double *yp, const std::vector<double> &g,
                 const std::vector<double> &xn) {
    double theta = 1.0;
    for (int j = 0; j < na; j++) {
      if (cls[j] == 0 && g[j] >= 0.0 && xn[j] < 0.0) {
        double t = 0.9*g[j]/(g[j] - xn[j]);
        if (t < theta) theta = t;
      }
    }
    for (int j = 0; j < na; j++) {
      yp[idx[j]] = g[j] + (cls[j] == 0 ? theta : 1.0)*(xn[j] - g[j]);
    }
    mixed = true;
  }

  // the accelerated states: index, order and column
  std::vector<int> idx, cls, colOf;
  // the columns: number, rows of each, the accelerated state at a row (-1:
  // none), order; for hold(): cycles in a row within the steady-state test,
  // cycles without progress, held, change when held, the one more solve done
  int nc = 1, nr = 0;
  std::vector<int> at, order, nOk, nFlat;
  std::vector<char> isHeld;
  std::vector<double> holdAt;
  bool polished = false;
  // per class of states: residual norm, first residual norm, ceiling ratio
  double rc[RXSS_ANDERSON_NCLASS] = {0.0}, r0c[RXSS_ANDERSON_NCLASS] = {0.0};
  // per class, the largest change of a state not held, in units of its current
  // tolerance
  double now[RXSS_ANDERSON_NCLASS] = {0.0};
  double ceilRatio[RXSS_ANDERSON_NCLASS] = {1e4, 1e8, 1e12, 1e16};
  int na = 0, nAll = 0, m = RXSS_ANDERSON_DEPTH;
  // ring buffers of the residual and output differences (column-major)
  std::vector<double> dF, dG, dTol, clear;
  std::vector<double> fPrev, gPrev, gLast, xPrev, x0, w, fMax;
  int nHist = 0, head = 0;
  bool havePrev = false, haveX = false;
  double bestAt[RXSS_ANDERSON_NCLASS] = {0.0}, maxRatio = RXSS_ANDERSON_MAXRATIO;
  int stall = 0, restarts = 0, top = 0;
  // cycles stepped, and the run of settled ones up to cycle settledAt
  int nStep = 0, settledAt = -2, nSettled = 0;
};

#endif // __RXODE2_SS_ANDERSON_H__
