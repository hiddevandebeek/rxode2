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
// model state x, for nonlinear models too.  So while the lower orders repeat
// their input, two cycles of any column give a pair (dS, Phi dS) that serves
// all columns, and each column is one linear solve with I - Phi.  One rule
// holds for all of them, the model states included: a column is solved, in
// turn, until its distance to the solution is down to the solver's error, and
// then repeats its input.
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
// (Sensitivity states have higher ceilings, below.)
#define RXSS_ANDERSON_MAXRATIO 1e4
// A forward-sensitivity state of order d is a derivative of the order d-1
// steady state, so its distance to the fixed point can reach the order d+1
// power of a model state's (a double pole of the carryover for a first
// derivative: dose/(k^2 ii) against dose/(k ii)).  Its ceiling is
// RXSS_ANDERSON_MAXRATIO^(1 + d), d up to RXSS_ANDERSON_NCLASS - 1; the
// states of the model keep RXSS_ANDERSON_MAXRATIO.
#define RXSS_ANDERSON_NCLASS 4
// share of the tolerance below which a distance is not solved for any further
#define RXSS_ANDERSON_EXACT 1e-3

class rxSsAnderson {
public:
  bool on = false;
  // the last cycle's input came from an AA step (not plain iteration)
  bool mixed = false;
  // AA gave up: the caller restarts plain iteration from start()
  bool fellBack = false;

  // lay: per state its order, then per state its row (the model state it is
  // a derivative of), then its column (rxSensLayDepth()); NULL without
  // sensitivities.  atol and rtol: the solver's own tolerances
  void init(int neq, const double *ssAtol, const double *ssRtol,
            const double *atol, const double *rtol, const int *lay) {
    eAtol = atol == NULL ? ssAtol : atol;
    eRtol = rtol == NULL ? ssRtol : rtol;
    on = false;
    mixed = false;
    fellBack = false;
    idx.clear();
    cls.clear();
    col.clear();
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
        col.push_back(c);
      }
    }
    nOrd = 1 + *(std::max_element)(order.begin(), order.end());
    na = (int)idx.size();
    if (na == 0) return;
    setCeilings(ssRtol);
    m = RXSS_ANDERSON_DEPTH;
    dF.assign((size_t)m*na, 0.0);
    dG.assign((size_t)m*na, 0.0);
    rxMemAssign(fixed, dT, (size_t)m*na, 0.0);
    rxMemAssign(fixed, tol, na, 0.0);
    fPrev.assign(na, 0.0);
    gPrev.assign(na, 0.0);
    gLast.assign(neq, 0.0);
    xPrev.assign(neq, 0.0);
    x0.assign(neq, 0.0);
    w.assign(na, 0.0);
    std::fill(ord, ord + m, -1);
    std::fill(used, used + m, 0);
    head = 0; havePrev = false; haveX = false; again = false;
    std::fill(bestAt, bestAt + RXSS_ANDERSON_NCLASS, INFINITY);
    stall = 0; restarts = 0; top = 0;
    rxMemAssign(fixed, done, nc, 0);
    rxMemAssign(fixed, dist, nc, INFINITY);
    nAll = neq;
    on = true;
  }

  // the input x of this cycle is settled: with sensitivities all orders are
  // solved, without it moved by less than the steady-state tolerance from the
  // previous cycle's input.  Before the first accelerated step the inputs are
  // plain iterates, which the residual test alone judges, as with
  // ssMethod = "iterate"
  bool settled(const double *x, const double *ssAtol, const double *ssRtol) const {
    if (!haveX) return true;
    if (nOrd > 1) return top == nOrd;
    for (int k = nAll; k--;) {
      if (ssRtol[k]*fabs(x[k]) + ssAtol[k] <= fabs(x[k] - xPrev[k])) return false;
    }
    return true;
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
    if (!haveX) std::copy(x, x + nAll, x0.begin());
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
    std::vector<double> xn = g;
    pushHistory(f, g);
    bool fit = solveInTurn(f, xn);
    int pr = progress(rc[(std::min)(top, nOrd - 1)]);
    if (pr < 0) return fallBack();
    // diverging: drop the history and take a plain step
    if (pr > 0) return restart();
    if (!fit && top == 0) return true;
    // past the divergence ceiling: take the plain step instead
    if (!stepOk(xn, g)) return restart();
    applyStep(yp, g, xn);
    return true;
  }

private:
  // the divergence ceiling of each class of states
  void setCeilings(const double *ssRtol) {
    maxRatio = RXSS_ANDERSON_MAXRATIO;
    for (int j = 0; j < na; j++) {
      if (ssRtol[idx[j]] > 0.0 && 0.1/ssRtol[idx[j]] < maxRatio) {
        maxRatio = 0.1/ssRtol[idx[j]];
      }
    }
    ceilRatio[0] = maxRatio;
    for (int c = 1; c < RXSS_ANDERSON_NCLASS; c++) ceilRatio[c] = ceilRatio[c - 1]*maxRatio;
  }

  // The next input xn (it holds g).  The columns are solved in turn: a solved
  // one repeats its input, so once those of the lower orders are solved, b of
  // order top is constant and its columns take the solution with I - Phi.  The
  // orders above it follow with P(x).  top goes back to an order that no longer
  // is within the tolerance.  The solver's steps, and so its error, depend on
  // the states that still move: once all columns are solved each is solved
  // once more.  False when no pair was there to solve with
  bool solveInTurn(const std::vector<double> &f, std::vector<double> &xn) {
    std::fill(used, used + m, 0);
    for (top = 0; top < nOrd; top++) {
      bool fit = false, all = true;
      for (int c = 0; c < nc; c++) {
        if (order[c] == top && !solve(c, f, xn, fit)) all = false;
      }
      if (!all) {
        for (int c = 0; c < nc; c++) if (order[c] > top) open(c);
        return fit;
      }
      stall = 0;
      if (top == nOrd - 1 && !again) {
        again = true;
        for (int c = 0; c < nc; c++) open(c);
        xn = gPrev;
        top = -1;
      }
    }
    return true;
  }

  // column c is to be solved (again)
  void open(int c) {
    done[c] = 0;
    dist[c] = INFINITY;
  }

  // The next input of column c; true when it is solved and repeats its input.
  // It is solved when it passes the steady-state test and its distance to the
  // solution xn no longer halves (or is RXSS_ANDERSON_EXACT of the tolerance):
  // what is left is the solver's error.  One tolerance is not enough, a small
  // derivative can depend on a large state's last digits
  bool solve(int c, const std::vector<double> &f, std::vector<double> &xn, bool &fit) {
    const bool within = norm(c, f) < 1.0;
    if (!within || !done[c]) {
      const bool some = extrapolate(c, f, xn);
      std::vector<double> d(na);
      for (int j = 0; j < na; j++) d[j] = xn[j] - xPrev[idx[j]];
      const double now = norm(c, d), last = dist[c];
      fit = fit || some;
      done[c] = nOrd > 1 && within &&
        (now <= RXSS_ANDERSON_EXACT || (std::isfinite(last) && now >= 0.5*last));
      dist[c] = some ? now : INFINITY;
      if (!done[c]) return false;
    }
    for (int j = 0; j < na; j++) if (col[j] == c) xn[j] = xPrev[idx[j]];
    return true;
  }

  // the largest change d of a state of column c in units of its tolerance
  double norm(int c, const std::vector<double> &d) const {
    double ret = 0.0;
    for (int j = 0; j < na; j++) if (col[j] == c) ret = (std::max)(ret, fabs(d[j])/tol[j]);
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
    std::fill(ord, ord + m, -1);
    std::fill(used, used + m, 0);
    head = 0; top = 0;
    for (int c = 0; c < nc; c++) open(c);
    return true;
  }

  // the residual f = g - x of the accelerated states and its weighted norm
  // per class; false when it is not finite
  bool residual(const double *yp, const double *x,
                const double *ssAtol, const double *ssRtol,
                std::vector<double> &f, std::vector<double> &g) {
    for (int c = 0; c < RXSS_ANDERSON_NCLASS; c++) rc[c] = 0.0;
    for (int j = 0; j < na; j++) {
      int k = idx[j];
      g[j] = yp[k];
      f[j] = yp[k] - x[k];
      if (!std::isfinite(g[j]) || !std::isfinite(f[j])) return false;
      // weights are fixed at the first step, so a state that only grows
      // (no steady state) cannot shrink its own residual
      tol[j] = ssRtol[k]*fabs(g[j]) + ssAtol[k];
      if (!havePrev) w[j] = 1.0/tol[j];
      double d = f[j]*w[j];
      rc[cls[j]] += d*d;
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

  // the history has pairs of sensitivities
  bool exact() const { return *(std::max_element)(ord, ord + m) > 0; }

  // the solver's error in state j over the last two cycles
  double noise(int j, const std::vector<double> &g) const {
    return eRtol[idx[j]]*(std::max)(fabs(g[j]), fabs(gPrev[j])) + eAtol[idx[j]];
  }

  // the changes since the last cycle, into place t of the history
  void store(int t, const std::vector<double> &f, const std::vector<double> &g) {
    for (int j = 0; j < na; j++) {
      const double df = f[j] - fPrev[j], dg = g[j] - gPrev[j], e = noise(j, g);
      // (next to sensitivities a state that moved by the error only did not
      // move: in another column that error can be large)
      const bool none = nOrd > 1 && fabs(df) <= e && fabs(dg) <= e;
      dF[(size_t)t*na + j] = none ? 0.0 : df;
      dG[(size_t)t*na + j] = none ? 0.0 : dg;
      dT[(size_t)t*na + j] = e;
    }
  }

  // Keep the changes since the last cycle.  The order top was moved while the lower
  // ones repeated their input, so each of its columns is a pair (dS, Phi dS).
  // It takes the oldest place, next to sensitivities the oldest one that the
  // last fit did not use, and none when it is all solver error
  void pushHistory(const std::vector<double> &f, const std::vector<double> &g) {
    double most = 0.0;
    for (int j = 0; j < na; j++) {
      if (cls[j] == top) most = (std::max)(most, fabs(f[j] - fPrev[j])/noise(j, g));
    }
    if (havePrev && top < nOrd && (top == 0 ? !exact() : most > 1.0)) {
      int t = head;
      for (int h = m; top > 0 && h--;) if (!used[(head + h) % m]) t = (head + h) % m;
      ord[t] = top;
      store(t, f, g);
      if (t == head) head = (head + 1) % m;
    }
    std::copy(f.begin(), f.end(), fPrev.begin());
    std::copy(g.begin(), g.end(), gPrev.begin());
    havePrev = true;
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
    return (nOrd == 1 && r > RXSS_ANDERSON_RESTART*best) ? 1 : 0;
  }

  // a pair of cycles of one column: its place in the history, its column, and
  // the size below which what is left of it is round-off
  struct pairT { int t, c; double cut; };

  // state of row i in column c (-1: none, it is and stays zero), and its
  // weight in a fit
  int state(int c, int i) const { return at[(size_t)c*nr + i]; }
  double weight(int c, int i) const {
    int j = state(c, i);
    if (j < 0) j = state(0, i);
    return j < 0 ? 0.0 : w[j];
  }

  // The pairs column c is fitted to, weighted, as the columns of Q, and their
  // solver error in E: those of the sensitivities, or the model states' own
  // until there are any
  std::vector<pairT> pairsFor(int c, std::vector<double> &Q, std::vector<double> &E) const {
    std::vector<pairT> pr;
    for (int h = 0; h < m; h++) {
      int t = (head - 1 - h + 2*m) % m;
      for (int p = 0; p < nc; p++) {
        if (order[p] != ord[t] || (exact() && p == 0)) continue;
        double n0 = 0.0;
        for (int i = 0; i < nr; i++) {
          int j = state(p, i);
          double wi = weight(c, i);
          Q.push_back(j < 0 ? 0.0 : dF[(size_t)t*na + j]*wi);
          E.push_back(j < 0 ? 0.0 : dT[(size_t)t*na + j]*wi);
          n0 += Q.back()*Q.back();
        }
        pr.push_back({t, p, 1e-10*sqrt(n0)});
      }
    }
    return pr;
  }

  // The next pair to use, from k on, and its norm nn; -1 for none.  Next to
  // sensitivities what is left of it has to stand out from the solver's error
  // in some state.  Of the sensitivities' pairs the clearest comes first, of
  // the model states' the newest
  int nextPair(int k, const std::vector<double> &Q, const std::vector<double> &E,
               const std::vector<pairT> &pr, double &nn) const {
    int ret = -1;
    double most = 1.0;
    for (int p = k; p < (int)pr.size(); p++) {
      double s = 0.0, clear = 0.0;
      for (int i = p*nr; i < (p + 1)*nr; i++) {
        s += Q[i]*Q[i];
        if (E[i] > 0.0) clear = (std::max)(clear, fabs(Q[i])/E[i]);
      }
      s = sqrt(s);
      if (!(s > pr[p].cut) || (nOrd > 1 && !(clear > most))) continue;
      ret = p;
      nn = s;
      most = clear;
      if (pr[p].c == 0) break;
    }
    return ret;
  }

  // modified Gram-Schmidt of the columns of Q; returns how many pairs are
  // used, which are moved to the front.  R is stored by column
  int orthogonalize(std::vector<double> &Q, std::vector<double> &E, std::vector<double> &R,
                    std::vector<pairT> &pr) const {
    const int np = (int)pr.size();
    int k = 0;
    double nn = 0.0;
    // (next to sensitivities at most one pair per state: more fit the noise)
    for (int b; (nOrd == 1 || k < nr) && (b = nextPair(k, Q, E, pr, nn)) >= 0; k++) {
      std::swap(pr[b], pr[k]);
      std::swap_ranges(Q.begin() + (size_t)b*nr, Q.begin() + (size_t)(b + 1)*nr, Q.begin() + (size_t)k*nr);
      std::swap_ranges(E.begin() + (size_t)b*nr, E.begin() + (size_t)(b + 1)*nr, E.begin() + (size_t)k*nr);
      std::swap_ranges(R.begin() + (size_t)b*np, R.begin() + (size_t)(b + 1)*np, R.begin() + (size_t)k*np);
      double *qk = &Q[(size_t)k*nr];
      for (int i = 0; i < nr; i++) qk[i] /= nn;
      R[(size_t)k*np + k] = nn;
      for (int p = k + 1; p < np; p++) {
        double *q = &Q[(size_t)p*nr];
        double d = 0.0;
        for (int i = 0; i < nr; i++) d += qk[i]*q[i];
        R[(size_t)p*np + k] = d;
        for (int i = 0; i < nr; i++) q[i] -= d*qk[i];
      }
    }
    return k;
  }

  // weighted least squares min ||W(f - dF gamma)|| for column c, then
  // xn = g - dG gamma (xn holds g); false when no pair is left (take the
  // plain step)
  bool extrapolate(int c, const std::vector<double> &f, std::vector<double> &xn) {
    std::vector<double> Q, E;
    std::vector<pairT> pr = pairsFor(c, Q, E);
    const int np = (int)pr.size();
    std::vector<double> R((size_t)np*np, 0.0);
    const int k = orthogonalize(Q, E, R, pr);
    std::vector<double> gam(k, 0.0);
    for (int p = 0; p < k; p++) {
      for (int i = 0; i < nr; i++) {
        int j = state(c, i);
        if (j >= 0) gam[p] += Q[(size_t)p*nr + i]*f[j]*weight(c, i);
      }
    }
    for (int p = k; p--;) {
      for (int s = p + 1; s < k; s++) gam[p] -= R[(size_t)s*np + p]*gam[s];
      gam[p] /= R[(size_t)p*np + p];
    }
    for (int p = 0; p < k; p++) {
      used[pr[p].t] = 1;
      for (int i = 0; i < nr; i++) {
        int j = state(c, i), h = state(pr[p].c, i);
        if (j >= 0 && h >= 0) xn[j] -= gam[p]*dG[(size_t)pr[p].t*na + h];
      }
    }
    return k > 0;
  }

  // write the next input, shortening the model states' step so a non-negative
  // one stays non-negative (a sensitivity has no such bound)
  void applyStep(double *yp, const std::vector<double> &g,
                 const std::vector<double> &xn) {
    double theta = 1.0;
    for (int j = 0; j < na; j++) {
      if (top == 0 && cls[j] == 0 && g[j] >= 0.0 && xn[j] < 0.0) {
        double t = 0.9*g[j]/(g[j] - xn[j]);
        if (t < theta) theta = t;
      }
    }
    for (int j = 0; j < na; j++) {
      yp[idx[j]] = top == 0 && cls[j] == 0 ? g[j] + theta*(xn[j] - g[j]) : xn[j];
    }
    mixed = true;
  }

  // the accelerated states: index, order and column
  std::vector<int> idx, cls, col;
  // the columns: number, rows of each, the accelerated state at a row, order;
  // and the number of orders
  int nc = 1, nr = 0, nOrd = 1;
  std::vector<int> at, order;
  // per column: solved, and its distance to the solution last cycle
  std::vector<char> done;
  std::vector<double> dist;
  // per class of states: residual norm, first residual norm, ceiling ratio
  double rc[RXSS_ANDERSON_NCLASS] = {0.0}, r0c[RXSS_ANDERSON_NCLASS] = {0.0};
  double ceilRatio[RXSS_ANDERSON_NCLASS] = {1e4, 1e8, 1e12, 1e16};
  int na = 0, nAll = 0, m = RXSS_ANDERSON_DEPTH;
  // ring buffers of the residual and output differences (column-major)
  // their noise(), and the order they are pairs of
  std::vector<double> dF, dG, dT;
  // (-1: empty), and whether the last fit used them
  int ord[RXSS_ANDERSON_DEPTH] = {0};
  char used[RXSS_ANDERSON_DEPTH] = {0};
  std::vector<double> fPrev, gPrev, gLast, xPrev, x0, w, tol;
  const double *eAtol = NULL, *eRtol = NULL;
  int head = 0;
  bool havePrev = false, haveX = false, again = false;
  double bestAt[RXSS_ANDERSON_NCLASS] = {0.0}, maxRatio = RXSS_ANDERSON_MAXRATIO;
  int stall = 0, restarts = 0, top = 0;
};

#endif // __RXODE2_SS_ANDERSON_H__
