// Transposed event jumps of the eta tangents of an adjoint's forward model z = (x, T), T_a = dx/deta_a, which the
// forward solve jumps with the event sensitivities (eventSens = "jump", rxode2parseHandleEvid.h).  Shared by the
// engines; the jumps of x itself stay with them.
//
// The tables are the dose blocks of the expansion (dF, dlag, drate: state x parameter).  The row of state c has the
// first derivatives g_p, the row of T_{c,a} the mixed ones g_ap (.rxAdjointExpand()); the etas are the last
// parameters.  drate is d rate()/dp, or d(1/dur())/dp.
//
//   infusion of rate R into c over [t0 + L, t0 + L + D):  T_{c,a} has the input R_a between the two times, and at each
//     T_{c,a} -= dR tau_a   (dR = R, tau = L at the start; dR = -R, tau = L + D at the stop)
//   bolus A into c at t0 + L:  T_a += A F_a e_c + L_a (f(x-) - f(x+))
// and with lambda the costate after the event, S_a = lambda on T_a, J = f_x:
//   input:   mu += int S_a[c] dt R_ap
//   switch:  mu -= S_a[c] (dR_p tau_a + dR tau_ap);  mu += tau_p (dR tau_a S_a'J[, c] - dR_a S_a[c])
//   bolus:   mu += A F_ap S_a[c] + L_ap S_a'(f- - f+) + v'(f_p- - f_p+) - (v'J+)[c] A F_p + L_p v'(J- - J+) f-
//            lambda_x += (J- - J+)' v,      v = sum_a L_a S_a
#ifndef RX_ADJ_TAN_JUMP_H
#define RX_ADJ_TAN_JUMP_H
enum { rxTanFixRate = 0, rxTanFixDur, rxTanModRate, rxTanModDur };

// the tangent layout of the solved model: ns states, then nA blocks of ns tangents (off: nA = 0)
struct rxAdjTanLay {
  int ns = 0, nA = 0, np = 0, nP = 0;   // nP: nA when the etas are the last parameters, else 0 (no modifier has one)
  rxAdjTanLay(int nBase, int np_, bool etaPar) : np(np_) {
    if (_rxEsActive && !_rxEsForeign && _rxEsPrOff == NULL && _rxEsNState > 0 && _rxEsNParam > 0 &&
        np_ > 0 && _rxEsNState * (1 + _rxEsNParam) == nBase) { ns = _rxEsNState; nA = _rxEsNParam; }
    if (etaPar) nP = nA;
  }
  bool on() const { return nA > 0; }
  int T(int a, int c) const { return ns + a * ns + c; }
  int pa(int a) const { return np - nA + a; }
  int of(int i) const { return i < ns || i >= T(nA, 0) ? i : (i - ns) % ns; }   // the state a tangent belongs to
  // whether an eta is in one of nBlk derivative blocks (every state x parameter)
  bool inRows(const double *D, int nBlk) const {
    for (size_t q = 0; D != NULL && q < (size_t)nBlk * T(nA, 0) * np; ++q)
      if (D[q] != 0.0 && (int)(q % np) >= pa(0)) return true;
    return false;
  }
};

// the event sensitivities off on this thread for one solve
struct rxAdjTanQuiet {
  const int prev = _rxEsForeign;
  rxAdjTanQuiet(bool quiet) { if (quiet) _rxEsForeign = 1; }
  rxAdjTanQuiet(const rxAdjTanQuiet &) = delete;
  ~rxAdjTanQuiet() { _rxEsForeign = prev; }
};

// one infusion into c: rate R = R0 [F] over [t0, t0 + D), D = D0 [F], and what the sweep adds up of it, per set for
// each eta and then for x itself: q the input quadrature, s0 / j0 the costate and S_a'J[, c] at its start, s1 / j1 at
// its stop
// (nothing is added when no stop is applied)
struct rxAdjTanWin {
  int c = -1, kind = 0, rec = -1, recOff = -1;   // the records of its start and its stop (-1: no stop is applied)
  double t0 = 0.0, t1 = R_PosInf;   // the times the input runs between (t1: also a record that cancels it)
  // the time f(), rate() and dur() are read at: the landing time for f() of a fixed duration (atLand), which moves with
  // the lag, else the dose's data time
  double tRead = 0.0;
  bool atLand = false, lagSplit = false;   // lagSplit: the forward tangents take the stop's lag from another record
  double R = 0.0, D = 0.0, F = 1.0, R0 = 0.0, D0 = 0.0, Ft = 0.0;   // Ft: dF/dt where it lands, with a lag
  // R, D and the lag (L at the start, M at the stop, whose record alag() may be read at): first and mixed derivatives
  std::vector<double> q, s0, j0, s1, j1, R1, D1, R2, D2, L1, L2, M1, M2;
  void clear(const rxAdjTanLay &L, int nSet) {
    rxMemAssign(adjointSweep, q, (size_t)nSet * (L.nA + 1), 0.0);
    s0 = q; j0 = q; s1 = q; j1 = q;
  }
  // first (p) and mixed (eta, p) derivatives of R and D from the rows of F and of rate() or 1/dur() (NULL: no block)
  void derivs(const rxAdjTanLay &L, const double *dF, const double *dW) {
    const int np = L.np, nT = c < L.ns ? L.nP : 0;
    rxMemAssign(adjointSweep, R1, np, 0.0); rxMemAssign(adjointSweep, D1, np, 0.0);
    rxMemAssign(adjointSweep, R2, (size_t)L.nA * np, 0.0); rxMemAssign(adjointSweep, D2, (size_t)L.nA * np, 0.0);
    const bool md = kind == rxTanModRate || kind == rxTanModDur;
    const double iW = !md ? 0.0 : kind == rxTanModRate ? 1.0 / R : D;
    auto f = [&](int s, int p) { return dF == NULL ? 0.0 : dF[(size_t)s * np + p]; };
    auto w = [&](int s, int p) { return dW == NULL || !md ? 0.0 : iW * dW[(size_t)s * np + p]; };
    // g = g0 F^x W^y (x 0 or 1; W is rate() or 1/dur()): R has x = 1 for a duration, y = 1 when modeled; D the others
    auto one = [&](bool x, double y, int p) { return (x ? f(c, p) + F * y * w(c, p) : y * w(c, p)); };
    auto two = [&](bool x, double y, int a, int p) {
      const int s = L.T(a, c), pa = L.pa(a);
      const double ww = y * w(s, p) + y * (y - 1.0) * w(c, pa) * w(c, p);
      return x ? f(s, p) + y * (f(c, pa) * w(c, p) + f(c, p) * w(c, pa)) + F * ww : ww;
    };
    const bool xR = kind == rxTanFixDur || kind == rxTanModDur;
    const double yR = md ? 1.0 : 0.0;
    for (int p = 0; p < np; ++p) {
      R1[p] = R0 * one(xR, yR, p); D1[p] = D0 * one(!xR, -yR, p);
      for (int a = 0; a < nT; ++a) {
        R2[(size_t)a * np + p] = R0 * two(xR, yR, a, p);
        D2[(size_t)a * np + p] = D0 * two(!xR, -yR, a, p);
      }
    }
  }
  void lagRows(const rxAdjTanLay &L, const double *dL, bool stop) {
    std::vector<double> &l1 = stop ? M1 : L1, &l2 = stop ? M2 : L2;
    rxMemAssign(adjointSweep, l1, dL + (size_t)c * L.np, dL + (size_t)(c + 1) * L.np);
    rxMemAssign(adjointSweep, l2, (size_t)L.nA * L.np, 0.0);
    for (int a = 0; c < L.ns && a < L.nP; ++a)
      std::copy_n(dL + (size_t)L.T(a, c) * L.np, L.np, l2.begin() + (size_t)a * L.np);
  }
  // F of an atLand window moves with the lag (first order; the mixed terms are not formed)
  void landing(const rxAdjTanLay &L, double Ft_) {
    Ft = Ft_;
    const bool xR = kind == rxTanFixDur || kind == rxTanModDur;
    if (Ft != 0.0) for (int p = 0; p < L.np; ++p) (xR ? R1 : D1)[p] += (xR ? R0 : D0) * Ft * L1[p];
  }
  // the lag rows of the stop's own record, just read into M1 / M2: used there when the solve times the stop with them
  // (own), else the start's.  The forward tangents always use the stop's
  void stopRows(const rxAdjTanLay &L, bool own) {
    if (own) return;
    const std::vector<double> m1 = M1, m2 = M2;
    M1 = L1; M2 = L2;
    for (int a = 0; kind == rxTanFixRate && a < L.nP; ++a) lagSplit = lagSplit || m1[L.pa(a)] != L1[L.pa(a)];
    lagSplit = lagSplit || (kind == rxTanFixRate && m2 != L2);
  }
  // an eta moves its start
  bool etaLag(const rxAdjTanLay &L) const {
    for (int a = 0; a < L.nP && !L1.empty(); ++a) if (L1[L.pa(a)] != 0.0) return true;
    return false;
  }
  bool moves() const {
    for (const std::vector<double> *v : {&R1, &D1, &R2, &D2, &L1, &L2, &M1, &M2})
      for (double z : *v) if (z != 0.0) return true;
    return false;
  }
  // set k's terms into mu
  void close(const rxAdjTanLay &L, int k, double *mu) const {
    const int np = L.np;
    auto l1 = [&](int p) { return L1.empty() ? 0.0 : L1[p]; };
    auto m1 = [&](int p) { return M1.empty() ? 0.0 : M1[p]; };
    const size_t i = (size_t)k * (L.nA + 1), x = i + L.nA;
    for (int p = 0; p < np; ++p) mu[p] += q[x] * R1[p] + R * (s1[x] * (m1(p) + D1[p]) - s0[x] * l1(p));
    for (int a = 0; c < L.ns && a < L.nP; ++a) {
      const size_t r = (size_t)a * np, ia = i + a;
      const double La = l1(L.pa(a)), Ta = m1(L.pa(a)) + D1[L.pa(a)], Ra = R1[L.pa(a)];
      const double c0 = R * La * j0[ia] - Ra * s0[ia], c1 = Ra * s1[ia] - R * Ta * j1[ia];
      for (int p = 0; p < np; ++p) {
        const double Lap = L2.empty() ? 0.0 : L2[r + p], Map = M2.empty() ? 0.0 : M2[r + p];
        mu[p] += q[ia] * R2[r + p] - s0[ia] * (R1[p] * La + R * Lap) + l1(p) * c0 +
          s1[ia] * (R1[p] * Ta + R * (Map + D2[r + p])) + (m1(p) + D1[p]) * c1;
      }
    }
  }
};
#endif
