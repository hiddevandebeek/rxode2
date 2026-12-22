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
  int ns = 0, nA = 0, np = 0;
  rxAdjTanLay(int nBase, int np_) {
    if (_rxEsActive && !_rxEsForeign && _rxEsPrOff == NULL && _rxEsNState > 0 && _rxEsNParam > 0 && np_ >= _rxEsNParam &&
        _rxEsNState * (1 + _rxEsNParam) == nBase) { ns = _rxEsNState; nA = _rxEsNParam; np = np_; }
  }
  bool on() const { return nA > 0; }
  int T(int a, int c) const { return ns + a * ns + c; }
  int pa(int a) const { return np - nA + a; }
};

// one infusion: its table terms and what the sweep collects between its stop and its start, per set and eta
struct rxAdjTanWin {
  int c = -1, kind = 0, rec = -1, on = 0, off = -1;   // on/off: the segments that start at its start and stop (-1: none)
  bool cut = false;                                   // ended by a record that does not move
  double R = 0.0, D = 0.0, F = 1.0;
  std::vector<double> q, sS, sJ;                      // int S_a[c] dt; S_a[c] and S_a'J[, c] at the stop
  std::vector<double> R1, D1, R2, D2;
  // derivatives of R and D from the rows of F and of rate() or 1/dur() (dF, dW: NULL without a block)
  void derivs(const rxAdjTanLay &L, const double *dF, const double *dW) {
    const int np = L.np, nA = L.nA;
    rxMemAssign(adjointSweep, R1, np, 0.0); rxMemAssign(adjointSweep, D1, np, 0.0);
    rxMemAssign(adjointSweep, R2, (size_t)nA * np, 0.0); rxMemAssign(adjointSweep, D2, (size_t)nA * np, 0.0);
    auto f = [&](int s, int p) { return dF == NULL ? 0.0 : dF[(size_t)s * np + p] / F; };
    auto w = [&](int s, int p) { return dW == NULL ? 0.0 : dW[(size_t)s * np + p]; };
    // R = R0 F^i W^j, D = D0 F^k W^-l: the relative derivatives of F and W (rate or 1/dur) combine
    const bool md = kind == rxTanModRate || kind == rxTanModDur;
    const double iW = !md ? 0.0 : kind == rxTanModRate ? 1.0 / R : D;
    const double rF = (kind == rxTanFixDur || kind == rxTanModDur) ? 1.0 : 0.0, rW = md ? 1.0 : 0.0;
    const double dFx = (kind == rxTanFixRate || kind == rxTanModRate) ? 1.0 : 0.0, dWx = md ? -1.0 : 0.0;
    auto one = [&](double x, double y, int p) { return x * f(c, p) + y * iW * w(c, p); };
    auto two = [&](double x, double y, int a, int p) {   // g_ap / g of g = F^x W^y, x in {0, 1}, y in {-1, 0, 1}
      const int s = L.T(a, c), pa = L.pa(a);
      const double fa = f(c, pa), fp = f(c, p), wa = iW * w(c, pa), wp = iW * w(c, p);
      return x * f(s, p) + y * iW * w(s, p) + x * y * (fa * wp + fp * wa) + y * (y - 1.0) * wa * wp;
    };
    for (int p = 0; p < np; ++p) {
      R1[p] = R * one(rF, rW, p); D1[p] = D * one(dFx, dWx, p);
      for (int a = 0; a < nA; ++a) { R2[(size_t)a * np + p] = R * two(rF, rW, a, p); D2[(size_t)a * np + p] = D * two(dFx, dWx, a, p); }
    }
  }
  // the infusion's terms of set k into mu, at its start: dL its lag rows (NULL: none), s0 / j0 (nA) S_a[c] and
  // S_a'J[, c] there
  void close(const rxAdjTanLay &L, int k, const double *dL, const double *s0, const double *j0, double *mu) const {
    const int np = L.np;
    auto l = [&](int s, int p) { return dL == NULL ? 0.0 : dL[(size_t)s * np + p]; };
    const bool stop = off >= 0 && !cut;
    for (int a = 0; a < L.nA; ++a) {
      const size_t i = (size_t)k * L.nA + a, r = (size_t)a * np;
      const int pa = L.pa(a);
      const double La = l(c, pa), Ta = La + D1[pa], Ra = R1[pa];
      const double qa = q.empty() ? 0.0 : q[i], ss = stop ? sS[i] : 0.0, sj = stop ? sJ[i] : 0.0;
      const double c0 = R * La * j0[a] - Ra * s0[a], c1 = Ra * ss - R * Ta * sj;
      for (int p = 0; p < np; ++p) {
        const double Lp = l(c, p), Lap = l(L.T(a, c), p);
        mu[p] += qa * R2[r + p] - s0[a] * (R1[p] * La + R * Lap) + Lp * c0 +
          ss * (R1[p] * Ta + R * (Lap + D2[r + p])) + (Lp + D1[p]) * c1;
      }
    }
  }
};
#endif
