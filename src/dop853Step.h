/* One step of dop853 (Hairer, Norsett, Wanner), shared by dopcor in dop853.c and by the one-step driver dop853s
   in rk4s.cpp, so both form the stage updates, the error norm and the next step size with the same arithmetic
   (bit for bit).  Needs dop853Tab.h.  The including C file may switch on GCC's "very-cheap" vectorizer with a
   #pragma GCC optimize before including this file; the sums keep their order either way. */
#ifndef DOP853_STEP_H
#define DOP853_STEP_H
#include <math.h>
#include <float.h>
#include "dop853Tab.h"
#ifdef __cplusplus
#define DOP_RESTRICT __restrict
#else
#define DOP_RESTRICT restrict
#endif

/* Defaults of the step size control (safety factor, bounds fac1, fac2 of hnew/h, Lund beta) */
#define DOP_SAFE 0.9
#define DOP_FAC1 0.333
#define DOP_FAC2 6.0

/* The stage updates of dopcor(), one function per number of terms.  Each loop takes two indices a pass with a
   scalar tail: GCC's "very-cheap" vectorizer model at -O2 adds neither a run-time aliasing check nor a scalar
   epilogue, so a body that already handles two indices is vectorized as it stands.  Below dopPairsMin states the
   plain loop is kept, as it measured faster there.  Each element is the same expression, evaluated in the same
   order, as in a plain loop.  (Every file including this header has its own dopPairsMin.) */
static int dopPairsMin = 4;

#define DOP_PAIRS(i, n, STMT) do {                                \
    if ((n) < dopPairsMin) {                                      \
      for (i = 0; i < (n); i++) { STMT; }                         \
    } else {                                                      \
      for (i = 0; i + 1 < (n); i += 2) {                          \
        STMT;                                                     \
        { const int dopI_ = i; i = dopI_ + 1; STMT; i = dopI_; }  \
      }                                                           \
      if (i < (n)) { STMT; }                                      \
    }                                                             \
  } while (0)

static inline void dopStage1(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * a1 * k1[i]);
}

static inline void dopStage2(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1,
                             double a2, const double *DOP_RESTRICT k2) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * (a1*k1[i] + a2*k2[i]));
}

static inline void dopStage3(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1,
                             double a2, const double *DOP_RESTRICT k2,
                             double a3, const double *DOP_RESTRICT k3) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * (a1*k1[i] + a2*k2[i] + a3*k3[i]));
}

static inline void dopStage4(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1,
                             double a2, const double *DOP_RESTRICT k2,
                             double a3, const double *DOP_RESTRICT k3,
                             double a4, const double *DOP_RESTRICT k4) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * (a1*k1[i] + a2*k2[i] + a3*k3[i] + a4*k4[i]));
}

static inline void dopStage5(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1,
                             double a2, const double *DOP_RESTRICT k2,
                             double a3, const double *DOP_RESTRICT k3,
                             double a4, const double *DOP_RESTRICT k4,
                             double a5, const double *DOP_RESTRICT k5) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * (a1*k1[i] + a2*k2[i] + a3*k3[i] + a4*k4[i] +
                                       a5*k5[i]));
}

static inline void dopStage6(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1,
                             double a2, const double *DOP_RESTRICT k2,
                             double a3, const double *DOP_RESTRICT k3,
                             double a4, const double *DOP_RESTRICT k4,
                             double a5, const double *DOP_RESTRICT k5,
                             double a6, const double *DOP_RESTRICT k6) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * (a1*k1[i] + a2*k2[i] + a3*k3[i] + a4*k4[i] +
                                       a5*k5[i] + a6*k6[i]));
}

static inline void dopStage7(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1,
                             double a2, const double *DOP_RESTRICT k2,
                             double a3, const double *DOP_RESTRICT k3,
                             double a4, const double *DOP_RESTRICT k4,
                             double a5, const double *DOP_RESTRICT k5,
                             double a6, const double *DOP_RESTRICT k6,
                             double a7, const double *DOP_RESTRICT k7) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * (a1*k1[i] + a2*k2[i] + a3*k3[i] + a4*k4[i] +
                                       a5*k5[i] + a6*k6[i] + a7*k7[i]));
}

static inline void dopStage8(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1,
                             double a2, const double *DOP_RESTRICT k2,
                             double a3, const double *DOP_RESTRICT k3,
                             double a4, const double *DOP_RESTRICT k4,
                             double a5, const double *DOP_RESTRICT k5,
                             double a6, const double *DOP_RESTRICT k6,
                             double a7, const double *DOP_RESTRICT k7,
                             double a8, const double *DOP_RESTRICT k8) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * (a1*k1[i] + a2*k2[i] + a3*k3[i] + a4*k4[i] +
                                       a5*k5[i] + a6*k6[i] + a7*k7[i] + a8*k8[i]));
}

static inline void dopStage9(int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                             double a1, const double *DOP_RESTRICT k1,
                             double a2, const double *DOP_RESTRICT k2,
                             double a3, const double *DOP_RESTRICT k3,
                             double a4, const double *DOP_RESTRICT k4,
                             double a5, const double *DOP_RESTRICT k5,
                             double a6, const double *DOP_RESTRICT k6,
                             double a7, const double *DOP_RESTRICT k7,
                             double a8, const double *DOP_RESTRICT k8,
                             double a9, const double *DOP_RESTRICT k9) {
  int i;
  DOP_PAIRS(i, n, yy1[i] = y[i] + h * (a1*k1[i] + a2*k2[i] + a3*k3[i] + a4*k4[i] +
                                       a5*k5[i] + a6*k6[i] + a7*k7[i] + a8*k8[i] +
                                       a9*k9[i]));
}

/* The 8th-order solution increment (into k4) and the new state (into k5). */
static inline void dopStageSol(int n, double *DOP_RESTRICT k4, double *DOP_RESTRICT k5,
                               const double *DOP_RESTRICT y, double h,
                               double b1, const double *DOP_RESTRICT k1,
                               double b6, const double *DOP_RESTRICT k6,
                               double b7, const double *DOP_RESTRICT k7,
                               double b8, const double *DOP_RESTRICT k8,
                               double b9, const double *DOP_RESTRICT k9,
                               double b10, const double *DOP_RESTRICT k10,
                               double b11, const double *DOP_RESTRICT k2,
                               double b12, const double *DOP_RESTRICT k3) {
  int i;
  DOP_PAIRS(i, n, (k4[i] = b1*k1[i] + b6*k6[i] + b7*k7[i] + b8*k8[i] + b9*k9[i] +
                   b10*k10[i] + b11*k2[i] + b12*k3[i],
                   k5[i] = y[i] + h * k4[i]));
}


static inline double dopMin(double a, double b) { return (a < b) ? a : b; }
static inline double dopMax(double a, double b) { return (a > b) ? a : b; }

/* Stage s (2..12) argument y + h * sum_j a_sj k_j into yy1; k[j] is the derivative of stage j + 1 */
static inline void dopStageAt(int s, int n, double *DOP_RESTRICT yy1, const double *DOP_RESTRICT y, double h,
                              const double *const *k) {
  const double (*A)[11] = DOP853_A;
  switch (s) {
  case 2: dopStage1(n, yy1, y, h, A[1][0], k[0]); break;
  case 3: dopStage2(n, yy1, y, h, A[2][0], k[0], A[2][1], k[1]); break;
  case 4: dopStage2(n, yy1, y, h, A[3][0], k[0], A[3][2], k[2]); break;
  case 5: dopStage3(n, yy1, y, h, A[4][0], k[0], A[4][2], k[2], A[4][3], k[3]); break;
  case 6: dopStage3(n, yy1, y, h, A[5][0], k[0], A[5][3], k[3], A[5][4], k[4]); break;
  case 7: dopStage4(n, yy1, y, h, A[6][0], k[0], A[6][3], k[3], A[6][4], k[4], A[6][5], k[5]); break;
  case 8: dopStage5(n, yy1, y, h, A[7][0], k[0], A[7][3], k[3], A[7][4], k[4], A[7][5], k[5],
                    A[7][6], k[6]); break;
  case 9: dopStage6(n, yy1, y, h, A[8][0], k[0], A[8][3], k[3], A[8][4], k[4], A[8][5], k[5],
                    A[8][6], k[6], A[8][7], k[7]); break;
  case 10: dopStage7(n, yy1, y, h, A[9][0], k[0], A[9][3], k[3], A[9][4], k[4], A[9][5], k[5],
                     A[9][6], k[6], A[9][7], k[7], A[9][8], k[8]); break;
  case 11: dopStage8(n, yy1, y, h, A[10][0], k[0], A[10][3], k[3], A[10][4], k[4], A[10][5], k[5],
                     A[10][6], k[6], A[10][7], k[7], A[10][8], k[8], A[10][9], k[9]); break;
  default: dopStage9(n, yy1, y, h, A[11][0], k[0], A[11][3], k[3], A[11][4], k[4], A[11][5], k[5],
                     A[11][6], k[6], A[11][7], k[7], A[11][8], k[8], A[11][9], k[9], A[11][10], k[10]); break;
  }
}

/* The 8th-order increment into k4 and the new state into k5 from the twelve stage derivatives */
static inline void dopSolStep(int n, double *DOP_RESTRICT k4, double *DOP_RESTRICT k5, const double *DOP_RESTRICT y,
                              double h, const double *const *k) {
  const double *B = DOP853_B;
  dopStageSol(n, k4, k5, y, h, B[0], k[0], B[5], k[5], B[6], k[6], B[7], k[7], B[8], k[8], B[9], k[9],
              B[10], k[10], B[11], k[11]);
}

/* The scaled error of a step: the 5th-order error estimate combined with the 3rd-order one.  k4 and k5 are the
   increment and the new state of dopSolStep; itoler 0: atoler[0], rtoler[0] for every state, else per state. */
static inline double dopErrNorm(int n, double h, const double *y, const double *const *k, const double *k4,
                                const double *k5, int itoler, const double *atoler, const double *rtoler) {
  const double *E = DOP853_E, *BHH = DOP853_BHH;
  const double *k1 = k[0], *k6 = k[5], *k7 = k[6], *k8 = k[7], *k9 = k[8], *k10 = k[9], *k2 = k[10], *k3 = k[11];
  double err = 0.0, err2 = 0.0;
  for (int i = 0; i < n; i++) {
    double sk = (itoler ? atoler[i] : atoler[0]) + (itoler ? rtoler[i] : rtoler[0]) * dopMax(fabs(y[i]), fabs(k5[i]));
    double erri = k4[i] - BHH[0]*k1[i] - BHH[1]*k9[i] - BHH[2]*k3[i];
    double sqr = erri / sk;
    err2 += sqr*sqr;
    erri = E[0]*k1[i] + E[5]*k6[i] + E[6]*k7[i] + E[7]*k8[i] + E[8]*k9[i] + E[9] * k10[i] + E[10]*k2[i] + E[11]*k3[i];
    sqr = erri / sk;
    err += sqr*sqr;
  }
  double deno = err + 0.01 * err2;
  if (deno <= 0.0)
    deno = 1.0;
  /* 1/(deno*n) overflows once the scaled error terms are subnormal */
  deno *= (double)n;
  return fabs(h) * err * (deno > 1.0 / DBL_MAX ? sqrt (1.0 / deno) : 1.0 / sqrt (deno));
}

/* The next step after an accepted step of size h (Lund stabilization with beta; expo1 = 1/8 - 0.2 beta, facold the
   previous accepted error, at least 1e-4; facc1 = 1/fac1, facc2 = 1/fac2) */
static inline double dopNextH(double h, double err, double expo1, double facold, double beta, double safe,
                              double facc1, double facc2) {
  double fac = pow(err, expo1) / pow(facold, beta);
  fac = dopMax(facc2, dopMin(facc1, fac / safe));
  return h / fac;
}

/* The next step after a rejected step */
static inline double dopRejectH(double h, double err, double expo1, double safe, double facc1) {
  return h / dopMin(facc1, pow(err, expo1) / safe);
}
#endif
