/* A solver-independent record of the accepted steps of a plain solve, written by the solver itself through a few
   calls (rxStepRec*) and read by the adjoint's backward driver (rk4s.cpp), which reverses the steps the objective's own
   solve took instead of integrating a second time.

   Layout (one record per subject solve): nq base states, s stages per step, steps n = 0 ..
     t0[n], h[n]            step start and signed size
     a[(n * s + i) * nq]    the nq base states of stage i (the argument the stage's slope was evaluated at)
     J[n * nq * nq], k[n * s * nq]   Rosenbrock / Radau extras (frozen Jacobian, stage vectors); empty for explicit RK
   The solve is cut in segments, one per call of the solver over [x0, x1] (events lie between them): seg[j] says which
   steps (n0 .. n1 - 1) it took and yEnd[j * ny ..] is the state at x1.  A solver hook is: rxStepRecHandle() once
   per call, rxStepRecTrial(h) for the stage buffer of a trial, rxStepRecAccept(h, t, h) when the step is accepted (a
   rejected trial writes nothing that survives), rxStepRecSegBegin / rxStepRecSegEnd around each call. */
#ifndef RX_STEP_REC_H
#define RX_STEP_REC_H
#include <stddef.h>
#ifdef __cplusplus
#include <vector>
#include <cstddef>
#include <cstring>
#include <memory>
// what a solver keeps with its record besides the steps (liblsoda: segments, events' states); replay skips it
struct rxStepAux { virtual ~rxStepAux() {} virtual void clear() = 0; virtual size_t bytes() const { return 0; } };
struct rxStepSeg { double x0, x1; size_t n0, n1; };
// an allocator whose resize leaves new doubles unset (a buffer written row by row, never zero-filled and then written)
template <class T> struct rxNoInit : std::allocator<T> {
  template <class U> struct rebind { typedef rxNoInit<U> other; };
  template <class U> void construct(U *p) { ::new ((void *)p) U; }
  template <class U, class... A> void construct(U *p, A &&...a) { ::new ((void *)p) U(std::forward<A>(a)...); }
};
struct rxStepRec {
  int s = 0, nq = 0, ny = 0;
  size_t ac = 0, sn0 = 0;                 // stage values of the accepted steps; the open segment's first step
  double sx0 = 0.0;                       // ... and its start
  bool bad = false;                       // a solver call failed
  std::vector<double> t0, h, a, J, yEnd;
  std::vector<double, rxNoInit<double>> k;  // extras; liblsoda: step n's block [corrector iterates, a row, metadata]
  std::vector<size_t> kEnd;               // where step n's extras end in k (a solver whose extras vary in width)
  std::vector<rxStepSeg> seg;
  std::unique_ptr<rxStepAux> aux;
  bool auxOn = false;                     // this record's solver fills aux (the buffer may hold an earlier solver's)
  void clear() {
    ac = sn0 = 0; sx0 = 0.0; t0.clear(); h.clear(); a.clear(); J.clear(); k.clear(); kEnd.clear(); yEnd.clear();
    seg.clear(); bad = auxOn = false; if (aux) aux->clear();
  }
  size_t nStep() const { return kEnd.empty() ? h.size() : kEnd.size(); }
  size_t bytes() const {
    return 8 * (t0.capacity() + h.capacity() + a.capacity() + J.capacity() + k.capacity() + yEnd.capacity() +
                kEnd.capacity()) + (aux ? aux->bytes() : 0);
  }
};
// Replay of a kept record into the backward driver's own record (dst: s, nq, t0, h, a, J, k), a segment per solver call
struct rxStepReplay {
  const rxStepRec *R = nullptr; size_t seg = 0; bool failed = false;
  // the next segment must be [xp, xout] and ny states wide; its steps and end state go to dst / y
  template <class D> bool take(D &dst, double xp, double xout, double *y, int ny) {
    if (R == nullptr || failed || R->auxOn) return false;   // (a record with an aux is read by its own solver)
    if (seg >= R->seg.size() || R->seg[seg].x0 != xp || R->seg[seg].x1 != xout || R->ny != ny || R->s != dst.s ||
        R->nq != dst.nq) { failed = true; return false; }
    const rxStepSeg &g = R->seg[seg];
    const size_t sq = (size_t)R->s * R->nq, qq = (size_t)R->nq * R->nq;
    dst.t0.insert(dst.t0.end(), R->t0.begin() + g.n0, R->t0.begin() + g.n1);
    dst.h.insert(dst.h.end(), R->h.begin() + g.n0, R->h.begin() + g.n1);
    dst.a.insert(dst.a.end(), R->a.begin() + g.n0 * sq, R->a.begin() + g.n1 * sq);
    if (!R->J.empty()) dst.J.insert(dst.J.end(), R->J.begin() + g.n0 * qq, R->J.begin() + g.n1 * qq);
    if (!R->k.empty()) dst.k.insert(dst.k.end(), R->k.begin() + g.n0 * sq, R->k.begin() + g.n1 * sq);
    std::memcpy(y, R->yEnd.data() + seg * (size_t)ny, (size_t)ny * sizeof(double));
    ++seg; return true;
  }
  bool complete() const { return R != nullptr && !failed && seg == R->seg.size(); }
};
// the subject's kept record (est's inner solve wrote it, the gradient's solve replays it): null when none may be used
rxStepRec *rxStepKeepGet(int sub);
void rxStepKeepSpend(int sub, bool replayed);
extern "C" {
#endif
void rxStepRecBegin(int nq, int s);
void *rxStepRecHandle(void);
double *rxStepRecTrial(void *h, int *nq);
void rxStepRecExtra(void *h, const double *J, size_t nJ, const double *k, size_t nk);
void rxStepRecAccept(void *h, double t, double dt);
void rxStepRecSegBegin(void *h, double x0);
void rxStepRecSegEnd(void *h, double x1, const double *y, int n, int ok);
void rxStepRecEnd(int sub, int ok);
int rxStepRecWant(void);                  /* est asked this thread's solve to keep its record: base states, else 0 */
void rxStepKeepCtl(int what, int sub, const int *lay);
int rxStepKeepAsk(int what, int sub);
#ifdef __cplusplus
}
#endif
#endif
