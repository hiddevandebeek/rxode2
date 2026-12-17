#include "rxStepRec.h"
#include "../inst/include/rxMemAlloc.h"
#include <algorithm>
// The kept records: one slot per subject, filled by est's inner solve (rxode2AdjKeepCtl what = 2 asks for it), taken by
// the gradient's solve at the same point (what = 3 allows it); the controls are those of the liblsoda records.
struct rxStepKeepSlot { bool valid = false, allow = false, done = false; rxStepRec rec; };
static std::vector<rxStepKeepSlot> rxKeepSlots;
static thread_local rxStepRec rxRecCur;
static thread_local bool rxRecOn = false, rxRecStash = false;
static int rxRecNq = 0;   // the adjoint layout's base states (est registers it: rxode2AdjKeepCtl what = 1)

extern "C" {
int rxStepRecWant(void) { return rxRecStash ? rxRecNq : 0; }
void rxStepRecBegin(int nq, int s) {
  rxRecCur.clear(); rxRecCur.nq = nq; rxRecCur.s = s; rxRecCur.ny = 0;
  rxRecOn = true;
}
// the thread's open record (one thread-local read per solver call; NULL: nothing is being kept)
void *rxStepRecHandle(void) { return rxRecOn ? &rxRecCur : NULL; }
// the stage buffer of a trial step: the tail of the record's stage array (a rejected trial is overwritten by the next)
double *rxStepRecTrial(void *h, int *nq) {
  rxStepRec *r = (rxStepRec *)h;
  const size_t sq = (size_t)r->s * (size_t)r->nq;
  *nq = r->nq;
  if (r->a.size() < r->ac + sq) rxMemResize(adjointSweep, r->a, std::max(r->ac + sq, 2 * r->a.size()));   // (doublings)
  return r->a.data() + r->ac;
}
void rxStepRecExtra(void *h, const double *J, size_t nJ, const double *k, size_t nk) {
  rxStepRec *r = (rxStepRec *)h;
  r->J.insert(r->J.end(), J, J + nJ); r->k.insert(r->k.end(), k, k + nk);
}
void rxStepRecAccept(void *h, double t, double dt) {
  rxStepRec *r = (rxStepRec *)h;
  r->ac += (size_t)r->s * (size_t)r->nq;
  r->t0.push_back(t); r->h.push_back(dt);
}
void rxStepRecSegBegin(void *h, double x0) { rxStepRec *r = (rxStepRec *)h; r->sx0 = x0; r->sn0 = r->nStep(); }
void rxStepRecSegEnd(void *h, double x1, const double *y, int n, int ok) {
  rxStepRec *r = (rxStepRec *)h;
  if (!ok || (r->ny != 0 && r->ny != n)) { r->bad = true; return; }
  r->ny = n;
  r->seg.push_back({r->sx0, x1, r->sn0, r->nStep()});
  r->yEnd.insert(r->yEnd.end(), y, y + n);
}
// the subject's solve is over: keep the record in its slot (a failed or empty one is dropped)
void rxStepRecEnd(int sub, int ok) {
  if (!rxRecOn) return;
  rxRecOn = false;
  if (sub < 0 || sub >= (int)rxKeepSlots.size()) return;
  rxStepKeepSlot &K = rxKeepSlots[(size_t)sub];
  K.valid = false; K.done = false;
  if (!ok || rxRecCur.bad || rxRecCur.seg.empty()) return;
  rxMemResize(adjointSweep, rxRecCur.a, rxRecCur.ac);   // (the stage buffer of a trial that was not taken)
  std::swap(K.rec, rxRecCur); K.valid = true;
}
// est's control (rxode2AdjKeepCtl): 0 size, 2 this thread's solves keep their record, 3 subject may replay, 4 drop
void rxStepKeepCtl(int what, int sub, const int *lay) {
  const bool in = sub >= 0 && sub < (int)rxKeepSlots.size();
  if (what == 0) {   // (the slots keep their buffers from one objective to the next: no allocation per solve)
    rxMemResize(adjointSweep, rxKeepSlots, (size_t)std::max(sub, 0));
    for (rxStepKeepSlot &K : rxKeepSlots) K.valid = K.allow = K.done = false;
  }
  else if (what == 1) rxRecNq = lay != NULL ? lay[1] : 0;
  else if (what == 2) rxRecStash = sub != 0;
  else if (what == 3) { if (in) rxKeepSlots[(size_t)sub].allow = lay != NULL; }
  else if (what == 4) {
    for (size_t i = 0; i < rxKeepSlots.size(); ++i) if (sub < 0 || (int)i == sub) rxKeepSlots[i].valid = false;
  }
}
// 5 kept, 6 bytes, 7 did the last gradient solve replay
int rxStepKeepAsk(int what, int sub) {
  if (sub < 0 || sub >= (int)rxKeepSlots.size()) return 0;
  const rxStepKeepSlot &K = rxKeepSlots[(size_t)sub];
  return what == 5 ? K.valid : what == 6 ? (int)std::min<size_t>(K.rec.bytes(), 2000000000u) : K.done;
}
}
const rxStepRec *rxStepKeepGet(int sub) {
  if (sub < 0 || sub >= (int)rxKeepSlots.size()) return nullptr;
  rxStepKeepSlot &K = rxKeepSlots[(size_t)sub];
  return K.valid && K.allow ? &K.rec : nullptr;
}
void rxStepKeepSpend(int sub, bool replayed) {
  if (sub < 0 || sub >= (int)rxKeepSlots.size()) return;
  rxStepKeepSlot &K = rxKeepSlots[(size_t)sub];
  K.valid = false; K.allow = false; K.done = replayed;
}
