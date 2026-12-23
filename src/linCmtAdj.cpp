// The hook of the linCmt() costate sweep: see inst/include/rxode2LinCmtAdj.h.
#define STRICT_R_HEADERS
#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#include "../inst/include/rxode2.h"
#include "../inst/include/rxode2parseHandleEvid.h"
#include "../inst/include/rxode2parseGetTime.h"
#include <R_ext/Rdynload.h>
#include "linCmtAdj.h"
#include "timsort.h"
#define SORT gfx::timsort
#include "par_solve.h"  // isIgnoredDoseRecord()
#include "../inst/include/rxTls.h"
#include <vector>

// written by the main thread before a solve, only read by the solver threads
typedef void (*tapeFn_t)(struct rx_solving_options_ind_s *, int);
static tapeFn_t lcTape = NULL;
static rxLcAdjCb_t adjFn = NULL;
static void *adjCtx = NULL;
// the dosing records of the subject this thread solves, in the order of the solve: the record, whether the solve skipped
// it, and the f() it applied (NA for an infusion)
struct rxLcRec { int raw; bool skip; double f; };
typedef std::vector<rxLcRec> rxLcRecs;
RX_TLS_OBJ(static, rxLcRecs, recs);

extern "C" {
void rxode2LinCmtAdjArm(rxLcAdjCb_t fn, void *ctx) {
  adjFn = NULL;  // stays off when the entry is missing (R_GetCCallable() raises the error)
  // resolved at every arming: a reloaded rxode2lincmt has its entry elsewhere
  if (fn != NULL) lcTape = (tapeFn_t) R_GetCCallable("rxode2lincmt", "linCmtAdjTape");
  adjCtx = ctx;
  adjFn = fn;
}

// what the solve did with the dosing record at sorted position at (rxode2LinCmtAdj.h)
// No tape was recorded (the forward sensitivities of rxode2lincmt ask here): f() of the dosing record at sorted position
// at, as handle_evid() reads it, at the record's time and position in the solve.  The f() that gives an infusion its
// length or rate is read at its data record (getAmtAtRecord())
static double rxLcRecF(rx_solving_options_ind *ind, int at, int raw) {
  rx_solving_options *op = (ind->op ? ind->op : &op_global);
  const int idx = ind->idx, keep = ind->cmt;
  int cmt, whI, x1, x2, x4;
  getWh(getEvid(ind, raw), &x1, &cmt, &x2, &whI, &x4);
  ind->idx = at;
  double f;
  if (whI == EVIDF_INF_RATE || whI == EVIDF_MODEL_RATE_ON || whI == EVIDF_MODEL_DUR_ON) {
    ind->cmt = cmt;
    f = getAmtAtRecordShiftNA(ind, raw, 1.0, getSolve(at), 0.0, 0);
    ind->cmt = keep;
  } else {
    const double t = raw < 0 ? getAllTimes(ind, raw) : ind->timeThread[raw];
    f = getAmtNoFlag(ind, ind->id, cmt, 1.0, t, getSolve(at));
  }
  ind->idx = idx;
  return f;
}

int rxode2LinCmtDoseRec(rx_solving_options_ind *ind, int at, double *f) {
  rx_solve *rx = (ind->rx ? ind->rx : &rx_global);
  rx_solving_options *op = (ind->op ? ind->op : &op_global);
  const int raw = ind->ix[at], keep = ind->wh0;
  *f = NA_REAL;
  if (adjFn == NULL) *f = rxLcRecF(ind, at, raw);
  for (size_t k = adjFn == NULL ? 0 : recs.size(); k-- > 0;) {
    if (recs[k].raw != raw) continue;
    if (recs[k].skip) return -2;
    *f = recs[k].f;
    break;
  }
  int wh, cmt, wh100, whI, wh0;
  getWh(getEvid(ind, raw), &wh, &cmt, &wh100, &whI, &wh0);
  if (whI == EVIDF_MODEL_RATE_OFF || whI == EVIDF_MODEL_DUR_OFF) return raw - 1;  // its start is the record before it
  if (whI != EVIDF_INF_RATE && whI != EVIDF_INF_DUR) return -1;
  ind->wh0 = wh0;
  const int on = getInfusionStartDose(raw, rx, op, ind);
  ind->wh0 = keep;
  return on < 0 ? -1 : ind->idose[on];
}

extern "C" void calc_lhs(int cSub, double t, double *A, double *lhs);

// The model's output lines for the dosing record at sorted position at, with the record's own covariates, as alag(),
// rate() and dur() read them: the output row where a lagged dose acts reads those of the time it lands.  rxode2lincmt
// takes d parameter / d eta of a dose from them.  0: they cannot be run again (the model pushes doses)
int rxode2LinCmtDoseLhs(rx_solving_options_ind *ind, int at) {
  rx_solve *rx = (ind->rx ? ind->rx : &rx_global);
  rx_solving_options *op = (ind->op ? ind->op : &op_global);
  const int raw = ind->ix[at];
  if (raw < 0 || op->indOwnAlloc) return 0;
  const int idx = ind->idx, rec = ind->recCovPos, parent = ind->lagParent;
  const std::vector<double> lhs(ind->lhs, ind->lhs + op->nlhs);
  std::vector<double> cov;
  for (int k = 0; k < op->ncov; ++k)
    if (op->par_cov[k]) cov.push_back(ind->par_ptr[op->par_cov[k] - 1]);
  ind->idx = at;
  ind->recCovPos = at + 1;
  ind->lagParent = getAddlParentPosition(ind) + 1;
  calc_lhs(ind->id, getAllTimes(ind, raw), getSolve(at), ind->lhs);
  for (int k = 0, j = 0; k < op->ncov; ++k)
    if (op->par_cov[k]) ind->par_ptr[op->par_cov[k] - 1] = cov[j++];
  std::copy(lhs.begin(), lhs.end(), ind->lhs);
  ind->cacheME = 0;
  ind->covSetRd = NULL;
  ind->idx = idx;
  ind->recCovPos = rec;
  ind->lagParent = parent;
  return 1;
}

int rxLcAdjActive(void) { return adjFn != NULL; }

void rxLcAdjBegin(struct rx_solving_options_ind_s *ind) {
  if (adjFn == NULL) return;
  recs.clear();
  lcTape(ind, 1);
}

// before the solve handles the record at ind->idx: will it skip it (cancelled by a reset or a steady-state dose)?
void rxLcAdjBefore(rx_solving_options_ind *ind) {
  const int raw = ind->ix[ind->idx];
  if (adjFn == NULL || getEvid(ind, raw) < 100) return;
  recs.push_back(rxLcRec{raw, isIgnoredDoseRecord(ind, raw) != 0, NA_REAL});
}

// right after it was handled: the dose history that f() may read is still the record's
void rxLcAdjAfter(rx_solving_options_ind *ind, double t, double *yp) {
  const int raw = ind->ix[ind->idx], evid = getEvid(ind, raw);
  if (adjFn == NULL || evid < 100 || recs.empty() || recs.back().raw != raw || recs.back().skip) return;
  int wh, cmt, wh100, whI, wh0;
  getWh(evid, &wh, &cmt, &wh100, &whI, &wh0);
  if (whI != EVIDF_NORMAL && whI != EVIDF_REPLACE && whI != EVIDF_MULT) return;
  const bool hasF = (ind->op ? ind->op : &op_global)->linCmtOriginMask != 0;
  recs.back().f = hasF ? getAmtNoFlag(ind, ind->id, cmt, 1.0, t, yp) : 1.0;
}

void rxLcAdjEnd(struct rx_solving_options_ind_s *ind, int id) {
  if (adjFn == NULL) return;
  adjFn(ind, id, adjCtx);
  lcTape(ind, 0);
}
}
