// Driver of the linCmt costate sweep (rxode2lincmt::linCmtAdjSweep), see inst/include/rxode2LinCmtAdj.h.
#define STRICT_R_HEADERS
#define R_NO_REMAP
#define USE_FC_LEN_T
#include <cstddef>
#include "rxomp.h"
#include "../inst/include/rxode2.h"
#include "../inst/include/rxode2EventTranslate.h"
#include <R_ext/Rdynload.h>
extern "C" double getTime(int idx, rx_solving_options_ind *ind);
#include <atomic>
#include <cmath>
#include <vector>
#include <string>
#include <cstring>
#include <climits>
#include "linCmtAdjDriver.h"
#include "rxProtect.h"
#include "../inst/include/rxMemAlloc.h"

namespace {
// The layouts of rxode2lincmt's linCmtAdjApi.h and linCmtTape.h (plain C, rows read through linCmtAdjTapeRows)
struct LcArgs {
  int ncmt, oral, trans;
  const double *th;
  int nLane;
  const int *lane;
  int nSet, nObs;
  const int *obsRow;
  const double *seed;
  double *pbar, *rbar;
  int *tapeIdx;
  int nTape;
  int why;
};
struct LcRec { double dt, rd, rc; int ss; double tau, tinf, amt; int cmt, carry; double drop[4]; };
struct LcRow { LcRec rec; int idx; double before[4], after[4]; };

typedef void (*tapeFn_t)(struct rx_solving_options_ind_s *, int);
typedef const void *(*rowsFn_t)(struct rx_solving_options_ind_s *, int *);
typedef int (*sweepFn_t)(struct rx_solving_options_ind_s *, LcArgs *);
tapeFn_t lcTape = NULL;
rowsFn_t lcRows = NULL;
sweepFn_t lcSweep = NULL;
std::atomic<rxLcAdjCb_t> adjFn(NULL);
void *adjCtx = NULL;

// resolved afresh at every arming: a reloaded rxode2lincmt has its entry points elsewhere
void lcBind(void) {
  lcTape = (tapeFn_t) R_GetCCallable("rxode2lincmt", "linCmtAdjTape");
  lcRows = (rowsFn_t) R_GetCCallable("rxode2lincmt", "linCmtAdjTapeRows");
  lcSweep = (sweepFn_t) R_GetCCallable("rxode2lincmt", "linCmtAdjSweep");
}

int refuse(rxLcAdjReq *q, int why, const char *msg) {
  q->why = why;
  q->msg = msg;
  return 0;
}

// first tape row with record index > rec (the record's own row ends before its dose; the dose enters the next row)
int rowOf(const std::vector<int> &ti, int rec) {
  for (size_t k = 0; k < ti.size(); k++) if (ti[k] > rec) return (int)k;
  return -1;
}
}  // namespace

extern "C" {
int rxLcAdjActive(void) { return adjFn.load() != NULL; }

void rxode2LinCmtAdjSet(rxLcAdjCb_t fn, void *ctx) {
  adjCtx = ctx;
  // resolve rxode2lincmt's entry points here, on the calling (main) thread: rxLcAdjBegin() runs in the parallel
  // subject loop, which must only read the three function pointers
  if (fn != NULL) lcBind();
  adjFn.store(fn);
}

void rxLcAdjBegin(struct rx_solving_options_ind_s *ind) {
  if (adjFn.load() != NULL && lcTape != NULL) lcTape(ind, 1);
}

void rxLcAdjEnd(struct rx_solving_options_ind_s *ind, int id) {
  rxLcAdjCb_t fn = adjFn.load();
  if (fn == NULL) return;
  fn(ind, id, adjCtx);
  if (lcTape != NULL) lcTape(ind, 0);
}
}

struct DoseIn {
  const double *dA, *dL, *dR, *dD;
};
static DoseIn doseIn(const rxLcAdjReq *q, int j) {
  const size_t o = (size_t)j * q->ncs;
  return DoseIn{q->dA ? q->dA + o : NULL, q->dLag ? q->dLag + o : NULL, q->dRate ? q->dRate + o : NULL,
                q->dDur ? q->dDur + o : NULL};
}
static double val(const double *v, int m) { return v ? v[m] : 0.0; }

// the rate bars of a row on which a rate (central rc, depot rd) is on
static double rateBar(const LcRow &row, const double *rb) {
  return (row.rec.rc != 0.0 ? rb[4] : 0.0) + (row.rec.rd != 0.0 ? rb[5] : 0.0);
}

// the dose of record i of the subject's event order (extra doses, such as lagged ones, have a negative raw index)
static double recDose(const rx_solving_options_ind *ind, int raw) {
  return raw >= 0 ? ind->dose[raw] : ind->extraDoseDose[-1 - raw];
}
// whether an infusion start record is into the depot (the first linCmt() amount of an oral model)
static bool isDepotRec(const rx_solving_options_ind *ind, int t) {
  rx_solving_options_ind *in = const_cast<rx_solving_options_ind *>(ind);
  int wh, cmt, wh100, whI, wh0;
  getWh(getEvid(in, ind->ix[t]), &wh, &cmt, &wh100, &whI, &wh0);
  return cmt == ind->op->linOffset;
}
// the share of an infusion of rate `rate` in the start and stop bars of a row, which hold those of all its rates: with
// one input (depot or central) on, rate / total; 0 when both are on and the bars cannot be split
static int rateShare(const LcRec &r, bool depot, double rate, double *share) {
  if (r.rd != 0.0 && r.rc != 0.0) return 0;
  const double tot = depot ? r.rd : r.rc;
  if (tot == 0.0) return 0;
  *share = rate / tot;
  return 1;
}

// the infusion stop records (a fixed infusion has +rate at its start and -rate at its stop; a stop sorts before a
// start at the same time), as positions in the event order
static std::vector<int> infStops(const rx_solving_options_ind *ind) {
  std::vector<int> st;
  for (int i = 0; i < ind->n_all_times; i++) {
    const int raw = ind->ix[i];
    if (getEvid(const_cast<rx_solving_options_ind *>(ind), raw) >= 10000 && recDose(ind, raw) < 0.0) st.push_back(i);
  }
  return st;
}

// the stop record of the infusion that record t starts: the first later record of its event code (compartment and
// kind) with its rate, skipping those of the same rate that started in between (-1: the infusion never stops)
static int infusionStop(const rx_solving_options_ind *ind, const std::vector<int> &stops, int t) {
  rx_solving_options_ind *in = const_cast<rx_solving_options_ind *>(ind);
  const int ev = getEvid(in, ind->ix[t]);
  const double rate = recDose(ind, ind->ix[t]);
  int ahead = 0;  // earlier infusions of this kind still running at t: they stop first
  for (int i = 0; i < t; i++)
    if (getEvid(in, ind->ix[i]) == ev && recDose(ind, ind->ix[i]) == rate) ahead++;
  for (size_t s = 0; s < stops.size(); s++) {
    if (getEvid(in, ind->ix[stops[s]]) != ev || recDose(ind, ind->ix[stops[s]]) != -rate) continue;
    if (stops[s] < t) ahead--;
    else if (ahead-- <= 0) return stops[s];
  }
  return -1;
}

// the first reset or compartment off (of compartment cmt) after record from and before record to (-1: none): it ends a
// running infusion
static int infusionCut(const rx_solving_options_ind *ind, int from, int to) {
  rx_solving_options_ind *in = const_cast<rx_solving_options_ind *>(ind);
  int wh, cmt, c, wh100, whI, wh0;
  getWh(getEvid(in, ind->ix[from]), &wh, &cmt, &wh100, &whI, &wh0);
  for (int i = from + 1; i < (to < 0 ? ind->n_all_times : to); i++) {
    const int ev = getEvid(in, ind->ix[i]);
    if (ev == 3) return i;
    if (ev < 100) continue;
    getWh(ev, &wh, &c, &wh100, &whI, &wh0);
    if (wh0 == EVID0_OFF && c == cmt) return i;
  }
  return -1;
}

// one infusion record: the start bar of its first row, the stop bar of its last row and the rate bars of its rows.  A
// row's start and stop bars are those of its total rate; this infusion's are its share of it.  An infusion a reset
// ends does not move its stop
static int chainInfusion(const rx_solving_options_ind *ind, rxLcAdjReq *q, const LcRow *rows, int nt,
                         const std::vector<int> &ti, const double *rbar, double *grad, const std::vector<int> &stops,
                         int j, int k, const DoseIn &d) {
  if (rows[k].rec.ss != 0) return refuse(q, 23, "not covered: a modelled steady-state infusion");
  if (rows[k].rec.rd == 0.0 && rows[k].rec.rc == 0.0)
    return refuse(q, 24, "not covered: an infusion record whose rate is not on the tape");
  const int stop = infusionStop(ind, stops, q->doseRec[j]);
  const int cut = infusionCut(ind, q->doseRec[j], stop);
  const int end = cut >= 0 ? cut : stop;
  const double rate = recDose(ind, ind->ix[q->doseRec[j]]);
  // central or depot: the rate of the rows that is this infusion's
  const bool depot = rows[k].rec.rd != 0.0 && (rows[k].rec.rc == 0.0 || (q->oral && isDepotRec(ind, q->doseRec[j])));
  int ke = k;
  while (ke + 1 < nt && (end < 0 ? rows[ke + 1].rec.rd != 0.0 || rows[ke + 1].rec.rc != 0.0 :
                         (cut >= 0 ? ti[ke + 1] < end : ti[ke + 1] <= end))) ke++;
  double rBar = 0.0;
  for (int r = k; r <= ke; r++) rBar += rbar[(size_t)r * 7 + (depot ? 5 : 4)];
  double sShare = 0.0, eShare = 0.0;
  if (!rateShare(rows[k].rec, depot, rate, &sShare) || (cut < 0 && !rateShare(rows[ke].rec, depot, rate, &eShare)))
    return refuse(q, 22, "not covered: overlapping infusions into both the depot and central compartments");
  const double sBar = rbar[(size_t)k * 7 + 2] * sShare, eBar = rbar[(size_t)ke * 7 + 3] * eShare;
  for (int m = 0; m < q->ncs; m++)
    grad[m] += (sBar + eBar) * val(d.dL, m) + eBar * val(d.dD, m) + rBar * val(d.dR, m);
  return 1;
}

// the derivative of the a_l lane weights themselves: grad[m] += sum_o,l aSeed[o,l] sum_s g[o,s] d2slot[s,l,m]
static void secondOrderSlots(const rxLcAdjReq *q, double *grad, int nSlot, int set) {
  if (q->nEta < 1 || q->aSeed == NULL) return;
  const int ncs = q->ncs, nE = q->nEta;
  const double *as = q->aSeed + (size_t)set * q->nObs * nE;
  for (int o = 0; o < q->nObs; o++)
    for (int l = 0; l < nE; l++) {
      const double a = as[(size_t)o * nE + l];
      if (a == 0.0) continue;
      for (int s = 0; s < nSlot; s++) {
        const double w = a * q->g[(size_t)o * nSlot + s];
        const double *d2 = q->d2slot + ((size_t)s * nE + l) * ncs;
        for (int m = 0; m < ncs; m++) grad[m] += w * d2[m];
      }
    }
}

// the share of bolus j in the boluses entering tape row k: the row's lag bar is that of their sum (one landing time),
// and each bolus moves its own amount; 0 when several boluses there cancel (their sum's bar cannot be split)
static int bolusShare(const rx_solving_options_ind *ind, const rxLcAdjReq *q, const std::vector<int> &ti, int j, int k,
                      double *share) {
  double tot = 0.0;
  int n = 0;
  for (int jj = 0; jj < q->nDose; jj++)
    if (!q->doseInf[jj] && rowOf(ti, q->doseRec[jj]) == k) {
      tot += recDose(ind, ind->ix[q->doseRec[jj]]);
      n++;
    }
  if (n <= 1) *share = 1.0;
  else if (tot != 0.0) *share = recDose(ind, ind->ix[q->doseRec[j]]) / tot;
  else return 0;
  return 1;
}

// the sweep reads a bolus's compartment off the amount it adds to row k: with a depot, a row where nothing arrives
// (f = 0) or boluses of different compartments arrive does not say whose dose bar the row holds
static bool bolusCmtKnown(const rx_solving_options_ind *ind, const rxLcAdjReq *q, const LcRow *rows,
                          const std::vector<int> &ti, int j, int k) {
  if (!q->oral) return true;
  rx_solving_options_ind *in = const_cast<rx_solving_options_ind *>(ind);
  bool arrives = false;
  for (int c = 0; c < q->ncmt + q->oral; c++) {
    const double p = k > 0 ? rows[k - 1].after[c] : ind->linCmtIni[c], a = rows[k].before[c];
    if (std::fabs(a - p) > 1e-9 * std::fmax(std::fabs(a), std::fabs(p))) arrives = true;
  }
  const int ev = getEvid(in, ind->ix[q->doseRec[j]]);
  for (int jj = 0; jj < q->nDose; jj++)
    if (!q->doseInf[jj] && rowOf(ti, q->doseRec[jj]) == k && getEvid(in, ind->ix[q->doseRec[jj]]) != ev) return false;
  return arrives;
}

// the chain of a bolus dose (dose j, its row k) into grad[ncs]: the row's dose bar per unit amount, its share of the
// row's lag bar; 0 with why set when not covered
static int chainBolus(const rx_solving_options_ind *ind, rxLcAdjReq *q, const LcRow *rows, const std::vector<int> &ti,
                      const double *rbar, double *grad, int j, int k) {
  const DoseIn d = doseIn(q, j);
  if (rows[k].rec.ss != 0 && d.dL != NULL) return refuse(q, 23, "not covered: a lag time on a steady-state dose");
  if ((d.dA != NULL || d.dL != NULL) && !bolusCmtKnown(ind, q, rows, ti, j, k))
    return refuse(q, 25, "not covered: a bolus whose compartment the tape does not show");
  const double *rb = &rbar[(size_t)k * 7];
  double share = 1.0;
  if (d.dL != NULL && !bolusShare(ind, q, ti, j, k, &share))
    return refuse(q, 25, "not covered: a lag time on boluses that cancel at one time");
  const double lagBar = rb[1] * share;
  for (int m = 0; m < q->ncs; m++) grad[m] += rb[0] * val(d.dA, m) + lagBar * val(d.dL, m);
  return 1;
}

// the slot bars' chain into grad[ncs]
static void firstOrderSlots(const rxLcAdjReq *q, const double *pbar, double *grad, int nSlot) {
  const int ncs = q->ncs;
  for (int s = 0; s < nSlot && q->dslot != NULL; s++)
    for (int m = 0; m < ncs; m++) grad[m] += pbar[s] * q->dslot[(size_t)s * ncs + m];
}

// the chain of every dose record into grad[ncs] (0 with why set when not covered)
static int chainDoses(const rx_solving_options_ind *ind, rxLcAdjReq *q, const LcRow *rows, int nt,
                      const std::vector<int> &ti, const std::vector<int> &stops, const double *rbar, double *grad) {
  for (int j = 0; j < q->nDose; j++) {
    const int k = rowOf(ti, q->doseRec[j]);
    if (k < 0) continue;  // after the last observation: no effect
    if (q->doseInf[j]) {
      if (!chainInfusion(ind, q, rows, nt, ti, rbar, grad, stops, j, k, doseIn(q, j))) return 0;
      continue;
    }
    if (!chainBolus(ind, q, rows, ti, rbar, grad, j, k)) return 0;
  }
  return 1;
}

// the chain of the sweep's bars into grad[ncs]: slots, then the dose records (0 with why set when not covered)
static int chainBars(const rx_solving_options_ind *ind, rxLcAdjReq *q, const LcRow *rows, int nt,
                     const std::vector<int> &ti, const std::vector<int> &stops, const double *pbar, const double *rbar,
                     double *grad, int nSlot, int set) {
  const int ncs = q->ncs;
  for (int m = 0; m < ncs; m++) grad[m] = 0.0;
  firstOrderSlots(q, pbar, grad, nSlot);
  secondOrderSlots(q, grad, nSlot, set);
  return chainDoses(ind, q, rows, nt, ti, stops, rbar, grad);
}

// bolus records in the event order from lo (a row's own record: its dose enters after the row) up to before hi
static int bolusBetween(const rxLcAdjReq *q, int lo, int hi) {
  int n = 0;
  for (int j = 0; j < q->nDose; j++)
    if (!q->doseInf[j] && q->doseRec[j] >= lo && q->doseRec[j] < hi) n++;
  return n;
}

// the central amount observation o sees when it has no tape row of its own (k: the last row up to it, -1 before the
// first): the boluses between row k and the next row land at the time of row k, so the amount is what row k ended
// with (before the first row: the initial amount) when they all follow the observation and what the next row starts
// from when they all precede it; 0 (why set) when the tape cannot tell (boluses on both sides, or before it with no
// row after them)
static int obsCenAmt(const rx_solving_options_ind *ind, rxLcAdjReq *q, const LcRow *rows, int nt, int k, int cen,
                     int obs, double *amt) {
  const int lo = k >= 0 ? rows[k].idx : -1, hi = k + 1 < nt ? rows[k + 1].idx : INT_MAX;
  const int pre = bolusBetween(q, lo, obs), post = bolusBetween(q, obs + 1, hi);
  if (post == 0 && k + 1 < nt) {
    *amt = rows[k + 1].before[cen];
    return 1;
  }
  if (pre == 0) {
    *amt = k >= 0 ? rows[k].after[cen] : ind->linCmtIni[cen];
    return 1;
  }
  if (k + 1 >= nt) return refuse(q, 25, "not covered: an observation behind a bolus at the time of the last tape row");
  return refuse(q, 25, "not covered: an observation between boluses at one time the tape does not separate");
}

// seeds on the central amount (and its lane sensitivities) and the direct 1/v1 term of C = A / v1 (0 with why set when
// an observation's amount is not on the tape)
static int buildSeed(const rx_solving_options_ind *ind, rxLcAdjReq *q, const LcRow *rows, int nt, int nA, int cen,
                     int set, double *seed, double *direct) {
  const double *wPred = q->wPred + (size_t)set * q->nObs;
  const double *wLane = q->wLane + (size_t)set * q->nObs * q->nLane;
  const int nl1 = 1 + q->nLane;
  const double v1 = q->th[1];
  for (int o = 0; o < q->nObs; o++) {
    double *sd = &seed[((size_t)o * nA + cen) * nl1];
    sd[0] += wPred[o] / v1;
    for (int e = 0; e < q->nLane; e++) sd[1 + e] += wLane[(size_t)o * q->nLane + e];
    // an observation at the time of the row before it (an infusion stop, a bolus, another observation) has no row of
    // its own: the sweep seeds it on the last row up to it (before the first row, at the first record time, nothing
    // but this direct term depends on a slot there)
    int k = -1;
    for (int r = 0; r < nt && rows[r].idx <= q->obsRow[o]; r++) k = r;
    double cenAmt = 0.0;
    if (k >= 0 && rows[k].idx == q->obsRow[o]) cenAmt = rows[k].after[cen];
    else if (!obsCenAmt(ind, q, rows, nt, k, cen, q->obsRow[o], &cenAmt)) return 0;
    direct[1] -= wPred[o] * cenAmt / (v1 * v1);
  }
  return 1;
}

// the seeds and direct terms of every seed set (0 with why set as in buildSeed)
static int buildSeeds(const rx_solving_options_ind *ind, rxLcAdjReq *q, const LcRow *rows, int nt, int nS,
                      std::vector<double> &seed, std::vector<double> &direct) {
  const int nA = q->ncmt + q->oral, cen = q->oral ? 1 : 0;
  const size_t sz = seed.size() / nS, nSlot = direct.size() / nS;
  for (int s = 0; s < nS; s++)
    // data(), not &seed[]: without observations the vector is empty
    if (!buildSeed(ind, q, rows, nt, nA, cen, s, seed.data() + sz * s, direct.data() + nSlot * s)) return 0;
  return 1;
}

// every record index of the request is a record of the subject
static int recsOk(const rx_solving_options_ind *ind, rxLcAdjReq *q) {
  for (int o = 0; o < q->nObs; o++)
    if (q->obsRow[o] < 0 || q->obsRow[o] >= ind->n_all_times) return refuse(q, 1, "bad arguments");
  for (int j = 0; j < q->nDose; j++)
    if (q->doseRec[j] < 0 || q->doseRec[j] >= ind->n_all_times) return refuse(q, 1, "bad arguments");
  return 1;
}

// the request's sizes and flags are ones the driver can index with
static bool badShape(const rxLcAdjReq *q) {
  return q->ncmt < 1 || q->ncmt > 3 || (q->oral != 0 && q->oral != 1) || q->nLane < 0 || q->nLane > 7 || q->ncs < 1 ||
         q->nObs < 0 || q->nDose < 0;
}

// what a multiply or replace record with a lag cannot get from the sweep's bars (dA of a multiply: its factor's bar;
// dLag of either: the move of what it removes)
static int eventsCovered(const rx_solving_options_ind *ind, rxLcAdjReq *q) {
  for (int j = 0; j < q->nDose; j++) {
    const int ev = getEvid(const_cast<rx_solving_options_ind *>(ind), ind->ix[q->doseRec[j]]);
    if (ev < 100) continue;
    int wh, cmt, wh100, whI, wh0;
    getWh(ev, &wh, &cmt, &wh100, &whI, &wh0);
    const DoseIn d = doseIn(q, j);
    for (int m = 0; m < q->ncs; m++)
      if ((whI == EVIDF_MULT && (val(d.dA, m) != 0.0 || val(d.dL, m) != 0.0)) ||
          (whI == EVIDF_REPLACE && val(d.dL, m) != 0.0))
        return refuse(q, 26, "not covered: a multiply with f() or a lag, or a replace with a lag");
  }
  return 1;
}

// what the driver does not serve, from the request and the records: a parameterization in which th[1] is not the
// central volume (trans 10: 1 / v = a + b + c; trans 11 with peripherals)
static int covered(const rx_solving_options_ind *ind, rxLcAdjReq *q) {
  if (q->trans == 10 || (q->trans == 11 && q->ncmt > 1))
    return refuse(q, 21, "not covered: a linCmt() parameterization without v as its second slot (trans 10, 11)");
  return eventsCovered(ind, q);
}

static int checkReq(const rx_solving_options_ind *ind, rxLcAdjReq *q) {
  if (q->slotsTv) return refuse(q, 20, "not covered: time-varying linCmt slots (one slot set per subject only)");
  if (badShape(q)) return refuse(q, 1, "bad arguments");
  if (q->nEta > 0 && q->aSeed != NULL && (q->g == NULL || q->d2slot == NULL))
    return refuse(q, 2, "an aSeed needs g and d2slot");
  if (!recsOk(ind, q) || !covered(ind, q)) return 0;
  if (lcSweep == NULL) return refuse(q, 3, "rxode2lincmt has no adjoint sweep entry");
  return 1;
}

// an observation behind a bolus at the bolus's time has no row: the sweep seeds it on the row before the bolus, which
// misses the dose parameters' paths into that observation (a bolus listed after it at that time does not reach it)
static int checkDoseObsRows(rxLcAdjReq *q, const LcRow *rows, int nt) {
  for (int o = 0; o < q->nObs; o++) {
    int k = -1;
    for (int r = 0; r < nt && rows[r].idx <= q->obsRow[o]; r++) k = r;
    if (k >= 0 && rows[k].idx == q->obsRow[o]) continue;
    if (bolusBetween(q, k >= 0 ? rows[k].idx : -1, q->obsRow[o]) > 0)
      return refuse(q, 24, "not covered: an observation at the time of a dose whose parameters vary");
  }
  return 1;
}

// the refusal for a sweep that returned why (0: ok)
static int sweepRefusal(rxLcAdjReq *q, int why) {
  static const char *m[] = {"", "the sweep refused its arguments",
                            "a dose in more than one compartment between two rows", "no tape"};
  return refuse(q, 30 + why, why >= 0 && why <= 3 ? m[why] : "sweep refused");
}

extern "C" int rxode2LinCmtAdjGrad(struct rx_solving_options_ind_s *ind, rxLcAdjReq *q) {
  q->why = 0;
  q->msg = "";
  if (!checkReq(ind, q)) return 0;
  const int nSlot = 2 * q->ncmt + q->oral, nA = q->ncmt + q->oral, cen = q->oral ? 1 : 0, nl1 = 1 + q->nLane;
  int nt = 0;
  const LcRow *rows = (const LcRow *) lcRows(ind, &nt);
  if (nt == 0) return refuse(q, 3, "no tape: the subject was not solved with the tape on");
  if ((q->dA || q->dLag || q->dRate || q->dDur) && !checkDoseObsRows(q, rows, nt)) return 0;
  const int nS = q->nSet > 1 ? q->nSet : 1;   // seed sets: one costate pass each over the one tape
  const size_t sz = (size_t)q->nObs * nA * nl1;
  std::vector<double> seed(sz * nS, 0.0), pbar((size_t)nSlot * nS, 0.0), rbar((size_t)nt * 7 * nS, 0.0);
  std::vector<int> ti(nt, 0);
  std::vector<double> direct((size_t)nSlot * nS, 0.0);
  if (!buildSeeds(ind, q, rows, nt, nS, seed, direct)) return 0;
  LcArgs a = {q->ncmt, q->oral, q->trans, q->th, q->nLane, q->lane, nS, q->nObs, q->obsRow, seed.data(),
              pbar.data(), rbar.data(), ti.data(), 0, 0};
  if (!lcSweep(ind, &a)) return sweepRefusal(q, a.why);
  if (a.nTape != nt) return refuse(q, 34, "tape rows and sweep rows differ");
  for (size_t i = 0; i < pbar.size(); i++) pbar[i] += direct[i];
  const std::vector<int> stops = infStops(ind);
  for (int s = 0; s < nS; s++)
    if (!chainBars(ind, q, rows, nt, ti, stops, &pbar[(size_t)nSlot * s], &rbar[(size_t)nt * 7 * s],
                   q->grad + (size_t)s * q->ncs, nSlot, s))
      return 0;
  return 1;
}

// ---- test hook (R helper .rxLinCmtAdjGrad): arms the callback with a request held in R vectors -------------------
namespace {
struct TestReq {
  std::vector<double> th, wPred, wLane, dslot, aSeed, gFwd, d2slot, dA, dLag, dRate, dDur, grad;
  std::vector<int> obsRow, lane, doseRec, doseInf;
  rxLcAdjReq q;
  int ncs = 0, nSet = 1, why = -1, nCalls = 0;
  std::string msg;
  std::vector<double> dump, dump2;  // per tape row: idx, rd, rc, ss
} tr;

template <class T> std::vector<T> vecOf(SEXP l, const char *nm);
template <> std::vector<double> vecOf<double>(SEXP l, const char *nm) {
  SEXP v = Rf_getAttrib(l, R_NamesSymbol);
  for (int i = 0; i < Rf_length(l); i++)
    if (!strcmp(CHAR(STRING_ELT(v, i)), nm)) {
      SEXP x = Rf_coerceVector(VECTOR_ELT(l, i), REALSXP);
      return std::vector<double>(REAL(x), REAL(x) + Rf_length(x));
    }
  return std::vector<double>();
}
template <> std::vector<int> vecOf<int>(SEXP l, const char *nm) {
  std::vector<double> d = vecOf<double>(l, nm);
  return std::vector<int>(d.begin(), d.end());
}
// an optional array is empty or has n values
bool sized(const std::vector<double> &v, size_t n) { return v.empty() || v.size() == n; }
bool secondOrderFits(const rxLcAdjReq &q, size_t nSlot) {
  const size_t nE = q.nEta > 0 ? q.nEta : 0;
  return sized(tr.aSeed, (size_t)q.nObs * nE * tr.nSet) && sized(tr.gFwd, (size_t)q.nObs * nSlot) &&
         sized(tr.d2slot, nSlot * nE * q.ncs);
}
// the spec's arrays have the sizes of the solved subject's records
bool specFits(const rxLcAdjReq &q) {
  const size_t nDc = (size_t)q.nDose * q.ncs, nSlot = 2 * (size_t)q.ncmt + (q.oral != 0);
  return tr.wPred.size() == (size_t)q.nObs * tr.nSet && tr.wLane.size() == (size_t)q.nObs * q.nLane * tr.nSet &&
         tr.th.size() >= nSlot &&
         sized(tr.dslot, nSlot * q.ncs) && sized(tr.dA, nDc) && sized(tr.dLag, nDc) && sized(tr.dRate, nDc) &&
         sized(tr.dDur, nDc) && secondOrderFits(q, nSlot);
}
int testCb(struct rx_solving_options_ind_s *ind, int, void *) {
  tr.nCalls++;
  // the records of the solved subject: observations, dose records (lagged doses are their own records; the
  // infusion start has dose > 0, its stop dose < 0)
  tr.obsRow.clear(); tr.doseRec.clear(); tr.doseInf.clear();
  for (int i = 0; i < ind->n_all_times; i++) {
    int raw = ind->ix[i], ev = getEvid(ind, raw);
    tr.dump2.push_back(i); tr.dump2.push_back(ev); tr.dump2.push_back(getTime(raw, ind));
    if (ev == 0) tr.obsRow.push_back(i);
    else if (ev >= 10000 && (ev / 10000) % 10 != EVIDF_REPLACE && (ev / 10000) % 10 != EVIDF_MULT) {
      if (recDose(ind, raw) > 0.0) { tr.doseRec.push_back(i); tr.doseInf.push_back(1); }
    } else if (ev >= 100) { tr.doseRec.push_back(i); tr.doseInf.push_back(0); }
  }
  rxLcAdjReq &q = tr.q;
  q.nObs = (int)tr.obsRow.size(); q.obsRow = tr.obsRow.data();
  q.nDose = (int)tr.doseRec.size(); q.doseRec = tr.doseRec.data(); q.doseInf = tr.doseInf.data();
  if (!specFits(q)) {
    tr.why = 1; tr.msg = "test hook: an array of the spec does not fit the solved records";
    return 0;
  }
  rxode2LinCmtAdjGrad(ind, &q);
  int nt = 0;
  const LcRow *rows = (const LcRow *) lcRows(ind, &nt);
  for (int k = 0; k < nt; k++) {
    tr.dump.push_back(rows[k].idx); tr.dump.push_back(rows[k].rec.rd);
    tr.dump.push_back(rows[k].rec.rc); tr.dump.push_back(rows[k].rec.ss);
  }
  tr.why = q.why;
  tr.msg = q.msg;
  return q.why == 0;
}
}  // namespace

static void checkGeo(const std::vector<double> &g) {
  // th is sized against the model in specFits(): a caller may arm a one-slot spec only to read the capabilities
  if (g.size() < 5 || g[3] < 1) (Rf_error)("test hook: spec needs geo (5 values, ncs >= 1)");
}

extern "C" SEXP _rxTestLinCmtAdjArm(SEXP spec) {
  tr = TestReq();
  tr.th = vecOf<double>(spec, "th");
  tr.wPred = vecOf<double>(spec, "wPred");
  tr.wLane = vecOf<double>(spec, "wLane");
  tr.dslot = vecOf<double>(spec, "dslot");
  tr.aSeed = vecOf<double>(spec, "aSeed");
  tr.gFwd = vecOf<double>(spec, "g");
  tr.d2slot = vecOf<double>(spec, "d2slot");
  tr.dA = vecOf<double>(spec, "dA");
  tr.dLag = vecOf<double>(spec, "dLag");
  tr.dRate = vecOf<double>(spec, "dRate");
  tr.dDur = vecOf<double>(spec, "dDur");
  tr.lane = vecOf<int>(spec, "lane");
  std::vector<double> g = vecOf<double>(spec, "geo");  // ncmt oral trans ncs slotsTv
  checkGeo(g);
  tr.ncs = (int)g[3];
  tr.nSet = g.size() > 5 && g[5] > 1 ? (int)g[5] : 1;
  rxMemAssign(fixed, tr.grad, (size_t)tr.ncs * tr.nSet, 0.0);  // test-only request buffer
  rxLcAdjReq &q = tr.q;
  q = rxLcAdjReq();
  q.ncmt = (int)g[0]; q.oral = (int)g[1]; q.trans = (int)g[2]; q.ncs = tr.ncs; q.slotsTv = (int)g[4]; q.nSet = tr.nSet;
  q.th = tr.th.data();
  q.wPred = tr.wPred.data();
  q.nLane = (int)tr.lane.size(); q.lane = tr.lane.data(); q.wLane = tr.wLane.data();
  q.dslot = tr.dslot.empty() ? NULL : tr.dslot.data();
  q.nEta = g.size() > 6 ? (int)g[6] : 0;
  q.aSeed = tr.aSeed.empty() ? NULL : tr.aSeed.data();
  q.g = tr.gFwd.empty() ? NULL : tr.gFwd.data();
  q.d2slot = tr.d2slot.empty() ? NULL : tr.d2slot.data();
  q.dA = tr.dA.empty() ? NULL : tr.dA.data();
  q.dLag = tr.dLag.empty() ? NULL : tr.dLag.data();
  q.dRate = tr.dRate.empty() ? NULL : tr.dRate.data();
  q.dDur = tr.dDur.empty() ? NULL : tr.dDur.data();
  q.grad = tr.grad.data();
  rxode2LinCmtAdjSet(&testCb, NULL);
  return R_NilValue;
}

extern "C" SEXP _rxTestLinCmtAdjResult(void) {
  rxode2LinCmtAdjSet(NULL, NULL);
  rxProtect rx_protect;
  SEXP ret = rx_protect.protect(Rf_allocVector(VECSXP, 7));
  SEXP g = rx_protect.protect(Rf_allocVector(REALSXP, (R_xlen_t)tr.ncs * tr.nSet));
  for (int i = 0; i < tr.ncs * tr.nSet; i++) REAL(g)[i] = tr.grad[i];
  SET_VECTOR_ELT(ret, 0, g);
  SET_VECTOR_ELT(ret, 1, Rf_ScalarInteger(tr.why));
  SET_VECTOR_ELT(ret, 2, Rf_mkString(tr.msg.c_str()));
  SET_VECTOR_ELT(ret, 3, Rf_ScalarInteger(tr.nCalls));
  SEXP dm = rx_protect.protect(Rf_allocVector(REALSXP, tr.dump.size()));
  for (size_t i = 0; i < tr.dump.size(); i++) REAL(dm)[i] = tr.dump[i];
  SET_VECTOR_ELT(ret, 4, dm);
  SEXP dm2 = rx_protect.protect(Rf_allocVector(REALSXP, tr.dump2.size()));
  for (size_t i = 0; i < tr.dump2.size(); i++) REAL(dm2)[i] = tr.dump2[i];
  SET_VECTOR_ELT(ret, 5, dm2);
  // what this driver's request struct serves, so a caller can tell an older driver (whose struct lacks the fields)
  SEXP caps = rx_protect.protect(Rf_allocVector(STRSXP, 5));
  SET_STRING_ELT(caps, 0, Rf_mkChar("nSet"));
  SET_STRING_ELT(caps, 1, Rf_mkChar("d2slot"));
  // what this driver gets right, for callers that must not use an older one: rxode2lincmt's entry points are bound on
  // the calling thread, and an observation at the first record time keeps its direct volume term
  SET_STRING_ELT(caps, 2, Rf_mkChar("mainBind"));
  SET_STRING_ELT(caps, 3, Rf_mkChar("firstObs"));
  // resets, replaces, multiplies and overlapping infusions are followed (with a kernel that reports "adjEvents")
  SET_STRING_ELT(caps, 4, Rf_mkChar("events"));
  SET_VECTOR_ELT(ret, 6, caps);
  SEXP nm = rx_protect.protect(Rf_allocVector(STRSXP, 7));
  const char *n[] = {"grad", "why", "msg", "nCalls", "tape", "recs", "caps"};
  for (int i = 0; i < 7; i++) SET_STRING_ELT(nm, i, Rf_mkChar(n[i]));
  Rf_setAttrib(ret, R_NamesSymbol, nm);
  return ret;
}
