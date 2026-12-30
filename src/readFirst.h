// -*- mode: C++; c-indent-level: 2; c-basic-offset: 2; indent-tabs-mode: nil; -*-
// The value a variable has at the start of a record (#3212, #3210).
//
// `if (WT > 70) WT <- 70`, `if (cp > peak) peak <- cp`: the model assigns such a
// variable, but may read it before that.  The text does not say whether it is an
// input or keeps the value of the previous record, so the solve decides: it
// starts from the input when the data or `iCov` supply it, else it keeps its
// value.  modelVars$readFirst lists these variables: the interpolation of
// a supplied value (as modelVars$interp, 1 for the default), or 0 when it is not
// used like this (a string, or a constant that lag() reads).
// - A name that is no parameter has a slot behind the declared parameters.
// - rx->inputMask has a bit for each name the solve supplies.
// - `param(WT)` in the model decides it in the text: WT is an input.
// - A constant is the default of a parameter (ka <- 1), so in
//   `if (WT > 70) WT <- 70` it is assigned only when WT is supplied.
// - rx_in_<x> is the start value of <x>, however it got it.  Generated models
//   write their expressions in it, so the order of their lines does not matter.
#ifndef __READFIRST_H__
#define __READFIRST_H__

#include "../inst/include/rxMemAlloc.h"
#include "parseSubjConst.h"
#include "subjConst.h"

#define rfRead 1  // read where not every path has assigned it (or never assigned on some path)
#define rfConst 2 // a constant is assigned to it inside if/else/while, where that is no default
#define rfSet 8   // an expression is assigned to it
#define rfDefault 16 // a constant is assigned to it

typedef struct {
  int *span;  // per line: the block it opens, -1 for none
  char *flag; // per symbol: rfRead, rfConst, ...
} rfWorkT;

static inline void rfLine(rfWorkT *w, int i, char *def, int inBlock) {
  for (int r = tb.lnR0[i]; r < tb.lnR0[i] + tb.lnRn[i]; ++r) {
    int k = tb.lnRef[r];
    if (!def[k]) w->flag[k] |= rfRead;
  }
  int ini = sbPm.lType[i] == TINI && sbPm.lProp[i] >= 0;
  int lhs = ini || sbPm.lType[i] == TMTIME ? sbPm.lProp[i] : scLineLhs(i);
  if (lhs < 0) return;
  def[lhs] = 1;
  if (!ini) {
    w->flag[lhs] |= rfSet;
    return;
  }
  w->flag[lhs] |= rfDefault;
  if (inBlock) w->flag[lhs] |= rfConst;
}

// Lines [a, b]; def: the symbols every path so far has assigned
static void rfLines(rfWorkT *w, int a, int b, char *def, int inBlock) {
  for (int i = a; i <= b; ++i) {
    rfLine(w, i, def, inBlock);
    int s = w->span[i];
    if (s < 0) continue;
    int els = tb.spElse[s], end = tb.spE[s];
    char *d1 = rxMemTag(fixed, R_Calloc(2 * NV + 1, char)), *d2 = d1 + NV;
    memcpy(d1, def, NV);
    memcpy(d2, def, NV);
    rfLines(w, i + 1, (els < 0 ? end : els) - 1, d1, 1);
    if (els >= 0) rfLines(w, els + 1, end - 1, d2, 1);
    for (int k = 0; k < NV; ++k) def[k] = d1[k] && d2[k];
    R_Free(d1);
    i = end;
  }
}

// Is symbol k assigned by the model and read before that?  Not an input assigned
// once (wt <- wt/70), which starts as the input, nor a parameter with a default
// value (ka <- 1).
static inline int rfIsMixed(int k, int flag) {
  int lh = tb.lh[k];
  if (tb.svOf[k] >= 0) return 0;
  int isDefault = tb.ini[k] == 1 && tb.ini0[k] == 0;
  if (lh == notLHS) return isDefault && (flag & rfConst);
  if (lh == isLHSparam) return isDefault;
  return ((flag & rfRead) || tb.lag[k]) && (scIsLhsKind(lh) || lh == isLhsStateExtra || lh == 29);
}

// Does a supplied value count, for a symbol of rfIsMixed()?  Not when every path
// assigns it before it is read (ka <- 1; ka <- ka*WT).
static inline int rfUsable(int k, int flag) {
  int lh = tb.lh[k];
  if (lh == isLHSstr || lh == isSuppressedLHSstr) return 0;
  if (lh == notLHS) return tb.lag[k] == 0;
  return (flag & rfRead) != 0;
}

// `param(WT)` says that WT is an input: it starts from the supplied value at every
// record and a solve has to supply it
static inline void svDeclared(int k, int flag) {
  int lh = tb.lh[k];
  if (!tb.decl[k] || !(flag & rfRead) || !(lh == notLHS || lh == isLHS || lh == isLHSparam) ||
      !rfIsMixed(k, flag) || !rfUsable(k, flag)) return;
  if (tb.ini[k] == 1) { // the constant is no default
    tb.ini[k] = 2;
    tb.iniv[k] = NA_REAL;
    tb.ini_i--;
  }
  tb.lh[k] = isLHSparam;
  if (tb.lho[k] == 0) tb.lho[k] = tb.lhi++;
}

#define svPrefix "rx_in_"

// rx_in_<x> of a variable x that the model assigns or declares: x, else -1
static inline int svFindOf(int k, const char *flag) {
  const char *s = tb.ss.line[k];
  int n = (int)strlen(svPrefix);
  // (isSuppressedLHS: resolved before)
  int read = tb.lh[k] == notLHS || tb.lh[k] == isSuppressedLHS;
  if (!read || (flag[k] & (rfSet | rfDefault)) || strncmp(s, svPrefix, n)) return -1;
  for (int x = 0; x < NV; ++x) {
    if (!strcmp(tb.ss.line[x], s + n)) {
      // (an estimation model names WT in param() and leaves its lines out)
      return tb.lh[x] != isState && ((flag[x] & (rfSet | rfDefault)) || tb.decl[x]) ? x : -1;
    }
  }
  return -1;
}

// Read / assignment flags of every symbol
static inline void rfFlags(char *flag) {
  int nl = sbPm.n;
  scLineEnsure(nl);
  rfWorkT w;
  w.flag = flag;
  w.span = rxMemTag(fixed, R_Calloc(nl + 1, int));
  for (int i = 0; i <= nl; ++i) w.span[i] = -1;
  for (int s = 0; s < tb.spN; ++s) {
    if (tb.spC[s] < nl && tb.spE[s] > tb.spC[s]) w.span[tb.spC[s]] = s;
  }
  char *def = rxMemTag(fixed, R_Calloc(NV + 1, char));
  rfLines(&w, 0, nl - 1, def, 0);
  // the output reads every variable at the end
  for (int k = 0; k < NV; ++k) {
    if (!def[k]) flag[k] |= rfRead;
  }
  R_Free(def);
  R_Free(w.span);
}

// Fill tb.svK, tb.svSlot and tb.svOf; modelVars$readFirst
static inline SEXP svResolve(void) {
  rxProtectGuard;
  tb.svK = rxMemTag(fixed, R_Realloc(tb.svK, NV + 1, int));
  tb.svSlot = rxMemTag(fixed, R_Realloc(tb.svSlot, NV + 1, int));
  tb.svOf = rxMemTag(fixed, R_Realloc(tb.svOf, NV + 1, int));
  char *flag = rxMemTag(fixed, R_Calloc(NV + 1, char));
  rfFlags(flag);
  for (int k = 0; k < NV; ++k) {
    tb.svK[k] = -1;
    tb.svOf[k] = svFindOf(k, flag);
  }
  for (int k = 0; k < NV; ++k) {
    if (tb.svOf[k] < 0) continue;
    flag[tb.svOf[k]] |= rfRead | rfConst; // read by the lines that read rx_in_<x>
    tb.lh[k] = isSuppressedLHS; // declared in the C code, no parameter and no output
  }
  for (int k = 0; k < NV; ++k) svDeclared(k, flag[k]);
  int n = 0, npar = 0, nk = 0;
  for (int k = 0; k < NV; ++k) {
    n += rfIsMixed(k, flag[k]);
    if (tb.lh[k] == notLHS || tb.lh[k] == isLHSparam) tb.svSlot[k] = npar++;
    else tb.svSlot[k] = -1;
  }
  SEXP ret = rxP(Rf_allocVector(INTSXP, n));
  SEXP names = rxP(Rf_allocVector(STRSXP, n));
  tb.svPar = 0;
  n = 0;
  for (int k = 0; k < NV; ++k) {
    if (!rfIsMixed(k, flag[k])) continue;
    int use = nk < 64 && rfUsable(k, flag[k]);
    SET_STRING_ELT(names, n, Rf_mkChar(tb.ss.line[k]));
    INTEGER(ret)[n++] = use ? tb.interp[k] + 1 : 0;
    if (!use) continue;
    tb.svK[k] = nk++;
    if (tb.svSlot[k] < 0) tb.svSlot[k] = npar + tb.svPar++;
  }
  Rf_setAttrib(ret, R_NamesSymbol, names);
  R_Free(flag);
  rxUPAll();
  return ret;
}

#endif // __READFIRST_H__
