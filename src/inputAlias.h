// -*- mode: C++; c-indent-level: 2; c-basic-offset: 2; indent-tabs-mode: nil; -*-
// `rx_in_<name>` is the value that is supplied for <name> (a covariate or a
// parameter), in a model that also assigns <name>: with `wt=rx_in_wt;` ahead of
// `if (wt>70) wt=70;` the variable wt starts from the input at every record.
// The parameter is called <name> in modelVars$params, so the data, the
// parameters and every caller see the name the user wrote (#3212).
#ifndef __INPUTALIAS_H__
#define __INPUTALIAS_H__

#define RX_IN "rx_in_"
#define RX_IN_N 6

// The name symbol `v` has as a parameter
static inline const char *inAliasParam(const char *v) {
  return strncmp(v, RX_IN, RX_IN_N) || !v[RX_IN_N] ? v : v + RX_IN_N;
}

// The symbol that param(v) or linear(v) declares: rx_in_<v> when the model has it
static inline char *inAliasDecl(char *v) {
  if (!tb.inDecl) return v;
  int n = (int)strlen(v);
  for (const char *p = strstr(gBuf, RX_IN); p != NULL; p = strstr(p + RX_IN_N, RX_IN)) {
    const char *nm = p + RX_IN_N;
    if (strncmp(nm, v, n) || isalnum((unsigned char)nm[n]) || nm[n] == '_' || nm[n] == '.') continue;
    char *ret = R_alloc(n + RX_IN_N + 1, sizeof(char));
    snprintf(ret, n + RX_IN_N + 1, "%s%s", RX_IN, v);
    return ret;
  }
  return v;
}

#endif // __INPUTALIAS_H__
