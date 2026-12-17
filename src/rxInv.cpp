#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#define USE_FC_LEN_T
// [[Rcpp::interfaces(r,cpp)]]
// [[Rcpp::depends(RcppArmadillo)]]
//#undef NDEBUG
#define STRICT_R_HEADER
#include <stdarg.h>
#include <RcppArmadillo.h>
#include <R.h>
#define _(String) (String)
using namespace Rcpp;
using namespace R;
using namespace arma;

//' Invert matrix using RcppArmadillo.
//'
//' @param matrix matrix to be inverted.
//'
//' @return inverse or pseudo inverse of matrix.
//'
//' @export
//' @family Utilities
//' @examples
//' rxInv(matrix(c(2, 1, 1, 2), 2))
// [[Rcpp::export]]
NumericVector rxInv(SEXP matrix){
  mat smatrix= as<mat>(matrix);
  mat imat;
  bool success;
  success = inv(imat, smatrix);
  if (!success){
    imat = pinv(smatrix);
    Rprintf("%s", _("matrix seems singular; Using pseudo-inverse\n"));
  }
  NumericVector ret;
  ret = wrap(imat);
  return(ret);
}
