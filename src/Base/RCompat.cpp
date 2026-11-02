#include <Rinternals.h>

// Compatibility shim for R 4.5+ where VECTOR_PTR was removed from libR.so
// but precompiled Rcpp.so expects it as a C symbol.
extern "C" {
SEXP* VECTOR_PTR(SEXP x) {
  return (SEXP*)DATAPTR(x);
}
}

