#include <RcppArmadillo.h>
using namespace arma;

RcppExport
SEXP kmeans(SEXP coords, SEXP centroids);

RcppExport SEXP farthest_points(SEXP sexp_coordinates, SEXP sexp_k);
