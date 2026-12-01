
#include "split.h"

// Weighted 2-means of the points (columns of coordinates_t), visited in the given order
// (decreasing mass); classification returned in that order.
SEXP split(SEXP sexp_vars)
{
    Rcpp::List vars = sexp_vars;
    Rcpp::NumericMatrix coordinates_t = vars["coordinates_t"];
    const mat X(coordinates_t.begin(), coordinates_t.nrow(), coordinates_t.ncol(), false, true);
    Rcpp::IntegerVector o = vars["order"]; // 0-based
    Rcpp::NumericVector mass = vars["mass"]; // in the order o

    unsigned int n = X.n_cols;
    mat centroids(X.n_rows,2);

    mat classif = zeros<mat>(n,1);

    centroids.col(0) = X.col(o[0]);
    
    {
        unsigned int k=1;
        while(all(X.col(o[0])-X.col(o[k])==0))
        {
            k++;
            if(k>=n)
                return Rcpp::wrap(classif);
        }
        centroids.col(1) = X.col(o[k]);
    }

    mat old_classif;
    unsigned int niter = 0;

    do
    {
        niter++;
        old_classif = classif;

        for(unsigned int p=0;p<n;p++)
        {
            double d0 = norm(vec(X.col(o[p])-centroids.col(0)),2);
            double d1 = norm(vec(X.col(o[p])-centroids.col(1)),2);

            classif(p) = (d0<d1)?0:1;
        }

        centroids.fill(0);

        colvec S(2);
        S.fill(0);
        for(unsigned int p=0;p<n;p++)
        {
            centroids.col(classif(p)) += mass[p]*X.col(o[p]);
            S(classif(p))+=mass[p];

        }

        centroids.col(0) /= 1.0*S(0);
        centroids.col(1) /= 1.0*S(1);

    } while(accu(classif-old_classif!=0)!=0 && niter < n); // as kmeans: no endless cycle

    return Rcpp::wrap(classif);
}
