
#include "split.h"

// Weighted 2-means of the points, visited in the given order (decreasing mass); point i is
// the concatenation of the columns i of the blocks. Classification returned in that order.
SEXP split(SEXP sexp_vars)
{
    Rcpp::List vars = sexp_vars;
    Rcpp::List blocks_R = vars["blocks"];
    std::vector<mat> blocks;
    unsigned int dim = 0;
    for(int b=0; b<blocks_R.size(); b++)
    {
        Rcpp::NumericMatrix B = blocks_R[b];
        blocks.push_back(mat(B.begin(), B.nrow(), B.ncol(), false, true)); // no copy
        dim += B.nrow();
    }
    Rcpp::IntegerVector o = vars["order"]; // 0-based
    Rcpp::NumericVector mass = vars["mass"]; // in the order o

    unsigned int n = blocks[0].n_cols;
    vec x(dim);
    auto point = [&](unsigned int i) -> const vec &
    {
        unsigned int r = 0;
        for(const mat & B : blocks)
        {
            x.subvec(r, r + B.n_rows - 1) = B.col(i);
            r += B.n_rows;
        }
        return x;
    };

    mat centroids(dim,2);

    mat classif = zeros<mat>(n,1);

    centroids.col(0) = point(o[0]);
    
    {
        unsigned int k=1;
        while(all(centroids.col(0)-point(o[k])==0))
        {
            k++;
            if(k>=n)
                return Rcpp::wrap(classif);
        }
        centroids.col(1) = point(o[k]);
    }

    mat old_classif;
    unsigned int niter = 0;

    do
    {
        niter++;
        old_classif = classif;

        for(unsigned int p=0;p<n;p++)
        {
            const vec & xp = point(o[p]);
            double d0 = norm(vec(xp-centroids.col(0)),2);
            double d1 = norm(vec(xp-centroids.col(1)),2);

            classif(p) = (d0<d1)?0:1;
        }

        centroids.fill(0);

        colvec S(2);
        S.fill(0);
        for(unsigned int p=0;p<n;p++)
        {
            centroids.col(classif(p)) += mass[p]*point(o[p]);
            S(classif(p))+=mass[p];

        }

        centroids.col(0) /= 1.0*S(0);
        centroids.col(1) /= 1.0*S(1);

    } while(accu(classif-old_classif!=0)!=0 && niter < n); // as kmeans: no endless cycle

    return Rcpp::wrap(classif);
}
