#include "kmeans.h"

SEXP kmeans(SEXP sexp_coordinates, SEXP sexp_centroids)
{
    mat coordinates = Rcpp::as<mat>(sexp_coordinates);
    mat centroids = Rcpp::as<mat>(sexp_centroids);

    mat classif = zeros<mat>(coordinates.n_rows,1);

    mat old_classif;

    unsigned int niter = 0;
    do
    {
        old_classif = classif;

        for(unsigned int i=0;i<classif.n_rows;i++)
        {

            double dmin = norm(rowvec(coordinates.row(i)-centroids.row(0)),2);
            unsigned int imin=0;
            for(unsigned int c=1;c<centroids.n_rows;c++)
            {
                double d = norm(rowvec(coordinates.row(i)-centroids.row(c)),2);
                if(d<dmin)
                {
                    dmin=d;
                    imin=c;
                }
            }


            classif(i) = imin;
        }

        centroids.fill(0);

        colvec S(classif.n_rows);
        S.fill(0);
        for(unsigned int i=0;i<classif.n_rows;i++)
        {
            centroids.row(classif(i)) += coordinates.row(i);
            S(classif(i))+=1;

        }

        for(unsigned int c=0;c<centroids.n_rows;c++)
        {
            centroids.row(c) /= 1.0*S(c);
        }

        niter++;

    } while(accu(classif-old_classif!=0)!=0 && niter<coordinates.n_rows);

    return Rcpp::wrap(classif);
}

// Euclidean distance between rows i and j, summed in the order of dist()
static inline double row_distance(const mat & X, unsigned int i, unsigned int j)
{
    double dev = 0;
    for(unsigned int c = 0; c < X.n_cols; c++)
    {
        double d = X(i,c) - X(j,c);
        dev += d*d;
    }
    return std::sqrt(dev);
}

// k seeds: the two farthest rows, then the row farthest from the seeds already chosen.
// Same choices (and ties) as which(D == max(D), arr.ind = TRUE)[1, ] and which.max() on the
// distance matrix D, without storing it. 1-based indices.
SEXP farthest_points(SEXP sexp_coordinates, SEXP sexp_k)
{
    mat X = Rcpp::as<mat>(sexp_coordinates);
    unsigned int k = Rcpp::as<unsigned int>(sexp_k);
    unsigned int n = X.n_rows;

    // first maximum in column-major order of D: smallest column, then smallest row
    double dmax = -1;
    unsigned int best_row = 0, best_col = 0;
    for(unsigned int j = 0; j < n; j++)
        for(unsigned int i = 0; i < n; i++)
        {
            double d = (i == j) ? 0 : row_distance(X, i, j);
            if(d > dmax)
            {
                dmax = d;
                best_row = i;
                best_col = j;
            }
        }

    std::vector<unsigned int> chosen;
    chosen.push_back(best_row);
    chosen.push_back(best_col);

    // distance of each row to its closest seed
    vec closest(n);
    for(unsigned int i = 0; i < n; i++)
        closest(i) = std::min(row_distance(X, i, best_row), row_distance(X, i, best_col));

    while(chosen.size() < k)
    {
        unsigned int next = closest.index_max(); // first maximum
        chosen.push_back(next);
        for(unsigned int i = 0; i < n; i++)
            closest(i) = std::min(closest(i), row_distance(X, i, next));
    }

    Rcpp::IntegerVector out(chosen.size());
    for(unsigned int p = 0; p < chosen.size(); p++)
        out[p] = chosen[p] + 1;
    return out;
}

