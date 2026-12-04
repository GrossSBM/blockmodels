# blockmodels (development version)

## New features

* New model `BM_bernoulli_multiplex_independent` for multiplex binary networks whose layers are independent given the blocks: one connectivity matrix per layer (`model_parameters[[Q]]$pi` is a list with one matrix per layer), with no interaction between the layers, as opposed to `BM_bernoulli_multiplex` which models the joint distribution of the layers. Available for SBM, SBM_sym and LBM memberships.
* `BM_bernoulli_multiplex_independent` handles missing values (`NA`) in the adjacency matrices, as the scalar models do: each layer has its own mask of observed entries, so a dyad missing on some layers only still contributes through its observed layers (missing at random assumption). The penalty of the connectivity parameters in the ICL is the sum over the layers of (number of parameters of the layer) × log(number of observed dyads in the layer); without missing values it is the same as before. The independent gaussian multivariate models still reject `NA` with an explicit error.
* `BM_bernoulli_multiplex` and `BM_gaussian_multivariate` (dependent layers) handle missing values (`NA`) in the adjacency matrices, under the missing at random assumption (see `notes/NA_dependent_multiplex.tex`): a dyad contributes through the marginal law of the layers observed on it, and a dyad observed on no layer is ignored. For `BM_bernoulli_multiplex`, the probability of a partial pattern is the sum of the probabilities of the combinations of values compatible with it; for `BM_gaussian_multivariate`, the marginal of the observed layers is gaussian, with the corresponding sub-matrix of `Sigma`. The M step has then no closed form: it is computed by inner EM iterations (a concave problem for `BM_bernoulli_multiplex`; conditional mean and covariance of the missing layers for `BM_gaussian_multivariate`), warm started from the previous M step, on sufficient statistics computed once per M step. The number of observations in the ICL penalty is the number of dyads observed on at least one layer. A warning is issued when two layers are never observed on the same dyads (their dependence is then not identified), and an error when a layer is never observed. Without missing values, the results are unchanged.
* New method `$add_inits(partitions)` of the models: runs the estimation from given partitions of the nodes (a vector of labels, or `list(rows, columns)` for LBM, or a list of them), keeps each fit if it improves the ICL, then explores again (splits and merges) from the new fits. It lets packages built on blockmodels (sbm, missSBM) start the estimation from their own clusterings without using the internal methods.

## Performance

* The estimation is 6 to 40 times faster on our benchmarks, and uses less memory; the selected models are the same:
  - the EM stops on a relative tolerance (1e-8 times the criterion, at most 1000 iterations) and is accelerated by SQUAREM, so the ICLs may differ slightly from the previous versions;
  - the network is stored once and shared by the workers, without the copies and matrices of ones it used to keep (as a sparse matrix for sparse scalar networks); for instance, the memory of `BM_bernoulli_multiplex` is halved;
  - the models with covariates on the edges are faster: the M step of `BM_gaussian_covariates` no longer depends on the number of nodes, and those of the other models are several times faster;
  - the spectral initialization of large networks computes only the leading eigenvectors (new dependency: RSpectra);
  - less overhead on the R side, which dominated for small networks (2 to 3 times faster for a few dozens of nodes).
* `ncores` defaults to `min(detectCores(), 8)`. When RhpcBLASctl is installed, the BLAS runs on one thread during the estimation.

## Bug fixes that change the results
* `BM_bernoulli_covariates`, `BM_bernoulli_covariates_fast` and `BM_poisson_covariates` now ignore the missing dyads (`NA`), as announced in 1.2.1.
* `BM_poisson`, `BM_gaussian` and `BM_gaussian_covariates`, directed SBM with missing values that are not symmetric: fixed E step.
* `BM_bernoulli_covariates` with LBM: the dyads (i, i) were left out.
* `BM_gaussian_multivariate` with LBM: the likelihood (hence the ICL) left out part of the dyads (i, i); the estimates are unchanged.
* `BM_poisson` with SBM and SBM_sym: the likelihood no longer includes the term log(X_ii!) of the diagonal, which the model ignores (the ICLs change by a constant when the diagonal is not null).
* Covariate models: fixed gradients of the M step (`BM_bernoulli_covariates_fast` and `BM_gaussian_covariates` with SBM_sym, `BM_poisson_covariates` with SBM and SBM_sym).
* `BM_gaussian_multivariate`: the number of parameters used in the ICL penalty counted `L^2` parameters for the `L x L` covariance matrix `Sigma` of the layers. Since `Sigma` is symmetric, it has `L(L+1)/2` free parameters, which is now what is counted. This changes the ICL values (when `L >= 2`) and may change the selected number of blocks.
* Multivariate models (`BM_bernoulli_multiplex`, `BM_bernoulli_multiplex_independent`, `BM_gaussian_multivariate`, `BM_gaussian_multivariate_independent`, `BM_gaussian_multivariate_independent_homoscedastic`): the ICL penalty on the connectivity parameters used `log(L * n(n-1))` (`log(L * n1 * n2)` for LBM, `log(L * n(n-1)/2)` for SBM_sym), where `L` is the number of layers. The number of observations is the number of dyads, each one carrying a vector of `L` values, so the penalty now uses `log(n(n-1))` (resp. `log(n1 * n2)`, `log(n(n-1)/2)`). This changes the ICL values and may change the selected number of blocks.

## Bug fixes
* Covariate models: the estimation could fail in `solve()` when the line search of the M step reached a non-finite criterion.
* `BM_bernoulli_multiplex`: the estimation failed ("attempt to select less than one element in get1index") when a combination of values over the layers (for instance `01` for two layers) was never observed in the network: its estimated probability was 0 and `0 * log(0)` gave `NaN` likelihoods and ICLs. The combinations which are never observed now have a probability of 0 and are skipped in the E and M steps. This happens for instance when a layer is included in another one, or when two layers are identical.

# blockmodels 1.2.1

## New features

* Added covariates on the nodes, driving the block memberships through a multinomial logistic regression (argument `nodes_covariates` of all the models: a list with one matrix named `node` for SBM and SBM_sym, or with matrices named `row` and/or `col` for LBM). The estimated coefficients are stored in the field `B` (and `G` for the columns of an LBM) of the memberships, and the ICL penalty accounts for them.
* Beginning adding handling of `NA` values in the data. Only scalar (with or without covariates) bernoulli, poisson and gaussian emission distribution models are supported for now. The `NA` values are ignored in the likelihood calculations, and the corresponding entries in the data are not used to update the parameters of the model. Multivariate models, and missing values in the edge covariates, stop with an explicit error.

## Bug fixes that change the results

* Undirected models (`SBM_sym` memberships, i.e. all `sbm::estimateSimpleSBM()` calls on a symmetric network, the default for symmetric networks): the E step actually executed was the one of `SBM`, which counts each dyad twice instead of once. As a consequence, the posterior probabilities (`Z`) were overconfident (too sharp) and the VEM did not exactly optimize the criterion it reports, although the final clustering was mostly unaffected on well-separated data. This also exposed (and fixes) two other, previously untested, latent bugs that were introduced by the same root cause (an `e_fixed_step()` overload resolved on the static, base `SBM` type instead of on the actual `SBM_sym` membership type, so the SBM_sym-specific E step code was never executed in practice):
  - `BM_gaussian_covariates` with `SBM_sym`: the E step used the wrong matrices (the variance term used the adjacency/covariates residual matrix instead of the "all ones" matrix, and vice-versa for the cross term).
  - `BM_bernoulli_covariates_fast` with `SBM_sym`: the E step was missing a `Z` factor, causing a matrix dimension mismatch (this model would error out with `SBM_sym` memberships). The `SBM` (directed) E step of the same model was also silently dropping half of its terms because of a stray semicolon, independently of the `SBM_sym` issue; both are fixed.

  Because of this fix, **all fits of a symmetric network (`SBM_sym`, including `sbm::estimateSimpleSBM()`) will return different, more accurate posterior probabilities and, for `BM_gaussian_covariates` and `BM_bernoulli_covariates_fast`, different parameter estimates as well.** Model selection and downstream uses of the posteriors may be affected, especially when the signal is weak (#8).
* Fixed `prediction()` of `BM_bernoulli_covariates` and `BM_bernoulli_covariates_fast`: the expected network is now the expectation under the posterior probabilities, sum over (q,l) of Z[i,q] Z[j,l] sigmo(m[q,l] + covariates effect), instead of sigmo(Z m Z' + covariates effect), which was exact only for indicator memberships (#2). As the residuals guide the initializations by splitting groups, the estimates of these models may slightly differ from the previous versions.
* `BM_gaussian` with SBM and SBM_sym memberships: the variance is now the mean squared error over the n(n-1) entries out of the diagonal (it was divided by n^2), consistently with the likelihood. Its estimate is multiplied by n/(n-1) compared to the previous versions.
* Gaussian models with `NA`: the variance and the likelihood use the number of observed entries, and the covariates of `BM_gaussian_covariates` on the missing entries are ignored. The residuals used for the initializations are null on the missing entries.

## Other changes

* Faster E and M steps in presence of `NA` (the mask is applied once to the precomputed matrices of the network), and no n x n matrix in the M step of the nodes covariates.
* Julien Chiquet is the new maintainer of the package; Louis Lacoste joins the authors.
* Test suite with testthat, continuous integration and pkgdown website on GitHub (<https://github.com/GrossSBM/blockmodels>).
* Added a `NEWS.md` file to track changes to the package.
