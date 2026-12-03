# Directed SBM with asymmetric missing values: at convergence, the posterior probabilities are a
# fixed point of the E step computed in R (Z = softmax(log alpha + lZ), lZ over the observed
# dyads (i, j) and (j, i)).

test_that("gaussian_covariates SBM: E step with asymmetric missing values", {
  set.seed(3)
  n <- 40; z <- rep(1:2, each = n / 2)
  mu <- matrix(c(1, 0, .5, 1.5), 2) * .4 # weak signal: soft memberships
  X <- matrix(rnorm(n * n), n)
  M <- matrix(rnorm(n * n, mu[z, z] + .5 * X), n)
  M[matrix(runif(n * n) < .3, n)] <- NA
  diag(M) <- 0
  Z <- diag(2)[z, ] * .8 + .1
  r <- blockmodels:::dispatcher("SBM", list(Z = Z), "gaussian_covariates",
                                list(adjacency = M, covariates = list(X)), TRUE)
  Z <- r$membership$Z; m <- r$model
  O <- 1 * !is.na(M); diag(O) <- 0
  R <- M - c(m$beta) * X; R[O == 0] <- 0
  lZ <- (2 * R %*% Z %*% t(m$mu) - O %*% Z %*% t(m$mu^2) +
         2 * t(R) %*% Z %*% m$mu - t(O) %*% Z %*% m$mu^2) / (2 * m$sigma2)
  lZ <- sweep(lZ, 2, log(colMeans(Z)), "+")
  P <- exp(lZ - apply(lZ, 1, max)); P <- P / rowSums(P)
  tol <- .1 / n # bounds of the memberships (TOL_P)
  P <- pmin(pmax(P, tol), 1 - tol); P <- P / rowSums(P)
  expect_lt(max(abs(P - Z)), 1e-2)
})
