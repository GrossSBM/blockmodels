# Intensities and covariate effect on different scales: the M step (BFGS) must still converge.

test_that("poisson_covariates SBM_sym recovers two blocks with strong intensities", {
  set.seed(7)
  n <- 40; z <- rep(1:2, each = n / 2)
  mu <- diag(15, 2) + 5
  X <- matrix(rnorm(n * n), n); X <- X + t(X)
  M <- matrix(rpois(n * n, mu[z, z] * exp(-2 * X)), n)
  M[lower.tri(M)] <- t(M)[lower.tri(M)]; diag(M) <- 0
  Z <- diag(2)[z, ] * .8 + .1
  m0 <- blockmodels:::dispatcher("SBM_sym", list(Z = Z), "poisson_covariates",
                                 list(adjacency = M, covariates = list(X)), FALSE)
  expect_equal(c(m0$model$beta), -2, tolerance = .1)
  r <- blockmodels:::dispatcher("SBM_sym", list(Z = Z), "poisson_covariates",
                                list(adjacency = M, covariates = list(X)), TRUE)
  expect_equal(sort(tabulate(max.col(r$membership$Z), 2)), c(20, 20))
  expect_equal(c(r$model$beta), -2, tolerance = .05)
})
