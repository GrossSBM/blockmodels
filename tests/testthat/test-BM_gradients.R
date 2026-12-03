# The analytic gradients of the models fitted by BFGS match central finite differences.

gradient_check <- function(membership, model, membership_init, network, h = 1e-5) {
  .Call("gradient_check", membership, model, membership_init, network, h, PACKAGE = "blockmodels")
}

for (model in c("bernoulli_covariates", "bernoulli_covariates_fast", "poisson_covariates",
                "gaussian_covariates")) {
  for (membership in c("SBM", "SBM_sym", "LBM")) {
    for (zero_diag in c(TRUE, FALSE)) {
      test_that(paste(model, membership, if (zero_diag) "" else "non-zero diagonal", "gradient"), {
        set.seed(5)
        n1 <- 18; n2 <- if (membership == "LBM") 14 else n1
        M <- switch(sub("_.*", "", model),
          bernoulli = matrix(rbinom(n1 * n2, 1, .3), n1),
          poisson = matrix(rpois(n1 * n2, 2), n1),
          gaussian = matrix(rnorm(n1 * n2), n1))
        X <- list(matrix(rnorm(n1 * n2), n1), matrix(rnorm(n1 * n2), n1))
        if (membership == "SBM_sym") {
          M[lower.tri(M)] <- t(M)[lower.tri(M)]
          X <- lapply(X, function(x) { x[lower.tri(x)] <- t(x)[lower.tri(x)]; x })
        }
        if (zero_diag) diag(M) <- 0
        soft <- function(n) diag(3)[rep(1:3, length.out = n), ] * .8 + .2 / 3
        init <- if (membership == "LBM") list(Z1 = soft(n1), Z2 = soft(n2)) else list(Z = soft(n1))
        r <- gradient_check(membership, model, init, list(adjacency = M, covariates = X))
        expect_equal(r$grad, r$finite_differences, tolerance = 1e-5)
      })
    }
  }
}
