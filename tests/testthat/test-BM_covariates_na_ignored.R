# The missing dyads must be ignored: the covariates on them cannot change the fit.

fit_with_covariates <- function(model, membership, M, X, Z) {
  init <- if (membership == "LBM") list(Z1 = Z$Z1, Z2 = Z$Z2) else list(Z = Z$Z)
  blockmodels:::dispatcher(membership, init, model, list(adjacency = M, covariates = list(X)), TRUE)
}

for (model in c("bernoulli_covariates", "bernoulli_covariates_fast", "poisson_covariates",
                "gaussian_covariates")) {
  for (membership in c("SBM", "SBM_sym", "LBM")) {
    test_that(paste(model, membership, "ignores the covariates on the missing dyads"), {
      set.seed(7)
      n1 <- 30; n2 <- if (membership == "LBM") 24 else n1
      M <- switch(sub("_.*", "", model),
        bernoulli = matrix(rbinom(n1 * n2, 1, .3), n1),
        poisson = matrix(rpois(n1 * n2, 2), n1),
        gaussian = matrix(rnorm(n1 * n2), n1))
      X <- matrix(rnorm(n1 * n2), n1)
      na <- matrix(runif(n1 * n2) < .2, n1)
      if (membership == "SBM_sym") {
        M[lower.tri(M)] <- t(M)[lower.tri(M)]
        X[lower.tri(X)] <- t(X)[lower.tri(X)]
        na[lower.tri(na)] <- t(na)[lower.tri(na)]
      }
      M[na] <- NA
      X2 <- X
      X2[na] <- X[na] + 5 # other covariates on the missing dyads only
      Z <- list(Z = diag(2)[rep(1:2, length.out = n1), ],
                Z1 = diag(2)[rep(1:2, length.out = n1), ], Z2 = diag(2)[rep(1:2, length.out = n2), ])
      r1 <- fit_with_covariates(model, membership, M, X, Z)
      r2 <- fit_with_covariates(model, membership, M, X2, Z)
      expect_equal(r1$PL, r2$PL, tolerance = 1e-8)
      expect_equal(r1$membership, r2$membership, tolerance = 1e-8)
    })
  }
}
