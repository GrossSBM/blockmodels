# The likelihood returned by the C++ is the one computed in R from the fitted parameters:
# all the dyads for LBM, i != j for SBM, i < j for SBM_sym.

for (membership in c("SBM", "SBM_sym", "LBM")) {
  test_that(paste("bernoulli_covariates", membership, "likelihood over the right dyads"), {
    set.seed(11)
    n1 <- 20; n2 <- if (membership == "LBM") 16 else n1
    M <- matrix(rbinom(n1 * n2, 1, .3), n1)
    X <- matrix(rnorm(n1 * n2), n1)
    if (membership == "SBM_sym") {
      M[lower.tri(M)] <- t(M)[lower.tri(M)]
      X[lower.tri(X)] <- t(X)[lower.tri(X)]
    }
    Z1 <- diag(2)[rep(1:2, length.out = n1), ]
    Z2 <- diag(2)[rep(1:2, length.out = n2), ]
    init <- if (membership == "LBM") list(Z1 = Z1, Z2 = Z2) else list(Z = Z1)
    r <- blockmodels:::dispatcher(membership, init, "bernoulli_covariates",
                                  list(adjacency = M, covariates = list(X)), FALSE)
    m <- r$model$m; beta <- r$model$beta
    Za <- if (membership == "LBM") r$membership$Z1 else r$membership$Z
    Zb <- if (membership == "LBM") r$membership$Z2 else r$membership$Z
    keep <- switch(membership, SBM = row(M) != col(M), SBM_sym = row(M) < col(M), LBM = TRUE)
    ll <- 0
    for (q in 1:2) for (l in 1:2) {
      C <- m[q, l] + c(beta) * X
      ll <- ll + sum((Za[, q] %o% Zb[, l] * (M * C + log(1 - plogis(C))))[keep])
    }
    prior <- if (membership == "LBM") {
      sum(Za %*% t(log(r$membership$alpha1))) + sum(Zb %*% t(log(r$membership$alpha2)))
    } else sum(Za %*% t(log(r$membership$alpha)))
    expect_equal(r$PL, ll + prior, tolerance = 1e-8)
  })
}
