# Sparse networks (adjacency stored as a sparse matrix in the C++): the M step and the likelihood
# returned by the C++ are the ones computed in R, with missing values.

for (law in c("bernoulli", "poisson")) for (membership in c("SBM", "SBM_sym", "LBM")) {
  test_that(paste(law, membership, "sparse storage"), {
    set.seed(5)
    n1 <- 40; n2 <- if (membership == "LBM") 30 else n1
    M <- matrix(if (law == "bernoulli") rbinom(n1 * n2, 1, .05) else rpois(n1 * n2, .06), n1)
    M[matrix(runif(n1 * n2) < .1, n1)] <- NA
    if (membership == "SBM_sym") M[lower.tri(M)] <- t(M)[lower.tri(M)]
    if (membership != "LBM") diag(M) <- 0
    expect_lt(mean(M != 0, na.rm = TRUE), .15)
    Za <- matrix(runif(n1 * 2), n1); Za <- Za / rowSums(Za)
    Zb <- if (membership == "LBM") { Z <- matrix(runif(n2 * 2), n2); Z / rowSums(Z) } else Za
    init <- if (membership == "LBM") list(Z1 = Za, Z2 = Zb) else list(Z = Za)
    r <- blockmodels:::dispatcher(membership, init, law, list(adjacency = M), FALSE)
    obs <- !is.na(M) & (membership == "LBM" | row(M) != col(M))
    keep <- obs & (membership != "SBM_sym" | row(M) < col(M))
    A <- M; A[!obs] <- 0
    par <- if (law == "bernoulli") r$model$pi else r$model$lambda
    ll <- 0
    for (q in 1:2) for (l in 1:2) {
      W <- (Za[, q] %o% Zb[, l]) * obs
      expect_equal(par[q, l], sum(W * A) / sum(W), tolerance = 1e-10)
      W <- (Za[, q] %o% Zb[, l]) * keep
      ll <- ll + sum(W * if (law == "bernoulli") A * log(par[q, l]) + (1 - A) * log(1 - par[q, l])
                         else A * log(par[q, l]) - par[q, l] - lfactorial(A))
    }
    prior <- if (membership == "LBM") {
      sum(Za %*% t(log(r$membership$alpha1))) + sum(Zb %*% t(log(r$membership$alpha2)))
    } else sum(Za %*% t(log(r$membership$alpha)))
    expect_equal(r$PL, ll + prior, tolerance = 1e-8)
  })
}
