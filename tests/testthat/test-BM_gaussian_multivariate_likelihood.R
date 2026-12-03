# LBM: the likelihood returned by the C++ is the one computed in R over all the dyads.

test_that("gaussian_multivariate LBM likelihood over all the dyads", {
  set.seed(4)
  n1 <- 15; n2 <- 12; K <- 2
  X <- lapply(1:K, function(k) matrix(rnorm(n1 * n2), n1))
  Z1 <- matrix(runif(n1 * 2), n1); Z1 <- Z1 / rowSums(Z1)
  Z2 <- matrix(runif(n2 * 3), n2); Z2 <- Z2 / rowSums(Z2)
  r <- blockmodels:::dispatcher("LBM", list(Z1 = Z1, Z2 = Z2), "gaussian_multivariate",
                                list(adjacency = X), FALSE)
  mu <- r$model$mu; S <- r$model$Sigma; iS <- solve(S)
  ll <- 0
  for (i in 1:n1) for (j in 1:n2) for (q in 1:2) for (l in 1:3) {
    d <- sapply(X, function(x) x[i, j]) - sapply(mu, function(m) m[q, l])
    ll <- ll + Z1[i, q] * Z2[j, l] *
      (-K / 2 * log(2 * pi) - .5 * log(det(S)) - .5 * c(t(d) %*% iS %*% d))
  }
  prior <- sum(Z1 %*% t(log(r$membership$alpha1))) + sum(Z2 %*% t(log(r$membership$alpha2)))
  expect_equal(r$PL, ll + prior, tolerance = 1e-8)
})
