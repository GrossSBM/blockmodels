test_that("leading eigenvectors by RSpectra are those of eigen()", {
  skip_on_cran()
  set.seed(3)
  n <- 2000; z <- sample(4, n, TRUE)
  P <- matrix(.02, 4, 4); diag(P) <- c(.2, .15, .1, .08)
  A <- matrix(rbinom(n * n, 1, P[z, z]), n); A[lower.tri(A)] <- t(A)[lower.tri(A)]
  d <- 1 / sqrt(rowSums(A) + 1); L <- A * outer(d, d)
  V <- blockmodels:::leading_eigenvectors(L, 4)
  W <- eigen(L, symmetric = TRUE)$vectors[, 1:4]
  expect_equal(dim(V), c(n, 4))
  expect_equal(abs(colSums(V * W)), rep(1, 4), tolerance = 1e-6)
})
