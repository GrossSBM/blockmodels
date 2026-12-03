blocks_net <- function(z1, z2, P, sym) {
  M <- matrix(rbinom(length(z1) * length(z2), 1, P[z1, z2]), length(z1))
  if (sym) { M[lower.tri(M)] <- t(M)[lower.tri(M)]; diag(M) <- 0 }
  M
}
ari <- function(a, b) {
  tab <- table(a, b); c2 <- function(x) sum(choose(x, 2))
  e <- c2(rowSums(tab)) * c2(colSums(tab)) / choose(sum(tab), 2)
  (c2(tab) - e) / ((c2(rowSums(tab)) + c2(colSums(tab))) / 2 - e)
}

test_that("add_inits on a model not estimated yet: explores up to Q, keeps the fit", {
  set.seed(1)
  z <- rep(1:3, each = 20); P <- matrix(.05, 3, 3); diag(P) <- .6
  M <- blocks_net(z, z, P, TRUE)
  m <- BM_bernoulli("SBM_sym", M, verbosity = 0, plotting = "", ncores = 1, explore_min = 2)
  m$add_inits(z, explore = FALSE)
  expect_gte(length(m$ICL), 3)
  expect_equal(m$explore_min, 2)
  expect_equal(ari(max.col(m$memberships[[3]]$Z), z), 1)
})

test_that("add_inits never decreases the ICL and accepts several partitions", {
  set.seed(2)
  z <- rep(1:3, each = 20); P <- matrix(.1, 3, 3); diag(P) <- .5
  M <- blocks_net(z, z, P, FALSE)
  m <- BM_bernoulli("SBM", M, verbosity = 0, plotting = "", ncores = 1)
  m$estimate()
  before <- m$ICL
  m$add_inits(list(sample(3, 60, TRUE), sample(c("a", "b"), 60, TRUE), z))
  expect_true(all(m$ICL[seq_along(before)] >= before - 1e-8))
})

test_that("add_inits for LBM: partitions of rows and columns, index Q1 + Q2", {
  set.seed(3)
  z1 <- rep(1:2, each = 20); z2 <- rep(1:3, each = 10)
  P <- matrix(c(.8, .1, .1, .7, .2, .6), 2)
  M <- blocks_net(z1, z2, P, FALSE)
  m <- BM_bernoulli("LBM", M, verbosity = 0, plotting = "", ncores = 1)
  m$add_inits(list(z1, z2), explore = FALSE)
  expect_equal(c(ncol(m$memberships[[5]]$Z1), ncol(m$memberships[[5]]$Z2)), c(2, 3))
})

test_that("add_inits checks the partitions", {
  set.seed(4)
  M <- blocks_net(rep(1:2, 10), rep(1:2, 10), matrix(c(.6, .1, .1, .6), 2), TRUE)
  m <- BM_bernoulli("SBM_sym", M, verbosity = 0, plotting = "", ncores = 1)
  expect_error(m$add_inits(rep(1:2, 5)), "length 20")
  expect_error(m$add_inits(c(NA, rep(1, 19))), "without missing values")
  m2 <- BM_bernoulli("LBM", M, verbosity = 0, plotting = "", ncores = 1)
  expect_error(m2$add_inits(list(list(rep(1:2, 10)))), "list \\(rows, columns\\)")
})
