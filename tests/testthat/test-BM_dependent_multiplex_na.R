# Missing values in the dependent multiplex models (bernoulli_multiplex and
# gaussian_multivariate), see notes/NA_dependent_multiplex.tex: a dyad
# contributes through the marginal law of its observed layers.

na_sym <- function(A) { A[lower.tri(A)] <- t(A)[lower.tri(A)]; A }
na_add <- function(X, p) lapply(X, function(a) { a[runif(length(a)) < p] <- NA; a })
na_rZ <- function(n, Q) { Z <- matrix(runif(n * Q), n); Z / rowSums(Z) }

# one M step from given memberships; returns the result and the (projected)
# memberships used by the C++ code
na_one_m_step <- function(mt, model, X, nr, nc) {
  Z1 <- na_rZ(nr, 2)
  memb <- if (mt == "LBM") list(Z1 = Z1, Z2 = na_rZ(nc, 3)) else list(Z = Z1)
  r <- blockmodels:::dispatcher(mt, memb, model, list(adjacency = X), FALSE)
  if (mt == "LBM") {
    Z1 <- r$membership$Z1; Z2 <- r$membership$Z2
    prior <- sum(Z1 %*% t(log(r$membership$alpha1))) + sum(Z2 %*% t(log(r$membership$alpha2)))
  } else {
    Z1 <- Z2 <- r$membership$Z
    prior <- sum(Z1 %*% t(log(r$membership$alpha)))
  }
  list(r = r, Z1 = Z1, Z2 = Z2, prior = prior)
}

# dyads used: off the diagonal for SBM, upper triangle for SBM_sym
na_dyads <- function(mt, nr, nc) {
  d <- expand.grid(i = 1:nr, j = 1:nc)
  if (mt == "SBM") d <- d[d$i != d$j, ]
  if (mt == "SBM_sym") d <- d[d$i < d$j, ]
  d
}

test_that("bernoulli_multiplex with NA: PL is the observed likelihood, at its maximum", {
  set.seed(21)
  for (mt in c("SBM", "SBM_sym", "LBM")) {
    nr <- 12; nc <- if (mt == "LBM") 9 else nr
    X <- na_add(lapply(1:3, function(k) matrix(rbinom(nr * nc, 1, .4), nr)), .25)
    if (mt == "SBM_sym") X <- lapply(X, na_sym)
    o <- na_one_m_step(mt, "bernoulli_multiplex", X, nr, nc)
    pi <- o$r$model$pi
    expect_equal(Reduce(`+`, pi), matrix(1, ncol(o$Z1), ncol(o$Z2)))
    pat <- lapply(names(pi), function(s) as.integer(strsplit(s, "")[[1]]))

    # expected counts of the partial patterns, and observed likelihood
    Np <- list(); comp <- list(); F <- 0
    d <- na_dyads(mt, nr, nc)
    for (e in seq_len(nrow(d))) {
      i <- d$i[e]; j <- d$j[e]
      y <- sapply(X, function(a) a[i, j]); ob <- !is.na(y)
      if (!any(ob)) next
      key <- paste(ifelse(ob, y, "N"), collapse = "")
      comp[[key]] <- which(vapply(pat, function(k) all(k[ob] == y[ob]), logical(1)))
      w <- outer(o$Z1[i, ], o$Z2[j, ])
      Np[[key]] <- (if (is.null(Np[[key]])) 0 else Np[[key]]) + w
      F <- F + sum(w * log(Reduce(`+`, pi[comp[[key]]])))
    }
    expect_equal(o$r$PL, F + o$prior, tolerance = 1e-10)

    # more EM iterations of the M step do not improve the likelihood (concave)
    if (mt == "SBM_sym") Np <- lapply(Np, function(m) (m + t(m)) / 2)
    N <- Reduce(`+`, Np)
    Fof <- function(p) sum(sapply(names(Np), function(k) sum(Np[[k]] * log(Reduce(`+`, p[comp[[k]]])))))
    p2 <- pi
    for (it in 1:200) {
      R <- lapply(p2, function(m) 0 * m)
      for (k in names(Np)) {
        r <- Np[[k]] / Reduce(`+`, p2[comp[[k]]])
        for (c in comp[[k]]) R[[c]] <- R[[c]] + r
      }
      p2 <- lapply(seq_along(p2), function(c) p2[[c]] * R[[c]] / N)
    }
    expect_lt(Fof(p2) - Fof(pi), 1e-6 * abs(F))
  }
})

test_that("gaussian_multivariate with NA: PL is the observed likelihood, at a stationary point", {
  set.seed(22)
  dmv <- function(y, m, S) {
    o <- !is.na(y); d <- y[o] - m[o]; So <- S[o, o, drop = FALSE]
    -sum(o) / 2 * log(2 * base::pi) - .5 * log(det(So)) - .5 * c(t(d) %*% solve(So, d))
  }
  for (mt in c("SBM", "SBM_sym", "LBM")) {
    nr <- 12; nc <- if (mt == "LBM") 9 else nr
    E <- matrix(rnorm(nr * nc), nr)
    X <- list(5 + E + matrix(rnorm(nr * nc, sd = .5), nr), -2 + 2 * E, matrix(rnorm(nr * nc), nr) - E)
    X <- na_add(X, .3)
    if (mt == "SBM_sym") X <- lapply(X, na_sym)
    o <- na_one_m_step(mt, "gaussian_multivariate", X, nr, nc)
    d <- na_dyads(mt, nr, nc)
    ll <- function(mu, S) {
      tot <- 0
      for (e in seq_len(nrow(d))) {
        i <- d$i[e]; j <- d$j[e]
        y <- sapply(X, function(a) a[i, j])
        if (all(is.na(y))) next
        for (q in 1:ncol(o$Z1)) for (l in 1:ncol(o$Z2))
          tot <- tot + o$Z1[i, q] * o$Z2[j, l] * dmv(y, sapply(mu, function(m) m[q, l]), S)
      }
      tot
    }
    mu <- o$r$model$mu; S <- o$r$model$Sigma
    l0 <- ll(mu, S)
    expect_equal(o$r$PL, l0 + o$prior, tolerance = 1e-10)

    # stationary point: null derivatives in Sigma and in a mean
    h <- 1e-4; g <- c()
    for (a in 1:3) for (b in a:3) {
      E1 <- matrix(0, 3, 3); E1[a, b] <- E1[b, a] <- h
      g <- c(g, (ll(mu, S + E1) - ll(mu, S - E1)) / (2 * h))
    }
    if (mt != "SBM_sym") {
      m2 <- mu; m2[[2]][1, 2] <- m2[[2]][1, 2] + h
      m3 <- mu; m3[[2]][1, 2] <- m3[[2]][1, 2] - h
      g <- c(g, (ll(m2, S) - ll(m3, S)) / (2 * h))
    }
    expect_lt(max(abs(g)), 1e-3 * abs(l0))
  }
})

test_that("dependent multiplex with NA: dyads observed on at least one layer in the ICL", {
  set.seed(23)
  n <- 10
  A <- lapply(1:2, function(k) matrix(rbinom(n * n, 1, .5), n))
  A[[1]][1, 2] <- NA                      # observed on layer 2 only: counted
  A[[1]][3, 4] <- A[[2]][3, 4] <- NA      # observed on no layer: not counted
  A[[1]][5, 5] <- NA                      # diagonal
  G <- lapply(A, function(a) a + rnorm(n * n))
  expect_equal(BM_bernoulli_multiplex("SBM", A, verbosity = 0)$data_number(), n * (n - 1) - 1)
  expect_equal(BM_gaussian_multivariate("SBM", G, verbosity = 0)$data_number(), n * (n - 1) - 1)
  expect_equal(BM_bernoulli_multiplex("LBM", A, verbosity = 0)$data_number(), n * n - 1)
})

test_that("dependent multiplex with NA: layers never observed together, or never observed", {
  set.seed(24)
  n <- 12
  G <- lapply(1:2, function(k) matrix(rnorm(n * n), n))
  G[[1]][, 1:6] <- NA
  G[[2]][, 7:12] <- NA
  expect_warning(BM_gaussian_multivariate("LBM", G, verbosity = 0), "never observed on the same dyads")
  B <- lapply(G, function(g) 1 * (g > 0))
  expect_warning(BM_bernoulli_multiplex("LBM", B, verbosity = 0), "never observed on the same dyads")
  B <- list(matrix(NA_real_, n, n), matrix(rbinom(n * n, 1, .5), n))
  diag(B[[1]]) <- 1
  expect_error(BM_bernoulli_multiplex("SBM", B, verbosity = 0), "The layer 1 has no observed value off the diagonal")
})

test_that("bernoulli_multiplex with NA: no bias on the joint probabilities", {
  set.seed(25)
  n <- 60; Q <- 2; Z <- rep(1:Q, each = n / 2)
  # P(00), P(01), P(10), P(11): strongly dependent layers
  law <- function(q, l) if (q == l) c(.3, .05, .05, .6) else c(.75, .1, .1, .05)
  A1 <- A2 <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) {
    k <- sample(0:3, 1, prob = law(Z[i], Z[j]))
    A1[i, j] <- k %/% 2; A2[i, j] <- k %% 2
  }
  X <- na_add(list(A1, A2), .3)
  m <- BM_bernoulli_multiplex("SBM", X, verbosity = 0, plotting = "", ncores = 1, explore_min = 2, explore_max = 2)
  m$estimate()
  cl <- apply(m$memberships[[2]]$Z, 1, which.max)
  expect_equal(length(unique(table(cl, Z))), 2) # perfect recovery: counts 0 and 30
  p11 <- diag(m$model_parameters[[2]]$pi[["11"]])
  expect_true(all(abs(p11 - .6) < .06))
})
