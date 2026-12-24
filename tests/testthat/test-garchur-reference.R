# Reference values are computed here with lm() and with a plain likelihood
# recursion maximized by optim(); no code of the package is used for them.

garch_series <- function(seed, n = 150, rho = 1, shift = 0) {
  set.seed(seed)
  z <- rnorm(n)
  e <- z
  h <- 1
  for (t in 2:n) {
    h <- 0.1 + 0.2 * e[t - 1]^2 + 0.7 * h
    e[t] <- z[t] * sqrt(h)
  }
  y <- e
  for (t in 2:n) y[t] <- rho * y[t - 1] + shift * (t > n / 2) + e[t]
  y
}

test_that("break dates have the largest |t| among all dates, one at a time", {
  for (seed in 1:3) {
    y <- garch_series(seed, n = 90)
    N <- length(y)
    tt <- 2:N
    d <- data.frame(y1 = y[-1], tt = tt, yl = y[-N])
    trim_n <- floor(0.15 * N)
    found <- integer(0)
    for (b in 1:2) {
      cand <- setdiff(trim_n:(N - trim_n), found)
      tv <- vapply(cand, function(tb) {
        dd <- cbind(d, du = as.numeric(tt > tb))
        abs(summary(lm(y1 ~ ., dd))$coefficients["du", 3])
      }, numeric(1))
      new <- cand[which.max(tv)]
      d[[paste0("d", b)]] <- as.numeric(tt > new)
      found <- c(found, new)
    }
    expect_equal(garchur(y, breaks = 2, nsim = 0)$break_dates, sort(found) + 1L)
  }
})

test_that("the likelihood is the maximum of the joint Gaussian likelihood", {
  y <- garch_series(11)
  r <- garchur(y, breaks = 1, nsim = 0)
  N <- length(y)
  X <- cbind(1, (2:N) / N, y[-N], as.numeric(2:N >= r$break_dates))
  ols <- lm.fit(X, y[-1])
  s2 <- mean(ols$residuals^2)
  ll <- function(b, kappa, alpha, beta) {
    e <- y[-1] - drop(X %*% b)
    h <- numeric(N - 1)
    h[1] <- kappa + (alpha + beta) * s2
    for (t in 2:(N - 1)) h[t] <- kappa + alpha * e[t - 1]^2 + beta * h[t - 1]
    sum(dnorm(e, 0, sqrt(h), log = TRUE))
  }
  # with the variance equation held at the estimates, the best mean equation
  # gives the reported rho and log-likelihood
  sc <- apply(X, 2, function(x) sqrt(s2) / sqrt(sum(x^2)))
  f <- function(u) -ll(ols$coefficients + u * sc, r$kappa, r$alpha, r$beta)
  o <- optim(rep(0, 4), f, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
  o <- optim(o$par, f, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
  expect_equal(-o$value, r$loglik, tolerance = 1e-6)
  b <- ols$coefficients + o$par * sc
  expect_equal(unname(b[3]), r$rho, tolerance = 1e-4)
  # no neighbouring variance equation is better
  for (g in list(c(1.05, 1, 1), c(0.95, 1, 1), c(1, 1.05, 1), c(1, 0.95, 1),
                 c(1, 1, 1.02), c(1, 1, 0.98)))
    expect_lt(ll(b, r$kappa * g[1], r$alpha * g[2], r$beta * g[3]), r$loglik + 1e-6)
})

test_that("scale, level and drift do not change the statistic", {
  y <- garch_series(12)
  a <- garchur(y, breaks = 2, nsim = 0)
  b <- garchur(1000 * y, breaks = 2, nsim = 0)
  d <- garchur(y + 5, breaks = 2, nsim = 0)
  expect_equal(b$break_dates, a$break_dates)
  expect_equal(b$stat, a$stat, tolerance = 1e-4)
  expect_equal(b$kappa, 1e6 * a$kappa, tolerance = 1e-3)
  expect_equal(d$stat, a$stat, tolerance = 1e-4)
})

test_that("p-value, critical values and decision agree and follow the seed", {
  y <- garch_series(13, rho = 0.3, shift = 3)
  set.seed(1)
  a <- garchur(y, breaks = 1, nsim = 99)
  set.seed(1)
  b <- garchur(y, breaks = 1, nsim = 99)
  expect_identical(a, b)
  expect_lt(a$stat, a$cv5)
  expect_lte(a$pvalue, 0.05)
  expect_match(a$decision, "^Reject H0")
  expect_lte(abs(a$break_dates - 76), 3)
})

test_that("without simulation there is no decision", {
  r <- garchur(garch_series(14), nsim = 0)
  expect_true(is.finite(r$stat))
  expect_true(all(is.na(c(r$pvalue, r$cv1, r$cv5, r$cv10))))
  expect_match(r$decision, "Not available")
})

test_that("a series without variation gives NA and a warning", {
  expect_warning(r <- garchur(rep(1, 60), breaks = 1), "could not be computed")
  expect_true(all(is.na(c(r$stat, r$rho, r$alpha, r$beta, r$loglik))))
  expect_match(r$decision, "Not available")
})
