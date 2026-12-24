test_that("a missing value inside the series stops every test", {
  set.seed(1)
  y <- cumsum(rnorm(80))
  z <- y
  z[40] <- NA
  expect_error(garchur(z, breaks = 1), "position\\(s\\) 40")
  expect_error(qadf(z), "position\\(s\\) 40")
  expect_error(suppressWarnings(urstat(z)), "position\\(s\\) 40")
})

test_that("missing values at the ends are removed with a message", {
  set.seed(1)
  y <- cumsum(rnorm(80))
  expect_message(a <- garchur(c(NA, y, NA), breaks = 1, nsim = 0), "2 missing")
  expect_equal(a, garchur(y, breaks = 1, nsim = 0))
})

test_that("no decision is given without a statistic", {
  y <- rep(c(1, 2), length.out = 60)
  r <- suppressWarnings(tryCatch(garchur(y * 0, breaks = 1), error = function(e) NULL))
  if (!is.null(r) && !is.finite(r$stat)) expect_match(r$decision, "Not available") else succeed()
})
