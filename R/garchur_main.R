#' GARCH Unit Root Test with Endogenous Structural Breaks
#'
#' Tests for a unit root in a regression with a constant, a trend, endogenous
#' breaks in the level and GARCH(1,1) errors, the model of Narayan and Liu
#' (2015). Critical values and the p-value are simulated for the series at hand.
#'
#' @param y Numeric vector. The time-series variable to be tested. Missing
#'   values inside the series stop with an error; at its start or end they are
#'   removed with a message.
#' @param breaks Integer. Number of structural breaks to estimate: 1, 2, or 3.
#'   Default is \code{2}.
#' @param model Character. Deterministic specification: \code{"ct"} (constant
#'   plus linear trend, default) or \code{"c"} (constant only).
#' @param trim Numeric. Trimming proportion for the grid search over break
#'   dates. Must be between 0.05 and 0.30. Default is \code{0.15}.
#' @param nsim Integer. Number of simulated series for the critical values and
#'   the p-value: \code{0} (none, and no decision) or at least 99. Default is
#'   \code{499}, which takes some seconds. Call \code{set.seed()} first to get
#'   the same values again.
#'
#' @return A list of class \code{"garchur"} containing:
#' \describe{
#'   \item{stat}{Numeric. t-statistic for \eqn{H_0: \rho = 1}.}
#'   \item{rho}{Numeric. Estimated AR coefficient.}
#'   \item{kappa}{Numeric. GARCH intercept.}
#'   \item{alpha}{Numeric. GARCH ARCH parameter.}
#'   \item{beta}{Numeric. GARCH GARCH parameter.}
#'   \item{ab}{Numeric. Sum alpha + beta (GARCH persistence).}
#'   \item{halflife}{Numeric. Half-life of volatility shocks, or \code{NA}
#'     if \code{alpha + beta >= 1}.}
#'   \item{loglik}{Numeric. Log-likelihood at convergence.}
#'   \item{break_dates}{Integer vector. Estimated break dates: the index of the
#'     first observation after each break.}
#'   \item{nobs}{Integer. Number of observations used.}
#'   \item{pvalue}{Numeric. Simulated p-value.}
#'   \item{cv1}{Numeric. 1 percent critical value.}
#'   \item{cv5}{Numeric. 5 percent critical value.}
#'   \item{cv10}{Numeric. 10 percent critical value.}
#'   \item{model}{Character. Model specification used.}
#'   \item{breaks}{Integer. Number of breaks.}
#'   \item{nsim}{Integer. Number of simulated statistics used.}
#'   \item{decision}{Character. Test decision.}
#' }
#'
#' @details
#' The model for the mean equation is:
#' \deqn{y_t = a_0 + a_1 t + \rho y_{t-1} + \sum_{j=1}^{m} \gamma_j DU_{jt} + \varepsilon_t}
#' where \eqn{DU_{jt} = 1(t \ge TB_j)}.  The errors follow a GARCH(1,1) process:
#' \deqn{h_t = \kappa + \alpha \varepsilon_{t-1}^2 + \beta h_{t-1}}
#' The null hypothesis is \eqn{H_0: \rho = 1} (unit root).
#'
#' Break dates are selected one at a time: each is the date with the largest
#' \eqn{|t|} of its dummy in the OLS mean equation that already holds the
#' dummies of the dates found before (Narayan and Liu, 2015, equations 3 and 4).
#'
#' The mean and the variance equation are estimated jointly by Gaussian maximum
#' likelihood with \eqn{\kappa > 0}, \eqn{\alpha, \beta \ge 0} and
#' \eqn{\alpha + \beta < 1}. The statistic is the t-ratio of
#' \eqn{\hat\rho - 1} with a covariance matrix that is robust to non-normal
#' errors (inverse information matrix on both sides of the outer product of the
#' scores, mean coefficients only). If the likelihood cannot be maximized, all
#' estimates are \code{NA} and a warning is given. The paper does not state the
#' covariance matrix or the constraint on \eqn{\alpha + \beta}; both are choices
#' of this package.
#'
#' The distribution under the null hypothesis depends on the sample size, the
#' number of breaks, the trimming and the GARCH parameters. It is simulated:
#' \code{nsim} random walks without breaks, of the length of the series and with
#' normal GARCH(1,1) errors that have the estimated \eqn{\alpha} and
#' \eqn{\beta}, go through the same break search and estimation. The critical
#' values are the quantiles of these statistics and the p-value is
#' \eqn{(1 + \#\{t^* \le t\}) / (\mathrm{nsim} + 1)}.
#'
#' These critical values are computed by the package and are not those of
#' Narayan and Liu (2015, Table 3), which hold for two breaks with a trend at
#' the 5 percent level, for 150, 250 and 500 observations, three pairs of GARCH
#' parameters and given break fractions (from -4.002 to -3.680). The simulated
#' values are further from zero.
#'
#' @references
#' Narayan, P. K. and Liu, R. (2015). A unit root model for trending time-series
#' energy variables. \emph{Energy Economics}, 50, 391--402.
#' \doi{10.1016/j.eneco.2014.11.021}
#'
#' @examples
#' set.seed(42)
#' y <- cumsum(rnorm(80))
#' # nsim is small to keep the example short
#' res <- garchur(y, breaks = 2, model = "ct", nsim = 99)
#' print(res)
#'
#' @export
garchur <- function(y,
                    breaks = 2L,
                    model  = c("ct", "c"),
                    trim   = 0.15,
                    nsim   = 499L) {

  model  <- match.arg(model)
  breaks <- as.integer(breaks)
  trim   <- as.numeric(trim)

  ## ---- Validation ----
  y <- .ur_series(as.numeric(y))
  N <- length(y)
  if (N < 30L)  stop("Insufficient observations (need >= 30, have ", N, ").")
  if (breaks < 1L || breaks > 3L) stop("'breaks' must be 1, 2, or 3.")
  if (trim < 0.05 || trim > 0.30) stop("'trim' must be between 0.05 and 0.30.")

  nsim <- as.integer(nsim)
  if (length(nsim) != 1L || is.na(nsim) || (nsim != 0L && nsim < 99L))
    stop("'nsim' must be 0 or at least 99.")

  ## ---- Step 1: Endogenous break-date selection (sequential max |t|) ----
  tb_idx <- .garchur_find_breaks(y, breaks, model, trim, N)

  ## ---- Step 2: GARCH(1,1) estimation ----
  result <- .garchur_estimate(y, tb_idx, model, N)
  tb_idx <- if (is.null(tb_idx)) rep(NA_integer_, breaks) else tb_idx + 1L

  ## ---- Step 3: Simulated critical values and p-value ----
  stat <- result$stat
  ab   <- result$alpha + result$beta
  cvs  <- rep(NA_real_, 3L)
  pval <- NA_real_
  sims <- numeric(0)
  if (!is.finite(stat)) {
    warning("The test statistic could not be computed; no decision is given.",
            call. = FALSE)
  } else if (nsim > 0L) {
    sims <- .garchur_null(nsim, N, result$alpha, result$beta, breaks, model, trim)
    sims <- sims[is.finite(sims)]
    if (length(sims) < 0.95 * nsim)
      warning(sprintf("%d of %d simulated series gave no statistic.",
                      nsim - length(sims), nsim), call. = FALSE)
    if (length(sims) > 0L) {
      cvs  <- unname(stats::quantile(sims, c(0.01, 0.05, 0.10)))
      pval <- (1 + sum(sims <= stat)) / (length(sims) + 1)
    }
  }

  ## ---- Decision ----
  decision <- if (!is.finite(stat))
    "Not available: the statistic could not be computed"
  else if (is.na(pval))
    "Not available: no critical values were simulated"
  else if (pval <= 0.01)
    "Reject H0 at 1%: Strong evidence of stationarity"
  else if (pval <= 0.05)
    "Reject H0 at 5%: Evidence of stationarity"
  else if (pval <= 0.10)
    "Reject H0 at 10%: Weak evidence of stationarity"
  else
    "Cannot reject H0: Evidence of a unit root"

  hl <- if (is.finite(ab) && ab < 1)
    log(0.5) / log(ab)
  else
    NA_real_

  structure(
    list(
      stat        = stat,
      rho         = result$rho,
      kappa       = result$kappa,
      alpha       = result$alpha,
      beta        = result$beta,
      ab          = ab,
      halflife    = hl,
      loglik      = result$loglik,
      break_dates = tb_idx,
      nobs        = N,
      pvalue      = pval,
      cv1         = cvs[1L],
      cv5         = cvs[2L],
      cv10        = cvs[3L],
      model       = model,
      breaks      = breaks,
      nsim        = length(sims),
      decision    = decision
    ),
    class = "garchur"
  )
}


# ============================================================
# Internal: sequential max |t| break-date selection
# ============================================================
## Rows are t = 2, ..., N. The dummies already found are kept as regressors
## when the next date is searched. With e and Q the residuals and the
## orthonormal basis of the other regressors, the squared t-ratio of a dummy d
## rises with (d'e)^2 / d'(I - QQ')d, so sums over t > tb give all dates at once.
#' @keywords internal
#' @noRd
.garchur_find_breaks <- function(y, n_breaks, model, trim, N) {
  trim_n <- max(2L, floor(trim * N))
  valid  <- trim_n:(N - trim_n)
  found  <- integer(0)
  tail_sum <- function(v) rev(cumsum(rev(v)))

  for (b in seq_len(n_breaks)) {
    qrz <- qr(.garchur_regressors(y, found, model, N))
    if (qrz$rank < ncol(qrz$qr)) return(NULL)
    Q <- qr.Q(qrz)
    e <- qr.resid(qrz, y[-1L])
    n <- N - 1L
    m <- n:1 - rowSums(apply(Q, 2L, tail_sum)^2)
    g <- tail_sum(e)^2 / m
    g[m < 1e-8 * n] <- -Inf
    cand  <- setdiff(valid, found)
    found <- c(found, cand[which.max(g[cand])])   # t > tb starts at row tb
  }
  sort(found)
}

## Constant, trend (model "ct"), y_{t-1} and the break dummies, t = 2, ..., N
#' @keywords internal
#' @noRd
.garchur_regressors <- function(y, tb_idx, model, N) {
  tt <- 2:N
  cbind(1, if (model == "ct") tt, y[-N], outer(tt, tb_idx, ">") + 0)
}


# ============================================================
# Internal: joint ML of the mean and the GARCH(1,1) equation
# ============================================================
## The mean regressors are put in an orthonormal basis and the residuals are
## divided by their OLS standard deviation. The variance equation is written
## in v = kappa / (1 - alpha - beta), p = alpha + beta and s = alpha / p, so
## the constraints are bounds. The squared residual and the variance before the
## first period are set to the OLS residual variance.
#' @keywords internal
#' @noRd
.garchur_estimate <- function(y, tb_idx, model, N) {
  none <- list(stat = NA_real_, rho = NA_real_, kappa = NA_real_,
               alpha = NA_real_, beta = NA_real_, loglik = NA_real_)
  if (is.null(tb_idx)) return(none)
  X   <- .garchur_regressors(y, tb_idx, model, N)
  qrx <- qr(X)
  k   <- ncol(X)
  n   <- nrow(X)
  if (qrx$rank < k) return(none)
  e0  <- qr.resid(qrx, y[-1L])
  s0  <- sqrt(mean(e0^2))
  if (!is.finite(s0) || s0 <= 1e-10 * max(abs(y))) return(none)
  e0  <- e0 / s0
  Q   <- qr.Q(qrx) * sqrt(n)

  ar1 <- function(x, b, init = 0)
    as.numeric(stats::filter(x, b, method = "recursive", init = init))
  parts <- function(th) {
    e <- e0 - as.numeric(Q %*% th[seq_len(k)])
    v <- th[k + 1L]; p <- th[k + 2L]; s <- th[k + 3L]
    a <- p * s
    b <- p * (1 - s)
    e2l <- c(1, e[-n]^2)
    list(e = e, v = v, p = p, s = s, a = a, b = b, e2l = e2l,
         h = ar1(v * (1 - p) + a * e2l, b, 1))
  }
  nll <- function(th) {
    z <- parts(th)
    if (any(!is.finite(z$h)) || any(z$h <= 0)) return(1e10)
    0.5 * sum(log(z$h) + z$e^2 / z$h)
  }
  ## sum_t w_t dh_t for a derivative dh_t = x_t + beta dh_{t-1} is sum_t x_t g_t
  ## with g_t = w_t + beta g_{t+1}, so one backward recursion serves all
  grad <- function(th) {
    z  <- parts(th)
    g  <- rev(ar1(rev(0.5 * (1 - z$e^2 / z$h) / z$h), z$b))
    d1 <- sum(g)
    da <- sum(g * z$e2l)
    db <- sum(g * c(1, z$h[-n]))
    c(-crossprod(Q, z$e * (2 * z$a * c(g[-1L], 0) + 1 / z$h)),
      (1 - z$p) * d1,
      -z$v * d1 + z$s * da + (1 - z$s) * db,
      z$p * (da - db))
  }

  lower <- c(rep(-Inf, k), 1e-6, 0, 0)
  upper <- c(rep(Inf, k), 1e6, 0.9999, 1)
  fits  <- lapply(list(c(1, 0.9, 0.1), c(1, 0.4, 0.6)), function(st)
    tryCatch(stats::nlminb(c(rep(0, k), st), nll, grad,
                           lower = lower, upper = upper,
                           control = list(iter.max = 500, eval.max = 1000)),
             error = function(e) NULL))
  ok <- vapply(fits, function(f) !is.null(f) && f$convergence == 0L &&
                 is.finite(f$objective) && f$objective < 1e10, logical(1))
  if (!any(ok)) return(none)
  fits <- fits[ok]
  th   <- fits[[which.min(vapply(fits, `[[`, numeric(1), "objective"))]]$par

  ## Covariance matrix of the mean coefficients: inverse information matrix on
  ## both sides of the sum of the outer products of the scores
  z   <- parts(th)
  dh  <- vapply(seq_len(k), function(j)
    ar1(c(0, -2 * z$a * z$e[-n] * Q[-n, j]), z$b), numeric(n))
  A   <- crossprod(Q / sqrt(z$h)) + 0.5 * crossprod(dh / z$h)
  B   <- crossprod(Q * (z$e / z$h) + 0.5 * dh * ((z$e^2 / z$h - 1) / z$h))
  Ai  <- tryCatch(chol2inv(chol(A)), error = function(e) NULL)
  if (is.null(Ai)) return(none)
  V   <- Ai %*% B %*% Ai

  ## Back to the coefficients of X
  Ri   <- backsolve(qr.R(qrx), diag(k)) * s0 * sqrt(n)
  j    <- if (model == "ct") 3L else 2L
  rho  <- qr.coef(qrx, y[-1L])[j] + sum(Ri[j, ] * th[seq_len(k)])
  se   <- sqrt(sum(Ri[j, ] * (V %*% Ri[j, ])))
  list(stat   = unname((rho - 1) / se),
       rho    = unname(rho),
       kappa  = z$v * (1 - z$p) * s0^2,
       alpha  = z$a,
       beta   = z$b,
       loglik = -nll(th) - n * log(s0) - 0.5 * n * log(2 * pi))
}


# ============================================================
# Internal: distribution of the statistic under the null hypothesis
# ============================================================
## Random walks without breaks and with normal GARCH(1,1) errors; the break
## search and the estimation are repeated in each. The scale of the errors and
## a drift (model "ct") do not matter for the statistic.
#' @keywords internal
#' @noRd
.garchur_null <- function(nsim, N, alpha, beta, breaks, model, trim) {
  burn <- 200L
  M    <- N + burn
  vapply(seq_len(nsim), function(i) {
    z <- stats::rnorm(M)
    if (alpha > 0) {
      h <- 1
      e <- z
      for (t in 2:M) {
        h    <- 1 - alpha - beta + (alpha * z[t - 1L]^2 + beta) * h
        e[t] <- z[t] * sqrt(h)
      }
      z <- e
    }
    y <- cumsum(z[burn + seq_len(N)])
    .garchur_estimate(y, .garchur_find_breaks(y, breaks, model, trim, N),
                      model, N)$stat
  }, numeric(1))
}


#' Print Method for garchur Objects
#'
#' @param x An object of class \code{"garchur"}.
#' @param ... Further arguments passed to or from other methods (unused).
#' @return Invisibly returns \code{x}.
#' @export
print.garchur <- function(x, ...) {
  cat("GARCH Unit Root Test (Narayan and Liu, 2015)\n")
  cat(strrep("-", 60), "\n")
  cat(sprintf("Model        : %s\n",
              if (x$model == "ct") "Constant + Trend" else "Constant"))
  cat(sprintf("Breaks       : %d\n", x$breaks))
  cat(sprintf("Observations : %d\n", x$nobs))
  cat("\nStructural Break Dates (indices):\n")
  for (j in seq_along(x$break_dates))
    cat(sprintf("  TB%d : obs %d\n", j, x$break_dates[j]))
  cat("\nGARCH(1,1) Variance Equation:\n")
  cat(sprintf("  kappa (constant) : %.6f\n", x$kappa))
  cat(sprintf("  alpha (ARCH)     : %.6f\n", x$alpha))
  cat(sprintf("  beta  (GARCH)    : %.6f\n", x$beta))
  cat(sprintf("  alpha+beta       : %.6f\n", x$ab))
  if (!is.na(x$halflife))
    cat(sprintf("  Half-life        : %.2f\n", x$halflife))
  if (!is.na(x$loglik))
    cat(sprintf("  Log-likelihood   : %.4f\n", x$loglik))
  cat("\nUnit Root Test:\n")
  cat(sprintf("  rho              : %.6f\n", x$rho))
  cat(sprintf("  t-statistic      : %.4f\n", x$stat))
  if (x$nsim > 0L) {
    cat(sprintf("  p-value          : %.4f (%d simulations)\n", x$pvalue, x$nsim))
    cat(sprintf("  Critical values  : 1%% = %.4f  5%% = %.4f  10%% = %.4f\n",
                x$cv1, x$cv5, x$cv10))
  }
  cat(sprintf("  Decision         : %s\n", x$decision))
  invisible(x)
}
