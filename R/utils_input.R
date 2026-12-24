#' Contiguous finite part of a series
#'
#' Missing values at the start or the end are removed with a message; inside
#' the series they are an error, because the tests use consecutive lags.
#' @keywords internal
#' @noRd
.ur_series <- function(y, name = "y") {
  bad <- !is.finite(y)
  if (!any(bad)) return(y)
  if (all(bad)) stop("'", name, "' has no finite value.", call. = FALSE)
  ok <- which(!bad)
  inside <- which(bad)
  inside <- inside[inside > min(ok) & inside < max(ok)]
  if (length(inside)) {
    stop(sprintf("'%s' has %d missing or infinite value(s) inside the series (position(s) %s). The test needs consecutive observations.",
                 name, length(inside), paste(utils::head(inside, 10L), collapse = ", ")),
         call. = FALSE)
  }
  message(sum(bad), " missing value(s) at the start or end of '", name, "' were removed.")
  y[!bad]
}
