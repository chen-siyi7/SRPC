#' Empirical genome-wide recalibration of test statistics
#'
#' The panel-aware variance is a finite-sample approximation that tends to err
#' on the safe side, leaving some power on the table. When many tests are run
#' genome-wide, the realized null distribution can be used to recalibrate the
#' statistics, tightening the variance toward the truth while still controlling
#' type-I error. This is a genomic-control style scaling: it divides the
#' squared statistics by an inflation factor estimated from the bulk of the
#' distribution, which is dominated by the null.
#'
#' Use with care: if a large fraction of tests are truly non-null, the
#' inflation factor absorbs real signal and the recalibration becomes
#' conservative rather than liberal. It is intended for the common case of a
#' sparse set of true effects among many tests.
#'
#' @param z A vector of z statistics from \code{srpc_test} across many units.
#' @param trim Fraction trimmed from each tail before estimating the inflation
#'   factor, to reduce the influence of true signals. Default 0.
#' @return A list with the inflation factor \code{lambda}, the recalibrated
#'   z statistics \code{z_cal} and two-sided p-values \code{p_cal}.
#' @export
srpc_calibrate <- function(z, trim = 0) {
  z <- z[is.finite(z)]
  chisq <- z^2
  if (trim > 0) {
    qs <- stats::quantile(chisq, c(trim, 1 - trim))
    keep <- chisq >= qs[1] & chisq <= qs[2]
  } else {
    keep <- rep(TRUE, length(chisq))
  }
  lambda <- stats::median(chisq[keep]) / stats::qchisq(0.5, df = 1)
  lambda <- max(lambda, 1e-8)
  z_cal <- z / sqrt(lambda)
  p_cal <- 2 * stats::pnorm(-abs(z_cal))
  list(lambda = lambda, z_cal = z_cal, p_cal = p_cal)
}
