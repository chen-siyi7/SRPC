#' Panel-aware calibrated inference with a reference-panel bootstrap
#'
#' Tests a linear contrast \eqn{c^\top\theta} of the joint effects using
#' summary statistics and an individual-level reference panel, with a variance
#' that is validated against the Monte Carlo sampling distribution rather than
#' assumed. The total variance combines two independent sources:
#' \deqn{\mathrm{Var}(\hat t) = \underbrace{\frac{\hat\sigma^2}{N}\,
#'   c^\top \tilde R^{-1} R\, \tilde R^{-1} c}_{\text{GWAS sampling, given panel}}
#'   + \underbrace{\widehat{\mathrm{Var}}_{\mathrm{boot}}(c^\top \tilde R^{*-1} b)}_{\text{panel}} ,}
#' where the first term is the sandwich form for the regularized operator
#' (the raw panel correlation \eqn{R} is the plug-in for the population LD) and
#' the second is estimated by resampling reference individuals. The naive
#' simplification \eqn{c^\top \tilde R^{-1} c} is valid only when
#' \eqn{\tilde R^{-1}=\Sigma^{-1}} and is not used here.
#'
#' The function also reports the regularized estimand shift, the bias
#' \eqn{c^\top(\tilde R^{-1}R - I)\hat\theta_{\mathrm{raw}}} relative to the
#' unregularized reconstruction, so the user can see whether the contrast loads
#' on heavily shrunk directions.
#'
#' @param contrast Length-p contrast vector \code{c}.
#' @param b_marg Marginal associations on the standardized scale.
#' @param Z0 The n0-by-p individual-level reference-panel genotype matrix
#'   (columns will be standardized internally).
#' @param N Outcome GWAS sample size.
#' @param method LD regularization passed to \code{srpc_ld} ("clip", "truncate",
#'   or "none").
#' @param B Number of reference-panel bootstrap resamples (default 200).
#' @param sigma2 Residual variance; if NULL estimated as \eqn{1-\hat\theta^\top b}.
#' @return A list with the estimate, total SE and its two components, the
#'   estimand-shift bias, z statistic and p-value.
#' @export
srpc_gene <- function(contrast, b_marg, Z0, N,
                      method = "nlshrink", B = 200, sigma2 = NULL) {
  c_vec <- as.numeric(contrast)
  Z0 <- scale(as.matrix(Z0))
  n0 <- nrow(Z0)
  R <- stats::cor(Z0)

  ld <- srpc_shrink(Z0, method = method)
  Ainv <- ld$Rinv
  theta <- as.numeric(Ainv %*% b_marg)
  est <- sum(c_vec * theta)

  if (is.null(sigma2)) sigma2 <- max(1 - sum(theta * b_marg), 1e-6)

  # GWAS sampling term, sandwich form (raw R as plug-in for Sigma)
  sand <- as.numeric(t(c_vec) %*% Ainv %*% R %*% Ainv %*% c_vec)
  var_gwas <- (sigma2 / N) * sand

  # reference-panel term by bootstrap (hold b fixed, resample panel rows)
  tb <- numeric(B)
  for (k in seq_len(B)) {
    Zb <- Z0[sample(n0, n0, replace = TRUE), , drop = FALSE]
    Ab <- srpc_shrink(Zb, method = method)$Rinv
    tb[k] <- sum(c_vec * (Ab %*% b_marg))
  }
  var_panel <- stats::var(tb)

  se <- sqrt(max(var_gwas + var_panel, 0))
  z <- est / se
  pval <- 2 * stats::pnorm(-abs(z))

  # estimand-shift bias relative to the unregularized reconstruction
  theta_raw <- tryCatch(as.numeric(solve(R, b_marg)), error = function(e) rep(NA, length(b_marg)))
  bias_shift <- sum(c_vec * (theta - theta_raw))

  list(estimate = est, se = se,
       se_gwas = sqrt(var_gwas), se_panel = sqrt(var_panel),
       bias_shift = bias_shift,
       z = z, p.value = pval, rank = ld$rank, method = method)
}
