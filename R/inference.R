#' Reconstruct joint effects from marginal summary statistics
#'
#' Given marginal (single-SNP) association estimates on the standardized scale
#' and a regularized LD object from \code{srpc_ld}, returns the joint
#' (conditional) effect vector, the COJO-style reconstruction.
#'
#' @param b_marg Length-p vector of marginal associations on the standardized
#'   scale, i.e. correlations between the outcome and each SNP. If you have
#'   z-scores and a per-SNP sample size N, pass \code{b_marg = z / sqrt(N)}.
#' @param ld A list returned by \code{srpc_ld}.
#' @return Length-p vector of joint effects.
#' @export
srpc_joint <- function(b_marg, ld) {
  as.numeric(ld$Rinv %*% b_marg)
}

#' Panel-aware calibrated inference for a linear contrast of joint effects
#'
#' Tests a linear functional \eqn{c^\top \beta} of the joint effects using
#' summary statistics and a small reference panel. The variance accounts for
#' the extra sampling variation introduced by estimating LD from a finite
#' panel, generalizing the corrected estimator of Xue, Shen and Pan (2023,
#' JASA, eq. 15) to a regularized LD operator.
#'
#' Three standard errors are returned so the user can see the trade-off:
#' \code{se_naive} ignores the panel (the usual, anti-conservative choice),
#' \code{se_corrected} adds the panel term, and the reported \code{se} is the
#' panel-corrected SE for the regularized estimator actually used.
#'
#' @param contrast Length-p vector \code{c}. For a single joint effect use a
#'   unit vector; for a TWAS-style test use the expression-prediction weights.
#' @param b_marg Marginal associations on the standardized scale (see
#'   \code{srpc_joint}).
#' @param ld A list returned by \code{srpc_ld}.
#' @param N The outcome GWAS sample size.
#' @param sigma2 Residual variance of the standardized outcome. If NULL it is
#'   estimated from the summary statistics as \eqn{1 - \beta^\top b_{marg}}.
#' @return A list with the estimate, standard errors, z statistic and p-value.
#' @export
srpc_test <- function(contrast, b_marg, ld, N, sigma2 = NULL) {
  c_vec <- as.numeric(contrast)
  beta <- srpc_joint(b_marg, ld)
  est <- sum(c_vec * beta)

  signal <- as.numeric(t(beta) %*% ld$R_reg %*% beta)   # beta' R beta
  if (is.null(sigma2)) {
    sigma2 <- 1 - sum(beta * b_marg)
    sigma2 <- max(sigma2, 1e-6)
  }

  quad <- as.numeric(t(c_vec) %*% ld$Rinv %*% c_vec)     # c' Rinv c
  n0 <- ld$n0

  base_var <- (sigma2 / N) * quad
  panel_var <- (1 / N + 1 / n0) * signal * quad
  corrected_var <- base_var + panel_var

  se_naive <- sqrt(max(base_var, 0))
  se <- sqrt(max(corrected_var, 0))
  z <- est / se
  pval <- 2 * stats::pnorm(-abs(z))

  list(estimate = est,
       se = se,
       se_naive = se_naive,
       z = z,
       p.value = pval,
       signal = signal,
       sigma2 = sigma2,
       rank = ld$rank,
       method = ld$method)
}
