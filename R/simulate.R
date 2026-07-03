#' Simulate summary statistics and a reference panel
#'
#' Generates data for validating panel-aware inference: a population LD matrix,
#' a finite reference panel drawn from it, and marginal GWAS associations for a
#' given joint effect vector. Genotypes are drawn from a multivariate normal,
#' matching the Wishart approximation used in the variance derivation; real SNP
#' genotypes are discrete, which the package documentation notes.
#'
#' @param Sigma Population p-by-p LD (correlation) matrix.
#' @param beta Length-p joint effect vector on the standardized scale.
#' @param N Outcome GWAS sample size.
#' @param n0 Reference-panel sample size.
#' @param sigma2 Residual variance of the standardized outcome (default 1).
#' @return A list with \code{b_marg} (marginal associations), \code{R_hat}
#'   (reference-panel correlation matrix) and \code{Sigma}.
#' @export
srpc_simulate <- function(Sigma, beta, N, n0, sigma2 = 1) {
  p <- nrow(Sigma)
  L <- chol(Sigma)  # upper triangular, Sigma = L' L

  # Reference panel: n0 individuals ~ N(0, Sigma), sample correlation.
  Z0 <- matrix(stats::rnorm(n0 * p), n0, p) %*% L
  R_hat <- stats::cor(Z0)

  # Population marginal associations m = Sigma %*% beta (standardized outcome).
  m <- as.numeric(Sigma %*% beta)
  # GWAS marginal estimates: Cov(b_marg) ~ (sigma2 / N) Sigma.
  noise <- as.numeric(t(L) %*% stats::rnorm(p)) * sqrt(sigma2 / N)
  b_marg <- m + noise

  list(b_marg = b_marg, R_hat = R_hat, Sigma = Sigma, beta = beta,
       N = N, n0 = n0)
}

#' AR(1) correlation matrix
#'
#' Convenience builder for a first-order autoregressive LD structure, a common
#' stylized model for a cis-region. The spectrum has a long tail of small
#' eigenvalues at high rho, which is the regime where small-panel inversion
#' hurts most.
#'
#' @param p Number of SNPs.
#' @param rho Adjacent-SNP correlation.
#' @return A p-by-p correlation matrix.
#' @export
srpc_ar1 <- function(p, rho = 0.7) {
  rho^abs(outer(seq_len(p), seq_len(p), "-"))
}
