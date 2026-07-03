#' Random-matrix regularization of a reference-panel LD matrix
#'
#' Denoises a reference-panel correlation (LD) matrix estimated from a small
#' number of individuals. Eigenvalues that fall below the Marchenko-Pastur
#' edge implied by the block's own dimension-to-sample ratio are treated as
#' sampling noise. They are either clipped to the bulk mean (keeping the
#' matrix full rank and invertible) or truncated (a low-rank projection).
#'
#' The point of the regularization is not the matrix itself but its inverse:
#' inverting a small-panel LD matrix amplifies sampling noise on the smallest
#' eigenvalues, and those directions carry almost no information about the
#' effects. Removing them removes most of the variance at little cost in signal.
#'
#' @param R A p-by-p symmetric reference-panel correlation matrix.
#' @param n0 The reference-panel sample size used to estimate \code{R}.
#' @param method "clip" (default) replaces noise eigenvalues with the bulk
#'   mean; "truncate" projects onto the signal subspace; "none" returns
#'   \code{R} unchanged (for comparison against the naive analysis).
#' @param ridge Optional small ridge added to all eigenvalues for numerical
#'   stability. Default 0.
#'
#' @return A list with the regularized matrix \code{R_reg}, its (pseudo-)inverse
#'   \code{Rinv}, the eigenvalues \code{values}, the MP edge \code{edge}, the
#'   number of retained signal directions \code{rank}, and the estimated bulk
#'   noise level \code{noise_var}.
#' @export
srpc_ld <- function(R, n0, method = c("clip", "truncate", "none"), ridge = 0) {
  method <- match.arg(method)
  R <- as.matrix(R)
  p <- nrow(R)
  if (ncol(R) != p) stop("R must be square.")
  if (n0 <= 0) stop("n0 must be positive.")

  eig <- eigen((R + t(R)) / 2, symmetric = TRUE)
  vals <- eig$values
  vecs <- eig$vectors
  vals[vals < 0] <- 0  # numerical floor; LD matrices are PSD

  q <- p / n0

  if (method == "none") {
    edge <- NA_real_
    noise_var <- NA_real_
    keep <- rep(TRUE, p)
    vals_reg <- vals + ridge
  } else {
    # Iteratively estimate the bulk noise level and the MP upper edge.
    # Eigenvalues above the edge are signal; the rest are noise.
    noise_var <- mean(vals)
    edge <- noise_var * (1 + sqrt(q))^2
    for (it in 1:50) {
      keep <- vals > edge
      if (!any(keep)) keep <- which.max(vals) == seq_len(p)
      nv_new <- if (all(keep)) noise_var else mean(vals[!keep])
      edge_new <- nv_new * (1 + sqrt(q))^2
      if (abs(edge_new - edge) < 1e-10 * (abs(edge) + 1e-10)) {
        noise_var <- nv_new; edge <- edge_new; break
      }
      noise_var <- nv_new; edge <- edge_new
    }
    keep <- vals > edge

    if (method == "clip") {
      bulk_mean <- if (all(keep)) noise_var else mean(vals[!keep])
      vals_reg <- vals
      vals_reg[!keep] <- bulk_mean
      vals_reg <- vals_reg + ridge
    } else { # truncate
      vals_reg <- vals + ridge
      vals_reg[!keep] <- 0
    }
  }

  R_reg <- vecs %*% diag(vals_reg, p) %*% t(vecs)
  inv_diag <- ifelse(vals_reg > 0, 1 / vals_reg, 0)
  Rinv <- vecs %*% diag(inv_diag, p) %*% t(vecs)

  list(R_reg = (R_reg + t(R_reg)) / 2,
       Rinv = (Rinv + t(Rinv)) / 2,
       values = vals,
       values_reg = vals_reg,
       edge = edge,
       rank = sum(keep),
       p = p, n0 = n0,
       noise_var = noise_var,
       method = method)
}
