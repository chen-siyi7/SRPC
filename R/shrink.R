#' Regularized LD operator from reference genotypes, several methods
#'
#' Computes a regularized reference LD matrix and its inverse from individual
#' level reference genotypes, supporting the random-matrix clipping used by SRPC
#' and standard competitors requested for comparison: ridge and Ledoit-Wolf
#' linear shrinkage toward the identity. All methods operate on the sample
#' correlation matrix of the standardized genotypes.
#'
#' @param Z0 n0-by-p reference genotype matrix (columns standardized internally).
#' @param method One of "none", "clip", "truncate", "ridge", "ledoitwolf".
#' @param lambda Ridge intensity; if NULL a data-driven default sqrt(p/n0) is used.
#' @return A list with \code{R_reg}, \code{Rinv}, \code{rank}, and method details,
#'   matching the structure used by \code{srpc_ld}.
#' @export
srpc_shrink <- function(Z0, method = c("nlshrink", "clip", "ridge", "ledoitwolf",
                                       "truncate", "none"),
                        lambda = NULL) {
  method <- match.arg(method)
  Z0 <- scale(as.matrix(Z0))
  n0 <- nrow(Z0); p <- ncol(Z0)
  R <- stats::cor(Z0)

  if (method %in% c("clip", "truncate", "none")) {
    ld <- srpc_ld(R, n0, method = method)
    return(ld)
  }

  if (method == "ridge") {
    if (is.null(lambda)) lambda <- sqrt(p / n0)
    R_reg <- R + lambda * diag(p)
    R_reg <- R_reg / (1 + lambda)            # keep unit diagonal
    Rinv <- solve(R_reg)
    return(list(R_reg = R_reg, Rinv = Rinv, rank = p, p = p, n0 = n0,
                method = "ridge", lambda = lambda))
  }

  if (method == "nlshrink") {
    # Ledoit-Wolf (2020) analytical nonlinear shrinkage (p <= n0 case).
    e <- eigen((R + t(R)) / 2, symmetric = TRUE)
    lam <- pmax(e$values, 1e-8)
    cc <- p / n0; h <- n0^(-1/3)
    lam_i <- matrix(lam, p, p); lam_j <- matrix(lam, p, p, byrow = TRUE)
    H <- h * lam_j; x <- (lam_i - lam_j) / H
    ft <- rowMeans((3 / (4 * sqrt(5))) * pmax(1 - x^2 / 5, 0) / H)
    Hf <- (-3 / (10 * pi)) * x +
          (3 / (4 * sqrt(5) * pi)) * (1 - x^2 / 5) *
          log(abs((sqrt(5) - x) / (sqrt(5) + x)))
    edge <- abs(abs(x) - sqrt(5)) < 1e-9
    Hf[edge] <- (-3 / (10 * pi)) * x[edge]
    Hft <- rowMeans(Hf / H)
    d <- lam / ((pi * cc * lam * ft)^2 + (1 - cc - pi * cc * lam * Hft)^2)
    V <- e$vectors
    R_reg <- V %*% (d * t(V))
    Rinv <- V %*% ((1 / d) * t(V))
    return(list(R_reg = R_reg, Rinv = Rinv, values = d, rank = p, p = p,
                n0 = n0, method = "nlshrink"))
  }

  # Ledoit-Wolf (2004) linear shrinkage toward m * I, m = tr(S)/p.
  S <- R                                     # sample correlation
  m <- sum(diag(S)) / p                      # = 1 for a correlation matrix
  d2 <- sum((S - m * diag(p))^2) / p         # normalized Frobenius
  # b2bar = (1/n0^2) sum_k || x_k x_k' - S ||^2, using the identity
  #   ||x x' - S||^2_F = (x'x)^2 - 2 x'S x + ||S||^2_F
  xtx <- rowSums(Z0^2)                       # x_k' x_k
  SX  <- Z0 %*% S                            # n0-by-p, row k = S x_k
  xSx <- rowSums(Z0 * SX)                    # x_k' S x_k
  SF2 <- sum(S^2)                            # ||S||^2_F (unnormalized)
  per_k <- (xtx^2 - 2 * xSx + SF2) / p       # normalized per observation
  b2bar <- sum(per_k) / n0^2
  b2 <- min(b2bar, d2)
  beta <- if (d2 > 0) b2 / d2 else 1         # weight on identity target
  alpha <- 1 - beta
  R_reg <- alpha * S + beta * m * diag(p)
  Rinv <- solve(R_reg)
  list(R_reg = R_reg, Rinv = Rinv, rank = p, p = p, n0 = n0,
       method = "ledoitwolf", shrinkage = beta)
}
