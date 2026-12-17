#' Benjamini & Bogomolov (2014) selective-inference adjustment
#' using external screening p-values (e.g., F-test p-values)
#'
#' The procedure at level `a` has two steps. Families are selected by applying
#' BH to `p_screen` at `a`. Within each of the `R` selected families, out of `m`
#' tested, BH is applied at the reduced level `a * R / m`.
#'
#' The adjusted p-value of a hypothesis is the smallest level `a` at which these
#' two steps reject it. Compare `adj_p` with any FDR level: `adj_p <= alpha`
#' gives exactly the rejections of the procedure run at `alpha`. `adj_p` does
#' not depend on the `alpha` argument, and every family with a screening p-value
#' has values, including those not selected at `alpha`, for which `adj_p`
#' exceeds `alpha`.
#'
#' @param mtx_p     Matrix of raw p-values (families x hypotheses). `NA`
#'   p-values are left out of the within-family adjustment and returned as `NA`.
#' @param p_screen  Vector of screening p-values (one per family). Families with
#'   an `NA` screening p-value are treated as not tested: they do not count
#'   towards `m` and their `adj_p` values are `NA`.
#' @param alpha     FDR level used to report `selected` and `alpha_star`
#'
#' @return A list with:
#'   - adj_p: matrix of adjusted p-values, with the dimensions of `mtx_p`
#'   - selected: integer indices of the families selected at `alpha`. Use this
#'     to tell families which failed screening from those which were screened in
#'     but have no rejected hypotheses
#'   - alpha_star: the within-family level at `alpha`, `alpha * R / m`
#' @export
#' @examples
#' mtx_p <- matrix(c(0.001, 0.02, 0.4, 0.6), nrow = 2,
#'                 dimnames = list(c("f1", "f2"), c("h1", "h2")))
#' p_screen <- c(f1 = 0.001, f2 = 0.5)
#' res <- bb2014(mtx_p, p_screen)
#' res$adj_p <= 0.05
bb2014 <- function(mtx_p, p_screen, alpha = 0.05) {

  # ---- Basic validation ----
  if (!is.matrix(mtx_p))
    stop("mtx_p must be a matrix of hypothesis-level p-values.")

  if (length(p_screen) != nrow(mtx_p))
    stop("p_screen must have the same length as the number of families (nrow(mtx_p)).")

  if (!is.numeric(p_screen) || any(p_screen < 0 | p_screen > 1, na.rm = TRUE))
    stop("p_screen must be valid p-values.")

  # ---- Name requirement ----
  if (is.null(rownames(mtx_p)) || is.null(names(p_screen))) {
    stop("Both mtx_p rownames and names(p_screen) must be provided.")
  }

  # Names must match exactly and in order
  if (!identical(rownames(mtx_p), names(p_screen))) {
    stop("Row names of mtx_p and names(p_screen) must be identical and in the same order.")
  }

  # ---- Selection step ----
  s <- p.adjust(p_screen, method = "BH")
  tested <- !is.na(s)
  m <- sum(tested)
  sel_fam <- which(s <= alpha)

  # ---- Within-family BH ----
  b <- mtx_p
  storage.mode(b) <- "double"
  for (i in seq_len(nrow(b))) {
    b[i, ] <- p.adjust(mtx_p[i, ], method = "BH")
  }

  # ---- Smallest level at which each hypothesis is rejected ----
  # For a in [s_sorted[k], s_sorted[k + 1]), k families are selected, so
  # hypothesis ij is rejected for some a in that interval if
  # b[i, j] * m / k < s_sorted[k + 1], i.e. b[i, j] < threshold[k]. threshold is
  # non-decreasing in k, so the first such k is found by findInterval, subject to
  # k being large enough for family i to be selected.
  s_sorted <- sort(s)
  threshold <- c(s_sorted[-1], Inf) * seq_len(m) / m
  first_selected <- rank(s, na.last = "keep", ties.method = "max")

  adj_mat <- b
  adj_mat[] <- NA_real_
  obs <- which(!is.na(b) & tested[row(b)])
  k <- pmax(findInterval(b[obs], threshold) + 1L, first_selected[row(b)[obs]])
  # b * m / k can land one ulp above the level at which b <= a * k / m holds
  # (b = 0.07, k / m = 0.7, a = 0.1), so take the value rounded to 15
  # significant figures where it satisfies that comparison
  within <- b[obs] * m / k
  rounded <- signif(within, 15)
  use_rounded <- b[obs] <= rounded * k / m
  within[use_rounded] <- rounded[use_rounded]

  adj_mat[obs] <- pmin(pmax(s_sorted[k], within), 1)

  list(
    adj_p = adj_mat,
    selected = sel_fam,
    alpha_star = if (m > 0) alpha * length(sel_fam) / m else 0
  )
}
