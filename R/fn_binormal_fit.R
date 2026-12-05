#' Anchor an equal-variance binormal ROC to a model's own PR-AUC
#'
#' The summary route reconstructs a decision curve from a reported PR-AUC alone. This helper
#' does the anchoring for one set of hold-out predictions: it computes the evaluation-set
#' prevalence and the pointwise PR-AUC at that prevalence, then solves for the binormal
#' separation \code{mu} whose PR-AUC matches it (\code{lsed::ap_binormal()}).
#'
#' @param truth Binary (0/1) observed outcomes.
#' @param prob Predicted probabilities, same length as \code{truth}.
#' @param grid Integration grid passed to \code{ap_binormal()}.
#' @param min_n Smallest evaluation set that is considered usable.
#' @return \code{NULL} when the set is unusable (one class only, or fewer than \code{min_n}
#'   points); otherwise a one-row tibble with \code{n}, \code{prev_holdout}, \code{pr_auc} and
#'   \code{mu} (\code{NA} if the root-finder fails).
fit_binormal_mu <- function(truth, prob, grid = 3000, min_n = 30) {
  if (length(unique(truth)) < 2 || length(truth) < min_n) return(NULL)

  pih <- mean(truth)
  pr  <- ap_pointwise(truth, prob, pih)
  mu  <- tryCatch(
    uniroot(function(m) ap_binormal(m, pih, grid = grid) - pr, c(1e-3, 8))$root,
    error = function(e) NA_real_
    )

  tibble::tibble(n = length(truth), prev_holdout = pih, pr_auc = pr, mu = mu)
}
