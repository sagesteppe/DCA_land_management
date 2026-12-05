#' Replicate selection for the hold-out prediction tables
#'
#' Keeps a fixed number of seeds per configuration so that every P:A ratio contributes the same
#' number of replicates to the cross-model summaries (Appendices 1, 3 and the AOA comparison).
#'
#' Seeds 5001-5003 are dropped: that replicate set has no AOA (DI) rows, and is not part of the
#' current design. Within each (resolution, design, P:A ratio) the \code{n} lowest remaining seeds
#' are kept, so the selection is deterministic. Raise \code{n} (e.g. to 10) once all ratios have
#' that many replicates; ratios with fewer than \code{n} keep what they have.
#'
#' @param dt A data.frame (or data.table) with columns \code{model}, \code{seed}, \code{resolution}, \code{design}.
#' @param n Replicates per configuration.
#' @return \code{dt} restricted to the selected seeds.
select_replicates <- function(dt, n = N_REP) {
  pa  <- as.numeric(sub(".*PA1:([0-9.]+)DO.*", "\\1", dt$model))
  key <- paste(dt$resolution, dt$design, pa)
  seeds <- unique(data.frame(key = key, seed = dt$seed))
  seeds <- seeds[seeds$seed >= 5101L, ]
  seeds <- seeds[order(seeds$key, seeds$seed), ]
  seeds <- seeds[ave(seeds$seed, seeds$key, FUN = seq_along) <= n, ]
  dt[paste(key, dt$seed) %in% paste(seeds$key, seeds$seed), ]
}

N_REP <- 9L   # replicates per P:A ratio; 10 once the 1:35-1:50 models finish
