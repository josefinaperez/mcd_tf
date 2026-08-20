suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(pROC)
})

compute_dual_metrics <- function(y, scores) {
  stopifnot(length(y) == length(scores))
  if (length(unique(y)) < 2L) {
    stop("compute_dual_metrics: need both classes (0 and 1) in y.")
  }

  roc_obj <- pROC::roc(
    response  = y,
    predictor = scores,
    levels    = c(0, 1),
    direction = "<",
    quiet     = TRUE
  )

  best <- pROC::coords(
    roc_obj,
    x           = "best",
    best.method = "youden",
    ret         = c("threshold", "sensitivity", "specificity"),
    transpose   = FALSE
  )
  best <- best[1, , drop = FALSE]

  sens <- as.numeric(best$sensitivity)
  spec <- as.numeric(best$specificity)

  tibble(
    threshold_max_tss = as.numeric(best$threshold),
    sensitivity       = sens,
    specificity       = spec,
    tss               = sens + spec - 1,
    fnr               = 1 - sens
  )
}

compute_boyce <- function(scores_pres,
                          scores_bg,
                          n_bins       = 101L,
                          window_width = 0.1) {
  stopifnot(length(scores_pres) > 0, length(scores_bg) > 0,
            window_width > 0, window_width < 1)

  s_min <- min(c(scores_pres, scores_bg), na.rm = TRUE)
  s_max <- max(c(scores_pres, scores_bg), na.rm = TRUE)
  if (!is.finite(s_min) || !is.finite(s_max) || s_max <= s_min) {
    return(NA_real_)
  }

  w <- (s_max - s_min) * window_width
  midpoints <- seq(s_min + w / 2, s_max - w / 2, length.out = n_bins)

  pe <- vapply(midpoints, function(m) {
    lo <- m - w / 2
    hi <- m + w / 2
    fp <- mean(scores_pres >= lo & scores_pres <= hi)
    fb <- mean(scores_bg   >= lo & scores_bg   <= hi)
    if (fb == 0) NA_real_ else fp / fb
  }, numeric(1))

  ok <- is.finite(pe)
  if (sum(ok) < 3L) return(NA_real_)

  suppressWarnings(
    stats::cor(midpoints[ok], pe[ok], method = "spearman")
  )
}

evaluate_run_dir <- function(run_dir) {
  preds_path <- file.path(run_dir, "predictions_test.csv")
  if (!file.exists(preds_path)) {
    stop("evaluate_run_dir: missing predictions_test.csv at ", preds_path)
  }

  preds <- readr::read_csv(preds_path, show_col_types = FALSE)
  required <- c("class", "score")
  missing_cols <- setdiff(required, names(preds))
  if (length(missing_cols) > 0) {
    stop(
      "evaluate_run_dir: predictions_test.csv at ", preds_path,
      " is missing column(s): ", paste(missing_cols, collapse = ", ")
    )
  }

  y <- as.integer(preds$class)
  s <- as.numeric(preds$score)

  dual <- compute_dual_metrics(y = y, scores = s)
  boyce <- compute_boyce(
    scores_pres = s[y == 1L],
    scores_bg   = s[y == 0L]
  )

  dual |> mutate(boyce = boyce)
}
