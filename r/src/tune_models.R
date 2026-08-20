source("r/src/train_models.R")
source("r/src/evaluate_model.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(purrr)
})

HP_PARAM_COLS <- c("regmult", "classes", "num.trees", "mtry", "min.node.size",
                   "max_depth", "learning_rate", "nrounds")

build_hp_grid <- function(algo, n_predictors) {
  algo <- match.arg(algo, SUPPORTED_ALGOS)

  if (algo == "maxnet") {
    grid <- expand.grid(regmult = c(0.5, 1, 2, 4),
                        classes = c("lq", "lqh", "lqhp"),
                        stringsAsFactors = FALSE)
    purrr::pmap(grid, function(regmult, classes)
      list(regmult = regmult, classes = classes))

  } else if (algo == "ranger") {
    mtry_vals <- sort(unique(pmax(1L, as.integer(
      c(floor(sqrt(n_predictors)), floor(n_predictors / 3))))))
    grid <- expand.grid(num.trees     = c(500L, 1000L),
                        mtry          = mtry_vals,
                        min.node.size = c(1L, 5L, 10L),
                        stringsAsFactors = FALSE)
    purrr::pmap(grid, function(num.trees, mtry, min.node.size)
      list(num.trees = num.trees, mtry = mtry, min.node.size = min.node.size))

  } else {
    grid <- expand.grid(max_depth     = c(3L, 6L),
                        learning_rate = c(0.05, 0.1, 0.3),
                        nrounds       = c(200L, 400L),
                        stringsAsFactors = FALSE)
    purrr::pmap(grid, function(max_depth, learning_rate, nrounds)
      list(max_depth = max_depth, learning_rate = learning_rate, nrounds = nrounds))
  }
}

complexity_rank <- function(algo, hp) {
  algo <- match.arg(algo, SUPPORTED_ALGOS)
  if (algo == "maxnet") {
    cls <- c(lq = 1, lqh = 2, lqhp = 3)[[hp$classes]]
    cls * 10 - hp$regmult
  } else if (algo == "ranger") {
    hp$mtry * 100 + hp$num.trees / 500 - hp$min.node.size
  } else {
    hp$max_depth * 1000 + hp$nrounds
  }
}

score_hp_combo <- function(algo, ds, fold_id, hp, seed = 42) {
  k <- max(fold_id)

  fold_preds <- purrr::map(seq_len(k), function(f) {
    test_mask  <- fold_id == f
    train_mask <- !test_mask
    if (sum(ds$y[train_mask] == 1L) < 5L ||
        length(unique(ds$y[test_mask])) < 2L) {
      return(NULL)
    }
    model_f  <- fit_model(algo,
                          ds$X[train_mask, , drop = FALSE],
                          ds$y[train_mask],
                          hp = hp, seed = seed)
    scores_f <- predict_score(model_f, ds$X[test_mask, , drop = FALSE])
    tibble::tibble(class = ds$y[test_mask], score = scores_f)
  })

  evaluable <- purrr::compact(fold_preds)
  if (length(evaluable) < 2L) return(NA_real_)

  pooled <- dplyr::bind_rows(evaluable)
  if (length(unique(pooled$class)) < 2L) return(NA_real_)

  compute_dual_metrics(pooled$class, pooled$score)$tss
}

tune_hp_for_dataset <- function(algo, ds, fold_id, grid = NULL, seed = 42) {
  if (is.null(grid)) grid <- build_hp_grid(algo, length(ds$predictors))

  tss <- vapply(grid, function(hp) score_hp_combo(algo, ds, fold_id, hp, seed = seed),
                numeric(1))

  scores_table <- purrr::map2_dfr(grid, tss, function(hp, t)
    dplyr::mutate(tibble::as_tibble(hp), tss = t))

  if (all(is.na(tss))) {
    warning("tune_hp_for_dataset: ningún combo evaluable para ", algo,
            "; se usan ALGO_DEFAULTS.")
    return(list(best_hp = ALGO_DEFAULTS[[algo]],
                scores_table = scores_table, best_tss = NA_real_))
  }

  best_tss <- max(tss, na.rm = TRUE)
  cand     <- which(!is.na(tss) & tss == best_tss)
  ranks    <- vapply(cand, function(i) complexity_rank(algo, grid[[i]]), numeric(1))
  best_idx <- cand[which.min(ranks)]

  list(best_hp = grid[[best_idx]], scores_table = scores_table, best_tss = best_tss)
}

hp_to_row <- function(run_id, algorithm, best_hp,
                      best_tss, n_combos, k_internal) {
  get <- function(nm, na_val) if (!is.null(best_hp[[nm]])) best_hp[[nm]] else na_val
  tibble::tibble(
    run_id            = run_id,
    algorithm         = algorithm,
    regmult           = get("regmult",       NA_real_),
    classes           = get("classes",       NA_character_),
    num.trees         = get("num.trees",     NA_integer_),
    mtry              = get("mtry",          NA_integer_),
    min.node.size     = get("min.node.size", NA_integer_),
    max_depth         = get("max_depth",     NA_integer_),
    learning_rate     = get("learning_rate", NA_real_),
    nrounds           = get("nrounds",       NA_integer_),
    best_internal_tss = best_tss,
    n_combos          = n_combos,
    k_internal        = k_internal
  )
}

hp_row_to_list <- function(row) {
  cols <- intersect(HP_PARAM_COLS, names(row))
  vals <- as.list(row[1, cols, drop = FALSE])
  vals[!vapply(vals, function(v) length(v) == 0L || is.na(v), logical(1))]
}
