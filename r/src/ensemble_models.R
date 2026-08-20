stratified_bootstrap_indices <- function(y, seed) {
  set.seed(seed)
  classes <- sort(unique(y))
  idx <- lapply(classes, function(cl) {
    pool <- which(y == cl)
    sample(pool, size = length(pool), replace = TRUE)
  })
  unlist(idx, use.names = FALSE)
}

fit_ensemble_member <- function(algo, X, y, hp = list(), seed = 42) {
  idx <- stratified_bootstrap_indices(y, seed = seed)
  Xb  <- X[idx, , drop = FALSE]
  yb  <- y[idx]
  fit_model(algo, Xb, yb, hp = hp, seed = seed)
}
