make_predict_fn <- function(model) {
  if (inherits(model, "maxnet")) {
    function(object, newdata) {
      as.numeric(predict(object, newdata = as.data.frame(newdata),
                         type = "cloglog", clamp = TRUE))
    }

  } else if (inherits(model, "ranger")) {
    if (!requireNamespace("ranger", quietly = TRUE)) {
      stop("make_predict_fn: falta el paquete 'ranger'")
    }
    function(object, newdata) {
      pr <- predict(object, data = as.data.frame(newdata))$predictions
      if (is.matrix(pr)) as.numeric(pr[, "1"]) else as.numeric(pr)
    }

  } else if (inherits(model, "xgb.Booster")) {
    if (!requireNamespace("xgboost", quietly = TRUE)) {
      stop("make_predict_fn: falta el paquete 'xgboost'")
    }
    feats <- model$feature_names
    if (is.null(feats) || length(feats) == 0L) {
      feats <- tryCatch(stats::variable.names(model), error = function(e) NULL)
    }
    if (is.null(feats) || length(feats) == 0L) {
      stop("make_predict_fn: no se pudieron resolver los feature names del ",
           "xgb.Booster; entrenar con una matriz de columnas nombradas")
    }
    function(object, newdata) {
      nd <- as.data.frame(newdata)
      missing <- setdiff(feats, names(nd))
      if (length(missing) > 0) {
        stop("make_predict_fn (xgboost): faltan columnas en newdata: ",
             paste(missing, collapse = ", "))
      }
      m <- as.matrix(nd[, feats, drop = FALSE])
      as.numeric(predict(object, newdata = m))
    }

  } else {
    stop("make_predict_fn: clase de modelo no soportada: ",
         paste(class(model), collapse = "/"))
  }
}

predict_fn <- function(object, newdata) {
  make_predict_fn(object)(object, newdata)
}
