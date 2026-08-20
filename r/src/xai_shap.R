suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggbeeswarm)
  library(patchwork)
  library(fastshap)
})

compute_shap <- function(model, X_explain, X_background,
                         pred_fn = predict_fn, nsim = 100) {
  stopifnot(identical(sort(names(X_explain)), sort(names(X_background))))
  set.seed(42)
  shap <- fastshap::explain(
    object       = model,
    X            = as.data.frame(X_background),
    pred_wrapper = pred_fn,
    nsim         = nsim,
    newdata      = as.data.frame(X_explain)
  )
  tibble::as_tibble(as.data.frame(unclass(shap)))
}

importance_from_shap <- function(shap_df) {
  shap_df |>
    tidyr::pivot_longer(everything(),
                        names_to = "variable",
                        values_to = "shap_value") |>
    dplyr::group_by(variable) |>
    dplyr::summarise(mean_abs_shap = mean(abs(shap_value)), .groups = "drop") |>
    dplyr::arrange(dplyr::desc(mean_abs_shap)) |>
    dplyr::mutate(rank = dplyr::row_number())
}

pretty_var <- function(x) gsub("wc2[._]1[._]2[._]5m[._]", "", x)

add_model_title <- function(p, model_label) {
  if (is.null(model_label)) return(p)
  p + patchwork::plot_annotation(
    title = model_label,
    theme = ggplot2::theme(plot.title = ggplot2::element_text(
      size = 14, face = "bold", hjust = 0.5)))
}

plot_shap_summary <- function(shap_df, X_explain, importance, run_id, model_label = NULL) {
  importance <- dplyr::mutate(importance, variable = pretty_var(variable))
  p_bar <- importance |>
    ggplot(aes(x = stats::reorder(variable, mean_abs_shap),
               y = mean_abs_shap)) +
    geom_col() +
    coord_flip() +
    labs(x = NULL, y = "|SHAP| medio",
         title = "Importancia global") +
    theme_minimal(base_size = 9)

  shap_long <- shap_df |>
    dplyr::mutate(.row = dplyr::row_number()) |>
    tidyr::pivot_longer(-".row", names_to = "variable",
                        values_to = "shap_value") |>
    dplyr::mutate(variable = pretty_var(variable))

  feat_long <- X_explain |>
    dplyr::as_tibble() |>
    dplyr::mutate(.row = dplyr::row_number()) |>
    tidyr::pivot_longer(-".row", names_to = "variable",
                        values_to = "feature_value") |>
    dplyr::mutate(variable = pretty_var(variable)) |>
    dplyr::group_by(variable) |>
    dplyr::mutate(feature_scaled = (feature_value - min(feature_value)) /
                                   (max(feature_value) - min(feature_value) + 1e-12)) |>
    dplyr::ungroup()

  bee_df <- dplyr::inner_join(shap_long, feat_long,
                              by = c(".row", "variable"))

  var_order <- importance$variable

  p_bee <- bee_df |>
    dplyr::mutate(variable = factor(variable, levels = rev(var_order))) |>
    ggplot(aes(x = shap_value, y = variable, color = feature_scaled)) +
    ggbeeswarm::geom_quasirandom(groupOnX = FALSE, size = 0.6, alpha = 0.7) +
    scale_color_gradient(low = "#3b4cc0", high = "#b40426",
                         name = "Feature\n(escalado)") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    labs(x = "Valor SHAP", y = NULL,
         title = "Distribución de contribuciones") +
    theme_minimal(base_size = 9) +
    theme(legend.position = "right")

  add_model_title(p_bar | p_bee, model_label)
}

select_local_points <- function(predictions_test, ds_model_ready,
                                 env_stack, critical_points, model) {
  pred_cols <- setdiff(names(ds_model_ready), c("class", "decimalLongitude", "decimalLatitude"))

  pres_feat <- ds_model_ready |>
    dplyr::rename(lon = decimalLongitude, lat = decimalLatitude) |>
    dplyr::select(lon, lat, dplyr::all_of(pred_cols))

  pres_pool <- predictions_test |>
    dplyr::filter(class == 1) |>
    dplyr::rename(lon = decimalLongitude, lat = decimalLatitude,
                  class_observed = class) |>
    dplyr::inner_join(pres_feat, by = c("lon", "lat")) |>
    dplyr::distinct(lon, lat, .keep_all = TRUE) |>
    dplyr::arrange(dplyr::desc(score))

  n_pres <- nrow(pres_pool)
  if (n_pres < 2) {
    stop("select_local_points: faltan presencias con features (", n_pres, ")")
  }

  set.seed(42)
  high_idx <- sample(seq_len(max(1, ceiling(n_pres * 0.2))), size = 1)
  low_idx  <- sample(seq(n_pres - ceiling(n_pres * 0.2) + 1, n_pres), size = 1)

  high_pres <- pres_pool[high_idx, ] |>
    dplyr::mutate(point_id = paste0("pres_high_", dplyr::row_number()),
                  origin   = "presencia_score_alto")
  low_pres <- pres_pool[low_idx, ] |>
    dplyr::mutate(point_id = paste0("pres_low_", dplyr::row_number()),
                  origin   = "presencia_score_bajo")

  pres_sel <- dplyr::bind_rows(high_pres, low_pres)

  crit_xy   <- as.matrix(critical_points[, c("lon", "lat")])
  crit_vals <- terra::extract(env_stack, crit_xy)
  crit_df <- tibble::tibble(
    point_id       = critical_points$point_id,
    lon            = critical_points$lon,
    lat            = critical_points$lat,
    score          = NA_real_,
    origin         = paste0("raster_", critical_points$region),
    class_observed = NA_integer_
  ) |>
    dplyr::bind_cols(tibble::as_tibble(crit_vals))

  missing_cols <- setdiff(pred_cols, names(crit_df))
  if (length(missing_cols) > 0) {
    stop("select_local_points: faltan columnas tras extract: ",
         paste(missing_cols, collapse = ", "))
  }

  predict_fn <- make_predict_fn(model)
  crit_ok <- stats::complete.cases(crit_df[, pred_cols, drop = FALSE])
  if (any(crit_ok)) {
    crit_df$score[crit_ok] <- predict_fn(
      model, as.data.frame(crit_df[crit_ok, pred_cols, drop = FALSE]))
  }

  out <- dplyr::bind_rows(
    pres_sel |> dplyr::select(point_id, lon, lat, score, origin,
                              class_observed, dplyr::all_of(pred_cols)),
    crit_df  |> dplyr::select(point_id, lon, lat, score, origin,
                              class_observed, dplyr::all_of(pred_cols))
  )

  n_before <- nrow(out)
  out <- out |>
    dplyr::filter(!dplyr::if_any(dplyr::all_of(pred_cols), is.na))
  n_dropped <- n_before - nrow(out)
  if (n_dropped > 0) {
    warning("select_local_points: ", n_dropped, " punto(s) diagnóstico(s) en celdas NA ",
            "descartado(s) (features incompletas).")
  }

  out
}

geocode_provincia <- function(meta) {
  shp <- "data/shp/argentina/gadm41_ARG_1.shp"
  if (!requireNamespace("sf", quietly = TRUE) || !file.exists(shp)) {
    return(rep(NA_character_, nrow(meta)))
  }
  prov <- sf::st_read(shp, quiet = TRUE)
  pts  <- sf::st_transform(
    sf::st_as_sf(meta, coords = c("lon", "lat"), crs = 4326),
    sf::st_crs(prov))
  idx  <- sf::st_within(pts, prov)
  vapply(idx, function(i) if (length(i)) prov$NAME_1[i[1]] else NA_character_,
         character(1))
}

plot_shap_local_panel <- function(shap_local_df, points, run_id, model_label = NULL) {
  shap_long <- shap_local_df |>
    tidyr::pivot_longer(-"point_id", names_to = "feature",
                        values_to = "shap_value") |>
    dplyr::mutate(feature = pretty_var(feature))

  meta_cols <- c("point_id", "lon", "lat", "score", "origin", "class_observed")
  fmt_val   <- function(v) sub("\\.", ",", trimws(formatC(v, format = "fg", digits = 3)))
  feat_long <- points |>
    dplyr::select(point_id, dplyr::all_of(setdiff(names(points), meta_cols))) |>
    tidyr::pivot_longer(-"point_id", names_to = "feature",
                        values_to = "feature_value") |>
    dplyr::mutate(feature = pretty_var(feature))

  shap_long <- shap_long |>
    dplyr::left_join(feat_long, by = c("point_id", "feature")) |>
    dplyr::mutate(label = paste0(feature, " = ", fmt_val(feature_value)))

  meta <- points |> dplyr::select(point_id, origin, score, lon, lat)
  meta$provincia <- geocode_provincia(meta)

  make_subplot <- function(pid) {
    sub <- shap_long |> dplyr::filter(point_id == pid)
    m   <- meta      |> dplyr::filter(point_id == pid)
    titlestr <- if (grepl("^raster_", m$origin)) {
      reg <- sub("^raster_", "", m$origin)
      sc  <- if (!is.na(m$score))
               sprintf(" (idoneidad %s)", sub("\\.", ",", sprintf("%.2f", m$score)))
             else ""
      sprintf("%s\npunto diagnóstico%s", reg, sc)
    } else {
      tipo <- if (grepl("alto", m$origin)) "bien predicha" else "mal predicha"
      loc  <- if (!is.na(m$provincia)) m$provincia
              else sprintf("(%.1f, %.1f)", m$lon, m$lat)
      sprintf("%s\n%s (score %s)", loc, tipo,
              sub("\\.", ",", sprintf("%.2f", m$score)))
    }
    sub |>
      dplyr::mutate(sign = ifelse(shap_value >= 0, "presence", "background")) |>
      ggplot(aes(x = stats::reorder(label, shap_value),
                 y = shap_value, fill = sign)) +
      geom_col() +
      coord_flip() +
      scale_fill_manual(values = c(presence = "#2ca02c",
                                   background = "#d62728"),
                        guide = "none") +
      labs(x = NULL, y = "contribución SHAP",
           title = titlestr) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(size = 11))
  }

  plots <- lapply(points$point_id, make_subplot)
  add_model_title(patchwork::wrap_plots(plots, ncol = 2), model_label)
}
