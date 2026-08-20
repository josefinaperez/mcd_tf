suppressPackageStartupMessages({
  library(sf)
  library(spdep)
  library(tibble)
})

AEA_ARGENTINA <- paste0(
  "+proj=aea +lat_1=-5 +lat_2=-42 +lat_0=-32 +lon_0=-60 ",
  "+datum=WGS84 +units=m +no_defs"
)

compute_residuals <- function(class, score) {
  stopifnot(length(class) == length(score))
  class <- as.numeric(class)
  if (!all(class %in% c(0, 1))) {
    stop("compute_residuals: 'class' debe ser binaria (0/1).")
  }
  class - as.numeric(score)
}

project_coords_aea <- function(lon, lat) {
  stopifnot(length(lon) == length(lat))
  pts <- sf::st_as_sf(
    data.frame(lon = lon, lat = lat),
    coords = c("lon", "lat"),
    crs    = 4326
  )
  pts <- sf::st_transform(pts, AEA_ARGENTINA)
  sf::st_coordinates(pts)
}

build_knn_listw <- function(coords_m, k = 8) {
  coords_m <- as.matrix(coords_m)
  n <- nrow(coords_m)
  stopifnot(ncol(coords_m) == 2, k >= 1, k < n)
  knn <- spdep::knearneigh(coords_m, k = k)
  nb  <- spdep::knn2nb(knn)
  spdep::nb2listw(nb, style = "W")
}

moran_test_residuals <- function(residuals, listw, nsim = 999, k = NA_integer_) {
  stopifnot(length(residuals) == length(listw$neighbours))
  mc <- spdep::moran.mc(
    x           = residuals,
    listw       = listw,
    nsim        = nsim,
    alternative = "greater",
    zero.policy = TRUE
  )
  n <- length(residuals)
  tibble::tibble(
    moran_i     = as.numeric(mc$statistic),
    expectation = -1 / (n - 1),
    sd          = stats::sd(mc$res),
    p_value     = as.numeric(mc$p.value),
    n           = n,
    k           = as.integer(k),
    nsim        = as.integer(nsim),
    alternative = "greater"
  )
}

residual_distance_correlogram <- function(coords_m,
                                          residuals,
                                          breaks = seq(0, 500e3, by = 50e3),
                                          nsim   = 499) {
  coords_m <- as.matrix(coords_m)
  stopifnot(ncol(coords_m) == 2,
            length(residuals) == nrow(coords_m),
            length(breaks) >= 2,
            all(diff(breaks) > 0))

  n_bands <- length(breaks) - 1L
  rows <- vector("list", n_bands)

  for (i in seq_len(n_bands)) {
    lo <- breaks[i]
    hi <- breaks[i + 1]
    nb <- tryCatch(
      spdep::dnearneigh(coords_m, d1 = lo, d2 = hi),
      error = function(e) NULL
    )

    n_links <- if (is.null(nb)) 0L else sum(spdep::card(nb))
    moran_i <- NA_real_
    p_value <- NA_real_

    if (!is.null(nb) && n_links > 0L) {
      listw <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)
      mc <- tryCatch(
        spdep::moran.mc(residuals, listw, nsim = nsim,
                        alternative = "greater", zero.policy = TRUE),
        error = function(e) NULL
      )
      if (!is.null(mc)) {
        moran_i <- as.numeric(mc$statistic)
        p_value <- as.numeric(mc$p.value)
      }
    }

    rows[[i]] <- tibble::tibble(
      dist_lo  = lo,
      dist_hi  = hi,
      dist_mid = (lo + hi) / 2,
      moran_i  = moran_i,
      p_value  = p_value,
      n_links  = n_links
    )
  }

  do.call(rbind, rows)
}
