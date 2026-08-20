suppressPackageStartupMessages(library(terra))

crop_mask_to_region <- function(rast, region_vect) {
  r <- terra::crop(rast, region_vect)
  terra::mask(r, region_vect)
}

align_to_template <- function(rast, template, method = "bilinear") {
  if (!terra::same.crs(rast, template)) {
    terra::project(rast, template, method = method)
  } else {
    terra::resample(rast, template, method = method)
  }
}

cover_fraction <- function(class_rast, target_class, template) {
  mask01 <- terra::ifel(class_rast == target_class, 1, 0)
  frac <- align_to_template(mask01, template, method = "average")
  frac * 100
}

temporal_mean <- function(stack) {
  terra::app(stack, fun = mean, na.rm = TRUE)
}

temporal_amplitude <- function(stack) {
  mx <- terra::app(stack, fun = max, na.rm = TRUE)
  mn <- terra::app(stack, fun = min, na.rm = TRUE)
  mx - mn
}

fill_na <- function(rast, value = 0) {
  terra::ifel(is.na(rast), value, rast)
}
