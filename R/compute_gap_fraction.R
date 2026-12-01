#' @rdname compute_canopy_openness
#' @export
compute_gap_fraction <- function(bin, seg, d, w = NULL) {
  .assert_single_layer(bin)
  .assert_same_geom(bin, seg)
  .check_vector(terra::values(bin, mat = FALSE), "logical", allow_na = TRUE,
                name = "bin")
  z <- .sky_segmentation_layer(d, "zenith")
  .assert_same_geom(bin, z, y_name = "d")
  # Retain the original IDs, but describe only observed upper-hemisphere cells.
  labels <- .segment_values(seg)
  zenith <- terra::values(z, mat = FALSE)
  labels[is.na(zenith) | zenith > 90] <- 0
  selected <- terra::rast(seg)
  terra::values(selected) <- labels
  features <- compute_features(bin, selected, d, w)
  out <- features[c("id", "mean", "zenith_mean", "zenith_min", "zenith_max",
                    "spherical_centroid_zenith", "spherical_centroid_azimuth")]
  names(out)[2] <- "gap_fraction"
  out
}
