#' Assign sky-grid labels
#'
#' @description
#' Divide the sky into zenith rings and geographic-azimuth sectors, with
#' independently chosen angular widths, and label the observed directions
#' on the image grid.
#'
#' @param d [terra::SpatRaster-class] from [direction_image()], with layers
#'   `zenith` and `azimuth` in degrees, in that order. Both layers are used.
#' @inheritParams ring_segmentation
#' @param n_sectors positive integer-like numeric vector of length one.
#'   Number of equal-width sectors covering a full turn in azimuth. Their
#'   width is `360 / n_sectors` degrees. Defaults to `360 / angle_width`,
#'   giving the same width as the rings. Supply it explicitly when the
#'   desired sector width differs from `angle_width`.
#' @param first_ring_different logical vector of length one. If `TRUE`, do not
#'   subdivide the first ring into sectors.
#'
#' @details
#' Rings extend from zenith to `n_rings * angle_width`, and sectors cover a
#' full turn from north toward east. The acquisition orientation is already expressed
#' in `d`; it does not change the boundaries or IDs of this sky partition.
#' Partial coverage produces partial segments, without renumbering them.
#' Without explicit counts, the grid covers the hemisphere with the same
#' angular width in both directions. Seven rings of 10 degrees and eight
#' sectors instead give 56 cells covering zenith angles up to 70 degrees.
#'
#' IDs encode both components as `sectorID * 1000 + ringID`. Ring and sector
#' IDs start at 1. Intervals include their upper boundary, and the first
#' interval on each axis also includes zero. See [ring_segmentation()] and
#' [sector_segmentation()].
#' Fewer than 1000 rings are supported by this label encoding.
#'
#' A cell receives zero if either required angle is missing or its zenith
#' angle exceeds `n_rings * angle_width`. When `first_ring_different = TRUE`, the entire first
#' ring receives ID 1000 and does not require azimuth. This includes a
#' direction exactly at zenith, whose azimuth is undefined.
#'
#' With the default subdivision, [sky_grid_centers()] supplies the angular
#' midpoint of each grid cell in radians, independently of image coverage.
#'
#' @return Single-layer [terra::SpatRaster-class] on the same grid as `d`,
#'   with integer segment labels and zero outside the segmentation. The
#'   object carries attributes `angle_width`, `n_rings`, `n_sectors`, and
#'   `first_ring_different`.
#' @seealso [sky_grid_centers()], [beckers_segmentation()]
#' @export
#' @examples
#' geometry <- list(
#'   model = "radial_projection",
#'   parameters = equidistant_coef,
#'   center_of_vision = c(40, 30),
#'   normalization_radius = 30,
#'   normalization_angle = 90
#' )
#' g <- set_internal_geometry(c(80, 60), geometry)
#' d <- direction_image(g, elevation = 32.5)
#' seg <- sky_grid_segmentation(d, 15)
#' plot(seg)
#' centers <- sky_grid_centers(15)
#'
#' # Choose ring and sector subdivisions independently.
#' seg <- sky_grid_segmentation(d, 10, n_rings = 7, n_sectors = 8)
#' plot(seg)
#' centers <- sky_grid_centers(10, n_rings = 7, n_sectors = 8)
sky_grid_segmentation <- function(d, angle_width,
                                  first_ring_different = FALSE,
                                  n_rings = 90 / angle_width,
                                  n_sectors = 360 / angle_width) {
  .check_vector(first_ring_different, "logical", 1)
  n_rings <- .sky_ring_count(angle_width, n_rings)
  n_sectors <- .sky_partition_count(n_sectors, "n_sectors")
  if (n_rings >= 1000) {
    stop("The sky-grid label encoding requires fewer than 1000 rings.",
         call. = FALSE)
  }
  rings <- ring_segmentation(d, angle_width, n_rings = n_rings)
  sectors <- sector_segmentation(d, 360 / n_sectors)
  g <- sectors * 1000 + rings
  g[rings == 0 | sectors == 0] <- 0
  if (first_ring_different) g[rings == 1] <- 1000
  names(g) <- paste0("Sky grid, ", n_rings, " rings x ", n_sectors, " sectors")
  attr(g, "angle_width") <- angle_width
  attr(g, "n_rings") <- n_rings
  attr(g, "n_sectors") <- n_sectors
  attr(g, "first_ring_different") <- first_ring_different
  g
}
