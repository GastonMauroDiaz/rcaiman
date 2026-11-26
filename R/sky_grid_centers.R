#' Generate the centers of a sky grid
#'
#' @description
#' Generate external viewing directions at the angular midpoints of the
#' zenith rings and geographic-azimuth sectors used by
#' [sky_grid_segmentation()].
#'
#' @details
#' The grid covers zenith angles from 0 to `n_rings * angle_width` degrees
#' and a full turn in azimuth,
#' measured from north toward east. The reference is the sky, independently
#' of the optical axis or acquisition orientation.
#'
#' Each direction is the midpoint of its two angular intervals, rather than
#' an area centroid. Equal angular widths do not give equal solid angles:
#' the cells occupy less sky near zenith than near the horizon.
#'
#' The centers correspond to the default `first_ring_different = FALSE` in
#' [sky_grid_segmentation()]. Generation is independent of image coverage,
#' raster dimensions, and projection model. Use [reproject_points()] with
#' the destination geometry and orientation to locate these directions in an
#' image, then [indices_from_coord()] or [add_indices()] to assign them to cells.
#'
#' @inheritParams sky_grid_segmentation
#'
#' @return data frame with `zenith` and `azimuth` in radians. Rows follow
#'   increasing zenith intervals; azimuth increases within each interval.
#' @seealso [sky_grid_segmentation()], [reproject_points()], [add_directions()]
#' @export
#' @examples
#' query_directions <- sky_grid_centers(15)
#' head(query_directions)
#' # A 70-degree zenith range, with eight sectors per ring.
#' centers <- sky_grid_centers(10, n_rings = 7, n_sectors = 8)
#' head(centers)
#'
#' geometry <- list(
#'   model = "radial_projection",
#'   parameters = equidistant_coef,
#'   center_of_vision = c(40, 30),
#'   normalization_radius = 30,
#'   normalization_angle = 90
#'  )
#' query_coord <- reproject_points(query_directions, geometry, elevation = 32.5)
sky_grid_centers <- function(angle_width, n_rings = 90 / angle_width,
                             n_sectors = 360 / angle_width) {
  n_rings <- .sky_ring_count(angle_width, n_rings)
  n_sectors <- .sky_partition_count(n_sectors, "n_sectors")
  zenith <- (seq_len(n_rings) - .5) * angle_width * pi / 180
  azimuth <- (seq_len(n_sectors) - .5) * (360 / n_sectors) * pi / 180
  directions <- expand.grid(azimuth = azimuth, zenith = zenith,
                              KEEP.OUT.ATTRS = FALSE)
  directions[c("zenith", "azimuth")]
}
