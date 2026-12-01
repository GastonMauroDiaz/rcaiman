#' Calculate gap fraction and canopy openness
#'
#' @description
#' Calculate the proportion of canopy gaps within angular segments or a selected
#' region of the upper hemisphere. Gap fraction supports either equal pixel
#' weights or explicit area weights; canopy openness uses solid-angle weights.
#'
#' @param bin logical [terra::SpatRaster-class] with one layer. `TRUE` denotes
#'   a gap and `FALSE` vegetation. Missing values are excluded from the fraction.
#'   See [binarize_with_thr()].
#' @param seg single-layer [terra::SpatRaster-class] of nonnegative integer
#'   labels, on the same grid as `bin`. Positive labels identify segments;
#'   zero and missing labels are excluded. Logical masks are also accepted,
#'   with `TRUE` defining a single segment. See [sky_grid_segmentation()].
#' @param d [terra::SpatRaster-class] from [direction_image()], with layers
#'   `zenith` and `azimuth` in degrees and on the same grid as `bin`. Both
#'   functions restrict coverage to zenith angles from 0 to 90 deg.
#'   `compute_canopy_openness()` only uses `zenith`; `compute_gap_fraction()`
#'   also uses `azimuth` for spherical centroids.
#' @param w numeric [terra::SpatRaster-class] with one layer and on the same grid
#'   as `bin`. Nonnegative, finite area weights, such as solid-angle weights
#'   from [area_weight_image()]. Relative weights suffice. Zero and missing
#'   weights contribute nothing. For `compute_gap_fraction()`, `NULL` gives
#'   every pixel unit weight. For `compute_canopy_openness()`, supply weights
#'   proportional to pixel solid angle.
#' @param m optional logical [terra::SpatRaster-class] with one layer, on the
#'   same grid as `bin`, and without missing values. `TRUE` selects pixels for
#'   canopy openness. When `NULL`, all observed upper-hemisphere pixels with
#'   available `bin` and `w` values are used.
#'
#' @details
#' Both functions calculate a weighted mean of a binary classification. For
#' selected valid pixels \eqn{M}, the fraction is
#' \deqn{F_M = \frac{\sum_{i \in M} b_i w_i}{\sum_{i \in M} w_i},}
#' where \eqn{b_i} is 1 for a gap and 0 for vegetation. Constant weights give
#' the traditional pixel-count fraction. Solid-angle weights give the fraction
#' of observed angular area occupied by gaps. Multiplying all weights by the
#' same positive constant leaves the fraction unchanged.
#'
#' For the same valid pixels and solid-angle weights, gap fraction and canopy
#' openness are numerically equal. The names express different scientific uses
#' of the same calculation. [compute_features()] provides the underlying
#' segment means and angular descriptors used by `compute_gap_fraction()`.
#'
#' @section Scientific interpretation:
#' Canopy openness describes angular sky exposure and is also used in studies
#' of the radiation environment. The CIMES
#' formulation of Jean-Michel Walter \insertCite{Gonsamo2011}{rcaiman} derives
#' openness by weighting segment gap fractions by their solid angles. Here,
#' solid-angle weights can be applied to individual pixels, including within
#' each segment, and normalized over the selected observed region.
#'
#' In the point-quadrat formulation of \insertCite{Nilson1971;textual}{rcaiman},
#' gap frequency is the probability of zero foliage contacts along a specified
#' direction. With photographs, this probability is estimated by grouping
#' observations over angular windows. Narrow zenith rings limit the mixing of
#' inclinations when these estimates are used to infer leaf area index (LAI).
#'
#' The traditional gap-fraction calculation assigns equal weight to each image
#' pixel. This is a sampling choice: the lens determines how densely different
#' directions are represented. Weighting by solid angle expresses an
#' angular-area average over the same window. For a vertical acquisition with a
#' radial lens, weights vary little within sufficiently narrow zenith rings.
#' Wider windows and inclined acquisitions can have greater variation. It is
#' noteworthy that weighting does not recover unobserved directions or make a
#' broad window equivalent to a single inclination for LAI inversion.
#'
#' @section Observed and nominal geometry:
#' Gap-fraction attributes describe the segment present on the raster within
#' the upper hemisphere, including both sky and vegetation. They do not describe
#' only its gaps. Positive weights determine the contributing geometry; missing
#' values in `bin` affect the fraction but not the geometric descriptors.
#'
#' The observed zenith range is obtained from pixel-center directions in `d`.
#' It is not the nominal interval used by the segmentation constructor, nor
#' does it include pixel edges. A field-of-view boundary or a mask can leave
#' only part of a nominal cell. The original `id` is retained, allowing scripts
#' to associate the result with nominal intervals when required by other
#' software. No unobserved cells are reconstructed.
#'
#' `zenith_mean` is an arithmetic mean of zenith angles with the chosen weights.
#' The spherical centroid instead averages weighted three-dimensional unit
#' vectors. A complete, symmetric zenith ring has a centroid towards zenith,
#' even when its observations are far from zenith. Use `zenith_mean` and the
#' observed range to describe its sampling inclination; the centroid is not
#' a substitute for a ring's inclination in LAI inversion.
#'
#' @section Coverage:
#' Directions below the horizon or with missing zenith angles are excluded,
#' independently of acquisition orientation. In particular, `!is.na(d$zenith)`
#' alone does not identify the upper hemisphere. Use `seg` to select regions
#' for gap fraction and `m` to restrict the region for canopy openness.
#'
#' Missing observations are excluded from numerator and denominator. A retained
#' segment without positive weight on valid observations has `gap_fraction = NA`;
#' canopy openness stops if its selection has no such weight. Neither function
#' estimates the fraction in unobserved parts of a nominal cell or hemisphere.
#'
#' Weights describe internal geometry and do not change with acquisition
#' orientation. Inclining the system can change the observed portion of the
#' canopy and therefore its measured fraction. No reprojection is performed.
#' Weights from [area_weight_image()] use its local solid-angle approximation
#' and currently support radial models; other valid weights can be supplied.
#'
#' @return
#' `compute_gap_fraction()` returns a data frame, ordered by segment `id`, with:
#' \describe{
#'   \item{`id`}{Original segment label.}
#'   \item{`gap_fraction`}{Weighted proportion of gaps, or the pixel-count
#'     proportion when `w = NULL`.}
#'   \item{`zenith_mean`, `zenith_min`, `zenith_max`}{Weighted mean and observed
#'     range of zenith angles, in radians.}
#'   \item{`spherical_centroid_zenith`, `spherical_centroid_azimuth`}{Direction
#'     of the spherical centroid in radians. Azimuth is `NA` at a pole. Both
#'     angles are `NA` if the resultant has numerically zero length or a
#'     contributing direction is missing.}
#' }
#' Angular descriptors are `NA` when no positive weight is present. No rows
#' are returned for labels absent from the selected upper-hemisphere coverage.
#'
#' `compute_canopy_openness()` returns a numeric vector of length one in
#' \eqn{[0,1]}: the proportion of selected valid angular coverage occupied by gaps.
#' @seealso [compute_features()], [compute_mean()], [area_weight_image()],
#'   [sky_grid_centers()]
#' @references \insertAllCited{}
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
#' w <- area_weight_image(g, geometry)
#'
#' # Illustrative binary pattern; supply a classification in real analyses.
#' bin <- g$internal_azimuth < 180
#' seg <- sky_grid_segmentation(d, 10, n_rings = 7, n_sectors = 8)
#' gf_pixels <- compute_gap_fraction(bin, seg, d)
#' gf_angular <- compute_gap_fraction(bin, seg, d, w)
#' head(gf_angular)
#'
#' # The horizon is applied automatically, including in inclined acquisitions.
#' compute_canopy_openness(bin, d, w)
#' m <- !is.na(d$zenith) & d$zenith <= 70
#' compute_canopy_openness(bin, d, w, m)
#'
#' # A single selected region gives the same fraction through either interface.
#' gf_region <- compute_gap_fraction(bin, m, d, w)
#' all.equal(gf_region$gap_fraction, compute_canopy_openness(bin, d, w, m))
compute_canopy_openness <- function(bin, d, w, m = NULL) {
  .assert_single_layer(bin)
  z <- .sky_segmentation_layer(d, "zenith")
  .assert_same_geom(bin, z, y_name = "d")
  .assert_area_weight_image(w)
  .assert_same_geom(bin, w)
  gaps <- terra::values(bin, mat = FALSE)
  weights <- terra::values(w, mat = FALSE)
  .check_vector(gaps, "logical", allow_na = TRUE, name = "bin")
  zenith <- terra::values(z, mat = FALSE)
  selected <- !is.na(gaps) & !is.na(weights) &
    !is.na(zenith) & zenith <= 90
  if (!is.null(m)) {
    .assert_logical_mask(m)
    .assert_same_geom(bin, m)
    selected <- selected & terra::values(m, mat = FALSE)
  }
  weights <- weights[selected]
  if (!length(weights) || !any(weights > 0)) {
    stop("The selected valid coverage must contain positive weights.",
         call. = FALSE)
  }
  # A common scale cancels in the ratio; rescale to avoid overflowing sums.
  weights <- weights / max(weights)
  sum(weights[gaps[selected]]) / sum(weights)
}
