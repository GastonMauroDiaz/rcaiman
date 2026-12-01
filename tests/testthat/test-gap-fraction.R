gap_test_layers <- function(z, a, bin, labels, weights = rep(1, length(z))) {
  layer <- function(x) {
    r <- terra::rast(nrows = 1, ncols = length(z), xmin = 0,
                     xmax = length(z), ymin = 0, ymax = 1)
    terra::values(r) <- x
    r
  }
  d <- c(layer(z), layer(a))
  names(d) <- c("zenith", "azimuth")
  list(bin = layer(bin), seg = layer(labels), d = d, w = layer(weights))
}

test_that("gap fractions share the generic mean and openness on the same coverage", {
  x <- gap_test_layers(c(20, 40, 60, 95, 70, NA, 90, 45), rep(15, 8),
    c(TRUE, FALSE, NA, TRUE, TRUE, TRUE, FALSE, TRUE),
    c(10, 10, 10, 20, 20, 20, 9000000000, 0), c(1, 3, 2, 1, 0, 1, 1, 1))
  f <- compute_gap_fraction(x$bin, x$seg, x$d, x$w)
  expect_equal(f$id, c(10, 20, 9000000000))
  expect_equal(f$gap_fraction, c(1/4, NA, 0))
  expect_equal(f$zenith_mean[1], (20 + 3*40 + 2*60)/6 * pi/180)
  expect_equal(c(f$zenith_min[1], f$zenith_max[1]), c(20, 60) * pi/180)
  expect_true(all(is.na(f[2, -1])))
  for (id in c(10, 9000000000)) {
    expect_equal(f$gap_fraction[f$id == id],
      compute_canopy_openness(x$bin, x$d, x$w, x$seg == id))
  }
  unweighted <- compute_gap_fraction(x$bin, x$seg, x$d)
  expect_equal(unweighted$gap_fraction, c(.5, 1, 0))
  expect_equal(unweighted$zenith_mean[1], 40*pi/180)
  generic <- compute_features(x$bin, x$seg, x$d)
  expect_equal(generic$mean[generic$id == 10], unweighted$gap_fraction[1])
  expect_equal(compute_features(x$bin, x$seg, x$d, x$w*0+1), generic)
  # A logical mask selects one segment, with the same horizon restriction as CO.
  mask <- x$seg > 0
  expect_equal(compute_gap_fraction(x$bin, mask, x$d, x$w)$gap_fraction,
               compute_canopy_openness(x$bin, x$d, x$w, mask))
})

test_that("angular descriptors describe the segment rather than its gaps", {
  x <- gap_test_layers(rep(60, 4), c(0, 90, 180, 270),
                        c(TRUE, FALSE, FALSE, NA), rep(1, 4))
  f <- compute_gap_fraction(x$bin, x$seg, x$d, x$w)
  expect_equal(f$gap_fraction, 1/3)
  expect_equal(f$zenith_mean, pi/3)
  expect_equal(f$spherical_centroid_zenith, 0)
  expect_true(is.na(f$spherical_centroid_azimuth))
  x$bin[] <- FALSE
  expect_equal(compute_gap_fraction(x$bin, x$seg, x$d, x$w)[-(1:2)], f[-(1:2)])
  # A segment straddling north has its centroid near north, not south.
  x <- gap_test_layers(c(40, 50), c(350, 10), c(TRUE, FALSE), c(5, 5), c(1, 3))
  f <- compute_gap_fraction(x$bin, x$seg, x$d, x$w)
  expect_lt(f$spherical_centroid_azimuth, 10*pi/180)
  expect_gt(f$spherical_centroid_azimuth, 0)
  expect_equal(compute_gap_fraction(x$bin, x$seg, x$d, x$w*7), f)
})

test_that("inclined observed coverage keeps IDs and measured rather than nominal ranges", {
  geometry <- list(model = "radial_projection", parameters = equidistant_coef,
    center_of_vision = c(20, 15), normalization_radius = 15, normalization_angle = 90)
  g <- set_internal_geometry(c(40, 30), geometry)
  d <- direction_image(g, elevation = 32.5)
  w <- area_weight_image(g, geometry)
  seg <- sky_grid_segmentation(d, 10, n_rings = 7, n_sectors = 8)
  # Crop a nominal ring further in direction space, without changing its ID.
  seg[!is.na(d$zenith) & d$zenith < 23] <- 0
  bin <- g$internal_azimuth < 180
  f <- compute_gap_fraction(bin, seg, d, w)
  ring_three <- f$id %% 1000 == 3
  expect_true(any(ring_three))
  expect_true(all(f$zenith_min[ring_three] >= 23*pi/180))
  expect_true(all(f$zenith_max[ring_three] <= 30*pi/180))
  region <- seg == f$id[1]
  expect_equal(f$gap_fraction[1], compute_canopy_openness(bin, d, w, region))
  expect_equal(nrow(compute_gap_fraction(bin, seg*0, d, w)), 0)
})

test_that("gap fractions enforce binary data, external directions and valid weights", {
  x <- gap_test_layers(c(30, 60), c(0, 90), c(TRUE, FALSE), c(1, 1))
  expect_error(compute_gap_fraction(x$w, x$seg, x$d), "logical")
  expect_error(compute_gap_fraction(x$bin, x$seg, x$d, -x$w), "non-negative")
  expect_error(compute_gap_fraction(x$bin, x$seg, x$d, terra::shift(x$w, dx=1)),
               "same geometry")
  x$d$zenith <- x$d$zenith * 0 + NA_real_
  expect_equal(nrow(compute_gap_fraction(x$bin, x$seg, x$d)), 0)
})
