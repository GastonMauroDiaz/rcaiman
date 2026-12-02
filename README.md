
<!-- README.md is generated from README.Rmd. Please edit that file -->

# rcaiman <img src="man/figures/logo.png" align="right" width="120" height="120" alt="rcaiman suite logo" />

<!-- badges: start -->

<!-- badges: end -->

`rcaiman` is an R toolbox for preprocessing and analysis of canopy
photographs. It provides tools to represent image geometry and
acquisition orientation, correct radiometric response, reproject images,
and work with point annotations. Image enhancement and basic and
advanced binarization support sky-canopy classification. Sky-radiance
modeling and interpolation support the estimation of canopy
transmittance under variable illumination.

## The rcaiman suite

`rcaiman` is the core toolbox of the suite and can be used independently
of its other components:

- [rcaiman.registry](https://github.com/GastonMauroDiaz/rcaiman.registry)
  provides calibration helpers and manages equipment specifications.
- [rcaiman.registry.data](https://github.com/GastonMauroDiaz/rcaiman.registry.data)
  distributes calibration records for reuse.
- [rcaiman-projects](https://github.com/GastonMauroDiaz/rcaiman-projects)
  provides RAW sensor-data extraction and a graphical workbench for
  projects, manual inputs, provenance, and reusable workflow templates.

## Development status and installation

This repository contains the development version of rcaiman v3. It is
not yet available on CRAN. We plan to submit v3 after a period of
testing by collaborators.

The previous CRAN release was [archived on June 9,
2026](https://CRAN.R-project.org/package=rcaiman) because it depended on
the archived `lidR` package. Version 3 no longer depends on `lidR`: the
relevant computations are now implemented in C++ within rcaiman.

You can install v3 from GitHub with:

``` r
# install.packages("devtools")
devtools::install_github("GastonMauroDiaz/rcaiman")
```

## Interface stability from v3

Version 3 introduces a deliberate break with earlier interfaces. From
the v3 release onward, established public interfaces remain compatible
within each major version. Replacements will be announced with an
alternative and a deprecation period before removal in a later major
release.

Public interfaces are stable unless marked otherwise. Stability is a
commitment to interface compatibility; implementations can continue to
improve.

Functions and model options marked experimental may change without a
deprecation period. Lifecycle labels describe interface stability;
scientific assumptions and limitations are explained in each function’s
help. Changes are recorded in [NEWS.md](NEWS.md).

The documentation supports researchers working directly in R or with
assistance from language models. Use the documentation for the installed
version when preparing scripts.

## From sensor data to canopy openness

This example uses a Nikon Coolpix 5700 with an FC-E9 fisheye converter.
The package includes sensor data extracted from a RAW photograph,
acquisition metadata, and a snapshot of the equipment’s calibration
records. The example TIFF has been reduced to 8-bit to keep the package
small.

We use `rcaiman.registry` to retrieve those records. Install its
development version before running the example:

``` r
devtools::install_github("GastonMauroDiaz/rcaiman.registry")
```

### Read the image and its specifications

``` r
library(rcaiman.registry)

img_file <- system.file("external/DSCN4248.tif", package = "rcaiman")
metadata <- read.delim(sub("\\.tif$", ".tsv", img_file))
sensor_data <- read_caim(img_file)

path <- system.file(
  "external/Nikon_Coolpix5700.FCE9_raw.yaml", package = "rcaiman"
)
my_entry <- read_registry_snapshot(path)
raw <- get_signature(my_entry, "raw")
cygm <- get_band_spec(raw, "cygm")
raw_geometry <- get_geometry_spec(cygm, "simple_method")
raw_radiometry <- get_radiometry_spec(raw_geometry, "photometric_sphere")
```

### Describe geometry on the original image grid

`g` describes directions relative to the optical axis; `d` expresses
them relative to zenith and north. Here, the default orientation
represents an upward-looking acquisition with the top of the sensor
toward north. The weights in `w` account for differences in the solid
angle represented by each pixel.

``` r
g <- set_internal_geometry(raw$dim, raw_geometry)
d <- direction_image(g, sensor_rotation = 0, azimuth_rotation = 0, elevation = 90)
w <- area_weight_image(g, raw_geometry)
m <- !is.na(g$off_axis)
```

### Separate the bands and correct their spatial response

This camera has a CYGM color filter array. Splitting it produces four
bands on the grid described by `g`. We use Cyan and select its
flat-field calibration by aperture. The fitted surface describes
relative instrumental response.

``` r
caim <- split_cfa(sensor_data, cfa_pattern = cygm$cfa_pattern)
names(caim)
#> [1] "Green"   "Magenta" "Yellow"  "Cyan"

aperture <- as.character(metadata$aperture)
ff <- trend_surface_image(
  caim$Cyan, raw_radiometry$parameters[[aperture]]$Cyan, m = m
)
r <- apply_flat_field(caim$Cyan, ff)
plot(r, col = gray.colors(256, start = 0, end = 1),
     axes = FALSE, legend = FALSE, main = "Flat-field corrected Cyan band")
```

<img src="man/figures/README-example-flat-field-1.png" alt="" width="100%" />

### Classify sky and vegetation

Becker’s segmentation partitions the sky into equal-solid-angle cells.
IsoData estimates a threshold within each observed segment, using `w` to
account for pixel solid angles. White pixels in the resulting binary
image represent canopy gaps.

``` r
seg <- beckers_segmentation(d, 20)
bin <- binarize_by_region(r, seg, method = "thr_isodata", w = w)

plot(seg, axes = FALSE, legend = FALSE, main = "Sky segments")
plot(bin, col = c("black", "white"), axes = FALSE, legend = FALSE,
     main = "Regional IsoData with solid-angle weights")
```

<img src="man/figures/README-example-classification-1.png" alt="" width="49%" /><img src="man/figures/README-example-classification-2.png" alt="" width="49%" />

### Calculate canopy openness

Openness is the solid-angle-weighted proportion of gaps in the selected
observed region. We can use the available upper hemisphere or restrict
the calculation to zenith angles up to 70 degrees. These calculations
use the original grid and calibrated geometry.

``` r
compute_canopy_openness(bin, d, w)
#> [1] 0.1386142
compute_canopy_openness(bin, d, w, m = m & d$zenith <= 70)
#> [1] 0.2008029
```

## Prepare an image for other software

Cropping changes the frame while preserving pixel values and the lens
projection. It can be used to save disk space. It is a viable choice
when the projection coeficients can be passed to the target software.
Reprojection is more versatile because resamples the image onto a chosen
projection and grid.

### Crop around the calibrated circle

For this upward-looking acquisition, the radial model gives the radius
at 90 degrees from the optical axis. We use it to frame the circle in a
square.

``` r
crop_radius <- calc_relative_radius(90, raw_geometry$parameters)
crop_radius <- round(crop_radius * raw_geometry$normalization_radius)
side <- 2 * crop_radius
upper_left_indices <- raw_geometry$center_of_vision - crop_radius + 1
cropped_bin <- crop_caim(bin, upper_left_indices, side, side)
```

### Reproject to an equidistant hemisphere

Alternatively, define an 800-by-800 equidistant destination with zenith
at the center and north at the top. Reprojection interpolates the binary
values; thresholding at 0.5 restores a logical image.

``` r
side <- 800
target_geometry <- list(
  model = "radial_projection",
  center_of_vision = c(side, side) / 2,
  parameters = equidistant_coef,
  normalization_radius = side / 2,
  normalization_angle = 90
)
reprojected_bin <- reproject_image(
  as.numeric(bin), d, c(side, side), target_geometry, parallel = FALSE
)
bin_equi <- binarize_with_thr(reprojected_bin, 0.5)
```

<img src="man/figures/README-example-export-comparison-1.png" alt="" width="49%" /><img src="man/figures/README-example-export-comparison-2.png" alt="" width="49%" />

## Three routes to hemispheR

The same classification can be passed to
[hemispheR](https://cran.r-project.org/web/packages/hemispheR/refman/hemispheR.html)
as an image or as a table of gap fractions. Install it separately with
`install.packages("hemispheR")`.

Chen et al. (1997, [p. 29430](https://doi.org/10.1029/97JD01107)) define
gap fraction as the percentage of sky seen from beneath the canopy. To
estimate that proportion from a photograph, we need to decide how each
pixel represents the angular region being measured. Defining rings and
sectors from calibrated directions determines which pixels belong to
each region; it does not make their solid angles equal.

The two names used in this field reflect different scientific uses. In
the point-quadrat theory formulation of [Nilson
(1971)](https://doi.org/10.1016/0002-1571(71)90092-6), gap frequency is
the probability of zero foliage contacts along a specified direction.
Narrow zenith rings help retain that directional meaning when estimating
LAI. Canopy openness describes angular sky exposure, also relevant to
the radiation environment.
[CIMES](https://doi.org/10.1016/j.compag.2011.10.001) calculates
openness by weighting segment gap fractions by their solid angles. With
pixel solid-angle weights, `compute_gap_fraction()` and
`compute_canopy_openness()` give the same fraction for the same observed
region. Their shared help page explains this connection and the choice
of weights.

The three routes below make that distinction explicit:

1.  **Reproject to equidistant and count pixels.** Use a common
    projection and let hemispheR calculate gap fractions from the
    standardized image.
2.  **Count pixels on the original grid.** Avoid resampling and retain
    equal weight per pixel, with the sampling density determined by the
    original lens.
3.  **Weight pixels by solid angle on the original grid.** Estimate the
    proportion of angular area occupied by gaps, accounting for the
    different solid angles represented by pixels.

All three start from the same classification `bin` and use seven zenith
rings of 10 degrees and eight azimuth sectors of 45 degrees.

<div style="background-color: #f0f4f8; padding: 15px; border-left: 4px solid #6482a0;">

**Note**

Working on the original grid also preserves the connection between image
annotations (for example, pixels marked as sky) and the acquired pixels.
If a calibration changes, directions, weights, and segment membership
can be recalculated while the annotations still identify the same
pixels. This is important when working with `fit_cie_model()`.

</div>

### 1. Transfer the reprojected image

Equidistant projection provides a common representation across lenses,
but does not preserve solid angle: equal-sized pixels do not all
represent equal angular areas. This route counts pixels after
interpolation and renewed thresholding of the binary image.

Use the equidistant image prepared above. `rcaiman` binary images
contain no missing values, so restore the reprojection’s `NA` footprint
for this transfer: hemispheR uses the exterior missing pixels to infer
the circle’s radius. Use `lens = "equidistant"` because that is the
destination projection.

``` r
library(hemispheR)

g_equi <- set_internal_geometry(c(side, side), target_geometry)
d_equi <- direction_image(g_equi)
m <- !is.na(d_equi$zenith) & d_equi$zenith <= 90
bin_equi[!m] <- NA
gf_reprojected <- gapfrac_fisheye(
  bin_equi,
  maxVZA = 90,
  lens = "equidistant",
  startVZA = 0,
  endVZA = 70,
  nrings = 7,
  nseg = 8,
  message = FALSE,
  display = TRUE
)
```

<img src="man/figures/README-example-hemispher-1.png" alt="" width="100%" />

``` r
canopy_reprojected <- canopy_fisheye(gf_reprojected)
```

With hemispheR 1.1.8, `gapfrac_fisheye()` reports that image metadata
are unavailable. That message refers to hemispheR’s metadata tags; the
geometry for this example is supplied by the standardized image and the
explicit arguments above.

### 2. Transfer gap fractions calculated without weights

The calibrated external directions let us define the same angular
intervals directly on the original grid. Each label identifies an
intersection of a ring and a sector. The mean of a binary image within
that cell is its gap fraction by pixel count.

This is the same equal-pixel averaging used by hemispheR, applied here
without reprojection. It need not give the same result as the first
route because the two grids distribute their samples differently within
each angular cell.

``` r
sky_grid <- sky_grid_segmentation(d, 10, n_rings = 7, n_sectors = 8)
gap_fraction <- compute_gap_fraction(bin, sky_grid, d)
```

This small helper arranges the segment fractions into the table expected
by `canopy_fisheye()`: one row per ring, angular midpoints in degrees,
and one `GF` column per sector. It uses the grid’s attributes and its
`sectorID * 1000 + ringID` labels. The first ring remains subdivided, as
in the default `first_ring_different = FALSE`.

``` r
as_hemispher_gf <- function(gap_fraction, seg, id) {
  angle_width <- attr(seg, "angle_width")
  n_rings <- attr(seg, "n_rings")
  n_sectors <- attr(seg, "n_sectors")
  labels <- outer(seq_len(n_rings), seq_len(n_sectors),
                  function(ring, sector) sector * 1000 + ring)
  gf <- matrix(gap_fraction$gap_fraction[match(as.vector(labels), gap_fraction$id)],
               nrow = n_rings, ncol = n_sectors)
  bounds <- seq(0, 360, length.out = n_sectors + 1)
  colnames(gf) <- paste0("GF", head(bounds, -1), "_", tail(bounds, -1))
  data.frame(id = id, ring = (seq_len(n_rings) - 0.5) * angle_width,
             gf, check.names = FALSE)
}

gf_pixels <- as_hemispher_gf(gap_fraction, sky_grid, id = "Cyan")
canopy_pixels <- canopy_fisheye(gf_pixels)
```

Rows are matched by their labels, so an unobserved cell remains `NA`
rather than becoming zero or shifting the other rows. In this example,
all 56 cells are observed. With partial coverage, inspect the table
before passing it to hemispheR: a missing cell is not a measured gap
fraction, and its treatment requires a scientific decision.

### 3. Transfer gap fractions calculated with solid-angle weights

Here we interpret the proportion of visible sky as a fraction of solid
angle within each cell. The weights `w` account for the angular area
represented by each pixel, so regions sampled more densely by the lens
do not contribute more simply because they contain more pixels. This
implements the angular interpretation of gap fraction directly on the
original grid.

`compute_gap_fraction()` uses the weighted means and angular descriptors
from `compute_features()`. For a binary image, the mean is the sum of
gap-pixel weights divided by the sum of all valid pixel weights in the
cell. The same helper formats these fractions for hemispheR.

For a vertical acquisition with a radially symmetric lens, solid-angle
weights vary little within sufficiently narrow zenith rings, so weighted
and unweighted means can be close. With wider rings or inclined
acquisitions, weights can vary more within a cell. Weighting corrects
the angular representation of the samples but cannot add spatial detail.

``` r
gap_fraction_w <- compute_gap_fraction(bin, sky_grid, d, w)
gf_solid_angle <- as_hemispher_gf(gap_fraction_w, sky_grid, id = "Cyan")
canopy_solid_angle <- canopy_fisheye(gf_solid_angle)
```

The returned table also describes the observed directions of each
segment, including sky and vegetation. `zenith_mean`, `zenith_min`, and
`zenith_max` are in radians and refer to pixel-center directions with
positive weight. They describe the coverage actually present, rather
than the constructor’s nominal intervals. A partial field of view or a
mask can make these differ.

``` r
head(gap_fraction_w[c("id", "gap_fraction", "zenith_mean", "zenith_min", "zenith_max")])
#>     id gap_fraction zenith_mean  zenith_min zenith_max
#> 1 1001   1.00000000   0.1166092 0.006568652  0.1743880
#> 2 1002   0.71418383   0.2711610 0.174581315  0.3489936
#> 3 1003   0.58248431   0.4417467 0.349136263  0.5234993
#> 4 1004   0.07771352   0.6143724 0.523625325  0.6979679
#> 5 1005   0.03571198   0.7878399 0.698180822  0.8726233
#> 6 1006   0.04636318   0.9616670 0.872737955  1.0471905
```

The spherical-centroid columns describe the direction of the segment’s
resultant vector. They should not replace a ring’s inclination: a
complete, symmetric ring has its resultant towards zenith. The helper
above deliberately uses nominal ring midpoints for hemispheR, retaining
the original IDs to match cells. Scripts that need the observed angular
descriptors can use the returned table directly. Neither description
reconstructs an unobserved part of a cell.

All three tables are processed by the same `canopy_fisheye()` function.
Here are selected outputs for comparison. Differences reflect the
preceding resampling and weighting choices; this example compares
workflows, rather than validating the accuracy of their final LAI
estimates.

``` r
comparison <- data.frame(
  workflow = c("Reprojected image", "Original grid, equal pixel weights",
               "Original grid, solid-angle weights"),
  rbind(canopy_reprojected, canopy_pixels, canopy_solid_angle)[
    c("Le", "L", "LX", "DIFN")
  ]
)
knitr::kable(comparison, row.names = FALSE)
```

| workflow                           |   Le |    L |   LX |   DIFN |
|:-----------------------------------|-----:|-----:|-----:|-------:|
| Reprojected image                  | 2.38 | 2.93 | 0.81 | 24.294 |
| Original grid, equal pixel weights | 2.37 | 2.93 | 0.81 | 24.352 |
| Original grid, solid-angle weights | 2.37 | 2.93 | 0.81 | 24.381 |

## Related software

[hemispheR](https://CRAN.R-project.org/package=hemispheR), by Francesco
Chianucci and Martin Macek, is an R package for processing hemispherical
canopy images and estimating canopy attributes.

[CIMES](http://jmnw.free.fr/), developed by Jean-Michel Walter, provides
programs for estimating canopy structure and solar radiation from
hemispherical photographs. Jean-Michel was an early mentor to the author
of rcaiman, and the solid-angle weighting formulation in CIMES informed
rcaiman’s canopy-openness calculations. Documentation and download links
are also available from [The Gonsamo
Group](https://remotesensing-mcmaster.org/data/).
