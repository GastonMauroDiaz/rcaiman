#' Read and write canopy images
#'
#' @description
#' Read a digital image as a [terra::SpatRaster-class] or write a canopy image
#' as an 8- or 16-bit unsigned-integer GeoTIFF.
#'
#' @details
#' [read_caim()] wraps [terra::rast()], so support for image formats depends on
#' the capabilities of the `terra` package. It does not crop or resample the
#' image. Use [crop_caim()] to define a processing geometry after reading.
#'
#' By default, three-layer images are assumed to be RGB and their layers are
#' renamed `"Red"`, `"Green"`, and `"Blue"`. Use `rgb_names = FALSE` to keep
#' the names returned by [terra::rast()]. Naming layers does not identify
#' spectral bands or perform a spectral transformation.
#'
#' [write_caim()] wraps [terra::writeRaster()]. It adds the `.tif` extension to
#' `path` if missing and writes `INT1U` data when `bit_depth = 8` or `INT2U` data
#' when `bit_depth = 16`. Files follow the standard `rcaiman` conventions and
#' can be consumed by
#' [rcaiman-projects](https://github.com/GastonMauroDiaz/rcaiman-projects).
#'
#' @section Example data:
#' The package includes example files available through
#' `system.file("external", package = "rcaiman")`.
#'
#' `sensor_data.tif` represents unprocessed sensor data extracted from a RAW
#' file, analogous to the `dcraw -D` output found in the early
#' digital hemispherical photography literature, such as
#' \insertCite{Lang2010;textual}{rcaiman}. Those files can be produced outside
#' `rcaiman`, for example with [LibRaw](https://www.libraw.org/homepage)-based
#' tools such as
#' [rcaiman-projects](https://github.com/GastonMauroDiaz/rcaiman-projects).
#'
#' Preprocessing of the example images requires explicit geometry and
#' radiometry specifications. These are also included with the package as a
#' registry snapshot (see
#' [rcaiman.registry](https://github.com/GastonMauroDiaz/rcaiman.registry)).
#'
#' \describe{
#'  \item{DSCN4248.tif and DSCN4248.tsv}{Sensor data and metadata extracted from
#'  a raw file ("DSCN4606.NEF") with rcaiman-projects. Original 16-bit TIFF file
#'  was degraded to 8-bit to save space.}
#'  \item{sky_points.csv and sun_disk_mark.csv}{points manually digitized over the
#'  DSCN4248.tif preprocessed with [split_cfa()].}
#'  \item{Nikon_Coolpix5700.FCE9_raw.yaml}{Registry snapshot valid for
#'  preprocessing "DSCN4248.tif".}
#'  \item{DSCN4500.JPG}{JPEG file obtained as described in \insertCite{Diaz2018}{rcaiman}.}
#'  \item{Nikon_Coolpix5700.FCE9_jpeg.yaml}{Registry snapshot valid for
#'  processing "DSCN4500.JPG".}
#' }
#'
#'
#' @param path character vector of length one. Source image path for
#'   [read_caim()] or destination path for [write_caim()]. When reading, include
#'   the file extension; if `NULL`, an example image is returned. When writing,
#'   the `.tif` extension is enforced.
#' @param fill_na character vector of length one. Method used to fill `NA`
#'   cells. Must be `"max"`, `"min"`, `"value"`, or `"none"`. Use `"max"` to
#'   fill with the image maximum, `"min"` to fill with the image minimum,
#'   `"value"` to fill with `fill_value`, and `"none"` to preserve `NA` values.
#' @param fill_value numeric vector of length one. Value used to fill `NA`
#'   cells when `fill_na = "value"`.
#' @param rgb_names logical vector of length one. Rename the layers of a
#'   three-layer image to `"Red"`, `"Green"`, and `"Blue"`. If `FALSE`, keep
#'   the names returned by [terra::rast()]. Images with other numbers of layers
#'   retain their names regardless of this argument.
#' @param caim [terra::SpatRaster-class] to write.
#' @param bit_depth numeric vector of length one. Either `8` or `16`.
#'
#' @return
#' - `read_caim()` returns a numeric [terra::SpatRaster-class]. Layers are named
#'   `"Red"`, `"Green"`, and `"Blue"` when a three-layer image is read with
#'   `rgb_names = TRUE`.
#' - `write_caim()` returns nothing and is called for its side effect.
#'
#' @note
#' `rcaiman` uses terra without geographic semantics: rasters are kept with unit
#' resolution (cell size = 1) and a standardized extent `ext(0, ncol, 0, nrow)`
#' with CRS EPSG:7589 (see [set_rcaiman_geometry()]).
#'
#' File extensions are interpreted with [tools::file_ext()].
#'
#' @export
#'
#' @seealso [crop_caim()]
#'
#' @references \insertAllCited{}
#'
#' @examples
#' r <- set_rcaiman_geometry(terra::rast(nrows = 12, ncols = 20))
#' values(r) <- 1
#' file <- tempfile(fileext = ".tif")
#' write_caim(r, file, 8)
#' read_caim(file)
#' unlink(file)
#'
#' # Keep the names of three bands that are not RGB.
#' bands <- c(r, r, r)
#' names(bands) <- c("Cyan", "Magenta", "Yellow")
#' file <- tempfile(fileext = ".tif")
#' write_caim(bands, file, 8)
#' names(read_caim(file, rgb_names = FALSE))
#' unlink(file)
#'
#' \dontrun{
#' dir(system.file("external", package = "rcaiman"))
#'
#' require(rcaiman.registry)
#' path <- system.file("external/DSCN4248.tif", package = "rcaiman")
#' sensor_data <- read_caim(path)
#'
#' path <- system.file("external/Nikon_Coolpix5700.FCE9_raw.yaml", package = "rcaiman")
#' my_entry <- read_registry_snapshot(path)
#' raw <- get_signature(my_entry, "raw")
#' cygm <- get_band_spec(raw, "cygm")
#'
#' caim <- split_cfa(sensor_data, cfa_pattern = cygm$cfa_pattern)
#' caim
#' caim <- map_spectral_bands(caim, spectral_mapping = cygm$spectral_mapping)
#' caim
#' terra::plotRGB(normalize_min_max(caim, clip = TRUE) * 255)
#'
#' path <- system.file("external/Nikon_Coolpix5700.FCE9_jpeg.yaml", package = "rcaiman")
#' my_entry <- read_registry_snapshot(path)
#' jpeg_geometry <- get_geometry_spec(my_entry, "jpeg", "rgb", "simple_method_rescaled")
#'
#' path <- system.file("external/DSCN4500.JPG", package = "rcaiman")
#' caim <- read_caim(path)
#'
#' crop_radius <- calc_relative_radius(90, jpeg_geometry$parameters)
#' crop_radius <- round(crop_radius * jpeg_geometry$normalization_radius)
#' side <- 2 * crop_radius
#' center_of_vision <- jpeg_geometry$center_of_vision
#' upper_left_indices <- center_of_vision - crop_radius + 1
#' centered_caim <- crop_caim(caim, upper_left_indices, side, side)
#' plot(centered_caim)
#' }
read_caim <- function(path = NULL,
                      fill_na = "max",
                      fill_value = NULL,
                      rgb_names = TRUE) {

  .check_vector(path, "character", 1, allow_null = TRUE)
  .check_vector(rgb_names, "logical", 1)
  if (is.null(path)) {
    path <- system.file("external/example.tif", package = "rcaiman")
  }
  .assert_file_exists(path)
  .assert_choice(fill_na, c("max", "min", "value", "none"))
  .check_vector(fill_value, "numeric", 1, allow_null = TRUE)

  # Preserve image row order explicitly, including in files without georeferencing.
  r <- terra::rast(path, noflip = TRUE)

  r <- set_rcaiman_geometry(r)

  if (fill_na != "none") {
    value <- switch(
      fill_na,
      max = .get_max(r),
      min = .get_min(r),
      value = fill_value
    )

    r[is.na(r)] <- value
  }

  if (rgb_names && terra::nlyr(r) == 3) names(r) <- c("Red", "Green", "Blue")
  r
}


#' @rdname read_caim
#' @export
write_caim <- function(caim, path, bit_depth) {
  .check_vector(path, "character", 1)

  if (!any(bit_depth == 16, bit_depth == 8)) {
    stop("bit_depth should be 8 or 16.")
  }

  caim <- set_rcaiman_geometry(caim)

  file_name <- basename(path)
  file_name <- .assert_file_extension(file_name, "tif")

  if (bit_depth == 8) {
    suppressWarnings(
      terra::writeRaster(
        caim,
        file.path(dirname(path), file_name),
        filetype = "GTiff",
        datatype = "INT1U",
        overwrite = TRUE,
        NAflag = 2^8
      )
    )
  } else {
    suppressWarnings(
      terra::writeRaster(
        caim,
        file.path(dirname(path), file_name),
        filetype = "GTiff",
        datatype = "INT2U",
        overwrite = TRUE,
        NAflag = 2^16
      )
    )
  }
}



