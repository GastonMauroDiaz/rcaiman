test_that("reading the RAW-derived demo TIFF preserves its pixel orientation", {
  path <- system.file("external/DSCN4248.tif", package = "rcaiman")
  r <- read_caim(path, fill_na = "none")
  expect_equal(dim(r), c(1924, 2576, 1))

  # Fixed row/column observations verified with an independent TIFF decoder.
  # Comparing only with terra::rast() would miss a change in terra's orientation.
  rows <- c(400, 650, 900, 1150, 1400)
  cols <- c(700, 1000, 1300, 1600, 1900)
  cells <- terra::cellFromRowCol(r, rows, cols)
  expect_equal(as.numeric(terra::extract(r, cells)[[1]]), c(0, 2, 173, 6, 0))
})

test_that("reading an RGB image and cropping preserve bands and cells", {
  path <- system.file("external/DSCN4500.JPG", package = "rcaiman")
  r <- read_caim(path, fill_na = "none")
  expect_setequal(names(r), c("Red", "Green", "Blue"))
  # Fixed values from an independent JPEG decoder also check image orientation.
  cells <- terra::cellFromRowCol(r, c(650, 1150), c(1000, 1600))
  expect_equal(unname(as.matrix(terra::extract(r, cells))),
               matrix(c(45, 79, 114, 137, 143, 175), nrow = 2))
  cropped <- crop_caim(r, c(3, 3), width = 6, height = 6)
  cells <- terra::cellFromRowCol(r, rep(3:8, each = 6), rep(3:8, times = 6))
  expect_equal(dim(cropped), c(6, 6, 3))
  expect_equal(terra::values(cropped), terra::values(r)[cells, ])
})

test_that("an unreferenced TIFF keeps its row order even when reading warns", {
  # 16-bit TIFF without spatial tags, written with tiff::writeTIFF():
  # matrix(1:12, nrow = 3, byrow = TRUE) / 65535, bits.per.sample = 16.
  path <- test_path("fixtures", "unreferenced-image.tif")
  expected <- matrix(as.numeric(1:12), nrow = 3, byrow = TRUE)
  r <- read_caim(path, fill_na = "none")
  expect_equal(as.matrix(r, wide = TRUE), expected)

  # An unrelated GDAL warning must not change pixel orientation or be swallowed.
  original_rast <- terra::rast
  local_mocked_bindings(rast = function(...) {
    warning("Unrelated reader warning", call. = FALSE)
    original_rast(...)
  }, .package = "terra")
  expect_warning(r <- read_caim(path, fill_na = "none"), "Unrelated reader warning")
  expect_equal(as.matrix(r, wide = TRUE), expected)
})

test_that("image writing and reading preserve row, column and band order", {
  # Every cell differs, so a flip cannot pass unnoticed as with a uniform image.
  r <- set_rcaiman_geometry(terra::rast(nrows = 3, ncols = 4, nlyrs = 3))
  terra::values(r) <- matrix(seq_len(36), ncol = 3)
  paths <- vapply(seq_len(4), function(i) tempfile(fileext = ".tif"), character(1))
  on.exit(unlink(paths))
  i <- 0L
  for (depth in c(8, 16)) {
    for (bands in c(1, 3)) {
      i <- i + 1L
      original <- r[[seq_len(bands)]]
      if (depth == 16) original <- original * 1000
      write_caim(original, paths[i], depth)

      # Inspect the saved file before applying read_caim's processing.
      saved <- terra::rast(paths[i])
      restored <- read_caim(paths[i], fill_na = "none", rgb_names = FALSE)
      context <- paste(depth, "bits,", bands, "bands")
      expect_equal(dim(saved), dim(original), info = context)
      expect_equal(unname(terra::values(saved)),
                   unname(terra::values(original)), info = context)
      expect_equal(dim(restored), dim(original), info = context)
      expect_equal(unname(terra::values(restored)),
                   unname(terra::values(original)), info = context)
    }
  }
})
