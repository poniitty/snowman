test_that("WRS rows are mosaicked without mixing the quality flags", {
  d <- tempfile("m")
  f <- c("LC08_L2SP_196011_20200515_20200825_02_T1_100830GMT.tif", "LC08_L2SP_196012_20200515_20200825_02_T1_100854GMT.tif")
  fake_image(d, f[1], rows = 1:18); fake_image(d, f[2], rows = 12:26, shift = 3)      # 18 rows; the overlap differs
  a <- terra::values(terra::rast(file.path(d, f[1]))); b <- terra::values(terra::rast(file.path(d, f[2])))
  expect_true(mosaic_rows(f, d))
  expect_equal(list.files(d), f[1])
  r <- terra::rast(file.path(d, f[1])); m <- terra::values(r)
  expect_equal(names(r), c(paste0("SR_B", 1:7), "ST_B10", "QA_PIXEL", "QA_RADSAT"))
  row <- rep(1:30, each = 30)
  expect_equal(m[row <= 18, "QA_PIXEL"], a[row <= 18, "QA_PIXEL"])                   # first row that has data
  expect_equal(m[row %in% 19:26, "QA_PIXEL"], b[row %in% 19:26, "QA_PIXEL"])         # not averaged with the fill value
  expect_true(all(m[row > 26, "QA_PIXEL"] == 1))
  expect_true(all(is.na(m[row > 26, "SR_B4"])))
  expect_false(any(qa_pixel_invalid(m[, "QA_PIXEL"])))
  # where both rows have data the first one stays: no averages
  i <- row %in% 12:18
  expect_equal(m[i, "SR_B5"], a[i, "SR_B5"])
  expect_equal(m[row %in% 19:26, "SR_B5"], b[row %in% 19:26, "SR_B5"])
})

test_that("a displaced WRS row is laid on the other one by what the two show", {
  w <- geo_world(); n <- w$n; row <- row(matrix(0, n, n)); d <- tempfile("m")
  f <- c(geo_name("LT05", "T2", "1990-07-12", row = "011"), geo_name("LT05", "T1", "1990-07-12", row = "012"))
  # the Tier 1 row covers the lower part, the Tier 2 row the upper part, displaced by 12 columns and -7 rows
  geo_image(file.path(d, f[1]), geo_view(w, "summer", dx = 12, dy = -7), empty = row > 90, seed = 5, noise = 0.001)
  geo_image(file.path(d, f[2]), geo_view(w, "summer"), empty = row < 60, seed = 5, noise = 0.001)
  expect_equal(row_order(f), 2:1)                                                    # Tier 1 sets the place
  expect_equal(row_order(sub("T2", "T1", f), c(0.4, 0.7)), 2:1)
  expect_equal(row_shift(file.path(d, f[2]), file.path(d, f[1])), c(12, -7))
  expect_true(mosaic_rows(f[2:1], d)); expect_equal(list.files(d), f[2])
  x <- geo_read(file.path(d, f[2])); truth <- geo_view(w, "summer")
  expect_equal(which(!x$ok), which((col(row) > n - 12 | row <= 7) & row < 60))       # the strips that the file lacks
  expect_gt(stats::cor(x$x[x$ok], truth[x$ok]), 0.99)
  expect_gt(stats::cor(x$x[x$ok & row < 60], truth[x$ok & row < 60]), 0.99)

  # rows that fit, rows without a common pattern, and rows with too small an overlap stay as they are
  a <- file.path(d, "a", f[2]); b <- file.path(d, "b", f[1])
  geo_image(a, geo_view(w, "summer"), empty = row < 60)
  geo_image(b, geo_view(w, "summer"), empty = row > 90, seed = 7); expect_equal(row_shift(a, b), c(0, 0))
  geo_image(b, 0.28 + 0.03 * smooth_field(n, 1, 9), empty = row > 90); expect_equal(row_shift(a, b), c(0, 0))
  geo_image(b, geo_view(w, "summer", dx = 12), empty = row > 65); expect_equal(row_shift(a, b), c(0, 0))
})

test_that("a row fills the edge of the other one, where some bands end", {
  d <- tempfile("m")
  f <- c("LC08_L2SP_196011_20200515_20200825_02_T1_100830GMT.tif", "LC08_L2SP_196012_20200515_20200825_02_T1_100854GMT.tif")
  fake_image(d, f[1], rows = 1:18); fake_image(d, f[2], rows = 12:26)
  r <- terra::rast(file.path(d, f[1])); r <- r * 1; v <- terra::values(r); row <- rep(1:30, each = 30)
  v[row == 18, c("SR_B1", "SR_B2")] <- NA; terra::values(r) <- v
  terra::writeRaster(r, file.path(d, f[1]), datatype = "INT2U", NAflag = 0, overwrite = TRUE)
  b <- terra::values(terra::rast(file.path(d, f[2])))
  expect_true(mosaic_rows(f, d)); m <- terra::values(terra::rast(file.path(d, f[1])))
  expect_equal(m[row == 18, ], b[row == 18, ]); expect_equal(m[row < 18, ], v[row < 18, ])
})

test_that("impossible QA_PIXEL values are recognised, real ones are not", {
  real <- c(1, 21824, 21826, 21888, 21952, 22018, 22080, 22280, 23826, 23888, 24088, 30048, 54596, 55052, # OLI
            5440, 5442, 5504, 5698, 5896, 7440, 7698, 7696, 13600, 13858, 13856)                        # TM, ETM+
  expect_false(any(qa_pixel_invalid(real)))
  mix <- utils::combn(c(1, 21824, 22280, 23888, 30048), 2, function(z) floor(mean(z)))
  expect_true(all(qa_pixel_invalid(mix)))
  expect_false(qa_pixel_invalid(NA))
})

test_that("images with averaged flags are found", {
  s <- fake_site(); bad <- "LC08_L2SP_196011_20200531_20200825_02_T1_100830GMT.tif"
  r <- terra::rast(file.path(s$img, s$files[1])); q <- r[["QA_PIXEL"]]
  r[["QA_PIXEL"]] <- terra::ifel(terra::init(q, "row") > 20, 10912, q)
  terra::writeRaster(r, file.path(s$img, bad), datatype = "INT2U", NAflag = 0)
  x <- suppressMessages(repair_landsat_qa(s$site, s$base, repair = FALSE))
  expect_equal(x$file, bad)
  expect_equal(x$share, 1 / 3, tolerance = 1e-3)
})

test_that("several images are repaired, also at a site without the columns of the geolocation check", {
  s <- fake_site(); f <- paste0("LC08_L2SP_196011_", c("20200531", "20200616"), "_20200825_02_T1_100830GMT.tif")
  r <- terra::rast(file.path(s$img, s$files[1])); q <- r[["QA_PIXEL"]]
  r[["QA_PIXEL"]] <- terra::ifel(terra::init(q, "row") > 20, 10912, q)
  for (x in f) terra::writeRaster(r, file.path(s$img, x), datatype = "INT2U", NAflag = 0)
  table <- data.frame(file = c(s$files, f), date = "2020-05-31", satid = "LC08")
  write.csv(table, file.path(s$img, "lss_final.csv"), row.names = FALSE)
  at <- list()
  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = function(file, dx, dy, out, grid, one_row) {
    at[[file]] <<- c(dx, dy)
    file.copy(file.path(s$img, s$files[1]), out)
    TRUE
  })
  x <- suppressMessages(repair_landsat_qa(s$site, s$base))
  expect_setequal(x$file, f); expect_equal(x$repaired, c(TRUE, TRUE)); expect_equal(at[f], stats::setNames(list(c(0, 0), c(0, 0)), f))
  expect_equal(nrow(suppressMessages(repair_landsat_qa(s$site, s$base))), 0)
  expect_false(dir.exists(file.path(s$img, "repair_tmp")))
  # with offsets of the geolocation check
  for (x in f) terra::writeRaster(r, file.path(s$img, x), datatype = "INT2U", NAflag = 0, overwrite = TRUE)
  table$geo_dx <- c(0, 0, 3, NA); table$geo_dy <- c(0, 0, -2, NA); write.csv(table, file.path(s$img, "lss_final.csv"), row.names = FALSE)
  suppressMessages(repair_landsat_qa(s$site, s$base))
  expect_equal(at[f], stats::setNames(list(c(3, -2), c(0, 0)), f))
})
