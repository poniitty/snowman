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
  i <- row %in% 12:18
  expect_equal(m[i, "SR_B5"], round((a[i, "SR_B5"] + b[i, "SR_B5"]) / 2), tolerance = 1e-4)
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
