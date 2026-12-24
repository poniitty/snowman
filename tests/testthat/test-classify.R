test_that("snow and vegetation are told apart, also where the surface temperature is missing", {
  skip_if_not_installed("lightgbm")
  s <- fake_site()
  suppressMessages(classify_landsat(s$table, s$site, s$base))
  for (f in s$files) {
    v <- terra::values(terra::rast(file.path(s$base, s$site, "classifications", f)))
    expect_equal(colnames(v), c("class", "land", "water", "snow", "cloud", "artif"))
    expect_false(anyNA(v[, "class"]))
    snow <- rep(1:30, each = 30) <= 15
    expect_gt(mean(v[snow, "class"] == 3), 0.9)
    expect_gt(mean(v[!snow, "class"] == 1), 0.9)
    expect_true(all(abs(rowSums(v[, -1]) - 100) <= 3))
  }
})

test_that("scenes without any surface temperature are classified, with or without the empty layer", {
  skip_if_not_installed("lightgbm")
  s <- fake_site(st_gap = 1:30)                                              # no temperature in the TM image
  f <- "LT05_L2SR_196011_19950512_20200912_02_T1_093000GMT.tif"                 # a product without the layer
  r <- terra::rast(file.path(s$img, s$files[2]))
  terra::writeRaster(r[[names(r) != "ST_B6"]], file.path(s$img, f), datatype = "INT2U", NAflag = 0)
  tab <- rbind(s$table[2, ], data.frame(file = f, satid = "LT05", date = as.Date("1995-05-12")))
  suppressMessages(classify_landsat(tab, s$site, s$base))
  snow <- rep(1:30, each = 30) <= 15
  for (x in tab$file) {
    v <- terra::values(terra::rast(file.path(s$base, s$site, "classifications", x)))[, "class"]
    expect_false(anyNA(v))
    expect_gt(mean(v[snow] == 3), 0.9)
    expect_gt(mean(v[!snow] == 1), 0.9)
  }
})

test_that("the bands get the OLI names, also when the temperature layer is missing", {
  s <- fake_site()
  nm <- c("B1", "B2", "B3", "B4", "B5", "B6", "B7", "B10", "QA", "RADSAT")
  for (f in s$files) {
    r <- terra::rast(file.path(s$img, f)); tm <- startsWith(f, "LT05")
    a <- landsat_bands(r, substr(f, 1, 4)); b <- landsat_bands(r[[!grepl("^ST_", names(r))]], substr(f, 1, 4))
    expect_equal(names(a), nm); expect_equal(names(b), nm)
    expect_equal(terra::values(b)[, -8], terra::values(a)[, -8])
    expect_true(all(is.na(terra::values(b)[, 8])))
    expect_equal(terra::values(a)[, "B5"], terra::values(r)[, if (tm) "SR_B4" else "SR_B5"])     # near infrared
    expect_equal(terra::values(a)[, "B10"], terra::values(r)[, if (tm) "ST_B6" else "ST_B10"])
    expect_equal(all(is.na(terra::values(a)[, "B1"])), tm)
  }
})

test_that("the median bands are paired with the image bands as in the training data of the model", {
  own <- paste0("B", 1:7); shifted <- c("B2", "B3", "B4", "B5", "B6", "B7", "B10")
  v <- function(s) readRDS(snowman_model_file(s))$vars
  expect_equal(median_pairs("LC08", v("LC08")), own)
  # the models of November 2026 were trained one band off; when they are replaced by models trained with
  # matching bands (without mr_diff_B1), the pairs follow and these two lines go
  expect_equal(median_pairs("LT05", v("TM05")), shifted)
  expect_equal(median_pairs("LE07", v("LE07")), shifted)
  new <- setdiff(v("TM05"), "mr_diff_B1")
  expect_equal(median_pairs("LT05", new), own)
  expect_equal(median_pairs("LE07", new), own)
})
