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
  bundled <- function(s) readRDS(snowman_model_file(s))
  expect_equal(median_pairs("LC08", bundled("LC08")), own)
  # the TM and ETM+ models of November 2026 were trained one band off: these two lines go when they are replaced
  expect_equal(median_pairs("LT05", bundled("TM05")), shifted)
  expect_equal(median_pairs("LE07", bundled("LE07")), shifted)
  # a LightGBM model shows it itself: mr_diff_B7 is the median minus the image, or minus the temperature
  set.seed(1)
  y <- rep(0:1, each = 300); d <- cbind(mr_diff_B1 = rnorm(600), mr_diff_B7 = rnorm(600, 5000 * y, 2000))
  model <- function(x) {
    b <- lightgbm::lgb.train(list(objective = "multiclass", num_class = 2, num_threads = 1, verbose = -1),
                             lightgbm::lgb.Dataset(x, label = y), nrounds = 5)
    s2_model(b, vars = colnames(x), classes = c("1", "3"))
  }
  expect_equal(median_pairs("LT05", model(d)), own)
  d[, "mr_diff_B7"] <- d[, "mr_diff_B7"] - 30000
  expect_equal(median_pairs("LE07", model(d)), shifted)
  # forests, and models without mr_diff_B7: by mr_diff_B1
  forest <- function(...) list(type = "rfsrc", vars = c(...))
  expect_equal(median_pairs("LE07", forest("B2", "mr_diff_B1", "mr_diff_B7")), shifted)
  expect_equal(median_pairs("LE07", forest("B2", "mr_diff_B7")), own)
  expect_equal(median_pairs("LT05", model(cbind(B2 = y + d[, 1], mr_diff_B5 = d[, 2]))), own)
})

test_that("the models that classified a site are recorded", {
  d <- tempfile("cls_"); dir.create(d)
  f1 <- file.path(d, "latest_TM05.rds"); f2 <- file.path(d, "latest_LC08.rds")
  saveRDS(list(a = 1), f1); saveRDS(list(a = 2), f2)
  record_classifier_models(d, c(TM05 = f1, LC08 = f2), c(TM05 = 3, LC08 = 7))
  record_classifier_models(d, c(LC08 = f2), 2, force = TRUE)
  r <- utils::read.csv(file.path(d, "classifier_models.csv"), stringsAsFactors = FALSE)
  expect_equal(nrow(r), 3)
  expect_equal(r$sensor, c("TM05", "LC08", "LC08")); expect_equal(r$images, c(3, 7, 2))
  expect_equal(r$model_md5[2], r$model_md5[3]); expect_false(r$model_md5[1] == r$model_md5[2])
  expect_equal(r$model_md5[1], unname(tools::md5sum(f1)))
  expect_equal(r$redone, c(FALSE, FALSE, TRUE))
  expect_silent(record_classifier_models(d, character(0), integer(0)))               # nothing to record
  expect_warning(record_classifier_models(file.path(d, "none", "x"), c(S2 = f1), 1), "could not be written")
})
