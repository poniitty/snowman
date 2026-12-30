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
  bundled <- function(s) readRDS(snowman_model_file(s))
  expect_equal(model_median_pairs(bundled("LC08"), "LC08"), "own")
  # the TM and ETM+ models of November 2026 were trained one band off; models that replace them say how they pair the bands
  for (s in c("TM05", "LE07")) {
    m <- bundled(s)
    expect_equal(model_median_pairs(m, s), if (is.null(m$info$median_pairs)) "shifted" else m$info$median_pairs)
  }
  # a LightGBM model shows it itself: mr_diff_B7 is the median minus the image, or minus the temperature
  set.seed(1)
  y <- rep(0:1, each = 300); d <- cbind(mr_diff_B1 = rnorm(600), mr_diff_B7 = rnorm(600, 5000 * y, 2000))
  own <- tiny_model(d, y)
  expect_equal(model_median_pairs(own, "TM05"), "own")
  d[, "mr_diff_B7"] <- d[, "mr_diff_B7"] - 30000
  shifted <- tiny_model(d, y)
  expect_equal(model_median_pairs(shifted, "LE07"), "shifted")
  # forests, and models without mr_diff_B7: by mr_diff_B1
  forest <- function(...) list(type = "rfsrc", vars = c(...))
  expect_equal(model_median_pairs(forest("B2", "mr_diff_B1", "mr_diff_B7"), "LE07"), "shifted")
  expect_equal(model_median_pairs(forest("B2", "mr_diff_B7"), "LE07"), "own")
  expect_equal(model_median_pairs(tiny_model(cbind(B2 = y + d[, 1], mr_diff_B5 = d[, 2]), y), "TM05"), "own")
  # a note in the model counts first
  own$info <- list(median_pairs = "shifted")
  expect_equal(model_median_pairs(own, "TM05"), "shifted")
})

test_that("the predictors are the differences, shares and pairs that they should be", {
  s <- fake_site(); pred <- file.path(s$base, s$site, "predictors")
  med <- terra::values(terra::rast(file.path(pred, "medianlandsat_5.tif")))
  for (f in s$files) {
    oli <- startsWith(f, "LC08"); sensor <- landsat_sensor(substr(f, 1, 4)); vars <- landsat_predictor_names(sensor)
    r <- terra::values(terra::rast(file.path(s$img, f)))
    own <- if (oli) paste0("SR_B", 1:7) else c(NA, paste0("SR_B", c(1:5, 7)))         # the image band of each OLI band
    d <- landsat_prep_predictors(as.data.frame(landsat_feature_stack(f, s$img, pred), na.rm = FALSE))
    expect_true(all(vars %in% names(d)))
    for (k in if (oli) 1:7 else 2:7) {
      expect_equal(d[[paste0("B", k)]], r[, own[k]], ignore_attr = TRUE)
      expect_equal(d[[paste0("mr_diff_B", k)]], med[, k] - r[, own[k]], ignore_attr = TRUE)
    }
    expect_equal(d$B5_B7, (d$B5 - d$B7) / (d$B5 + d$B7))
    expect_equal(d$B5_min5_B7_min5, (d$B5_min5 - d$B7_min5) / (d$B5_min5 + d$B7_min5))
    expect_equal(stats::median(d$slope), 2.862, tolerance = 1e-3); expect_equal(unique(as.character(d$esalc)), "30")
    expect_equal(range(d$snow_probs5), c(0, 1)); expect_equal(max(d$cloud_probs25), 0)
    expect_false(any(c("B10", "RADSAT") %in% names(d)))
    if (!oli) expect_false(any(c("B1", "mr_diff_B1") %in% names(d)))
    # only what is asked for
    few <- landsat_feature_stack(f, s$img, pred, vars = c("mr_diff_B6", "B5_min5_B7_min5"))
    expect_setequal(names(few), c("QA", paste0("B", if (oli) 1:7 else 2:7), "mr_diff_B6", "B5_min5", "B7_min5"))
  }
  # the pairs of the models until December 2026: the next image band, the temperature at the end
  f <- s$files[2]; r <- terra::values(terra::rast(file.path(s$img, f)))
  d <- terra::values(landsat_feature_stack(f, s$img, pred, vars = c("mr_diff_B1", "mr_diff_B7"), median_pairs = "shifted"))
  expect_equal(d[, "mr_diff_B1"], med[, 1] - r[, "SR_B1"], ignore_attr = TRUE)
  ok <- !is.na(r[, "ST_B6"])
  expect_equal(d[ok, "mr_diff_B7"], med[ok, 7] - r[ok, "ST_B6"], ignore_attr = TRUE)
  expect_false(anyNA(d[, "mr_diff_B7"]))
})

test_that("a model trained on the predictors gives the same probabilities in the classification", {
  s <- fake_site(); pred <- file.path(s$base, s$site, "predictors"); models <- tempfile("models_"); dir.create(models)
  snow <- rep(1:30, each = 30) <= 15
  want <- list()
  for (f in s$files) {
    sensor <- landsat_sensor(substr(f, 1, 4))
    d <- landsat_prep_predictors(as.data.frame(landsat_feature_stack(f, s$img, pred), na.rm = FALSE))
    set.seed(3)
    y <- as.integer(ifelse(stats::runif(900) < 0.2, !snow, snow)) * 2L                  # 0 land, 2 snow, with wrong labels
    y[sample(900, 60)] <- 1L
    m <- tiny_model(s2_model_matrix(d, landsat_predictor_names(sensor)), y, classes = c("1", "2", "3"),
                    info = list(sensor = sensor, median_pairs = "own", flat_slope = 2))
    saveRDS(m, file.path(models, paste0("latest_", sensor, ".rds")))
    expect_message(check_landsat_model(file.path(models, paste0("latest_", sensor, ".rds"))), "fits snowman")
    want[[f]] <- s2_predict_probs(m, d) * 100
  }
  suppressMessages(classify_landsat(s$table, s$site, s$base, model_dir = models))
  for (f in s$files) {
    v <- terra::values(terra::rast(file.path(s$base, s$site, "classifications", f)))
    expect_equal(v[, c("land", "water", "snow")], round(want[[f]]), ignore_attr = TRUE)
    expect_equal(v[, "class"], max.col(want[[f]], ties.method = "first"), ignore_attr = TRUE)
    expect_gt(length(unique(v[, "snow"])), 5)
  }
})

test_that("models that do not fit the predictors are refused, with the reason", {
  for (s in c("TM05", "LE07", "LC08")) expect_message(check_landsat_model(snowman_model_file(s)), "fits snowman")
  tm <- readRDS(snowman_model_file("TM05")); lc <- readRDS(snowman_model_file("LC08"))
  expect_silent(check_landsat_model(lc, quiet = TRUE))
  expect_error(check_landsat_model(tm, "LE07"), "trained for TM05, not for LE07")
  x <- lc; x$vars <- rev(x$vars)
  expect_error(check_landsat_model(x), "another order")
  x <- lc; x$vars[2] <- "elevation"
  expect_error(check_landsat_model(x), "does not calculate for LC08: elevation")
  x <- lc; x$classes <- c("land", "water", "snow", "cloud")
  expect_error(check_landsat_model(x), "its classes are land")
  x <- lc; x$info$sensor <- NULL
  expect_error(check_landsat_model(x), "Give the sensor")
  # values in other units, a wrong note on the median bands
  set.seed(2); y <- rep(0:1, each = 300)
  expect_silent(check_landsat_model(tiny_model(cbind(slope = 40 * y + runif(600)), y), "LC08", quiet = TRUE))
  expect_error(check_landsat_model(tiny_model(cbind(slope = 4000 * y + runif(600)), y), "LC08"), "snowman gives degrees")
  expect_error(check_landsat_model(tiny_model(cbind(B5 = 0.5 * y + runif(600) / 10), y), "LC08"), "digital numbers")
  m <- tiny_model(cbind(mr_diff_B7 = rnorm(600, 5000 * y - 30000, 2000)), y, info = list(median_pairs = "own"))
  expect_error(check_landsat_model(m, "TM05"), "paired as \"shifted\", not as \"own\"")
  # classify_landsat() stops before it classifies anything
  s <- fake_site(); d <- tempfile("models_"); dir.create(d); saveRDS(tm, file.path(d, "latest_LC08.rds"))
  expect_error(suppressMessages(classify_landsat(s$table, s$site, s$base, model_dir = d)), "trained for TM05, not for LC08")
  expect_length(list.files(file.path(s$base, s$site, "classifications"), "tif$"), 0)
})

test_that("a forest gets the land cover as it was trained with, as classes or as numbers", {
  skip_if_not_installed("randomForestSRC")
  set.seed(1); n <- 400
  d <- data.frame(B2 = rnorm(n), esalc = sample(c(10, 30, 60, 80), n, TRUE))
  y <- factor(ifelse(d$B2 + 2 * (d$esalc %in% c(30, 80)) + rnorm(n, 0, 0.2) > 1, 3, 1))
  p <- landsat_prep_predictors(d)
  expect_s3_class(p$esalc, "factor")
  for (x in list(d, p)) {
    m <- randomForestSRC::rfsrc(y ~ ., data = cbind(y = y, x), ntree = 40)
    pr <- s2_predict_probs(m, p)
    expect_gt(mean(colnames(pr)[max.col(pr)] == y), 0.95)
  }
})

test_that("a few images that fail give a warning, many stop the function", {
  res <- function(bad, n) lapply(seq_len(n), function(k) list(file = paste0("image", k), ok = k > bad, msg = if (k > bad) NA_character_ else "damaged"))
  expect_warning(x <- suppressMessages(summarise_classifications(res(2, 40))), "2 image\\(s\\) could not be classified")
  expect_length(x, 38)
  expect_error(suppressMessages(summarise_classifications(res(6, 40))), "6 of 40 images .*reason: damaged")
  expect_error(suppressMessages(summarise_classifications(res(2, 2))), "2 of 2 images")
  expect_warning(suppressMessages(summarise_classifications(res(20, 40), max_failed = 1)), "20 image")
  empty <- list(list(file = "a", ok = FALSE, msg = NA_character_))                      # hardly any data in the image: no failure
  expect_silent(suppressMessages(summarise_classifications(empty)))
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
  # images classified with another model than the one in use now
  expect_silent(warn_other_models(d, c(TM05 = f1, LC08 = f2)))
  expect_warning(warn_other_models(d, c(TM05 = f2, LC08 = f2)), "3 of TM05")
  expect_warning(warn_other_models(d, c(LC08 = f1)), "2 of LC08")                     # (the 7 before were classified again)
  record_classifier_models(d, c(LC08 = f1), 9, force = TRUE)
  expect_silent(warn_other_models(d, c(LC08 = f1)))
  expect_silent(warn_other_models(tempfile(), c(LC08 = f1)))                          # no record
  expect_warning(record_classifier_models(file.path(d, "none", "x"), c(S2 = f1), 1), "could not be written")
})

test_that("very dark pixels of Landsat 8-9, whose bands are stored as 0, get a class; real gaps do not", {
  skip_if_not_installed("lightgbm")
  s <- fake_site(); f <- file.path(s$img, s$files[1])
  r <- terra::rast(f); v <- terra::values(r); v[is.na(v)] <- 0
  dark <- 850:860; gap <- 40:45
  v[dark, c("SR_B1", "SR_B2", "SR_B4", "SR_B5")] <- 0
  v[gap, grepl("^SR_", colnames(v))] <- 0
  terra::values(r) <- v; terra::writeRaster(r, f, overwrite = TRUE, datatype = "INT2U", NAflag = 0)
  st <- terra::values(landsat_feature_stack(s$files[1], s$img, file.path(s$base, s$site, "predictors")))
  expect_true(all(st[dark, c("B1", "B2", "B4", "B5")] == 1)); expect_false(any(st[dark, c("B3", "B6", "B7")] == 1))
  expect_true(all(is.na(st[gap, "QA"]))); expect_false(anyNA(st[dark, "QA"]))
  suppressMessages(classify_landsat(s$table, s$site, s$base))
  k <- terra::values(terra::rast(file.path(s$base, s$site, "classifications", s$files[1])))[, "class"]
  expect_false(anyNA(k[dark])); expect_true(all(is.na(k[gap])))
})

test_that("a site without land cover gets the model fitted without it", {
  skip_if_not_installed("lightgbm")
  d <- tempfile("models_"); dir.create(d); p <- tempfile("pred_"); dir.create(p)
  cover <- function(v) terra::writeRaster(terra::rast(nrows = 4, ncols = 4, vals = v), file.path(p, "ESALC.tif"), overwrite = TRUE, datatype = "INT1U")
  set.seed(1); y <- rep(0:1, each = 300); x <- cbind(B6 = 9000 + 9000 * y + rnorm(600, 0, 500), esaw = runif(600))
  save <- function(vars, name) saveRDS(tiny_model(x[, vars, drop = FALSE], y, info = list(sensor = "LC08")), file.path(d, name))
  save(c("B6", "esaw"), "latest_LC08.rds")
  cover(30); expect_equal(basename(site_model_file("LC08", p, d)), "latest_LC08.rds")
  cover(0); expect_error(site_model_file("LC08", p, d), "latest_LC08_no_landcover.rds")
  save("B6", "latest_LC08_no_landcover.rds")
  expect_message(m <- site_model_file("LC08", p, d), "No land cover"); expect_equal(basename(m), "latest_LC08_no_landcover.rds")
  expect_equal(suppressMessages(basename(site_model_file("LC08", p, file = file.path(d, "latest_LC08.rds")))), "latest_LC08_no_landcover.rds")
  # and in classify_landsat()
  s <- fake_site(); e <- file.path(s$base, s$site, "predictors", "ESALC.tif")
  r <- terra::rast(e); terra::values(r) <- 0; unlink(e); terra::writeRaster(r, e)
  suppressMessages(classify_landsat(s$table[1, ], s$site, s$base, model_dir = d))
  rec <- utils::read.csv(file.path(s$base, s$site, "classifications", "classifier_models.csv"))
  expect_equal(rec$model_md5, unname(tools::md5sum(file.path(d, "latest_LC08_no_landcover.rds"))))
  # a model that does not use land cover is used everywhere
  save("B6", "latest_LC08.rds"); expect_equal(basename(site_model_file("LC08", p, d)), "latest_LC08.rds")
})

test_that("very dark pixels of Sentinel-2 before baseline 04.00 are read as the darkest value", {
  d <- tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE))
  b <- c("B02", "B03", "B04", "B08", "B11", "B12", "SCL")
  r <- terra::rast(nrows = 1, ncols = 6, xmin = 0, xmax = 60, ymin = 0, ymax = 10, crs = "EPSG:32634", nlyrs = 7, names = b)
  #        dark, all vis dark, bright edge, no data, no SWIR, defective
  terra::values(r) <- rbind(c(0, 300, 200, 400, 90, 80, 2), c(0, 0, 0, 0, 90, 80, 6), c(0, 4000, 4000, 4000, 900, 800, 11),
                            rep(0, 7), c(0, 300, 200, 400, 0, 0, 2), c(0, 300, 200, 400, 90, 80, 1))
  old <- "S2A_MSIL2A_T34WEC_20190410_20190410_101031GMT.tif"; new <- "S2A_MSIL2A_T34WEC_20230410_20230410_101031GMT.tif"
  for (f in c(old, new)) terra::writeRaster(r, file.path(d, f), datatype = "INT2U", NAflag = 0)
  v <- terra::values(read_sentinel2(old, d))
  expect_equal(unname(v[, "B02"]), c(1, 1, NA, NA, NA, NA))
  expect_equal(unname(v[, "B08"]), c(400, 1, 4000, NA, 400, 400))
  expect_equal(unname(v[2, c("B03", "B04", "B11")]), c(1, 1, 90))
  # after 04.00 a 0 is always missing data
  expect_true(all(is.na(terra::values(read_sentinel2(new, d))[, "B02"])))
})

test_that("terrain without a water mask for new models, with that of WorldCover for the earlier ones", {
  s <- fake_site(); on.exit(unlink(s$base, recursive = TRUE)); pred <- file.path(s$base, s$site, "predictors")
  t0 <- terra::rast(file.path(s$img, s$files[1]))[[1]]; n <- terra::ncell(t0)
  # left half: a lake (WorldCover) with artefacts of the DEM of up to 1 degree; right half: a slope
  lake <- terra::xFromCell(t0, seq_len(n)) < 5e5 + 450; set.seed(1)
  z <- ifelse(lake, 500 + runif(n, 0, 0.2), 500 + (terra::xFromCell(t0, seq_len(n)) - 5e5 - 450) / 2)
  put <- function(v, f) { x <- terra::rast(t0); terra::values(x) <- v; terra::writeRaster(x, file.path(pred, f), overwrite = TRUE) }
  put(z, "COPDEM.tif"); put(as.numeric(lake), "ESAW.tif"); put(ifelse(lake, 40, 2657), "slope.tif")
  stk <- function(...) terra::values(landsat_feature_stack(s$files[1], s$img, pred, vars = c("slope", "hillshade"), ...))
  new <- stk(); old <- stk(flat_slope = NULL)
  col <- rep(1:30, 30); row <- rep(1:30, each = 30); inner <- row %in% 3:28
  expect_true(all(new[inner & col %in% 3:13, "slope"] == 0)); expect_equal(new[inner & col %in% 18:28, "slope"], rep(26.57, 26 * 11), tolerance = 1e-3)
  sun <- landsat_sun(s$files[1], lon = 21.4, lat = 68.5)
  expect_equal(unique(round(new[inner & col %in% 3:13, "hillshade"], 2)), round(sin(sun$elev * pi / 180), 2))
  # WorldCover does not reach the new models
  put(rep(0, n), "ESAW.tif"); put(rep(3000, n), "slope.tif"); again <- stk()
  k <- inner & col %in% 2:29      # (the outermost pixels have the slope of slope.tif)
  expect_equal(again[k, "slope"], new[k, "slope"]); expect_equal(again[k, "hillshade"], new[k, "hillshade"], tolerance = 1e-6)
  # earlier models: slope 0 and the median of the hillshade on the water of WorldCover
  expect_true(all(old[lake, "slope"] == 0)); expect_true(all(old[!lake, "slope"] > 26)); expect_length(unique(old[lake, "hillshade"]), 1)
  # the model tells which: classify_landsat() passes it on
  y <- rep(0:1, each = 300); x <- cbind(slope = 20 * y + runif(600))
  expect_silent(check_landsat_model(tiny_model(x, y, info = list(flat_slope = 2)), "LC08", quiet = TRUE))
  expect_error(check_landsat_model(tiny_model(x, y, info = list(flat_slope = "2 degrees")), "LC08"), "flat_slope")
})
