# A tiny synthetic Landsat site (30 x 30 pixels): snow in the upper half, vegetation in the lower half
qa_value <- c(clear = 21824, cloud = 22280, snow = 30048, tm_clear = 5440, tm_snow = 13600, fill = 1)

fake_image <- function(dir, file, tm = FALSE, rows = 1:30, st_gap = NULL, shift = 0) {
  nr <- 30; nc <- 30
  bands <- if (tm) c(paste0("SR_B", c(1:5, 7)), "ST_B6") else c(paste0("SR_B", 1:7), "ST_B10")
  r <- terra::rast(nrows = nr, ncols = nc, xmin = 5e5, xmax = 5e5 + 30 * nc, ymin = 7.6e6, ymax = 7.6e6 + 30 * nr,
                   crs = "EPSG:32634", nlyrs = length(bands) + 2)
  names(r) <- c(bands, "QA_PIXEL", "QA_RADSAT")
  row <- rep(seq_len(nr), each = nc)
  snow <- row + shift <= nr / 2
  dn <- function(refl) round((refl + 0.2) / 2.75e-05)
  sn <- c(blue = 0.80, green = 0.78, red = 0.76, nir = 0.68, swir1 = 0.08, swir2 = 0.06)
  vg <- c(blue = 0.03, green = 0.05, red = 0.04, nir = 0.30, swir1 = 0.16, swir2 = 0.08)
  ord <- if (tm) c("blue", "green", "red", "nir", "swir1", "swir2") else
    c("blue", "blue", "green", "red", "nir", "swir1", "swir2")
  set.seed(nchar(file) + shift)
  v <- vapply(ord, function(b) dn(ifelse(snow, sn[[b]], vg[[b]]) * (1 + stats::rnorm(nr * nc, 0, 0.03))), numeric(nr * nc))
  st <- round((ifelse(snow, 271, 288) - 149) / 0.00341802)
  v <- cbind(v, st, ifelse(snow, qa_value[[if (tm) "tm_snow" else "snow"]], qa_value[[if (tm) "tm_clear" else "clear"]]), 0)
  out <- !row %in% rows
  v[out, ] <- NA; v[out, ncol(v) - 1] <- 1
  if (!is.null(st_gap)) v[(rep(seq_len(nc), nr)) %in% st_gap, length(bands)] <- NA
  terra::values(r) <- v
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  terra::writeRaster(r, file.path(dir, file), datatype = "INT2U", NAflag = 0, overwrite = TRUE)
  invisible(snow)
}

fake_site <- function(st_gap = 11:14) {
  base <- tempfile("snowman"); site <- "fake"
  img <- file.path(base, site, "imagery"); pred <- file.path(base, site, "predictors")
  files <- c("LC08_L2SP_196011_20200515_20200825_02_T1_100830GMT.tif", "LT05_L2SP_196011_19950520_20200912_02_T1_093000GMT.tif")
  fake_image(img, files[1]); fake_image(img, files[2], tm = TRUE, st_gap = st_gap)
  dir.create(pred)
  t0 <- terra::rast(file.path(img, files[1]))[[1]]
  put <- function(v, f, nm = NULL) {
    x <- terra::rast(t0, nlyrs = NCOL(v)); terra::values(x) <- v
    if (!is.null(nm)) names(x) <- nm
    terra::writeRaster(x, file.path(pred, f), overwrite = TRUE)
  }
  n <- terra::ncell(t0)
  put(500 + terra::yFromCell(t0, seq_len(n)) %% 900 / 20, "COPDEM.tif")
  put(rep(286, n), "slope.tif"); put(rep(30, n), "ESALC.tif"); put(rep(0, n), "ESAW.tif")
  med <- matrix(rep(round((c(0.03, 0.03, 0.05, 0.04, 0.3, 0.16, 0.08) + 0.2) / 2.75e-05), each = n), n)
  put(med, "medianlandsat_5.tif", paste0("B", 1:7))
  put(matrix(rep(c(0.76, -0.5, -0.1, 0.17, 0.04), each = n), n), "medianindices.tif", c("ndvi", "ndsi", "kbri", "swm", "bitm"))
  list(base = base, site = site, img = img, files = files,
       table = data.frame(file = files, satid = substr(files, 1, 4), date = as.Date(c("2020-05-15", "1995-05-20"))))
}

# A small LightGBM model on the matrix x; y: 0, 1, ... in the order of the classes
tiny_model <- function(x, y, classes = c("1", "3"), info = NULL) {
  b <- lightgbm::lgb.train(list(objective = "multiclass", num_class = length(classes), num_threads = 1, verbose = -1),
                           lightgbm::lgb.Dataset(x, label = y), nrounds = 5)
  s2_model(b, vars = colnames(x), classes = classes, info = info)
}
