# A synthetic landscape with Landsat scenes of known geolocation errors, for the check of locate_landsat().
# The "world" is larger than the site, so that displaced scenes show ground from outside it.

# smooth random field (wavelengths of about `s` pixels), mean 0, sd 1
smooth_field <- function(n, s, seed) {
  set.seed(seed)
  k <- pmin(0:(n - 1), n:1) / n
  f <- outer(k, k, function(a, b) exp(-2 * (pi * s)^2 * (a^2 + b^2)))
  x <- Re(stats::fft(stats::fft(matrix(stats::rnorm(n * n), n)) * f, inverse = TRUE))
  (x - mean(x)) / stats::sd(as.vector(x))
}

geo_world <- function(n = 140, margin = 90, seed = 1) {
  N <- n + 2 * margin
  ground <- smooth_field(N, 1, seed) + 0.7 * smooth_field(N, 3, seed + 1)        # vegetation, streams, rocks
  hill <- smooth_field(N, 18, seed + 2)
  snow <- smooth_field(N, 1.5, seed + 3) + 0.5 * ground                          # drifts, bare ridges
  list(n = n, margin = margin, h = 600 + 300 * hill, summer = 0.28 + 0.03 * ground, winter = 0.65 + 0.05 * snow)
}

# near-infrared reflectance of the site in a scene whose content lies dx columns east and dy rows south of its
# place, read with an offset (ox, oy); relief: pixels per metre of elevation (east, south) in an image without
# terrain correction
geo_view <- function(w, season, dx = 0, dy = 0, ox = 0, oy = 0, relief = c(0, 0)) {
  g <- w[[season]]; r <- w$margin + seq_len(w$n); k <- r
  R <- matrix(r, w$n, w$n); K <- matrix(k, w$n, w$n, byrow = TRUE)
  R <- R + oy - dy; K <- K + ox - dx
  at <- function(m, a, b) m[cbind(as.vector(a), as.vector(b))]
  if (any(relief != 0)) {                                   # where the ground shown here is: a few iterations
    R0 <- R; K0 <- K
    for (i in 1:6) {
      h <- at(w$h, pmin(pmax(round(R), 1), nrow(g)), pmin(pmax(round(K), 1), ncol(g))) - 600
      R <- R0 - matrix(h * relief[2], w$n); K <- K0 - matrix(h * relief[1], w$n)
    }
  }
  R <- pmin(pmax(R, 1), nrow(g) - 1); K <- pmin(pmax(K, 1), ncol(g) - 1)
  a <- floor(R); b <- floor(K); u <- R - a; v <- K - b                 # (bilinear for parts of a pixel)
  matrix((1 - u) * (1 - v) * at(g, a, b) + (1 - u) * v * at(g, a, b + 1) + u * (1 - v) * at(g, a + 1, b) +
           u * v * at(g, a + 1, b + 1), w$n)
}

# writes an image: `nir` reflectance (matrix); cloud (TRUE/FALSE matrix): opaque cloud; haze: added brightness that
# the QA band calls cloud; empty: pixels without data
geo_image <- function(file, nir, cloud = NULL, haze = 0, empty = NULL, snow = FALSE, seed = 1, noise = 0.004) {
  n <- nrow(nir); set.seed(seed)
  tm <- grepl("^L[TE]", basename(file)); sat <- substr(basename(file), 1, 4)
  bands <- if (tm) c(paste0("SR_B", c(1:5, 7)), "ST_B6") else c(paste0("SR_B", 1:7), "ST_B10")
  nir <- nir * (1 - haze) + haze * 0.5 + stats::rnorm(n * n, 0, noise)
  qa <- matrix(if (snow) (if (tm) 13600 else 30048) else if (tm) 5440 else 21824, n, n)
  if (haze > 0) qa[] <- if (tm) 5896 else 22280
  if (!is.null(cloud)) { nir[cloud] <- 0.7 + stats::rnorm(sum(cloud), 0, 0.03); qa[cloud] <- if (tm) 5896 else 22280 }
  dn <- round((as.vector(t(nir)) + 0.2) / 2.75e-05); q <- as.vector(t(qa))
  v <- cbind(matrix(dn, n * n, length(bands) - 1), 41000, q, 0)
  if (!is.null(empty)) { i <- as.vector(t(empty)); v[i, ] <- NA; v[i, ncol(v) - 1] <- 1 }
  r <- terra::rast(nrows = n, ncols = n, xmin = 5e5 + 15, xmax = 5e5 + 15 + 30 * n, ymin = 7.6e6 + 15,
                   ymax = 7.6e6 + 15 + 30 * n, crs = "EPSG:32634", nlyrs = ncol(v),
                   names = c(bands, "QA_PIXEL", "QA_RADSAT"))
  terra::values(r) <- v
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  terra::writeRaster(r, file, datatype = "INT2U", NAflag = 0, overwrite = TRUE, filetype = "GTiff")
  invisible(file)
}

geo_name <- function(sat, tier, date, row = "011", path = "196", time = "100830")
  sprintf("%s_L2SP_%s%s_%s_20200825_02_%s_%sGMT.tif", sat, path, row, format(as.Date(date), "%Y%m%d"), tier, time)

# A site with 5 Tier 1 scenes of Landsat 7-8 in July and in April (snow), and the scenes `cases`: a list of
# lists(file, season, ...) with the arguments of geo_view() and geo_image()
geo_site <- function(w, cases, refs = TRUE) {
  base <- tempfile("geo")
  site <- "synthetic"
  img <- file.path(base, site, "imagery")
  pred <- file.path(base, site, "predictors")
  dir.create(pred, recursive = TRUE)
  good <- if (!refs) list() else c(
    lapply(1:5, function(i) list(file = geo_name(c("LC08", "LE07")[i %% 2 + 1], "T1", sprintf("%d-07-%02d", 2013 + i, 8 + i)),
                                 season = "summer")),
    lapply(1:5, function(i) list(file = geo_name(c("LC08", "LE07")[i %% 2 + 1], "T1", sprintf("%d-04-%02d", 2013 + i, 18 + i)),
                                 season = "winter", snow = TRUE)))
  all <- c(good, cases)
  for (i in seq_along(all)) {
    x <- all[[i]]
    v <- x[intersect(names(x), c("dx", "dy", "relief"))]
    p <- x[intersect(names(x), c("cloud", "haze", "empty", "snow", "noise"))]
    nir <- if (is.null(x$nir)) do.call(geo_view, c(list(w, x$season), v)) else x$nir
    do.call(geo_image, c(list(file.path(img, x$file), nir, seed = i), p))
  }
  h <- terra::rast(terra::rast(file.path(img, all[[1]]$file)), nlyrs = 1)
  i <- w$margin + seq_len(w$n); terra::values(h) <- as.vector(t(w$h[i, i]))
  terra::writeRaster(h, file.path(pred, "COPDEM.tif"))
  tab <- suppressMessages(search_image_df(site, base))
  cls <- file.path(base, site, "classifications"); dir.create(cls)
  for (f in tab$file) writeLines("a classification", file.path(cls, f))
  list(base = base, site = site, img = img, dir = file.path(base, site), cls = cls, cases = cases, w = w,
       aside = file.path(img, "geolocation_rejected"), log = file.path(base, site, "geolocation_landsat.csv"))
}

# stands in for the download: the scenes of the site as they are read with an offset
geo_archive <- function(s, fail = character(0)) {
  force(s); force(fail)
  function(file, dx, dy, out, grid, ...) {
    if (file %in% fail) stop("no connection")
    x <- Filter(function(z) z$file == file, s$cases)[[1]]
    v <- x[intersect(names(x), c("dx", "dy", "relief"))]
    p <- x[intersect(names(x), c("cloud", "haze", "empty", "snow", "noise"))]
    do.call(geo_image, c(list(out, do.call(geo_view, c(list(s$w, x$season, ox = dx, oy = dy), v)), seed = 99), p))
    TRUE
  }
}
