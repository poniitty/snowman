# ==========================================================================
# One image from the WRS rows of a pass
#
# Where a site lies in two WRS rows of a path, each row is a product of its own: cut from the same pass, but
# with its own georeference. Two Tier 1 rows fit each other. A Tier 2 row can be displaced by kilometres
# against the other one, and the average of the two (snowman up to 0.2.1) then showed the ground twice. The rows
# are therefore laid on each other by what they show in their overlap, and the second one only fills what the
# first leaves empty.
# ==========================================================================

# Internal: the order in which rows are used: Tier 1 first (it sets the place of the image), then the one with
# most data (`data`: share of the area with data, or NULL)
row_order <- function(files, data = NULL) {
  tier <- vapply(strsplit(basename(files), "_"), function(z) if (length(z) >= 7) z[7] else NA_character_, "")
  if (is.null(data)) data <- rep(0, length(files))
  data[is.na(data)] <- 0
  order(!tier %in% "T1", -data)
}

# Internal: how far the content of row b lies from that of row a, in whole pixels (columns east, rows south);
# c(0, 0) where the overlap does not show it. a, b: image files on the same grid, or what geo_read() returns.
# The two rows hold the same pixels of the same pass, so their patterns agree almost perfectly at the right
# shift: only rows that do not agree as they are (correlation below 0.6) are searched.
row_shift <- function(a, b, min_n = 1500) {
  if (is.character(a)) a <- geo_read(a)
  if (is.character(b)) b <- geo_read(b)
  if (is.null(a$tex)) a$tex <- geo_texture(a$x, a$ok)
  if (is.null(b$tex)) b$tex <- geo_texture(b$x, b$ok)
  agree <- function(dx, dy) {
    nr <- nrow(a$x); nc <- ncol(a$x)
    r <- seq_len(nr); k <- seq_len(nc); r <- r[r + dy >= 1 & r + dy <= nr]; k <- k[k + dx >= 1 & k + dx <= nc]
    o <- a$ok[r, k] & b$ok[r + dy, k + dx]
    if (sum(o) < min_n) return(NA_real_)
    A <- a$tex[r, k][o]; B <- b$tex[r + dy, k + dx][o]
    sum(A * B) / sqrt(sum(A^2) * sum(B^2))
  }
  r0 <- agree(0, 0)
  if (is.finite(r0) && r0 >= 0.6) return(c(0L, 0L))
  fr <- geo_frame(nrow(a$x), ncol(a$x), max(4, floor(min(dim(a$x)) * 0.6)))
  xc <- function(p, q) Re(stats::fft(Conj(geo_fft(p, fr)) * geo_fft(q, fr), inverse = TRUE)[fr$iy, fr$ix]) / (fr$P * fr$Q)
  n <- xc(a$ok * 1, b$ok * 1)
  z <- xc(a$tex, b$tex) / sqrt(pmax(n, 1)); z[n < min_n] <- NA
  if (sum(!is.na(z)) < 200) return(c(0L, 0L))
  p <- geo_peak((z - stats::median(z, na.rm = TRUE)) / stats::mad(z, na.rm = TRUE), fr)
  r <- agree(p$dx, p$dy)
  clear <- p$z >= 12 && p$z >= 1.5 * p$z2 && isTRUE(r >= 0.4) && !isTRUE(r < r0 + 0.1)
  if (clear) as.integer(c(p$dx, p$dy)) else c(0L, 0L)
}

# Internal: one image `filename` from the rows `files` (on the same grid). The first one sets the place; every
# further row is moved onto it (row_shift()) and fills only pixels where the first one has no data, or data in fewer
# bands (the edges of a row). The quality layers are bit fields, so they go with the pixel they belong to.
join_rows <- function(files, filename) {
  rs <- lapply(files, terra::rast)
  nm <- unique(unlist(lapply(rs, names)))
  nm <- c(sort(grep("^SR_", nm, value = TRUE)), sort(grep("^ST_", nm, value = TRUE)), sort(grep("^QA_", nm, value = TRUE)))
  nr <- terra::nrow(rs[[1]]); nc <- terra::ncol(rs[[1]])
  read <- function(r) {
    v <- terra::values(r)
    w <- matrix(NA_real_, nrow(v), length(nm), dimnames = list(NULL, nm)); w[, colnames(v)] <- v
    w
  }
  oli <- grepl("^L[CO]0[89]", basename(files[1]))
  nir <- if (oli) "SR_B5" else "SR_B4"
  sr <- grep("^SR_", nm)
  seen <- function(w) { q <- w[, "QA_PIXEL"]; !is.na(q) & bitwAnd(as.integer(q), 1L) == 0L }
  bands <- function(w) seen(w) * (1 + rowSums(!is.na(w[, sr, drop = FALSE])))
  look <- function(w) {
    ok <- seen(w) & !is.na(w[, nir]); x <- w[, nir] * 2.75e-05 - 0.2; x[!ok] <- 0
    m <- function(v) matrix(v, nr, nc, byrow = TRUE)
    list(x = m(x), ok = m(ok))
  }
  out <- read(rs[[1]]); shifts <- list(c(0L, 0L))
  for (k in seq_along(files)[-1]) {
    w <- read(rs[[k]])
    s <- row_shift(look(out), look(w)); shifts[[k]] <- s
    if (any(s != 0)) {                                                 # its content lies s east / south: moved back
      r <- rep(seq_len(nr), each = nc) + s[2]; cc <- rep.int(seq_len(nc), nr) + s[1]
      i <- r >= 1 & r <= nr & cc >= 1 & cc <= nc
      v <- w; v[] <- NA
      v[i, ] <- w[(r[i] - 1) * nc + cc[i], ]; w <- v
    }
    i <- bands(w) > bands(out)
    out[i, ] <- w[i, ]
  }
  out[!seen(out), "QA_PIXEL"] <- 1                                     # the fill value of QA_PIXEL
  x <- terra::rast(rs[[1]], nlyrs = length(nm)); terra::values(x) <- out; names(x) <- nm
  write_landsat_image(x, filename)
  invisible(shifts)
}

# Internal: joins the rows (files) of one pass into the first file; the others are deleted. TRUE, or the error
# message.
mosaic_rows <- function(files, image_dir) {
  tryCatch({
    out_file <- file.path(image_dir, files[1])
    tmp_file <- paste0(out_file, ".part")
    join_rows(file.path(image_dir, files), tmp_file)
    if (!file.rename(tmp_file, out_file)) stop("could not replace ", out_file)
    unlink(file.path(image_dir, files[-1]))
    TRUE
  }, error = function(e) conditionMessage(e))
}
