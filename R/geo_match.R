# ==========================================================================
# Finding the place of an image by its fine pattern
#
# Helpers of locate_landsat() (a scene against the mean pattern of the season) and of join_rows() (two WRS
# rows of one pass against each other). The pattern is the near-infrared band minus its local mean, divided
# by its local spread: it follows ridges, streams and shores and hardly depends on the brightness, so scenes
# under snow, thin cloud or haze show it too. Every shift is tried at once with FFTs.
#
# Base R and terra only: geo_cluster() sends these functions to the parallel workers.
# ==========================================================================

# Internal: sums over (2h + 1) x (2h + 1) windows, cut at the edges of the matrix
geo_box_sum <- function(x, h) {
  down <- function(x) {
    n <- nrow(x); nc <- ncol(x)
    C <- matrix(cumsum(x), n)
    i <- seq_len(n)
    lo <- rbind(c(0, C[n, -nc]), C)
    C[pmin.int(i + h, n), ] - lo[pmax.int(i - h - 1L, 0L) + 1L, ]
  }
  t(down(t(down(x))))
}

# Internal: the fine pattern of a band x (matrix) at the pixels ok: minus the 3 x 3 mean, divided by the 9 x 9
# spread, clipped at 3; 0 where there is no data
geo_texture <- function(x, ok, h = 1L, H = 4L, clip = 3) {
  full <- all(ok); nr <- nrow(x); nc <- ncol(x)
  count <- function(h) {
    if (!full) return(geo_box_sum(ok * 1, h))
    g <- function(n) pmin.int(seq_len(n) + h, n) - pmax.int(seq_len(n) - h, 1L) + 1
    outer(g(nr), g(nc))
  }
  some <- function(v) stats::median(v[seq.int(1, length(v), length.out = min(length(v), 20000))])
  if (!full) x[!ok] <- 0
  d <- x - geo_box_sum(x, h) / count(h)
  if (!full) d[!ok] <- 0
  v <- geo_box_sum(d * d, H) / count(H)
  if (!full) v[!ok] <- 1
  d <- d / sqrt(v + 1e-3 * some(if (full) v else v[ok]) + 1e-12)
  d[d > clip] <- clip; d[d < -clip] <- -clip
  d
}

# Internal: what the check reads of an image: near infrared (reflectance), the pixels with data (ok) and
# those that the QA band calls cloud or cirrus (cloud), as matrices
geo_read <- function(file) {
  r <- terra::rast(file)
  b <- if (grepl("^L[CO]0[89]", basename(file))) "SR_B5" else "SR_B4"
  r <- r[[c(b, "QA_PIXEL")]]
  nr <- terra::nrow(r); nc <- terra::ncol(r)
  v <- terra::values(r)
  q <- as.integer(v[, 2]); q[is.na(q)] <- 1L
  ok <- !is.na(v[, 1]) & bitwAnd(q, 1L) == 0L
  m <- function(x) matrix(x, nr, nc, byrow = TRUE)
  x <- v[, 1] * 2.75e-05 - 0.2; x[!ok] <- 0
  list(x = m(x), ok = m(ok), cloud = m(ok & bitwAnd(q, 12L) != 0L))
}

# Internal: sizes of the zero-padded FFTs for nr x nc images and shifts of up to L pixels
geo_frame <- function(nr, nc, L) {
  P <- stats::nextn(nr + L + 1); Q <- stats::nextn(nc + L + 1)
  lag <- -L:L
  list(nr = nr, nc = nc, L = L, P = P, Q = Q, lag = lag, iy = (lag %% P) + 1, ix = (lag %% Q) + 1)
}
geo_fft <- function(m, fr) {
  o <- matrix(0, fr$P, fr$Q)
  o[seq_len(fr$nr), seq_len(fr$nc)] <- m
  stats::fft(o)
}

# Internal: number of a scene's pixels (w: 1 with data, 0 without) inside the area at every shift
geo_overlap <- function(w, fr) {
  cum <- function(x) {                                                # cumulative sums down the columns
    C <- matrix(cumsum(x), nrow(x))
    C - rep(c(0, C[nrow(C), -ncol(C)]), each = nrow(C))
  }
  I <- rbind(0, cbind(0, t(cum(t(cum(w))))))
  at <- function(l, n) pmin(pmax(l, 0), n) + 1
  r0 <- at(fr$lag, fr$nr); r1 <- at(fr$nr + fr$lag, fr$nr)
  c0 <- at(fr$lag, fr$nc); c1 <- at(fr$nc + fr$lag, fr$nc)
  I[r1, c1] - I[r0, c1] - I[r1, c0] + I[r0, c0]
}

# Internal: mean and spread of the match over the shifts around each shift (about +-40), from blocks of
# b x b shifts, so that the height of a match means the same in every scene and at every shift
geo_local <- function(z, ok, b = 8L, h = 5L) {
  nr <- nrow(z); nc <- ncol(z)
  re <- unique(c(seq.int(min(b, nr), nr, by = b), nr)); ce <- unique(c(seq.int(min(b, nc), nc, by = b), nc))
  blocks <- function(x) {
    down <- function(x, e) {
      n <- nrow(x)
      C <- matrix(cumsum(x), n)
      A <- C[e, , drop = FALSE] - rep(c(0, C[n, -ncol(x)]), each = length(e))
      A - rbind(0, A[-length(e), , drop = FALSE])
    }
    t(down(t(down(x, re)), ce))
  }
  k <- geo_box_sum(blocks(ok * 1), h)
  m <- geo_box_sum(blocks(z), h) / k
  v <- geo_box_sum(blocks(z * z), h) / k - m * m
  m[k < 300] <- NA
  ri <- findInterval(seq_len(nr) - 1L, re) + 1L; ci <- findInterval(seq_len(nc) - 1L, ce) + 1L
  list(m = m[ri, ci], s = sqrt(pmax(v, 1e-12))[ri, ci])
}

# Internal: the highest match of a surface z over the shifts: its height, whole-pixel shift (dx columns
# east, dy rows south) and sub-pixel shift (x, y; band-limited interpolation), the highest match elsewhere
# (more than 4 pixels away) and the highest one within 3 pixels of no shift
geo_peak <- function(z, fr) {
  nr <- nrow(z); nc <- ncol(z)
  k <- which.max(z); i <- (k - 1) %% nr + 1; j <- (k - 1) %/% nr + 1
  gx <- gy <- 0
  if (i > 6 && i <= nr - 6 && j > 6 && j <= nc - 6) {
    t <- seq(-1, 1, by = 0.05)
    sinc <- function(x) ifelse(x == 0, 1, sin(pi * x) / (pi * x))
    K <- outer(t, -6:6, function(a, b) sinc(a - b) * sinc((a - b) / 7))
    w <- z[(i - 6):(i + 6), (j - 6):(j + 6)]; w[is.na(w)] <- 0
    f <- K %*% w %*% t(K); n <- length(t)
    q <- which.max(f) - 1; a <- q %% n + 1; b <- q %/% n + 1
    # between the steps of 0.05: the top of a parabola through the three values
    top <- function(v) { d <- v[1] - 2 * v[2] + v[3]; if (d < 0) 0.5 * (v[1] - v[3]) / d * 0.05 else 0 }
    gy <- t[a] + if (a > 1 && a < n) top(f[(a - 1):(a + 1), b]) else 0
    gx <- t[b] + if (b > 1 && b < n) top(f[a, (b - 1):(b + 1)]) else 0
  }
  y <- z
  y[max(1, i - 4):min(nr, i + 4), max(1, j - 4):min(nc, j + 4)] <- NA
  k2 <- which.max(y); if (!length(k2)) k2 <- k
  c0 <- fr$L + 1; u <- -min(3, fr$L):min(3, fr$L); near <- z[c0 + u, c0 + u]
  list(z = z[k], dx = fr$lag[j], dy = fr$lag[i], x = fr$lag[j] + gx, y = fr$lag[i] + gy,
       z2 = if (is.na(y[k2])) -Inf else y[k2], dx2 = fr$lag[(k2 - 1) %/% nr + 1], dy2 = fr$lag[(k2 - 1) %% nr + 1],
       z_near = if (all(is.na(near))) NA_real_ else max(near, na.rm = TRUE))
}

# Internal: a scene as the matching needs it: the FFT of its pattern as a complex matrix, without the pixels that the
# QA band calls cloud (real part) and with them (imaginary part: the QA band often calls snow and haze cloud), so
# that one inverse FFT gives both matches; n: how many pixels of each kind lie in the area at every shift
geo_scene_fft <- function(S, fr) {
  w <- S$ok & !S$cloud
  list(F = geo_fft(matrix(complex(real = S$tex * w, imaginary = S$tex), fr$nr, fr$nc), fr),
       n = list(clear = geo_overlap(w * 1, fr), all = if (any(S$cloud)) geo_overlap(S$ok * 1, fr)))
}

# Internal: the match of a scene (geo_scene_fft()) with one reference (Fref: the FFT of its pattern): the highest
# points of the surfaces without ($clear) and with ($all) the pixels called cloud
geo_match <- function(Fref, Fs, fr, min_n = 1500) {
  Z <- stats::fft(Conj(Fref) * Fs$F, inverse = TRUE)[fr$iy, fr$ix] / (fr$P * fr$Q)
  one <- function(z, n) {
    if (is.null(n) || max(n) < min_n) return(NULL)
    z <- z / sqrt(pmax(n, 1))
    bad <- n < max(min_n, 0.12 * max(n)); z[bad] <- 0
    l <- geo_local(z, !bad)
    z <- (z - l$m) / l$s; z[bad] <- NA
    if (sum(!is.na(z)) < 200) NULL else geo_peak(z, fr)
  }
  Filter(Negate(is.null), list(clear = one(Re(Z), Fs$n$clear), all = one(Im(Z), Fs$n$all)))
}

# Internal: the better of the two matches, and what it says: "in place" (a match of height 5 within 3 pixels),
# "displaced" (a higher one, 7, farther away, that stands out from any other), or "no place". Heights are
# standard deviations above the other shifts; mirror images, which should match nowhere, reach 6 at most.
geo_best <- function(p) {
  p[[which.max(vapply(p, function(q) max(q$z_near, if (q$z >= 7) q$z else 0, na.rm = TRUE), 0))]]
}
geo_status <- function(p, z_near = 5, z_far = 7) {
  far <- max(abs(p$dx), abs(p$dy)) > 3
  if (far && p$z >= z_far && p$z >= 1.3 * p$z2) return("displaced")
  if (is.finite(p$z_near) && p$z_near >= z_near) "in place" else "no place"
}

# --------------------------------------------------------------------------
# Images without terrain correction
#
# Tier 2 TM scenes for which USGS found no ground control points are processed without an elevation model
# (L1GS). High ground then lies away from the satellite's ground track by its elevation times the tangent of
# the view angle, up to about 5 pixels per 1000 m at the edge of the image.
# --------------------------------------------------------------------------

# Internal: longitude of the ground track of a WRS-2 path at a latitude (descending, daytime passes)
wrs_track_lon <- function(path, lat) {
  rad <- pi / 180; i <- 98.2 * rad                                     # inclination of the orbit
  u <- -asin(pmax(-1, pmin(1, sin(lat * rad) / sin(i))))              # angle since the descending node
  l <- -64.6 - (path - 1) * 360 / 233 + atan2(cos(i) * sin(u), cos(u)) / rad - u / (2 * pi) * 98.884 * 0.25
  (l + 180) %% 360 - 180
}

# Internal: displacement (pixels east and south) per metre of elevation in an image of a WRS path that lacks
# the terrain correction, at a place (705 km: height of the orbit; 6371 km: radius of the Earth)
relief_shift <- function(path, lon, lat, res = 30) {
  rad <- pi / 180
  km <- ((lon - wrs_track_lon(path, lat) + 180) %% 360 - 180) * 111.3 * cos(lat * rad)
  al <- atan((wrs_track_lon(path, lat + 0.5) - wrs_track_lon(path, lat - 0.5)) * cos(lat * rad))
  k <- km * cos(al) * (1 / 705 + 1 / 6371) / res
  c(east = k * cos(al), south = k * sin(al))
}

# Internal: the nt x nt parts of the area, in each the lower and the higher half of its ground (h: elevation), with
# the FFTs of the reference R there: the same for all scenes compared with this reference. W: largest shift searched.
geo_part_frames <- function(R, h, nt = 3L, W = 8L) {
  nr <- nrow(R); nc <- ncol(R)
  cr <- cut(seq_len(nr), nt, labels = FALSE); cc <- cut(seq_len(nc), nt, labels = FALSE)
  out <- list()
  for (p in seq_len(nt)) for (q in seq_len(nt)) {
    r <- which(cr == p); k <- which(cc == q)
    H <- h[r, k]; hi <- H > stats::median(H)
    if (diff(range(H)) < 60) hi[] <- FALSE                             # flat: one set
    P <- stats::nextn(length(r) + 2 * W); Q <- stats::nextn(length(k) + 2 * W)
    two <- function(m) {                                               # lower half: real part, higher half: imaginary part
      o <- matrix(0i, P, Q)
      o[W + seq_along(r), W + seq_along(k)] <- complex(real = m * !hi, imaginary = m * hi)
      Conj(stats::fft(o))
    }
    at <- function(s) if (any(s)) c(col = mean(k[col(H)[s]]), row = mean(r[row(H)[s]]), elev = mean(H[s])) else rep(NA_real_, 3)
    out[[length(out) + 1]] <- list(part = length(out) + 1L, r = r, k = k, P = P, Q = Q, FR = two(R[r, k]),
                                   F1 = two((R[r, k] != 0) * 1), low = at(!hi), high = at(hi))
  }
  list(parts = out, W = W)
}

# Internal: the shifts of the parts (geo_part_frames()) of a scene, relative to the scene's shift (dx, dy)
geo_parts <- function(G, S, dx, dy, min_n = 300) {
  W <- G$W; fr <- list(lag = -W:W, L = W); nr <- nrow(S$tex); nc <- ncol(S$tex); out <- NULL
  for (g in G$parts) {
    rr <- (min(g$r) - W):(max(g$r) + W) + dy; kk <- (min(g$k) - W):(max(g$k) + W) + dx
    ir <- rr >= 1 & rr <= nr; ik <- kk >= 1 & kk <= nc
    if (sum(ir) < 12 || sum(ik) < 12) next
    m <- matrix(0i, g$P, g$Q)
    m[which(ir), which(ik)] <- complex(real = S$tex[rr[ir], kk[ik]], imaginary = S$ok[rr[ir], kk[ik]] * 1)
    Fm <- stats::fft(m)
    # the FFTs of the two real matrices from that of the complex one
    i <- c(1, g$P:2); j <- c(1, g$Q:2); Fc <- Conj(Fm[i, j]); Fx <- (Fm + Fc) / 2; Fo <- (Fm - Fc) / 2i
    lag <- function(A, B) {
      z <- stats::fft(A * B, inverse = TRUE) / (g$P * g$Q)
      iy <- (fr$lag %% g$P) + 1; ix <- (fr$lag %% g$Q) + 1
      z[iy, ix]
    }
    # correlation with (lower + i higher): the conjugate of the reference's FFT turns the sign of the imaginary part
    z <- lag(g$FR, Fx); n <- lag(g$F1, Fo)
    for (w in 1:2) {
      zw <- if (w == 1) Re(z) else -Im(z); nw <- round(if (w == 1) Re(n) else -Im(n))
      if (max(nw) <= min_n) next
      zw <- zw / sqrt(pmax(nw, 1)); zw[nw <= min_n] <- NA
      if (sum(!is.na(zw)) < 150) next
      q <- geo_peak((zw - stats::median(zw, na.rm = TRUE)) / stats::mad(zw, na.rm = TRUE), fr)
      a <- if (w == 1) g$low else g$high
      if (q$z >= 5.5 && max(abs(q$dx), abs(q$dy)) <= W - 2 && q$z >= 1.3 * q$z2)
        out <- rbind(out, c(part = g$part, a, x = q$x, y = q$y, z = q$z))
    }
  }
  if (is.null(out)) NULL else as.data.frame(out)
}

# Internal: where the content of every ground pixel lies in an image, in pixels east (dx) and south (dy): the
# image's shift, a missing terrain correction (f$terrain) and a small linear change over the area (a stretch
# or turn). h: elevation (matrix); f: one row of the results of geo_fine_fit()
geo_field <- function(f, h) {
  nr <- nrow(h); nc <- ncol(h)
  u <- (col(h) - nc / 2) / 1000; v <- (row(h) - nr / 2) / 1000
  k <- if (f$terrain %in% 1) (h - f$elev0) else 0                      # (TRUE, or 1 in a table of results)
  list(dx = f$ax + f$bx * u + f$cx * v + k * f$relief_x, dy = f$ay + f$by * u + f$cy * v + k * f$relief_y)
}

# Internal: the image's pattern at the ground pixels when every pixel is taken from where geo_field() says its
# content lies, correlated with the reference R
geo_field_r <- function(R, S, d) {
  nr <- nrow(R); nc <- ncol(R)
  r <- row(R) + round(d$dy); k <- col(R) + round(d$dx)
  i <- r >= 1 & r <= nr & k >= 1 & k <= nc
  j <- cbind(r[i], k[i])
  x <- matrix(0, nr, nc); ok <- matrix(FALSE, nr, nc)
  x[i] <- S$x[j]; ok[i] <- S$ok[j]; x[!ok] <- 0
  if (sum(ok) < 1500) return(NA_real_)
  T <- geo_texture(x, ok); m <- ok & R != 0
  sum(R[m] * T[m]) / sqrt(sum(R[m]^2) * sum(T[m]^2))
}

# Internal: does a scene lack the terrain correction, and is it stretched or turned? The shifts of the parts of
# the image are fitted with (a) one shift, (b) the displacement by elevation that the view angle gives for an
# image without terrain correction, (c) a linear change over the area, (d) both. The simplest one stays unless
# the pattern of the whole image fits the reference clearly better (`gain`) with another. R: the reference,
# G: geo_part_frames() of it, h: elevation, g: relief_shift(), dx, dy, x, y: the scene's shift.
geo_fine_fit <- function(R, G, S, h, g, dx, dy, x, y, gain = 0.01) {
  f <- list(terrain = NA, relief_x = g[["east"]], relief_y = g[["south"]], elev0 = stats::median(h), ax = x, bx = 0, cx = 0,
            ay = y, by = 0, cy = 0, n_parts = 0L, parts = NA_real_, r_shift = NA_real_, r_terrain = NA_real_,
            r_linear = NA_real_, r_both = NA_real_)
  o <- geo_parts(G, S, dx, dy)
  if (is.null(o) || length(unique(o$part)) < 3) return(f)
  f$n_parts <- length(unique(o$part))
  W <- pmin(o$z, 20)^2; o$x <- o$x + dx; o$y <- o$y + dy
  u <- (o$col - ncol(h) / 2) / 1000; v <- (o$row - nrow(h) / 2) / 1000
  f$elev0 <- stats::weighted.mean(o$elev, W)
  k <- o$elev - f$elev0
  fit <- function(terrain, linear) {
    q <- f; q$terrain <- terrain
    E <- cbind(o$x, o$y) - if (terrain) cbind(k * f$relief_x, k * f$relief_y) else 0
    if (terrain || linear) {
      X <- if (linear) cbind(1, u, v) else cbind(rep(1, nrow(o)))
      m <- stats::lm.wfit(X, E, W)
      b <- rbind(matrix(m$coefficients, ncol = 2), matrix(0, 3 - ncol(X), 2)); b[is.na(b)] <- 0
      q$ax <- b[1, 1]; q$bx <- b[2, 1]; q$cx <- b[3, 1]; q$ay <- b[1, 2]; q$by <- b[2, 2]; q$cy <- b[3, 2]
      E <- matrix(m$residuals, ncol = 2)
    } else E <- cbind(o$x - x, o$y - y)                                # the shift of the whole image
    e <- sqrt(rowSums(E^2))
    q$parts <- round(max(tapply(seq_along(e), o$part, function(i) stats::weighted.mean(e[i], W[i]))), 2)
    q$r <- geo_field_r(R, S, geo_field(q, h))
    q
  }
  relief <- diff(stats::quantile(h, c(0.02, 0.98), names = FALSE)) * sqrt(sum(g^2))     # pixels, over the area
  m <- list(shift = fit(FALSE, FALSE))
  if (relief >= 0.75) m$terrain <- fit(TRUE, FALSE)
  if (f$n_parts >= 6) {
    m$linear <- fit(FALSE, TRUE)
    if (relief >= 0.75) m$both <- fit(TRUE, TRUE)
  }
  r <- vapply(m, function(q) if (is.na(q$r)) -Inf else q$r, 0)
  # the simplest first: a more complicated one only for a clear gain
  best <- "shift"
  for (nm in intersect(c("terrain", "linear", "both"), names(m))) {
    if (r[[nm]] > r[[best]] + if (best == "shift") gain else gain / 2) best <- nm
  }
  out <- m[[best]]; out$r <- NULL
  for (nm in names(m)) out[[paste0("r_", nm)]] <- m[[nm]]$r
  if (relief < 0.75) out$terrain <- NA                                 # no effect here either way
  out
}

# Internal: writes the image `file` to `out` with every ground pixel taken from where its content lies: `dx`
# columns east and `dy` rows south (numbers, or matrices of the size of the image)
geo_rewrite <- function(file, out, dx, dy) {
  r <- terra::rast(file)
  nr <- terra::nrow(r); nc <- terra::ncol(r); n <- nr * nc
  row <- rep(seq_len(nr), each = nc); col <- rep.int(seq_len(nc), nr)
  as_cells <- function(x) if (is.matrix(x)) as.vector(t(x)) else x
  rr <- row + round(as_cells(dy)); cc <- col + round(as_cells(dx))
  i <- which(rr >= 1 & rr <= nr & cc >= 1 & cc <= nc)
  v <- terra::values(r)
  w <- matrix(NA_real_, n, ncol(v), dimnames = dimnames(v))
  w[i, ] <- v[(rr[i] - 1) * nc + cc[i], ]
  q <- which(colnames(w) == "QA_PIXEL")
  w[is.na(w[, q]), q] <- 1                                             # the fill value of the QA band
  x <- terra::rast(r); terra::values(x) <- w; names(x) <- names(r)
  write_landsat_image(x, out)
}

# Internal: writes a Landsat image: band by band, so that a step that needs two bands reads only these, and
# compressed with the differences between neighbours (about a third smaller than terra's default)
write_landsat_image <- function(x, file) {
  terra::writeRaster(x, file, filetype = "GTiff", datatype = "INT2U", NAflag = 0, overwrite = TRUE,
                     gdal = c("INTERLEAVE=BAND", "COMPRESS=DEFLATE", "PREDICTOR=2"))
}
