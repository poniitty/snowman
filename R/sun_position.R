# Internal: sun elevation and azimuth (degrees) at the acquisition time of Landsat files
landsat_sun <- function(files, lon, lat) {
  p <- strsplit(basename(files), "_")
  t <- as.POSIXct(vapply(p, function(z) paste(z[4], sub("GMT.tif$", "", z[8])), ""), format = "%Y%m%d %H%M%S", tz = "UTC")
  sun_position(t, lon, lat)
}

# Internal: sun elevation and azimuth (degrees, clockwise from north) at times t (POSIXct) and a place (NOAA
# solar equations, without refraction)
sun_position <- function(t, lon, lat) {
  rad <- pi / 180
  jd <- as.numeric(t) / 86400 + 2440587.5; T <- (jd - 2451545) / 36525
  L0 <- (280.46646 + T * (36000.76983 + T * 0.0003032)) %% 360
  M <- 357.52911 + T * (35999.05029 - 0.0001537 * T); e <- 0.016708634 - T * (0.000042037 + 0.0000001267 * T)
  C <- sin(M * rad) * (1.914602 - T * (0.004817 + 0.000014 * T)) + sin(2 * M * rad) * (0.019993 - 0.000101 * T) +
    sin(3 * M * rad) * 0.000289
  lam <- L0 + C - 0.00569 - 0.00478 * sin((125.04 - 1934.136 * T) * rad)
  eps <- 23 + (26 + (21.448 - T * (46.815 + T * (0.00059 - T * 0.001813))) / 60) / 60 +
    0.00256 * cos((125.04 - 1934.136 * T) * rad)
  decl <- asin(sin(eps * rad) * sin(lam * rad)); y <- tan(eps * rad / 2)^2
  eqt <- 4 / rad * (y * sin(2 * L0 * rad) - 2 * e * sin(M * rad) + 4 * e * y * sin(M * rad) * cos(2 * L0 * rad) -
                    0.5 * y^2 * sin(4 * L0 * rad) - 1.25 * e^2 * sin(2 * M * rad))
  ha <- (((as.numeric(t) %% 86400) / 60 + eqt + 4 * lon) / 4 - 180) * rad
  zen <- acos(pmin(1, pmax(-1, sin(lat * rad) * sin(decl) + cos(lat * rad) * cos(decl) * cos(ha))))
  az <- atan2(sin(ha), cos(ha) * sin(lat * rad) - tan(decl) * cos(lat * rad)) / rad + 180
  data.frame(elev = 90 - zen / rad, az = az %% 360)
}
