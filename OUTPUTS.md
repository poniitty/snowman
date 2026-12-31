# snowman outputs: files, variables and how to read them

This document describes the files snowman writes for one site, the variables in them and what
matters when using them. Each site has its own folder `<base_dir>/<site_name>/`. A Landsat site
and a Sentinel-2 site use the same layout, each in its own base directory.

| Folder or file | Holds | Written by |
|---|---|---|
| `imagery/` | the downloaded images and the scene tables | `extract_landsat()`, `extract_sentinel2()` |
| `predictors/` | static layers (elevation, slope, land cover) and median images | `calc_static_predictors()`, `calc_predictors()` |
| `classifications/` | per image: class and class probabilities of every pixel | `classify_landsat()`, `classify_sentinel2()` |
| `snow_variables.tif` | multi-year snow variables per pixel | `calc_snow_variables()` |
| `geolocation_landsat.csv` | geolocation check of the Landsat scenes | `locate_landsat()` |

The packages kinos (snow reconstruction) and ruska (phenology) read these files from the same
folders, under these names.

Contents:
1. [Grid and coordinates](#grid-and-coordinates)
2. [Images](#images-imagery)
3. [Scene tables and logs](#scene-tables-and-logs)
4. [Predictors](#predictors-predictors)
5. [Classifications](#classifications-classifications)
6. [Snow variables](#snow-variables-snow_variablestif)
7. [Geolocation check](#geolocation-check-geolocation_landsatcsv)
8. [What to keep](#what-to-keep)

---

## Grid and coordinates

- **Grid.** All rasters of a site share one grid:
  - the area of interest (a square of `aoi_size` km around a point, or the polygon's extent);
  - in its UTM zone (WGS84, e.g. EPSG:32634);
  - at 30 m for Landsat, 10 m for Sentinel-2 (some Sentinel-2 predictors are also at 30 m, named
    `...30.tif`).
- **Scene id.** Images are named after the scene they come from:
  - Landsat: `<sat>_L2SP_<pathrow>_<acquisition date>_<processing date>_02_<tier>_<hhmmss>GMT.tif`,
    e.g. `LC08_L2SP_195012_20130504_20220506_02_T2_101220GMT.tif`;
  - Sentinel-2: the L2A product name.

  The same name is used for the image, its classification and its row in the scene table.
- **Dates.** Calendar dates, UTC. The acquisition time is in the file name.

---

## Images: `imagery/`

### Landsat images

Collection 2 Level-2 surface reflectance and temperature from Microsoft Planetary Computer, cropped
to the site and joined from the WRS rows that cover it. One GeoTIFF per acquisition, `INT2U`,
0 = no data. The layers are named after the USGS assets and keep the USGS scaling:

| Layer | Content | To physical units |
|---|---|---|
| `SR_B1` ... `SR_B7` | surface reflectance (OLI: B1 coastal, B2 blue, B3 green, B4 red, B5 NIR, B6 SWIR1, B7 SWIR2; TM/ETM+: B1 blue, B2 green, B3 red, B4 NIR, B5 SWIR1, B7 SWIR2) | reflectance = DN x 0.0000275 - 0.2 |
| `ST_B10` (OLI), `ST_B6` (TM/ETM+) | surface temperature | K = DN x 0.00341802 + 149.0 |
| `QA_PIXEL` | pixel quality bits (fill, cloud, cloud shadow, snow, water, confidences) | see USGS Collection 2 QA |
| `QA_RADSAT` | radiometric saturation bits | |

Where the site lies in two WRS rows of a path, the rows are joined into one image, which keeps the name of the first
one: a Tier 1 row if there is one. The other row is laid on it by what the two show in their overlap (a Tier 2 row can
be displaced by kilometres) and only fills pixels that the first one leaves empty. Nothing is averaged. Images made by
version 0.2.1 or earlier hold averages of the two rows, and those of version 0.2.0 or earlier averaged QA values, which
are meaningless: `repair_landsat_qa()` finds and replaces the latter, `locate_landsat()` those that show the ground twice.
A saturated band (bright snow in the visible bands of
TM and ETM+) has the value 65535.

TM and ETM+ images have 9 layers, OLI 10. They are numbered by their own band designations (TM
`SR_B4` is NIR, OLI `SR_B5`). The median images and classifiers align them (see
[Predictors](#predictors-predictors)).

`imagery/geolocation_rejected/`: Tier 2 TM and Landsat 7 scenes that `locate_landsat()` set aside because their place
cannot be found. They are moved here, not deleted, and are not used by any later step. `scenes.csv` in the folder lists
them, those that show most of the ground first, with the columns of the scene table and `geo_reason`: `no place found`,
or `shows the ground twice` (two displaced WRS rows in one image that could not be downloaded again). To use a scene after
a look by eye, run `locate_landsat(data.frame(file = "..."), site_name, base_landsat_dir, set_aside = FALSE)`. Scenes that
are deleted here are not downloaded again.

### Sentinel-2 images

Level-2A from Microsoft Planetary Computer, one GeoTIFF per acquisition at 10 m. Layers `B01` ...
`B12`, `B8A` (reflectance x 10000, `INT2U`, 0 = no data) and `SCL` (the Sen2Cor scene
classification).

From processing baseline 04.00 (scenes from 25 January 2022) the reflectance has an offset of 1000:
reflectance = (DN - 1000) / 10000. Earlier scenes have DN / 10000. The baseline of each scene is in
`PROCESSING_BASELINE` of the scene table. `read_sentinel2()` returns the bands with the offset
removed.

---

## Scene tables and logs

### `imagery/lss_final.csv` (Landsat), `imagery/s2s_final.csv` (Sentinel-2)

The usable scenes of the site, one row per image on disk (or classified and since deleted). This is
the table the later steps and `search_image_df()` use.

| Column | Meaning |
|---|---|
| `file` | image file name (= scene id) |
| `id` | running number |
| `DATE_ACQUIRED`, `date`, `time` | acquisition date and time (UTC) |
| `CLOUD_COVER` | catalogue cloud cover of the whole scene (%); not the site's |
| `SUN_ELEVATION` | sun elevation at acquisition (degrees) |
| `area` | site name |
| `collection`, `tier` | Landsat collection (`C2`) and tier (`T1`: precise geolocation, `T2`: less precise) |
| `satid` | `LT04`, `LT05`, `LE07`, `LC08`, `LC09` (Sentinel-2: `S2A`, `S2B`, `S2C`) |
| `path`, `row` | (Landsat) WRS-2 path and row |
| `fill_proportion` | share of the site without data in this image |
| `cloud_proportion` | share of the site with high-confidence cloud (Landsat QA_PIXEL; Sentinel-2 SCL) |
| `clear_proportion` | share of the site with data and without cloud |
| `geo_status`, `geo_dx`, `geo_dy`, `geo_x`, `geo_y`, `geo_z`, `geo_terrain`, `geo_parts`, `geo_version` | (Landsat, after `locate_landsat()`) see [Geolocation check](#geolocation-check-geolocation_landsatcsv) |
| `PROCESSING_BASELINE`, `SUN_AZIMUTH`, `RELATIVE_ORBIT` | (Sentinel-2) processing baseline (needed for the reflectance offset), sun azimuth, relative orbit; the tile is part of the file name |

Scenes with less than `min_clear` (default 0.1) of the site clear are not kept.

### Other tables in `imagery/`

| File | Holds |
|---|---|
| `lss_rejected.csv`, `s2s_rejected.csv` | scenes not used, with their fill, cloud and clear shares: too cloudy at the QA screening or after download, or (Landsat, `reason` = `geolocation`) without a place that can be found. They are not downloaded again on a re-run; delete the file (or use `force`) to check them again |
| `lss.csv`, `s2s.csv` | catalogue metadata of every downloaded scene, also of those later rejected |
| `download_log.csv` | how every scene ended, run by run: `time`, `file`, `status`, `attempts`, `round`, `message` (the reason). `SUCCESS`, `EXISTS`: the image is there. `NOT_NEEDED`: the row adds nothing to the area. `NO_OVERLAP`: the scene does not reach the area. `BROKEN`: a file is missing on the server or damaged there (`message` names the band). `NETWORK`: the archive was busy or could not be reached. `ERROR`: another reason. Scenes with one of the last three are tried again on a re-run |
| `lss_screen_log.csv`, `s2s_screen_log.csv` | the clear-sky screening of the last run: per acquisition (`acq`) whether it passed (`ok`), its clear share (`clear`), time (`secs`), file reads (`reads`, `failed_reads`), whether it was read from overviews (`coarse`) and the `error` if any |
| `s2s_merged.csv` | (Sentinel-2) acquisitions mosaicked from several tiles |

---

## Predictors: `predictors/`

Inputs of the classifiers, also used by kinos and ruska. All on the site grid.

| File | Content | Unit |
|---|---|---|
| `COPDEM.tif` | elevation, Copernicus GLO-30 DEM (`ALOSDEM.tif` in sites made by older versions) | m |
| `slope.tif` | slope x 100, from the elevation model alone (until snowman 0.5.0: 0 where more than 20 % of the pixel is water in WorldCover) | degrees x 100 (`INT2U`) |
| `ESALC.tif` | ESA WorldCover 2021 land cover, the most common 10 m class in the pixel: 10 trees, 20 shrubland, 30 grassland, 40 cropland, 50 built-up, 60 bare/sparse vegetation, 70 snow and ice, 80 water, 90 wetland, 95 mangroves, 100 moss and lichen; 0 no data (everywhere in Antarctica) | class code |
| `ESAW.tif` | share of the pixel that is water in WorldCover | 0-1 |
| `medianlandsat_<month>.tif` | (Landsat) median cloud-free reflectance of the month over up to 50 clearest images, layers `B1` ... `B7` in OLI order (B2 blue, B3 green, B4 red, B5 NIR, B6 SWIR1, B7 SWIR2; TM/ETM+ bands are aligned to these, B1 is empty for them). Gaps filled by a 5x5 mean | DN, as the images |
| `medianindices.tif` | (Landsat) indices of the median images: `ndvi`, `ndsi` (green - SWIR1)/(green + SWIR1), `kbri` (SWIR1 - NIR)/(20 x sqrt(SWIR1 + NIR)), `swm` (blue + green)/(NIR + SWIR1), `bitm` (RMS of blue, green, red) | |
| `medians2_<month>.tif`, `COPDEM30.tif`, ... | (Sentinel-2) the corresponding Sentinel-2 layers | |

---

## Classifications: `classifications/`

One GeoTIFF per image, same name and grid as the image, `INT1U`, 6 layers:

| Layer | Content | Unit |
|---|---|---|
| `class` | the most probable class: 1 land, 2 water, 3 snow, 4 cloud, 5 image artefact (Landsat 4-5 only) | class |
| `land`, `water`, `snow`, `cloud`, `artif` | class probability from the classifier | % (0-100) |

- No-data where the image has no data.
- The probabilities sum to about 100 (rounding).
- TM and ETM+ with the models of November 2026, which use the surface temperature: where it is missing (fixed
  blocks of pixels), it is filled from the surroundings (0 where a whole image has none).
- The classifiers are LightGBM models trained per sensor. Besides the bands they
  use the static predictors (`COPDEM`, `slope`, `ESALC`, `ESAW`) and the median images.
- **Caution:** because of those static predictors, the water and snow probabilities carry the
  site's usual pattern even when an image is of another place or garbled. Check the geolocation
  (`locate_landsat()`) rather than trusting a plausible-looking classification.
- `classifier_models.csv` in the same folder records which models classified the images: one line per
  run of `classify_landsat()` / `classify_sentinel2()` and model (`time`, `snowman_version`, `sensor`,
  `model_file`, its MD5 checksum `model_md5` and date, the number of `images`, and whether existing
  classifications were `redone`). Classifications made before version 0.4.1 have no record.

A pixel's observation counts as snow-free when `land + water` is high, as snow when `snow` is high,
and as unknown when it is cloud or near cloud (see `calc_snow_variables()`).

---

## Snow variables: `snow_variables.tif`

Written by `calc_snow_variables()` into the site folder, in sites made by older versions as
`snow_vars.tif`. kinos and ruska read it there.

- **One typical snow year per pixel.** For each pixel, a cyclic smooth curve of the snow probability
  over the day of the year is fitted to all its observations of all years (a logistic GAM). The
  variables describe that typical year: an average over the image period, not a single year.
- **Which images.** Usually one sensor and a recent decade, e.g. Landsat 8 OLI 2015-2024, given by
  `image_df`.
- **Settings.** The image period, sensor, method and thresholds are stored as metadata tags
  (`terra::metags(rast("snow_variables.tif"))`).
- **Format.** `FLT4S`, one layer per variable. Day variables are days of the **calendar** year
  (1-365).

| Layer | Meaning | Unit |
|---|---|---|
| `nobs` | observation days of the pixel (an image date counts once) | count |
| `nyears` | years with observations | count |
| `gamr2` | deviance explained by the fitted curve | 0-1 |
| `max_snow_doy`, `min_snow_doy` | day of the curve's maximum and minimum (30-day moving mean) | day of year |
| `max_snow_prop`, `min_snow_prop` | the curve's maximum and minimum snow probability (30-day moving mean) | 0-1 |
| `scd_raw` | weighted snow share of the observations x 365 (no curve; biased by when the images were taken) | days |
| `snow_days` | days on which the fitted probability is at least `threshold` (0.5) | days |
| `scd` | snow-cover duration: the sum of the fitted daily probabilities over the year | days |
| `melt` | melt-out: the first day after the curve's maximum on which the probability falls below `threshold` | day of year |
| `ns` | snow onset: the first day after the curve's minimum on which the probability rises above `threshold` | day of year |
| `scd_se`, `melt_se`, `ns_se` | standard errors of `scd`, `melt`, `ns` (delta method from the curve's covariance; capped at 182.5) | days |
| `melt_nobs`, `ns_nobs` | observations within ±`window` (30) days of melt-out and onset, over all years | count |
| `water` | water in the classified images: more often water than land among the cloud-free, snow-free classes, and not nearly always snow or ice | 1 water, 0 not |
| `water_share` | images with water as a share of those with water or land | 0-1 |
| `esalc` | ESA WorldCover class / 10 (1 trees, 2 shrubland, 3 grassland, 4 cropland, 5 built-up, 6 bare, 7 snow and ice, 8 water, 9 wetland, 10 moss and lichen). Where WorldCover has no data (Antarctica): 8 on the classified water, 0 elsewhere | class |
| `elevation` | elevation (from `COPDEM.tif`) | m |
| `ndvi` | median NDVI (from `medianindices.tif`) | |

### Missing values and special cases

- **Too few observations.** All curve variables are `NA` where the pixel has `min_obs` (20)
  observation days or fewer.
- **Snow-free or snow-covered almost all year.** Curve variables are also `NA` where the snow share
  is below 2 % or above 98 % of the observations (`scd_raw` is then the best measure).
- **No crossing of the threshold.** `melt` and `ns` are `NA` where the curve never crosses it
  (snow-free all year, or snowy all year).
- **Months without images.** At high latitudes there are no images during the polar night.
  Months whose noon sun is below 15 degrees and that have no images are added as snowy
  pseudo-observations (`missing_months = "low_sun"`). Months missing for other reasons (clouds) are
  bridged by the curve.

### Interpretation

- **Typical year, not a trend.** `scd`, `melt` and `ns` describe the typical year of the image
  period. For year-to-year snow and trends, use kinos, which reconstructs each year.
- **The standard errors are conservative.** In simulations the true mean melt-out lay within ±1.96
  SE in 98-100 % of pixels. Read them as relative reliability (they grow with fewer, noisier or
  badly timed observations), not as calibrated intervals.
- **Late-melting pixels** (snowbeds) are most sensitive to the timing of the images. `melt_nobs`
  shows how many observations bracket their melt-out.

---

## Geolocation check: `geolocation_landsat.csv`

Landsat scenes, mostly Tier 2 scenes of TM and Landsat 7, can be displaced by up to 8 km. `locate_landsat()` compares the
fine pattern of the near infrared of each scene with the mean pattern of clear Tier 1 scenes of the season, at every
shift. It checks all TM scenes, all Tier 2 scenes, the scenes that serve as reference (Landsat 8-9 where possible) and
the 40 clearest Tier 1 scenes of each later sensor in the snow-free season. The scene table `lss_final.csv` holds what
later steps need:

| Column | Meaning |
|---|---|
| `geo_status` | `in place`; `relocated` (was displaced by more than 3 pixels; the image on disk is corrected); `unverified` (its place could not be found, mostly because of cloud; Tier 1 and Landsat 8-9 scenes, which were never displaced in the tests, and scenes that were taken back after a look by eye); `not checked` (the other Tier 1 scenes of Landsat 7-9) |
| `geo_dx`, `geo_dy` | whole pixels (east, south) that the content was away from its place and has been moved back |
| `geo_x`, `geo_y` | the offset that is left in the image (pixels east and south; under 0.75 where it could be measured well). Single scenes: accurate to 0.02-0.09 pixels. The median over the Tier 1 scenes of a sensor shows the sensor's own offset of a few metres, which ruska corrects for |
| `geo_z` | height of the match, in standard deviations above the other shifts. 5 is needed for a scene in place, 7 for a displaced one; from 12 on the offset is measured well |
| `geo_terrain` | `TRUE`: the scene lacked the terrain correction, which has been added; `FALSE`: it did not; empty: not a Tier 2 TM scene, or too little relief or cloud-free ground to tell |
| `geo_parts` | largest offset left in one of nine parts of the image (pixels; Tier 2 TM scenes) |
| `geo_version` | version of the check (2). Empty: not checked yet, or by snowman 0.2.1 or earlier |

`geolocation_landsat.csv` has one row per checked scene, the latest check:

| Column | Meaning |
|---|---|
| `file`, `sensor`, `tier`, `date` | the scene |
| `status` | as `geo_status`, or `set aside: <reason>` |
| `height`, `second_height` | heights of the match and of the next best one elsewhere, when first checked. A scene counts as displaced when the first is 1.3 times the second |
| `found_dx`, `found_dy` | the offset found in this check (pixels east, south) |
| `reference` | the references that showed it: `season`, or `near season` (a neighbouring half-month); `with cloud pixels`: including the pixels that the QA band calls cloud |
| `with_data`, `clear` | share of the area with data, and without cloud (QA band) |
| `action` | what was done: `downloaded again`, `moved by 1, 0 pixels`, `terrain correction added`, `stretch taken out`, `moved in the file, not downloaded` (run the check again with a connection), `place not confirmed`, ... |
| `terrain_missing`, `stretch`, `parts` | details for Tier 2 TM scenes: missing terrain correction; largest displacement at a corner of the area by the stretch or turn that was taken out (pixels); as `geo_parts` |
| `time`, `version` | when checked, version of the check |

---

## What to keep

| Needed by | Files |
|---|---|
| kinos (snow reconstruction) | `snow_variables.tif`, `classifications/`, `predictors/` (DEM, land cover), `imagery/lss_final.csv` |
| ruska (phenology) | the images (`imagery/`), `classifications/`, the scene table |
| reclassification with a new model, another geolocation check | images and `predictors/` |

The images are the largest part of a site; delete them only when no package needs them any more.
kinos's `clean_kinos(ls, "imagery")` does this for a kinos landscape and lists the files first.
Images deleted after classification are still in the scene table and are not downloaded again on a
re-run. (`snowman_cleanup()` stops parallel workers; it does not remove files.)
