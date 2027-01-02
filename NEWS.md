# snowman 0.5.2 (2027-01-02)

* **All parallel steps use all cores again on systems that bind OpenMP threads to cores** (as CSC Roihu; lines such as
  `Process 2213865 level 1 thread 000 affinity 0` in the console are a sign of it). The workers of the download, of checking and joining the images
  and of the predictors bound themselves to the same first core and took turns on it. The classification, the
  geolocation and the snow variables were protected already. Results do not change.

# snowman 0.5.1 (2026-12-31)

* **Sentinel-2 images from 30 November 2026 on are found again.** The catalogue of the Planetary Computer describes them in a new
  form (other names for the satellite, the tile and the projection), and `extract_sentinel2()` passed over them without a message. Both
  forms are read now; run `extract_sentinel2()` again to add the missing images.

# snowman 0.5.0 (2026-12-30)

* **Water comes from the classified images.** `calc_snow_variables()` adds two layers to `snow_variables.tif`: `water` (1 where a pixel was more
  often water than land among its cloud-free, snow-free classes, and was not nearly always snow or ice: settings `water_min_obs`, `water_max_snow`) and `water_share`. They use all images of
  the site instead of ESA WorldCover's single year, and exist everywhere. `esalc` is still WorldCover; where WorldCover has no data
  (Antarctica) it is 8 on the classified water and 0 elsewhere, so that kinos and ruska find the water there.
* **Models without any land cover.** Until now slope was set to 0, and hillshade to its median, on the water of WorldCover, which carried that map
  into the models. For models that say so (`info$flat_slope`, from the new fitting script) all ground below 2 degrees, water or land, now
  has slope 0 and the hillshade of level ground, from the DEM alone. The models included now were trained with the water mask and still get it:
  their classifications do not change.
* `slope.tif` is no longer 0 on water. Sites made earlier can stay as they are.
* `landsat_feature_stack()` and `s2_feature_stack()` have the argument `flat_slope`. The default for Landsat is 2 degrees.

# snowman 0.4.4 (2026-12-30)

* **Very dark pixels of Sentinel-2 images before 2022 get a class.** Before processing baseline 04.00 negative reflectances were cut off at 0,
  which also means "no data", and `classify_sentinel2()` left out these pixels. `read_sentinel2()` now gives such a visible or near
  infrared band the darkest value, 1, as in later baselines, where both shortwave infrared bands and SCL have data and no visible band is bright (as
  at the edge of a swath). Training points extracted with `s2_feature_stack()` get the same values when they are extracted anew.

# snowman 0.4.3 (2026-12-30)

* **Very dark pixels of Landsat 8-9 get a class.** In deep shade and dark water the atmospheric correction can push the visible and
  near infrared bands below the lowest value of the scale; they are stored as 0, which also means "no data", and `classify_landsat()`
  left out these pixels (0.8 % of all pixels in 1402 images of 11 sites, up to 20 % of an image). Where both shortwave infrared bands have data,
  such a band now counts as the darkest value, 1. Existing classifications get these pixels with `force = TRUE`.
* **Sites without land cover.** ESA WorldCover leaves out Antarctica, and the predictors could not be made there. Now the land cover layers are 0,
  and `classify_landsat()` and `classify_sentinel2()` use a model fitted without land cover, `latest_<sensor>_no_landcover.rds`
  (e.g. `latest_LC08_no_landcover.rds`), or stop and say that it is missing. A model that does not use land cover is used everywhere.

# snowman 0.4.2 (2026-12-30)

## Training data and classification use the same code

* **`landsat_feature_stack()` and `landsat_prep_predictors()`** calculate the predictors of the Landsat classifiers. `classify_landsat()` uses
  them, and training data can be gathered with them, so that a model gets the same predictors in both, as it has been for Sentinel-2 all
  along. The classifications do not change (48 images of all sensors compared).
* **`check_landsat_model()`** checks that a model file fits: every predictor can be calculated for the sensor, with the same name, order and
  unit as in the training data; the classes are known; the bands of the median image are paired as in the training data; the model predicts.
  `classify_landsat()` checks each model before it uses it, and stops with the reasons.
* New TM and ETM+ models note in `info$median_pairs` that each band of the median image is compared with the same band of the image
  (`"own"`). The models of November 2026, which are one band off, are still recognised and used as before.

* `classify_landsat()` and `classify_sentinel2()` warn when some of the site's images were classified with another model than the one in use now
  (`classifications/classifier_models.csv`): kinos and ruska should not get a mixture. `force = TRUE` classifies them all again.
* **When more than `max_failed` of the images (default 5 %, and more than 5 images) cannot be classified, `classify_landsat()` and
  `classify_sentinel2()` stop with an error** that names the reason, after they have saved the others. Before, they only gave a warning,
  even if every image had failed. `max_failed = 1` never stops.

## Fix

* **A script that is not run in RStudio could hang for ever.** On Linux, after a few images had been classified in the main process (10 or
  fewer), a later call with parallel workers never ended: the forked workers waited for threads of LightGBM that existed only in the main
  process. All parallel steps now use separate R processes, as in RStudio.
* No more warnings about replaced imports when snowman is loaded.

# snowman 0.4.1 (2026-12-30)

* `classify_landsat()` and `classify_sentinel2()` keep a record of the classifier models they used:
  `classifications/classifier_models.csv`, one line per run and model, with the model file's MD5 checksum, its date,
  the snowman version and the number of images. The classifications of a site are made over many runs and are the
  input of kinos and ruska; nothing in the site folder said which model had made them.
* An unused internal function removed.

# snowman 0.4.0 (2026-12-29)

## Failed downloads: the reason decides what happens

* **Only a busy archive or a lost connection is waited for.** When a scene fails, the archive is now asked directly what is
  wrong with the file, because the error messages do not tell it reliably. This holds for `extract_landsat()`,
  `extract_sentinel2()` and the downloads of `locate_landsat()` and `repair_landsat_qa()`.
  - A file that is missing or damaged on the server is given up within seconds (`BROKEN`), and the log names the band. It is called
    damaged only after the whole file has been downloaded and cannot be read from the disk either; if it can, the scene is saved.
    Before, such a scene could hold up a run for seven minutes.
  - A few scenes that fail because of the archive (`NETWORK`) are tried again at the end of the run, without a pause if the archive
    answers.
  - When many scenes in a row fail like that, the whole run waits until the archive answers again, at most `max_wait` minutes
    (default 60), and goes on with fewer workers if it refuses so many requests at once.
  - The run stops at once when images cannot be written (full disk, quota) or when none of the first 16 scenes comes although the
    archive answers.
  - **When more than `max_failed` of the site's scenes (default 5 %, and more than 5 scenes) are missing at the end, the function stops
    with an error**, after it has saved what came. The same call goes on with the missing scenes; `max_failed = 1` never stops.
* **A second attempt is a real one.** GDAL remembers for the life of the R process that a file could not be opened, so later attempts
  failed without asking the server: a scene was lost, or called damaged, because of a single refused request.
* Connections that hang are given up after 20 to 30 seconds. GDAL waited for them without a limit.
* The arguments `max_retries`, `http_retries` and `http_retry_delay` have smaller defaults, and `retry_wait` is the first pause while the
  archive is busy.

## Fixes

* **Elevation and land cover are complete, or the step stops.** When one map tile could not be read, for example because of one refused
  request, `calc_static_predictors()` (and `calc_predictors_s2()`) went on without it: its part of the area got the elevation 0 or no land
  cover (`ESALC.tif` = 0), with a warning at most. Such a tile is now read again, and if it does not come, the function stops and names it.
  In a site made with an earlier version, look for land with the value 0 in `ESALC.tif` or `COPDEM.tif`. If there is any, run
  `calc_static_predictors()` again, then `calc_predictors()` and `classify_landsat(force = TRUE)`.
* Outside RStudio, parallel downloads could hang for ever: the forked workers shared the connection of the main process. Downloads now always
  use separate R processes, as many as `workers` says, whatever the number of cores.
* After a run that was killed, the next one completes images that cover only a part of the area, and fills the catalogue data
  (sun elevation, cloud cover, processing baseline) of the images that were already there. Missing values in the tables of existing sites are
  filled in the same way.
* An image that was deleted because it could not be read is downloaded again at the next run, as announced.
* `extract_sentinel2()` reads every new image when it checks them; before, only the file headers.
* `repair_landsat_qa()` repaired only one image at a site that `locate_landsat()` had not checked yet; the others failed with "missing
  value where TRUE/FALSE needed".
* New dependencies: curl, httr and jsonlite, which rstac needs too.

# snowman 0.3.2 (2026-12-29)

* `extract_landsat()` stopped after the downloads with "a character vector argument expected", before the scene table was
  written, in every run that had downloaded new images (since version 0.2.1: two internal functions had the same name).
  The downloaded images are not lost: with this version, the same call goes on from them.

# snowman 0.3.1 (2026-12-29)

* `locate_landsat()` called with the scene table (`locate_landsat(image_df, ...)`, as in the README) checks the whole
  site, also the Tier 2 scenes that version 0.2.1 or earlier had set aside. Version 0.3.0 left those out, although
  they are the ones that the new check can bring back; it checked them only when called without `image_df`.

# snowman 0.3.0 (2026-12-29)

## One geolocation check for snowman, kinos and ruska

* **`locate_landsat()` is new** and replaces the three separate checks of the packages. It recognises a scene by
  the fine pattern of the near infrared (each pixel minus its 3 x 3 mean, divided by the local spread), compared with
  the mean pattern of the 10 clearest Tier 1 Landsat 8-9 scenes of the half-month, at every shift up to 70 % of the area's
  width. Snow, haze and thin cloud do not disturb it, so it places the scenes that kinos needs as well as those for ruska.
  On the 16 619 scenes of 14 test areas it put about 130 more TM scenes at their right place than the old check, 100 of
  them from 1984-1999, and used none at a wrong place (before: 92). It takes seconds to a few minutes per site.
  - It checks all TM scenes and all Tier 2 scenes, also of Landsat 7-9, and the 40 clearest Tier 1 scenes of each later
    sensor in the snow-free season, whose offsets of a few metres ruska needs (`geo_x`, `geo_y`; accurate to 0.5 m for
    shifts made on real images).
  - Displaced scenes are downloaded again in parallel. Without a connection they are moved in the file, and downloaded
    by the next run.
  - Offsets of 1-3 pixels are moved back in the file (kinos and ruska did this each for itself).
  - Tier 2 TM scenes without terrain correction (nearly half of those in which it could be measured) are recognised and
    corrected with the elevation model.
  - Tier 2 TM and Landsat 7 scenes whose place cannot be found are moved to `imagery/geolocation_rejected/`, with a
    list (`scenes.csv`), and can be taken back (`set_aside = FALSE`).
* **Run it again at existing sites**, then `classify_landsat()`: all scenes are checked once more, also those that the
  old check relocated or dropped. The arguments that tuned the old check (`sensors`, `z_min`, ...) are gone.
* The scene table has the new columns `geo_x`, `geo_y`, `geo_terrain`, `geo_parts` and `geo_version`
  (see `OUTPUTS.md`); `geo_support` is gone.

## The WRS rows of a pass are joined, not averaged

* Where a site lies in two rows of a path, the second row now fills only what the first one leaves empty, and is first
  laid on it by what the two show in their overlap. A Tier 1 row comes first and sets the place. Before, the rows were
  averaged where they overlap: a displaced Tier 2 row then showed the ground twice (20 scenes at Andoya and Furka).
  `locate_landsat()` finds such images of existing sites and downloads them again.

## Fixes

* Version 0.2.1 no longer asked for the package lwgeom, but still needed it: on a computer without it,
  `extract_landsat()` and `extract_sentinel2()` stopped when they measured the footprints of the scenes. Areas are now
  measured in the site's UTM zone.
* `extract_landsat(force = TRUE)` also deletes the scenes that were set aside.
* `repair_landsat_qa()` downloads in parallel.
* New Landsat images are written band by band, so that steps that need two bands do not read all ten, and are about
  a third smaller. All steps read old and new images.

# snowman 0.2.1 (2026-12-24)

## Landsat fixes that change results: repair or classify existing sites again

* **Quality flags of mosaicked WRS rows.** Where a site lies in two rows of a path, `QA_PIXEL` and
  `QA_RADSAT` were averaged like the reflectances, although they are bit fields. Where the rows' flags
  differed, and wherever only one of the rows had data ("clear" averaged with the fill value 1 reads as
  snow and water), the flags were meaningless: at Kilpisjarvi 84 % of the Landsat 8 scenes of the path
  with two rows, on average 14 % of their pixels. The flags now come from the first row that has
  data. ruska reads the flags; snowman's median images and classifier use them too. The new function
  `repair_landsat_qa()` finds the affected images of an existing site and downloads them again.
* **Pixels without surface temperature** had no class in any TM and ETM+ scene. The models of these sensors
  use the temperature, although it was never meant to be a predictor: the differences from the monthly median
  image are paired one band off in their training data, so that `mr_diff_B7` is the median B7 minus the
  temperature (see "Landsat classification" below). The temperature is missing in fixed blocks of pixels where
  its emissivity source has gaps (8 % of the pixels at Kilpisjarvi, 11 % at Kilimanjaro). Until the models are
  retrained with matching bands, which need no temperature, the gaps are filled from the surroundings (in
  scenes where the real temperature was hidden, 99.9 % of the pixels got the same class). An image without
  any temperature gets 0, the value of a missing temperature in the training data (same class in 98-99 %).
  `classify_landsat()` sees from a model which pairs it was trained with, so retrained models only have to
  be put in place. Run `classify_landsat(force = TRUE)` for the TM and ETM+ scenes of existing sites.
* **Scenes without a surface temperature product** (`L2SR` instead of `L2SP` in the file name; USGS cannot
  make it for a few scenes) stopped `calc_predictors()` and could not be classified, whatever the sensor. They
  are now used like the others.
* **Sun azimuth of the hillshade predictor** was mirrored (morning sun in the west) at sites where the
  overpass falls on the previous UTC day (east of about 150 degrees E: New Zealand, eastern
  Australia, Kamchatka). The sun position is now calculated in snowman.

## Other changes

* `search_image_df()` keeps the scene table of `extract_landsat()` and adds images that are missing from
  it. Before, a different number of rows and images made it write the table again from the file names,
  which lost the sun elevation, the geolocation status and the scenes whose images had been deleted.
* `calc_predictors()` no longer empties the session's temporary folder (which also deleted the user's own
  files there), reads the quality flags about 100 times faster (minutes per site), and no longer runs
  forever at sites under permanent snow or ice.
* Fewer packages to install: ggplot2, lwgeom, purrr, solartime, tidyr and zoo are no longer needed, and
  randomForestSRC only for random-forest models of your own (the bundled models are LightGBM).
* Unit tests (`tests/testthat`): mosaics and quality flags, scene table, gap filling, sun position,
  snow curve, and a classification of a synthetic scene.

* `OUTPUTS.md`: the files of a site, their layers and columns, units and interpretation.
* `calc_snow_variables()`: 31 December of a leap year counts as day 365 (it stopped with "subscript
  out of bounds" when the images included that date).

## Fix: re-runs downloaded the same WRS rows again

* Mosaicked WRS rows keep the first row's file name and the other rows' files are deleted, so a re-run
  saw only the first row of an acquisition. Every acquisition whose image still leaves part of the AOI
  empty (>= 0.5 %: Landsat 7 SLC-off stripes, an AOI reaching beyond the footprints) had its other rows
  downloaded and mosaicked again on every run, and lost its classification each time. Rows downloaded
  in earlier runs (from `imagery/download_log.csv`, so this also holds for existing sites) and rows that
  the screening found to add less than 0.1 % of the AOI (now logged as NOT_NEEDED) are no longer tried
  again. Rows whose download failed are still retried.

## Fix: slow screening pool (since 1f51750)

* Each acquisition was its own parallel job, and future searched the code for the job's variables
  every time. In RStudio on Roihu that took about 2 s per job in the main session, so the 16 workers
  waited (30 acquisitions per minute, though a read took 0.2 s). The jobs now carry an explicit list of
  their variables (no search) and up to four acquisitions each: in a test, the main session spent
  0.7 s on 300 acquisitions instead of about 10 s.

## Screening diagnostics

* The progress lines of the clear-sky screening give the median and maximum time per acquisition, the
  number of acquisitions with failed reads and the most common error. `imagery/lss_screen_log.csv`
  (`s2s_screen_log.csv`) lists for every acquisition: checked or not, clear share, seconds, reads,
  failed reads, whether read at the coarse resolution, and the error.

## Fixes to the clear-sky screening (since 1f51750)

* The 120 m read counted pixels outside the scene as clear: the USGS QA_PIXEL files do not declare
  their fill value 1 as no data, so writing 1 outside the tile made GDAL rewrite every fill pixel to 0
  (clear). Outside the tile 65535 is now written (read as no data). With the AOI across a scene edge
  the fill share at 120 m now matches 30 m (0.720 vs 0.7195; before: 0.40).
* The screening uses the download workers by default (`screen_workers = NULL`). Starting another set
  of workers took longer than it saved: on Roihu 16 workers started in about 1.2 min, 48 in about 3 min
  (on 16 cores), with the same throughput afterwards.

## Fix: no Landsat file could be read (since d9fc6bb)

* CPL_VSIL_CURL_ALLOWED_EXTENSIONS, set among the COG settings, made GDAL refuse every file opened by
  the signed Planetary Computer form (`/vsicurl?pc_url_signing=yes&...&url=...`): GDAL tests the
  extension on the text before the first "?". All QA reads and all downloads failed. It is no longer
  set, and the value set by those versions is removed from the session.
* The screening stops when none of the first acquisitions can be read and reports the error, instead
  of retrying every acquisition.

## Faster clear-sky screening

* Landsat QA bands are read at `screen_res` (new argument, default 120 m) through GDAL warp, which
  takes the internal overview of the cloud-optimised GeoTIFF: one or two blocks per file (often one
  HTTP request) instead of all full-resolution blocks of the AOI. The values are checked for what only
  averaged overviews give (odd values other than the fill value 1, or more than 150 distinct values);
  such acquisitions are read again at full resolution, and their number is reported. `screen_res =
  NULL` reads at full resolution. Sentinel-2 SCL stays at 20 m (averaged class codes cannot be told
  from real ones).
* The screening keeps a pool of workers busy without batches: a new acquisition starts as soon as one
  is done, so a slow read or a retry holds up only its own worker. It uses `screen_workers` workers (new
  argument of `extract_landsat()` and `extract_sentinel2()`; default three times `workers`, at most 48),
  since the reads wait on the network, not the CPU. A worker that stops leaves its acquisition to be
  downloaded and checked as before, and the pool is restarted (up to three times).
* Tested on synthetic QA COGs: clear share at 120 m within 0.0005 of the full-resolution value.

## Faster geolocation check

* `locate_landsat()` checks scenes in groups of up to `group_size` (8) scenes within the same
  `group_days` (5) days of the year. The reference scenes are read, the fingerprint made, the FFTs of
  the fixed references (water, fingerprint) computed and the control scene tested once per group
  instead of once per scene; each scene then only reads itself. The references are the ones nearest to
  the group's middle day (at most `group_days`/2 days from each scene's own nearest).
* `ncc_fft()` takes the precomputed FFTs of its reference and does two cross-correlations per inverse
  FFT (real and imaginary parts): 3 inverse FFTs instead of 6, same values.
* On 60 Andøya TM scenes, 58 got the same status and shift as before; the other two were weak
  "no match" cases.

## Clear-sky screening of the AOI before the download

* `extract_landsat()` and `extract_sentinel2()` read the QA band (QA_PIXEL; Sentinel-2 SCL at 20 m) of
  every tile of every acquisition for the AOI alone before downloading anything else. Acquisitions
  with less than `min_clear` (new default 0.05) of the AOI clear in the mosaic of their tiles are
  skipped and recorded in `lss_rejected.csv` / `s2s_rejected.csv` (not checked again on a re-run).
  The tiles (WRS rows, MGRS tiles) needed to cover the AOI are chosen from the same QA data instead of
  the catalogue footprints, and all of them are downloaded.
* The catalogue cloud filter of whole scenes is gone by default (`minclouds = NULL`; it was 50). Scenes
  mostly cloudy elsewhere but clear over the AOI are now downloaded; scenes clear elsewhere but cloudy
  over the AOI are no longer downloaded and deleted. `minclouds` can still be given to make the
  screening faster.
* Acquisitions that cannot be screened (the QA band cannot be read) are downloaded as before, and the
  downloaded images are checked once more with the same measure (`min_clear`).
* With `max_per_month` (Sentinel-2), acquisitions are ranked by the clear share of the AOI instead of
  the catalogue cloud cover.
* Faster screening: the tiles of an acquisition are read largest catalogue overlap first, and reading
  stops once the AOI is covered with data (a second WRS row is read only where the first leaves a gap).
* GDAL settings for cloud-optimised GeoTIFFs over HTTP in every worker (screening and downloads): no
  directory listing and no probes for side-car files on opening a file, the header read in one
  request, HTTP/2 multiplexing (GDAL_DISABLE_READDIR_ON_OPEN,
  GDAL_INGESTED_BYTES_AT_OPEN, GDAL_HTTP_MERGE_CONSECUTIVE_RANGES, GDAL_HTTP_MULTIPLEX). Values set by
  the user are kept.
* `extract_landsat()` reports the time of the catalogue search, the checks, mosaicking and coverages.
* Faster checks after the download: the readability check and the cloud/fill/clear proportions are one
  pass over the new images (only band 4 and the QA band are read), with vectorised bit tests and no
  garbage collection per image: 0.03 s instead of 0.33 s per image (same values). Only mosaicked
  images are measured again.
* Mosaicking (Landsat WRS rows, Sentinel-2 tiles) runs in parallel, one acquisition per job, written
  straight to disk.

## Fixes

* `locate_landsat()`: every relocation failed with "!anyNA(x) is not TRUE" (the AOI box of the
  relocated download had named extent values, `c(xmin = e[1])` giving "xmin.xmin"), so scenes found
  displaced were dropped as "relocation failed" instead of being downloaded again at their true place.
* `calc_predictors()` and `classify_landsat()` leave out (with a message) scenes of `image_df` whose
  images are gone, e.g. Tier 2 scenes moved away by `locate_landsat()`, instead of stopping with "file
  does not exist". Use the table that `locate_landsat()` returns (or `search_image_df()`).

## Faster snow variables

* `calc_snow_variables()` (method "fast") sums each pixel's observations per day of the year before
  fitting its snow curve: the curve depends on the day only, so the likelihood and all results are
  unchanged (tested identical to the decimal on Andoya and Kilpisjarvi), but the cost grows with the
  number of distinct days (at most 365) instead of the number of images. Only pixels that have not yet
  converged are iterated further. On the 8 km test windows the fit is 5-7 times faster; the whole
  Andoya window (1391 images) takes 4.8 min on one core.
* Parallel workers of `calc_snow_variables()` use one BLAS and OpenMP thread each and are released from
  a core binding inherited from the session. R linked to a threaded BLAS (OpenBLAS, MKL; usual on HPC
  systems) otherwise starts as many BLAS threads in every worker as there are cores: on a 2-core test,
  two forked workers were 5.6 times slower than one process, and with 16 workers the oversubscription
  is far worse. RhpcBLASctl, which sets the BLAS threads, is now a dependency (Imports).

## Geolocation of Landsat TM scenes

* New `locate_landsat()`, run between `extract_landsat()` and `calc_predictors()`: checks every Landsat
  4-5 TM scene against the terrain shading of the DEM at its sun position, the lakes of ESA WorldCover
  and same-season Tier 1 ETM+/OLI scenes, over shifts up to a third of the area's width (FFT masked
  cross-correlation of high-pass filtered images). Confirmed displaced scenes that are a pure shift are
  downloaded again at their true place; Tier 2 scenes that match nowhere are dropped (images moved to
  `imagery/geolocation_rejected/`, recorded in `lss_rejected.csv`). On the 8 km Kilpisjarvi test window:
  38 of 387 TM scenes relocated (up to 2.7 km), 36 dropped; the offsets agree within 2 px with those of
  kinos for all 28 scenes that kinos also shifted.
* New `calc_static_predictors()` (Copernicus DEM, slope, ESA WorldCover), which `locate_landsat()` needs;
  `calc_predictors()` calls it when the static layers are missing.

* `classify_landsat()` and `classify_sentinel2()` return the file names of the classified images
  invisibly and print only a count.

## Copernicus DEM

* The DEM is now the Copernicus GLO-30 DEM (`cop-dem-glo-30` on the Planetary Computer), written as
  `predictors/COPDEM.tif` (Sentinel-2: `COPDEM30.tif` and `COPDEM.tif`). The ALOS DSM is no longer
  downloaded. Sites processed with earlier versions keep working: where `COPDEM.tif` is missing,
  `ALOSDEM.tif` is used (classification hillshade, `calc_snow_variables()`). Running
  `calc_predictors()` again on such a site adds `COPDEM.tif`, which is then used.

## Missing WRS rows

* `extract_landsat()` dropped a WRS row of an acquisition when the catalogue footprint of another row
  seemed to cover the area. The footprints are not reliable for this, above all for Landsat 5: at
  Kilpisjarvi 50 of 113 Landsat 5 acquisitions of path 195 had only row 11, leaving most of the area
  empty. After the download, the dropped rows of every acquisition whose images leave part of the area
  empty are now downloaded too and mosaicked in the same run. For sites downloaded earlier, running
  `extract_landsat()` again fetches the missing rows of partial images still on disk.

## Mosaicking without memory growth

* `extract_landsat()` mosaics the WRS rows of an acquisition straight from their files to a temporary
  file that then replaces the first row's image. The earlier code made in-memory copies of every image
  (`r[r == 0] <- NA`); R does not see terra's memory, so the session grew by about 20 MB per mosaic of
  a 16 km area (test: 60 mosaics, 0.2 -> 2.0 GB) and could run out of memory over hundreds of
  acquisitions. Now memory stays flat (0.3 GB), the step is about 2.5 times faster and the images are
  identical. `extract_sentinel2()` frees each in-memory mosaic at once.

## Downloads survive a dead worker

* Downloads run in batches of four scenes per worker, with a progress message after each batch
  (scenes done, minutes left). A worker that dies now loses only its batch, not the whole round: the
  workers are restarted explicitly with the same number of workers (the restart is reported, and the
  run goes on sequentially if they cannot be started), and the round continues. After three lost
  batches in a row the run halves the workers. Before, a dead worker failed every scene of the round,
  and a failed restart could leave the retry rounds running silently on one process.

## Snow variables written to disk

* `calc_snow_variables()` writes its result to `<base_landsat_dir>/<site_name>/snow_variables.tif`,
  where ruska and kinos read it, so it no longer has to be saved by hand.

## Workers and temporary files

* Downloads and processing use separate numbers of workers. `workers` sets the downloads (network-bound,
  more workers than cores helps); the CPU- and memory-bound steps (checking, mosaicking and coverages
  in `extract_sentinel2()` and `extract_landsat()`, the predictors, classification and snow metrics)
  use at most the cores available to the R session (`parallelly::availableCores()`, which respects
  Slurm allocations). New argument `process_workers` in `extract_sentinel2()` and `extract_landsat()`.
  Earlier, a download plan with e.g. 16 workers on an 8-core session was reused for the processing
  steps, which could kill workers ("error writing to connection").
* Workers started by `extract_sentinel2()` and `extract_landsat()` are stopped when the function exits,
  and `classify_landsat()` sets its own plan instead of reusing a running one, so idle download workers
  are no longer reused for CPU-heavy steps.
* New argument `temp_dir` in `extract_sentinel2()`, `extract_landsat()`, `calc_predictors_s2()` and
  `calc_snow_variables()` for the temporary files, e.g. the node-local disk of an HPC node
  (`temp_dir = Sys.getenv("TMPDIR")`). The default places them as before.

## Full AOI coverage of images on tile borders

* `extract_sentinel2()` and `extract_landsat()` judge the catalogue cloud cover (`minclouds`) per
  acquisition (one satellite pass) instead of per tile: when one Sentinel-2 tile or Landsat WRS row of
  an acquisition passes, the other tiles / rows needed to cover the AOI are downloaded too, even if
  their own catalogue cloud cover is higher. Earlier, an AOI straddling two tiles could get an image
  covering only part of it. The tiles of one pass show the same clouds over the AOI (the catalogue value
  describes the whole 100 km tile), and the clear proportion of the AOI itself is still checked after
  the mosaicking.
* Re-runs complete such partial images of earlier runs: acquisitions whose image on disk leaves more
  than 0.5% of the AOI empty stay open, their missing tiles / rows are downloaded and mosaicked with
  the earlier image, and its old classification is deleted so that it is classified again. All other
  known acquisitions are closed, so (for Sentinel-2) tiles skipped as not needed are no longer
  downloaded again on a re-run.

## Calibrated class probabilities

* A classifier model can carry a probability calibration (`model$calibration`: temperature scaling,
  optionally with class offsets), fitted on the out-of-fold predictions of the site-grouped
  cross-validation by calibrate_models.R. `s2_predict_probs()` applies it (new `s2_calibrate_probs()`),
  so `classify_landsat()` and `classify_sentinel2()` write calibrated probabilities. Temperature scaling
  alone does not change the classification, only the confidence of the probabilities; the class
  offsets also correct class shares shifted by the per-site balancing of the training data.

## Faster snow variables

* `calc_snow_variables(method = "fast")` (new default) fits the seasonal snow curve of all pixels of a
  chunk together with matrix operations instead of one `mgcv::gam()` per pixel. The model is the same
  (binomial, cyclic cubic spline of the day of year with k = 5, probability weights, pseudo-observations
  of missing months); each pixel is still fitted with its own data only and gets its own smoothing
  parameter, chosen by mgcv's REML criterion over a grid (`lambdas`). The spline knots are placed per
  pixel as gam() places them (at quantiles of the pixel's own observation days), rounded to
  `knot_step` = 10 days so that pixels with similar observation days share a basis (`knots =
  "landscape"`: one set of knots from all image dates, faster but ~1 day less accurate for pixels with
  their own data gaps, e.g. persistent clouds or shade). In tests across snow regimes (Arctic with polar
  night, alpine, southern hemisphere, Mediterranean, glaciers, tropical mountains, few noisy images)
  and pixel-specific data gaps, the same pixels are fitted, snow cover duration agrees within ~0.1-0.2
  days and melt / onset within 0-2 days (median), with the same accuracy against the simulated truth;
  2-8 times faster per pixel, ~20 times faster end to end on a test site. A pixel's result does not
  depend on the other pixels (tested). `method = "gam"` gives the earlier per-pixel fits.
* `calc_snow_variables(missing_months = "low_sun")` (new default): pseudo-observations of snow are added
  only for months without images whose noon sun is below 15 degrees at the landscape's latitude (polar
  night, low winter sun). Earlier, every month without images was taken as snowy, which made a snow
  season out of e.g. the cloudy wet-season months of tropical landscapes. `"all"` restores that.
  The pseudo-observations are no longer drawn at random (their expected number per month), so results
  are reproducible.
* `chunk_cells = NULL` (new default) sets the chunk size from the number of images.
* New uncertainty and observation-density layers in `calc_snow_variables()` (both methods):
  `scd_se`, `melt_se`, `ns_se` (standard errors in days from the Bayesian covariance of each pixel's
  fitted curve, delta method; conservative, a relative measure of reliability) and `melt_nobs`,
  `ns_nobs` (observations within +-`window` days of melt-out and onset). Little extra time.
* The thresholds of `calc_snow_variables()` are arguments: `min_images` (50), `max_cloud` (0.8),
  `min_prob` (20), `min_obs` (20), `threshold` (0.5, for snow days, melt-out and onset), `window`
  (30). The settings are stored with the result as metadata tags (`terra::metags()`).

## Parallel classification on systems with OpenMP thread binding

* `classify_landsat()` and `classify_sentinel2()`: the parallel workers now get one OpenMP thread
  each and no OpenMP thread binding. Where binding is switched on (`OMP_PROC_BIND` / `OMP_PLACES`, as
  on CSC Roihu), every worker bound its main thread to the same first core of the job, so all
  workers shared one core (test with 2 workers: 15.8 s before, 7.0 s now, 10.1 s sequential).
  Workers that were started earlier (a reused plan, forked processes) release the binding themselves.

* `classify_sentinel2()`: the number of workers is limited to what the job's memory allows (about
  `memmax + 2.5` GB each; read from the job's cgroup, e.g. Slurm or an RStudio session on Roihu).
  The workers are started for each call and stopped at its end, so memory is not carried over from
  one landscape to the next. If a worker stops (e.g. killed for too much memory), the images not yet
  classified are classified with half as many workers instead of the whole call failing.
  Classifications are written under a temporary name and renamed when complete.

## Snow variables from Sentinel-2; one sensor per base directory

* `calc_snow_variables()` works on Sentinel-2 classifications (10 m) as on Landsat ones. New argument
  `sensor` ("landsat" / "sentinel2"): the snow variables come from one sensor; NULL (default) takes it
  from the file names and stops if `image_df` has both. Steps tied to the pixel size use ground
  distances: clear pixels within 30 m of a cloud are left out (3 x 3 pixels for Landsat as before,
  7 x 7 for Sentinel-2), and the land cover is aggregated only if it is finer than the output.
  For Landsat, the `esalc` layer is now the 30 m class of ESALC.tif; earlier versions aggregated it
  a second time (most common class of 90 x 90 m). The snow variables themselves are unchanged.
* `search_image_df()` recognises Sentinel-2 images and returns `s2s_final.csv`, completed with images
  missing from it.
* Landsat and Sentinel-2 data of a site must be in separate base directories (they use the same
  predictor and table file names on different grids). `extract_landsat()`, `extract_sentinel2()`,
  `calc_predictors()` and `calc_predictors_s2()` stop with a message if the site folder holds data of
  the other sensor.

## Models included in the package; only what the model needs is downloaded and calculated

* The latest classifier models can be shipped with the package in `inst/extdata/models/`
  (`latest_TM05.rds`, `latest_LE07.rds`, `latest_LC08.rds`, `latest_S2.rds`). New
  `snowman_model_file()` finds them. `classify_landsat(model_dir = NULL)` and
  `classify_sentinel2(model_file = NULL)` use them by default; a `model_dir` / `model_file` given by
  the user takes precedence. lightgbm moved from Suggests to Imports (the models are LightGBM models).
* `extract_sentinel2()` has a new argument `bands`. The default `"model"` downloads only the bands
  the Sentinel-2 model needs (its predictors' bands plus B02, B03, B04, B08, B11 and SCL, which
  snowman itself needs); with the reduced model B02, B03, B04, B06, B08, B11, B12 and SCL: about a
  third less to download and 40% less disk space. `"all"` downloads all 13 layers (e.g. for training
  data); a vector of bands is completed with the bands snowman and the model need, whatever the
  choice. Images of one acquisition with different band sets (earlier and new downloads) are
  mosaicked from their common bands. A warning tells if images downloaded earlier lack bands needed
  now. New `s2_model_requirements()` lists what a model needs.
* `calc_predictors_s2()` has new arguments `median_images` and `model_file`. The monthly median
  images, its slowest step, are calculated only if the model uses them (default `NULL`), or always
  with `TRUE`; `FALSE` is overridden (with a message) when the model uses them. The median images
  have the reflectance bands present in the images.
* `read_sentinel2()`, `s2_feature_stack()` and `classify_sentinel2()` work with images of any band
  subset; `s2_feature_stack()` reads the median images only if the model uses them.
  `classify_sentinel2()` skips (with a warning) images that lack bands the model uses.
* `classify_landsat()` calculates only the predictors the model uses: the median-image differences
  and median indices only when used (before always), only the band pairs in the model (before all
  ~190 pairs of every pixel), and the pixel table only of the needed layers. The QA bits are read
  with vectorised bit operations instead of a per-pixel R function (about 1 s per QA layer and
  scene), and the cloud bit once for the 5- and 25-pixel proportions. Identical results, 30-45%
  faster per scene in tests.

## Landsat classification: features now match the models' training data

* `classify_landsat()` also takes LightGBM models (made with `s2_model()`, e.g. by
  fit_GBM_model_landsat.R); random forest models (plain `rfsrc` forests) work as before. Both are
  predicted with `s2_predict_probs()`; the output layers are unchanged.

* `classify_landsat()`: for Landsat 4-7, the median-image differences (`mr_diff_*`) are now
  calculated as in the models' training data. There, the images had no B1 layer, so the
  median bands B1-B7 were subtracted from the image layers B2-B7 and B10 in layer order (e.g.
  `mr_diff_B7` = median B7 - thermal B10, about -30000; `mr_diff_B1` = median B1 - B2). The
  classifier instead used aligned bands with an empty B1 (`mr_diff_B1` = median B1, all
  values beyond the models' split points). The TM05 model uses `mr_diff_B1`, `_B5`, `_B6`
  and the LE07 model `mr_diff_B1`, `_B5`, `_B6`, `_B7`. Landsat 8-9 were not affected.
  Landsat 4-7 images classified earlier should be classified again (`force = TRUE`).
* `calc_predictors()`: the median indices use the 5 clearest scenes per month (before: 3)
  and the monthly median images the 50 clearest (before: 30), as in the models' training data.

## Sentinel-2 classification

* New `calc_predictors_s2()`, `classify_sentinel2()`: the Sentinel-2 counterparts of
  `calc_predictors()` and `classify_landsat()`. The classifications are at 10 m and
  have the same layers as the Landsat ones (`class`, `land`, `water`, `snow`,
  `cloud`, `artif`), so `calc_snow_variables()` works on them unchanged
  (`base_landsat_dir = base_sentinel2_dir`). One model for Sentinel-2A, 2B and 2C;
  `download_model("S2")` fetches `latest_S2.rds` once it is published.
* `classify_sentinel2()` takes random forest or LightGBM models: `s2_model()` wraps a fitted model,
  `s2_predict_probs()` predicts both kinds with the same code in training and classification
  (`s2_model_matrix()` gives LightGBM's predictor matrix). Only the features the model uses are
  calculated, and pixels are predicted in chunks. `lightgbm` is a suggested package.
* New `s2_feature_stack()` and `s2_prep_predictors()` build the classifier's
  features (shared by model training and classification), and `read_sentinel2()`
  reads an image harmonised across the processing baseline 04.00 change (+1000
  reflectance offset since 25 January 2022).
* `extract_sentinel2()`: new arguments `groups` (download only given scenes, e.g.
  those of training data), `max_per_month` (at most this many scenes per calendar
  month, preferring scenes covering the AOI and low cloud cover) and `min_clear`
  (rejection threshold, previously fixed at 0.1). The processing baseline of each
  scene is recorded in the scene tables (`PROCESSING_BASELINE`; from the product name when the
  catalogue item has no baseline property).
* `extract_sentinel2()` no longer fails on catalogue items without a `created` date (older scenes,
  e.g. 2017): the processing date in the file name then comes from the product generation time or
  the product name.
* `extract_sentinel2()`: the tiles of one acquisition (satellite, date and time) are mosaicked into
  one image when the AOI straddles MGRS tiles, so an acquisition is one observation (before, each
  tile was a separate image and the ~10 km tile overlap was observed twice). Copies of one tile are
  mosaicked the same way. Each pixel comes from one input image with all its bands and SCL (the
  image with most valid pixels first); values are no longer averaged (averaging also mixed SCL class
  codes). Scenes with and without the baseline 04.00 offset are not mixed. Merged tile images are
  recorded in `s2s_merged.csv`. Images of earlier runs that were not mosaicked are mosaicked on the
  next run.
* `extract_sentinel2()` is several times faster: each scene is read with GDAL's warp from a virtual
  raster of its 13 band files, straight onto the AOI's 10 m grid, instead of reading each band with
  terra and reprojecting it with `terra::project()`. On Roihu (4 cores), reprojection with terra took
  8 s per scene alone and 59 s with 8 parallel workers; GDAL's warp took 12 s and 21 s for the whole
  scene (open, read, warp, write). Pixel values are the same (nearest neighbour; >99.8% identical,
  the rest differ only where a pixel centre falls on a boundary between source pixels).
* `calc_predictors_s2()` is faster: each scene is masked and harmonised in one pass (median images
  and indices), the gaps of the monthly median images are interpolated over the months only where
  there are gaps (vectorised; `terra::approximate()` took ~2 min per band at 10 m, now seconds), and
  the per-scene and per-band steps run in parallel with the new `workers` argument. The results are
  identical; the time axis of the interpolation is now the month number (before: the order of the
  available months; the same when no month is missing).
* `extract_sentinel2()` downloads only the tiles of an acquisition that are needed to cover the AOI
  (by the catalogue footprints; MGRS tiles overlap widely near UTM zone edges, so one tile often
  covers a site that touches two). After the download the decision is checked against the data:
  if the downloaded tiles leave more than 0.5% of the AOI without valid pixels, the skipped tiles of
  that acquisition are downloaded too. Of several processings of the same tile and acquisition (the
  catalogue keeps reprocessed versions, e.g. 2022-2023 scenes reprocessed in 2024), only the newest
  is downloaded; older ones only if a gap remains after the other tiles.
* `extract_sentinel2()`: two passes of one satellite on the same day (high latitudes) are separate
  scenes (the scene key includes the time).
* `extract_sentinel2()`: footprints are intersected with the AOI itself, not its bounding box in
  degrees; tiles that do not reach the AOI (status NO_OVERLAP) are recorded and not retried (before,
  they failed after five attempts in three rounds, delaying every run).
* `extract_sentinel2(max_per_month = )` counts acquisitions (with all their tiles) and takes them in
  turn from the different years, so that the scenes of the median images are spread over the years.
* `calc_predictors_s2()`, `classify_sentinel2()`: new `memmax` limits terra's memory use. terra
  estimates the free memory from the whole node, which on a shared HPC node is far more than a job
  may use; R could crash when computing the median images. Intermediates are kept on disk. The
  download workers of `extract_sentinel2()` are limited to 1 GB each in the same way.
* `extract_sentinel2()` works with catalogue items that lack optional properties (`created`,
  `view:sun_elevation`, `s2:granule_id`, `eo:cloud_cover`; common for older scenes): items are
  identified by their item id, missing values are left NA, and file names are built by one function
  for both the download and the scene table.
* `extract_sentinel2()`: fixed "subscript out of bounds" when taking the pixel grid from a scene's
  B04 band (`rstac::assets_url()` returns unnamed URLs).

## Downloads (`extract_landsat()`, `extract_sentinel2()`)

* Images now cover the whole AOI grid: each scene is cut with the snapped AOI grid
  extent (plus 2 pixels) instead of the AOI itself. Before, `crop()` snapped the cut
  to the nearest pixel edge, so the outermost row or column was left empty on each
  side where the AOI edge lay more than half a pixel inside the grid edge; the
  cloud-mask step of `calc_snow_variables()` widened this to 2 pixels without snow
  variables. Images downloaded earlier keep the empty edges.
* Robust to throttling by the Planetary Computer: GDAL retries failed HTTP
  requests (`http_retries`, `http_retry_delay`), each scene is attempted up to
  `max_retries` times with growing waits (with jitter, so parallel workers do not
  retry in step), and scenes that still fail get up to `retry_rounds` further
  rounds after a pause (`retry_wait`). STAC searches are retried as well, and
  follow the API's paging (no 1000-item limit).
* No silent losses: the outcome of every scene is appended to
  `imagery/download_log.csv`, scenes that could not be downloaded are reported in
  a warning and in `attr(result, "failed")`, and they are attempted again on the
  next run.
* A band that cannot be read now fails the scene (and it is retried) instead of
  being replaced by an empty band. When the same band(s) fail in three attempts in
  a row while all other bands open, the file is taken to be damaged on the server:
  the scene is logged as BROKEN after about 20 s instead of being retried for
  minutes (it is attempted again on the next run).
* Images are written under a temporary name and renamed only after they have
  been read back, so an interrupted run leaves no partial images.
* Incremental updates: a re-run downloads only scenes that are not yet known
  (images on disk, scenes in `lss_final.csv` / `s2s_final.csv` even if their
  images were deleted after classification, and scenes rejected as cloudy,
  recorded in `lss_rejected.csv` / `s2s_rejected.csv`). Only the new images are
  checked, mosaicked and added to the final scene table. Previously, scenes were
  skipped by acquisition date only (a second satellite on the same date was never
  downloaded) and cloudy scenes were downloaded again on every run.
* Sentinel-2: Sentinel-2C is supported (and in the default `sats`); bands are
  opened and resampled one by one (10, 20 and 60 m bands); fixed the mosaicking
  of more than two same-day images and the duplicate handling of more than two
  overlapping items.
