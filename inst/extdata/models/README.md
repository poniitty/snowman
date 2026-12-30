# Classifier models included in snowman

Put the latest models here with these exact names:

| File               | Sensor                        | Read by                                   |
|--------------------|-------------------------------|-------------------------------------------|
| `latest_TM05.rds`  | Landsat 4-5 TM                | `classify_landsat()`                      |
| `latest_LE07.rds`  | Landsat 7 ETM+                | `classify_landsat()`                      |
| `latest_LC08.rds`  | Landsat 8-9 OLI               | `classify_landsat()`                      |
| `latest_S2.rds`    | Sentinel-2 (S2A, S2B, S2C)    | `classify_sentinel2()`, `extract_sentinel2()`, `calc_predictors_s2()` |

Optional: `latest_<sensor>_no_landcover.rds` (e.g. `latest_LC08_no_landcover.rds`, `latest_S2_no_landcover.rds`), a model
fitted without `esalc` and `esaw`. It is used only at sites where ESA WorldCover has no data (Antarctica: `ESALC.tif` is 0
everywhere) and the sensor's usual model needs land cover.

Each file is a `snowman::s2_model()` object (LightGBM or random forest), saved with
`saveRDS(model, file, compress = TRUE)` by the model-fitting scripts.

**A new Landsat model** has to be trained on the predictors that `classify_landsat()` calculates:

- `landsat_feature_stack()` gives them for an image (extract it at the training points), and
  `landsat_prep_predictors()` adds the band pairs and treats missing values and land cover. `classify_landsat()`
  uses the same two functions.
- `check_landsat_model("latest_TM05.rds")` tells whether a model file fits, or what does not. `classify_landsat()`
  does the same check before it uses a model.
- After a change of model, classify all images of the sensor again (`force = TRUE`).

**TM and ETM+ models of November 2026:** the differences from the monthly median image (`mr_diff_*`) are
paired one band off in their training data (`mr_diff_B7` = median B7 minus the surface temperature).
`classify_landsat()` recognises these models and gives them the same pairs. New models compare each band with its own
median, say so in `info$median_pairs = "own"`, and have no `mr_diff_B1` (these sensors have no coastal band) and no
temperature.

**Slope and hillshade** of a model with `info$flat_slope` (a number of degrees, from the fitting script of 30 December 2026) come from the
elevation model alone: ground less steep than this has slope 0 and the hillshade of level ground. A model without it was trained
with the water mask of ESA WorldCover in these two layers, and `classify_landsat()` and `classify_sentinel2()` give it the same.

When the package is installed, this folder becomes `<library>/snowman/extdata/models/`, and the
functions find the models with `snowman_model_file("LC08")` etc. A `model_dir` (classify_landsat) or
`model_file` (Sentinel-2 functions) given by the user takes precedence.

`extract_sentinel2(bands = "model")` and `calc_predictors_s2()` read `latest_S2.rds` to find out which
bands and median images the model needs, so replacing the Sentinel-2 model can change what is
downloaded and calculated.
