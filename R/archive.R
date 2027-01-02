# ==========================================================================
# The image archive (Microsoft Planetary Computer): its answers, and waiting for it
#
# A download fails for one of four reasons, and each needs another reaction:
#   NETWORK  the archive is busy (too many requests, server errors) or cannot be reached: waiting helps
#   BROKEN   the file is missing on the server or damaged there: waiting does not help
#   DISK     the image cannot be written here (disk full, quota, permission): no other scene will work either
#   ERROR    anything else, e.g. a worker process that died
# The error messages are no safe guide. Older versions of terra do not pass on what GDAL says, and a file that is
# asked for without a valid signature is "not found". So the archive is asked directly (archive_answer()), and a
# file that it sends but GDAL cannot read is downloaded whole and read from the disk, which settles it.
# ==========================================================================

# Internal: an address at the archive. The environment variable SNOWMAN_ARCHIVE replaces the server (for tests).
archive_url <- function(path = "") {
  paste0(sub("/$", "", Sys.getenv("SNOWMAN_ARCHIVE", "https://planetarycomputer.microsoft.com")), path)
}
stac_url <- function() archive_url("/api/stac/v1/")

# Internal: the address under which GDAL reads a file of the archive, signed by GDAL. Addresses without http(s) are
# files on the disk (tests).
signed_vsicurl <- function(hrefs, collection) {
  ifelse(grepl("^https?://", hrefs), paste0("/vsicurl?pc_url_signing=yes&pc_collection=", collection, "&url=", hrefs), hrefs)
}

# Internal: the longest time (minutes) that a step waits for the archive in all, where the function has no argument for it
archive_max_wait <- function() getOption("snowman.max_wait", 60)

# Internal: does an error message tell that the archive was busy or out of reach? (GDAL, curl and httr)
says_network <- function(msg) {
  grepl(paste0("HTTP (error|response) code(:| on .*?:) (0|403|408|409|425|429|5[0-9][0-9])\\b|",
               "HTTP status '?(403|408|409|425|429|5[0-9][0-9])|",
               "timed? ?out|could ?n.t (resolve|connect)|could not (resolve|connect)|failed to connect|unable to connect|",
               "connection[^|]{0,20} (reset|refused|closed|aborted|died)|(recv|send|receive) failure|empty reply|",
               "SSL (connect|routines|handshake)|network is unreachable|too slow|transfer closed|temporary failure"),
        paste(msg, collapse = " | "), ignore.case = TRUE, perl = TRUE)
}

# Internal: the reason in such a message, in a few words
network_reason <- function(msg) {
  msg <- paste(msg, collapse = " | ")
  code <- regmatches(msg, regexec("HTTP (error|response) code(:| on .*?:) ([0-9]{1,3})\\b", msg, perl = TRUE))[[1]]
  if (length(code)) return(if (code[4] == "0") "no answer" else paste("HTTP", code[4]))
  code <- regmatches(msg, regexec("HTTP status '?([0-9]{3})", msg))[[1]]
  if (length(code)) return(paste("HTTP", code[2]))
  why <- regmatches(msg, regexec("(could n[o']t|couldn.t|failed to|unable to|connection|operation|resolving|time|ssl|empty)[^|:']{3,60}", msg, ignore.case = TRUE))[[1]]
  if (length(why)) trimws(sub(" *\\[.*", "", why[1])) else short_message(msg, 80)
}

# Internal: the end of an error message that is worth showing: without the long addresses
short_message <- function(msg, n = 300) {
  x <- gsub("/vsicurl\\?[^ ]*[&?]url=", "", trimws(gsub("\\s+", " ", paste(msg, collapse = " | "))))
  x <- gsub("\\?st=[^ :]*", "", gsub("https?://[^ ]*/", "", x))
  substr(sub("^Error( in [^:]*)? ?: ?", "", x), 1, n)
}

# Internal: evaluates `expr` (reading from the archive with terra or sf) and returns its value, or an object of class
# "gdal_failure": the error message with GDAL's own messages, which terra and sf pass on as warnings. A block that could
# not be read is a failure even where only a warning tells of it.
gdal_try <- function(expr) {
  said <- character(0)
  x <- tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) structure(conditionMessage(e), class = "gdal_failure"))
  lost <- grepl("IReadBlock failed|cannot read values", said)
  if (inherits(x, "gdal_failure") || any(lost)) {
    first <- if (inherits(x, "gdal_failure")) as.character(x) else "a part of the file could not be read"
    return(structure(paste(unique(c(first, utils::tail(unique(said), 4))), collapse = " | "), class = "gdal_failure"))
  }
  x
}
is_failure <- function(x) inherits(x, "gdal_failure")

# Internal: an error that carries the status of a failed download (see download_rounds())
stop_download <- function(status, ...) {
  stop(structure(class = c("snowman_download", "error", "condition"), list(message = paste0(...), call = NULL, status = status)))
}

# Internal: one web request. Returns list(code, content), or list(code = NA, error)
web_get <- function(url, range = NULL, timeout = 30) {
  h <- curl::new_handle(connecttimeout = min(20, timeout), timeout = timeout, followlocation = TRUE)
  if (!is.null(range)) curl::handle_setopt(h, range = range)
  tryCatch({
    x <- curl::curl_fetch_memory(url, handle = h)
    list(code = x$status_code, content = x$content)
  }, error = function(e) list(code = NA_integer_, error = conditionMessage(e)))
}

# Internal: `href` with a signature. A character string, or a list (state, what) as from archive_answer()
sign_href <- function(href) {
  x <- web_get(archive_url(paste0("/api/sas/v1/sign?href=", curl::curl_escape(href))))
  if (is.na(x$code)) return(list(state = "network", what = paste("no connection:", network_reason(x$error))))
  if (x$code != 200) return(list(state = "network", what = paste("the signing service answers HTTP", x$code)))
  u <- tryCatch(jsonlite::fromJSON(rawToChar(x$content))$href, error = function(e) NULL)
  if (is.null(u)) list(state = "network", what = "the signing service gives no signature") else u
}

# Internal: how does the archive answer now when the file `href` is asked for? It is asked for the first bytes, with a new
# signature. `state` is "ok" (a TIFF file comes), "broken" (no such file, an empty file, something else than a TIFF) or
# "network" (busy, refused, no connection); `what` is the answer in words. With stac_url() the catalogue is asked.
archive_answer <- function(href) {
  say <- function(state, what) list(state = state, what = what)
  if (identical(href, stac_url())) {                                   # the catalogue instead of a file
    x <- web_get(href)
    return(if (identical(as.integer(x$code), 200L)) say("ok", "the catalogue answers") else
      say("network", if (is.na(x$code)) paste("no connection:", network_reason(x$error)) else paste("the catalogue answers HTTP", x$code)))
  }
  if (!grepl("^https?://", href)) {                                    # a file on the disk (tests)
    x <- if (file.exists(href)) list(code = 200, content = readBin(href, "raw", 1024)) else list(code = 404)
  } else {
    u <- sign_href(href)
    if (is.list(u)) return(u)
    x <- web_get(u, range = "0-1023")
  }
  if (is.na(x$code)) return(say("network", paste("no connection:", network_reason(x$error))))
  if (x$code %in% c(404, 410)) return(say("broken", paste0("missing on the server (HTTP ", x$code, ")")))
  if (x$code == 416) return(say("broken", "an empty file on the server"))
  if (!x$code %in% c(200, 206)) return(say("network", paste("the archive answers HTTP", x$code)))
  if (length(x$content) < 8) return(say("broken", "an empty file on the server"))
  b <- as.integer(x$content[1:4])
  tiff <- list(c(73, 73, 42, 0), c(77, 77, 0, 42), c(73, 73, 43, 0), c(77, 77, 0, 43))
  if (!any(vapply(tiff, function(m) all(b == m), NA))) return(say("broken", "no TIFF file on the server"))
  say("ok", "the archive sends the file")
}

# Internal: downloads the whole file `href` to `file`. TRUE, or a list (state, what) as from archive_answer()
fetch_whole <- function(href, file) {
  if (!grepl("^https?://", href)) return(if (file.copy(href, file, overwrite = TRUE)) TRUE else list(state = "broken", what = "missing"))
  u <- sign_href(href)
  if (is.list(u)) return(u)
  h <- curl::new_handle(connecttimeout = 20, low_speed_time = 30, low_speed_limit = 1000, timeout = 1800)
  tryCatch({
    x <- curl::curl_fetch_disk(u, file, handle = h)
    if (x$status_code == 200) TRUE else list(state = "network", what = paste("the archive answers HTTP", x$status_code))
  }, error = function(e) list(state = "network", what = paste("no connection:", network_reason(conditionMessage(e)))))
}

# Internal: makes GDAL ask for files again that it could not open. GDAL remembers for the life of the R process that a
# file "does not exist", also after a refusal or a busy server, and every later attempt then fails without a request.
forget_files <- function(urls) {
  urls <- urls[startsWith(urls, "/vsicurl")]
  if (!length(urls)) return(invisible(NULL))
  clear <- tryCatch(getExportedValue("terra", "clearVSIcache"), error = function(e) NULL)      # terra 1.8-29 or later
  if (!is.null(clear)) try(clear(), silent = TRUE)
  # Older versions of terra, and sf where it has a GDAL of its own (Windows, macOS): a file that is opened with this option is
  # forgotten when it is closed. The first opening still finds the old entry and makes no request.
  old <- Sys.getenv("CPL_VSIL_CURL_NON_CACHED", unset = NA)
  Sys.setenv(CPL_VSIL_CURL_NON_CACHED = "/vsicurl?pc_url_signing=yes")
  on.exit(if (is.na(old)) Sys.unsetenv("CPL_VSIL_CURL_NON_CACHED") else Sys.setenv(CPL_VSIL_CURL_NON_CACHED = old))
  one_gdal <- .Platform$OS.type == "unix" && !identical(Sys.info()[["sysname"]], "Darwin")
  if (is.null(clear)) for (u in urls) gdal_try(terra::rast(u))
  if (!one_gdal) for (u in urls) gdal_try(sf::gdal_utils("info", u, quiet = TRUE))
  invisible(NULL)
}

# Internal: can files be written into `dir`? (2 MB are written: a full disk or quota shows only then)
can_write <- function(dir, size = 2e6) {
  f <- tempfile("write_test", dir)
  on.exit(unlink(f))
  tryCatch({
    suppressWarnings(writeBin(raw(size), f))
    isTRUE(file.size(f) == size)
  }, error = function(e) FALSE)
}

# Internal: text of the errors for a scene whose data do not reach the area
no_overlap_text <- "do not overlap|no overlap|extents do not|NO_OVERLAP"

# Internal: reads the window of every band file of a scene. `read(address, k)` reads band k, from the archive or, for a
# file that was downloaded whole, from the disk. What happens when a band cannot be read depends on the reason:
#   busy archive, no connection  the missing bands once more after a short pause, `max_tries` times in all: NETWORK
#   no such file, or no TIFF     BROKEN at once
#   the archive sends the file   the band once more (now asked for anew); if it fails again, the whole file is downloaded and
#                                read from the disk. If that works, the scene is saved; if not, the file is damaged: BROKEN
# `tmp`: where a whole file is put. Returns list(status = "OK" / "NETWORK" / "BROKEN" / "NO_OVERLAP" / "DISK", attempts, message,
# bands).
read_bands <- function(hrefs, collection, read, max_tries = 3, tmp = tempfile("whole")) {
  urls <- signed_vsicurl(hrefs, collection)
  name <- sub("\\.tiff?$", "", basename(hrefs), ignore.case = TRUE)
  bands <- vector("list", length(hrefs)); fails <- integer(length(hrefs)); tries <- 0L; net <- 0L; note <- character(0)
  end <- function(status, msg) list(status = status, attempts = tries, message = msg, bands = bands)
  repeat {
    tries <- tries + 1L; answer <- NULL
    for (k in which(vapply(bands, is.null, NA))) {
      x <- gdal_try(read(urls[k], k))
      if (is_failure(x)) {
        if (grepl(no_overlap_text, x, ignore.case = TRUE)) return(end("NO_OVERLAP", "the scene does not reach the area"))
        answer <- if (says_network(x)) list(state = "network", what = network_reason(x)) else archive_answer(hrefs[k])
        if (answer$state == "broken") return(end("BROKEN", paste0(name[k], ": ", answer$what)))
        if (answer$state == "network") { answer$band <- name[k]; break }
        fails[k] <- fails[k] + 1L
        if (fails[k] >= 2L) {
          whole <- fetch_whole(hrefs[k], tmp)
          full <- !isTRUE(whole) && !can_write(dirname(tmp))            # (asked before the part that came is deleted)
          if (isTRUE(whole)) x <- gdal_try({ v <- read(tmp, k); terra::values(v) <- terra::values(v); v })
          unlink(tmp)
          if (full) return(end("DISK", paste0(name[k], ": the whole file could not be written")))
          if (!isTRUE(whole)) {
            if (whole$state == "broken") return(end("BROKEN", paste0(name[k], ": ", whole$what)))
            answer <- c(whole, band = name[k])
            break
          }
          if (is_failure(x)) return(end("BROKEN", paste0(name[k], ": damaged on the server (downloaded whole, it cannot be read: ",
                                                         short_message(x, 200), ")")))
          note <- c(note, paste(name[k], "read from the whole file"))
        }
      }
      if (!is_failure(x)) bands[[k]] <- x
    }
    missing <- vapply(bands, is.null, NA)
    if (!any(missing)) return(end("OK", paste(note, collapse = "; ")))
    if (identical(answer$state, "network")) {
      net <- net + 1L
      if (net >= max_tries) return(end("NETWORK", paste0(answer$band, ": ", answer$what)))
      backoff_wait(net)
    }
    forget_files(urls[missing])
  }
}

# --------------------------------------------------------------------------
# Waiting for the archive
# --------------------------------------------------------------------------

# Internal: Sys.sleep(), replaced in tests
nap <- function(s) Sys.sleep(s)

# Internal: wait before a retry, growing exponentially, with jitter so that many parallel workers do not retry at the
# same moment
backoff_wait <- function(attempt, base = 5, cap = 300) {
  nap(min(cap, base * 2^(attempt - 1)) * stats::runif(1, 0.75, 1.25))
}

# Internal: counts the waiting of one run (one object for its search, its clear-sky check and its downloads): the first pause is
# `first` seconds, each further one twice as long, up to 5 minutes; at most `max_wait` minutes in all
new_watch <- function(first = 60, max_wait = archive_max_wait()) {
  list2env(list(first = first, limit = 60 * max_wait, waited = 0, turn = 0L), parent = emptyenv())
}
calm_down <- function(watch) watch$turn <- 0L                           # the archive works again: the next pause is short

in_words <- function(s) if (s < 100) paste(round(s), "s") else paste(round(s / 60, if (s < 600) 1 else 0), "min")

# Internal: one pause. FALSE when the time of the run is used up.
take_pause <- function(watch, why) {
  s <- min(300, watch$first * 2^watch$turn, watch$limit - watch$waited)
  if (s < 1) return(FALSE)
  message("  ", why, ": waiting ", in_words(s), if (watch$waited > 0) paste0(" (", in_words(watch$waited), " waited so far, at most ",
                                                                          in_words(watch$limit), ")"))
  nap(s)
  watch$waited <- watch$waited + s
  watch$turn <- watch$turn + 1L
  TRUE
}

# Internal: waits until the archive sends the file `href` again (best one that came earlier in the run). `busy`: downloads
# failed although it does (too many requests at once): one pause in any case. FALSE when the time of the run is used up.
wait_for_archive <- function(watch, href, busy = FALSE) {
  repeat {
    a <- archive_answer(href)
    if (a$state != "network" && !busy) return(TRUE)
    if (!take_pause(watch, if (a$state != "network") "The archive is busy" else if (startsWith(a$what, "no connection"))
      paste0("The archive cannot be reached (", sub("no connection: ", "", a$what), ")") else
        paste0("The archive is busy (", a$what, ")"))) return(FALSE)
    busy <- FALSE
  }
}

# Internal: does the archive answer at all? One small request, tried twice: for steps that can do without it.
archive_reachable <- function(wait = 5) {
  ask <- function() archive_answer(stac_url())$state == "ok"
  ask() || { nap(wait); ask() }
}

# Internal: runs a request to the catalogue (a function without arguments) and repeats it while the archive is busy or out of
# reach, as long as `watch` allows. A request that the catalogue refuses for another reason stops at once.
stac_with_retry <- function(request, watch = new_watch(), label = "STAC request") {
  first <- watch$first; watch$first <- min(10, first)                  # the catalogue refuses requests more often, but only for seconds
  on.exit({ watch$first <- first; calm_down(watch) })
  odd <- 0L                                                            # failures although the catalogue answers
  repeat {
    x <- tryCatch(httr::with_config(httr::timeout(300), request()), error = function(e) e)
    if (!inherits(x, "error")) return(x)
    msg <- short_message(conditionMessage(x))
    if (grepl("HTTP status '4", msg) && !says_network(msg)) stop_download("ERROR", label, " was refused: ", msg)
    a <- archive_answer(stac_url())                                    # says the reason more clearly than the message
    if (a$state == "network") msg <- sub("^no connection: ", "", a$what) else {
      if (grepl("content type response", msg)) msg <- "an error page instead of an answer"
      if (!says_network(msg)) odd <- odd + 1L
      if (odd >= 5L) stop_download("ERROR", label, " failed five times, although the catalogue answers: ", msg)
    }
    if (!take_pause(watch, paste0(label, " failed (", msg, ")")))
      stop_download("NETWORK", label, " failed, also after waiting ", in_words(watch$waited), ": ", msg)
  }
}

# Internal: STAC search over the whole period, following the API's paging (no limit of 1000 items)
stac_search_all <- function(collection, aoi, start_date, end_date, watch = new_watch()) {
  bb <- sf::st_bbox(sf::st_transform(aoi, 4326))
  it <- stac_with_retry(function() {
    rstac::stac(stac_url()) %>%
      rstac::stac_search(collections = collection, bbox = as.numeric(bb),
                         datetime = stac_datetime(start_date, end_date), limit = 1000) %>%
      rstac::get_request() %>%
      rstac::items_fetch(progress = FALSE)
  }, watch, paste("The search in the catalogue", collection))
  if (collection == "sentinel-2-l2a") it$features <- lapply(it$features, s2_catalogue_entry)
  it
}

# Internal: a Sentinel-2 entry of the catalogue in the form that snowman reads. Images from 30 November 2026 on have
# platform "sentinel-2a" (before: "Sentinel-2A"), the tile only in grid:code ("MGRS-32VMN"; before: s2:mgrs_tile "32VMN") and
# the projection in proj:code ("EPSG:32632"; before: proj:epsg 32632). Entries of the earlier form stay as they are.
s2_catalogue_entry <- function(x) {
  p <- x$properties
  if (!is.null(p$platform)) p$platform <- sub("^sentinel-2([a-z])$", "Sentinel-2\\U\\1", p$platform, perl = TRUE)
  if (is.null(p$`s2:mgrs_tile`)) {
    from <- c(p$`grid:code`, x$id, p$`s2:product_uri`)
    tile <- stringr::str_match(from, "(?:MGRS-|_T)([0-9]{2}[A-Z]{3})(?:_|$)")[, 2]
    if (any(!is.na(tile))) p$`s2:mgrs_tile` <- tile[!is.na(tile)][1]
  }
  if (is.null(p$`proj:epsg`) && !is.null(p$`proj:code`)) p$`proj:epsg` <- as.integer(sub("^EPSG:", "", p$`proj:code`))
  x$properties <- p
  x
}

# Internal: runs `run()`, which reads the files `hrefs` (map tiles: all of them are needed) with GDAL, until it works. After a
# passing fault it is run again at once; while the archive is busy it waits; when a file is missing or cannot be read
# although the archive sends it, it stops and says so.
read_tiles <- function(hrefs, collection, run, what, watch = new_watch()) {
  cloud_gdal_env()
  urls <- signed_vsicurl(hrefs, collection); fails <- 0L
  repeat {
    x <- gdal_try(run(urls))
    if (!is_failure(x)) return(x)
    a <- lapply(hrefs, archive_answer); state <- vapply(a, `[[`, "", "state")
    bad <- which(state == "broken")
    if (length(bad)) stop(what, " could not be downloaded: ", basename(hrefs[bad[1]]), " is ", a[[bad[1]]]$what, call. = FALSE)
    fails <- fails + 1L; away <- which(state == "network")
    if (!length(away) && !says_network(x) && fails >= 3L) stop(what, " could not be read: ", short_message(x), call. = FALSE)
    if (length(away) || (fails > 1L && says_network(x))) {
      if (!wait_for_archive(watch, hrefs[c(away, 1)[1]], busy = !length(away)))
        stop(what, " could not be downloaded, also after waiting ", in_words(watch$waited), ": ", short_message(x), call. = FALSE)
    }
    forget_files(urls)
  }
}

# Internal: the VRT file holds all of `urls` (gdalbuildvrt leaves out files that it cannot open, with a warning only)
check_vrt <- function(vrt, urls) {
  txt <- readLines(vrt, warn = FALSE)
  out <- !vapply(basename(urls), function(b) any(grepl(b, txt, fixed = TRUE)), NA)
  if (any(out)) stop("cannot open ", paste(basename(urls)[out], collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

# --------------------------------------------------------------------------
# A pool of workers
# --------------------------------------------------------------------------

# Internal: a plan with `workers` separate R processes. Forked processes (future's "multicore") must not be used: in downloads
# they share the open connections of the main process to the server and wait for each other's answers for ever, and in the
# classification they wait for ever for the threads of LightGBM when the main process has used it before.
# Each worker gets one OpenMP thread and may run on all cores of the job: where the environment binds OpenMP threads to cores
# (OMP_PROC_BIND, as on some clusters), every worker would bind itself to the same first core, and a session that is
# bound already hands its single core down to the processes that it starts. The session's own settings are put back.
start_worker_plan <- function(workers) {
  # downloads wait for the network, so more workers than cores are fine: parallelly warns about them, and refuses three times as many
  old <- options(parallelly.maxWorkers.localhost = c(Inf, Inf))
  on.exit(options(old))
  if (workers <= 1) {
    future::plan(future::sequential)
    return(invisible(NULL))
  }
  old_env <- omp_single_thread_env()
  on.exit(restore_env(old_env), add = TRUE)
  if (identical(Sys.info()[["sysname"]], "Linux")) {
    own <- tryCatch(parallel::mcaffinity(), error = function(e) NULL)
    if (length(own)) {
      on.exit(try(parallel::mcaffinity(own), silent = TRUE), add = TRUE)
      cpus <- job_cpus()
      if (length(setdiff(cpus, own))) try(parallel::mcaffinity(cpus), silent = TRUE) else release_core_binding()
    }
  }
  future::plan(future::multisession, workers = workers)
  invisible(NULL)
}

# Internal: the workers of extract_landsat() and extract_sentinel2(). A plan with workers that the user has set is kept. Returns the
# plan to go back to, or NULL.
set_download_workers <- function(workers) {
  now <- future::nbrOfWorkers(); old <- future::plan()
  if (workers > 1 && now > 1 && !inherits(old, "multicore")) {
    message("Reusing existing parallel plan with ", now, " workers.")
    return(NULL)
  }
  ok <- tryCatch({ start_worker_plan(workers); TRUE }, error = function(e) {
    message("Parallel workers could not be started (", conditionMessage(e), "): the downloads run one after another.")
    future::plan(future::sequential)
    FALSE
  })
  if (ok && workers > 1) message("Downloads with ", workers, " parallel R processes.")
  old
}

# Internal: runs the jobs `ids` on the workers of the current plan. Every worker is kept busy: the next job starts as soon as
# one is done, so that a slow one holds up only its own worker.
#   launch(id)        returns the future of a job
#   done(id, value)   takes its result, or the error (a condition)
#   hold()            is asked after every finished job; at TRUE no new job starts, the running ones are finished, and then
#   resume()          decides: TRUE goes on, FALSE ends the run. The jobs that were not started are returned.
# A worker that dies (a crash in GDAL, killed for its memory use) is no error that the job could catch. Its job gets the
# error, and all workers are started again; after `max_deaths` in a row with half as many.
run_pool <- function(ids, launch, done, hold = function() FALSE, resume = function() TRUE, max_deaths = 3) {
  k <- future::nbrOfWorkers(); running <- list(); deaths <- 0L
  collect <- function(nm) {                                            # TRUE: its worker has died
    v <- tryCatch(future::value(running[[nm]]), error = function(e) e)
    running[[nm]] <<- NULL
    died <- inherits(v, "FutureError")
    if (!died) deaths <<- 0L
    done(as.integer(nm), v)
    died
  }
  collect_all <- function() any(vapply(names(running), collect, NA))
  revive <- function() {
    while (length(running)) collect_all()
    deaths <<- deaths + 1L
    if (deaths >= max_deaths && k > 1L) { k <<- max(1L, k %/% 2L); deaths <<- 0L }
    k <<- restart_workers(k)
  }
  repeat {
    if (hold()) {
      if (collect_all()) revive()
      if (!resume()) return(ids)
      k <- future::nbrOfWorkers()
    }
    while (length(running) < k && length(ids)) {
      id <- ids[1]; ids <- ids[-1]
      f <- tryCatch(launch(id), error = function(e) e)
      if (inherits(f, "error")) { done(id, f); revive(); break }
      running[[as.character(id)]] <- f
    }
    if (!length(running)) { if (length(ids)) next else return(integer(0)) }
    ready <- names(running)[vapply(running, future::resolved, NA)]
    if (!length(ready)) { Sys.sleep(0.05); next }
    # one at a time, so that hold() sees every result
    if (collect(ready[1])) revive()
  }
}

# Internal: stops the workers of the current plan and starts `n` new ones. Returns the number that runs.
restart_workers <- function(n) {
  ok <- tryCatch({
    future::plan(future::sequential)                                   # stops the old workers
    start_worker_plan(n)
    future::nbrOfWorkers() >= n
  }, error = function(e) { message("  the workers could not be started again: ", conditionMessage(e)); FALSE })
  if (!ok) { future::plan(future::sequential); n <- 1L }
  message("  ", if (n > 1) paste(n, "workers started again") else "going on without parallel workers")
  n
}
