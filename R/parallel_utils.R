# ==========================================================================
# Workers and temporary files
#
# Downloads are network-bound and benefit from more workers than cores;
# checking, mosaicking, classification and the snow metrics are CPU- and
# memory-bound, and more workers than cores only make R processes compete for
# the session's cores and memory (on an HPC node this can kill workers). The
# CPU-bound steps therefore use at most the cores available to the session.
# ==========================================================================

# Internal: number of workers for CPU- and memory-bound steps: at most the cores available to the R
# session (parallelly::availableCores() respects Slurm allocations, cgroups and mc.cores)
cpu_workers <- function(workers, what = "processing") {
  workers <- max(1L, as.integer(workers))
  cores <- tryCatch(as.integer(parallelly::availableCores()), error = function(e) NA_integer_)
  if (!is.na(cores) && workers > cores) {
    message("Using ", cores, " workers for ", what, " (the cores available to this session) instead of ",
            workers, ".")
    workers <- cores
  }
  workers
}

# Internal: makes the active plan have `workers` workers (sequential for 1; multisession in RStudio
# and on Windows, multicore elsewhere) and returns a function restoring the previous plan. Nothing
# changes if the active plan already has that many workers.
use_workers <- function(workers) {
  if (future::nbrOfWorkers() == workers) return(function() invisible(NULL))
  old <- future::plan()
  if (workers <= 1) future::plan(future::sequential) else start_parallel_plan(workers)
  function() future::plan(old)
}

# Internal: a temporary directory: `temp_dir` if given, otherwise `default`; created if missing
snowman_temp_dir <- function(temp_dir, default) {
  d <- if (is.null(temp_dir) || is.na(temp_dir) || !nzchar(temp_dir)) default else temp_dir
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  d
}

# Internal: workers for the clear-sky screening, which waits on the network: `screen_workers`, else
# three times the download workers (at most 48); 1 stays 1.
screen_pool_size <- function(screen_workers, workers) {
  if (!is.null(screen_workers)) return(max(1L, as.integer(screen_workers)))
  w <- max(1L, as.integer(workers))
  if (w <= 1L) 1L else min(48L, 3L * w)
}
