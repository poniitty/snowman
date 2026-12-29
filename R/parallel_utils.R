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
# changes if the active plan already has that many workers. `network`: for downloads, which need separate processes
# (see start_download_plan()).
use_workers <- function(workers, network = FALSE) {
  old <- future::plan()
  if (future::nbrOfWorkers() == workers && !(network && workers > 1 && inherits(old, "multicore"))) return(function() invisible(NULL))
  if (workers <= 1) future::plan(future::sequential) else if (network) start_download_plan(workers) else start_parallel_plan(workers)
  function() future::plan(old)
}

# Internal: a temporary directory: `temp_dir` if given, otherwise `default`; created if missing
snowman_temp_dir <- function(temp_dir, default) {
  d <- if (is.null(temp_dir) || is.na(temp_dir) || !nzchar(temp_dir)) default else temp_dir
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  d
}

# Internal: workers for the clear-sky screening: `screen_workers` if given, else NULL (the plan of the
# downloads as it is: starting workers costs more than more workers save).
screen_pool_size <- function(screen_workers, workers) {
  if (is.null(screen_workers)) return(NULL)
  max(1L, as.integer(screen_workers))
}

# Internal: the CPUs that this job may use (1, 2, ...), from its cpuset or the affinity of the R process; NULL
# where unknown. On some clusters the environment binds the first OpenMP thread to one core, and every process
# started from the session inherits that single core.
job_cpus <- function() {
  parse <- function(x) {
    x <- trimws(x[1])
    if (is.na(x) || !nzchar(x)) return(NULL)
    v <- unlist(lapply(strsplit(x, ",")[[1]], function(r) {
      ab <- suppressWarnings(as.integer(strsplit(r, "-")[[1]]))
      if (length(ab) == 2) seq(ab[1], ab[2]) else ab
    }))
    v <- v[is.finite(v)]
    if (length(v)) v + 1L                                              # the kernel counts from 0, R from 1
  }
  rd <- function(f) tryCatch(suppressWarnings(readLines(f, n = 1)), error = function(e) NA_character_)
  cg <- tryCatch(sub("^[^:]*:[^:]*:", "", suppressWarnings(readLines("/proc/self/cgroup"))), error = function(e) character(0))
  for (path in unique(c(file.path("/sys/fs/cgroup", cg, "cpuset.cpus.effective"), "/sys/fs/cgroup/cpuset.cpus.effective",
                        file.path("/sys/fs/cgroup/cpuset", cg, "cpuset.cpus")))) {
    v <- parse(rd(path))
    if (length(v)) return(v)
  }
  st <- tryCatch(suppressWarnings(readLines("/proc/self/status")), error = function(e) character(0))
  parse(sub("^Cpus_allowed_list:\\s*", "", grep("^Cpus_allowed_list:", st, value = TRUE)))
}
