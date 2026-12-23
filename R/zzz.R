#' An environment for storing the package global variables
#'
#' @keywords internal
#' @export
.misha <- new.env(parent = emptyenv())

.onLoad <- function(lib, pkg) {
    # NOTE: do not set the process umask here. misha used to call
    # Sys.umask("0002") at load time, which changed the umask of the whole R
    # session - every package, for the rest of the session - and never
    # restored it. The permissions misha needs for its own writes are applied
    # scoped instead, by .gwith_umask() around the write itself; see the
    # gpermissions.umask option.

    options(.ginteractive = FALSE)
    options(.gautocompletion = FALSE)

    # umask applied around misha's own writes into a database - see
    # .gwith_umask(). It is a live option rather than a .ggetOption() fallback
    # because options(gpermissions.umask = NULL) *removes* the option in R, so
    # an unset option and an explicit NULL are indistinguishable; only a live
    # option lets NULL mean "leave the process umask alone". Set it after
    # library(misha), not in .Rprofile: this line runs at load time.
    options(gpermissions.umask = .misha_defaults$gpermissions.umask)

    options(gmax.processes = .default_max_processes())
    options(gmax.processes2core = 2)

    # Auto-configure gmax.data.size based on system memory and cores
    # This ensures the package "just works" for most users without manual tuning
    sys_mem <- get_system_memory()
    optimal_size <- calculate_optimal_gmax_data_size(sys_mem)
    options(gmax.data.size = optimal_size)

    # Auto-configure gmax.mem.usage based on system memory
    # Use 80% of RAM to avoid memory throttling with many parallel kids
    optimal_mem_usage_kb <- max(10000000, floor(sys_mem * 0.8 / 1024))
    options(gmax.mem.usage = optimal_mem_usage_kb)
    options(gbig.intervals.size = 1000000)
    options(gbuf.size = 1000)
    options(gmin.scope4process = 10000)
    options(gseq.extract.probe.usec = 100)
    options(gmultitasking = TRUE)

    # gmultitasking.strategy: how gextract distributes work when gmultitasking
    # is TRUE. "auto" picks "tracks" (each mclapply worker handles a track
    # subset) for many-track workloads and "tiles" otherwise (legacy misha
    # multitask: each fork-kid gets a tile range × all tracks). On cold-NFS
    # gextract over many dense tracks, "tracks" measured ~5× faster than
    # "tiles" (n106 cold-cache head-to-head). Use "tiles" or "tracks" to
    # force a strategy.
    options(gmultitasking.strategy = "auto")

    options(gquantile.edge.data.size = 100000)
    options(gpv.middle.size = 0.96)
    options(gpv.middle.precision = 10^(-4))
    options(gpv.edge.precision = 10^(-9))

    options(gtrack.chunk.size = 100000)
    options(gtrack.num.chunks = 1000)

    # Worker count for the parallel empty-chrom signature-file path in
    # gtrack.create_sparse on non-indexed DBs. NFSv3 saturates around 4
    # concurrent CREATEs; set to 1 to disable parallelism. Capped at 32
    # in C++.
    options(gtrack.create.threads = 4L)

    # set the groot to samples dir
    if (!exists("GROOT", envir = .misha)) {
        gdb.init_examples()
    }

    utils::suppressForeignCheck(c("retv", "."))
    utils::globalVariables(c("retv", "."))
}

.onAttach <- function(lib, pkg) {
    assign(".GFUNCS", getNamespaceExports("misha"), envir = .misha)
    assign("GITERATOR.INTERVALS", NULL, envir = .misha)

    assign(".GLIBDIR", path.package("misha"), envir = .misha)
}

.onDetach <- function(lib) {}

.onUnload <- function(lib) {
    if (exists(".GFUNCS", envir = .misha)) {
        remove(".GFUNCS", envir = .misha)
    }

    if (exists(".GLIBDIR", envir = .misha)) {
        remove(".GLIBDIR", envir = .misha)
    }

    if (exists("ALLGENOME", envir = .misha)) {
        remove("ALLGENOME", envir = .misha)
    }

    if (exists("GINTERVID", envir = .misha)) {
        remove("GINTERVID", envir = .misha)
    }

    if (exists("GITERATOR.INTERVALS", envir = .misha)) {
        remove("GITERATOR.INTERVALS", envir = .misha)
    }

    if (exists("GROOT", envir = .misha)) {
        remove("GROOT", envir = .misha)
    }

    if (exists("GWD", envir = .misha)) {
        remove("GWD", envir = .misha)
    }

    if (exists("GTRACKS", envir = .misha)) {
        remove(list = get("GTRACKS", envir = .misha), envir = .misha)
        remove("GTRACKS", envir = .misha)
    }

    if (exists("GINTERVS", envir = .misha)) {
        remove(list = get("GINTERVS", envir = .misha), envir = .misha)
        remove("GINTERVS", envir = .misha)
    }
}
