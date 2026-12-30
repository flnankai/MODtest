# Paper outputs are kept distinct from fresh Monte Carlo runs.
kim_curves <- function(plot = TRUE) {
    if (!is.logical(plot) || length(plot) != 1L || is.na(plot))
        stop("plot must be TRUE or FALSE.")
    read_power <- function(name) {
        path <- system.file("replication", "simulation", name, package = "MODtest",
                            mustWork = TRUE)
        x <- utils::read.csv(path, stringsAsFactors = FALSE)
        x[order(x$case, x$index), c("case", "index", "parameter", "power")]
    }
    x <- read_power("MOD_Kim_Gamma.csv")
    y <- read_power("CA_Kim_v9.csv")
    # KIMG and KIME are the ordinates preserved in simulation/plot.py.
    z <- data.frame(case = x$case, index = x$index, parameter = x$parameter,
                    MOD = x$power, CA_MOD = y$power,
                    KIMG = c(.051,.860,1,1,1, .054,.099,.281,.698,.936,
                             .049,.047,.059,.056,.058),
                    KIME = c(.049,.849,1,1,1, .050,.088,.124,.177,.202,
                             .049,.048,.053,.052,.051))
    if (plot) {
        old <- graphics::par(mfrow = c(1, 3), mar = c(3.3, 3.6, 2.1, .7),
                             mgp = c(2, .6, 0))
        on.exit(graphics::par(old), add = TRUE)
        for (k in 1:3) {
            v <- z[z$case == k, ]
            graphics::matplot(1:5, as.matrix(v[, 4:7]), type = "b", col = "black",
                lty = 1:4, pch = c(1, 16, 2, 5), ylim = c(0, 1), xaxt = "n",
                xlab = c("Mean shift", "Covariance shift", "Degrees of freedom")[k],
                ylab = if (k == 1L) "Rejection frequency" else "")
            graphics::axis(1, 1:5, labels = v$parameter)
            if (k == 1L) graphics::legend("bottomright", bty = "n", cex = .75,
                legend = c("MOD", "CA-MOD", "KIMG", "KIME"), lty = 1:4,
                pch = c(1, 16, 2, 5))
        }
        return(invisible(z))
    }
    z
}

export_replication <- function(path) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path) ||
        file.exists(path)) stop("Choose a new directory for this copy.")
    src <- system.file("replication", package = "MODtest", mustWork = TRUE)
    if (!dir.create(path, recursive = TRUE)) stop("Cannot create replication directory.")
    ok <- file.copy(list.files(src, full.names = TRUE), path, recursive = TRUE)
    npz <- system.file("extdata", "distances.npz", package = "MODtest", mustWork = TRUE)
    if (!all(ok) || !file.copy(npz, file.path(path, "empirical")))
        stop("Copy failed. Check the destination and available space.")
    invisible(normalizePath(path))
}
