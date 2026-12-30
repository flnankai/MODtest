library(MODtest)

# Design
local({
    d <- mod_designs()
    stopifnot(nrow(d) == 279L, sum(d$setting == "I") == 215L,
              nrow(mod_designs("II")) == 64L, nrow(mod_designs("Kim")) == 15L,
              all(mod_designs("S.9")$reps == 5000L), !anyDuplicated(d))

    # Synthetic checks only. The designs in the published tables are not run.
    set.seed(894)
    state <- .Random.seed
    x0 <- mod_sample(2, 24, 2, seed = 17)
    x1 <- mod_sample(2, 24, 2, case = 1, seed = 17)
    x2 <- mod_sample(2, 24, 2, case = 2, seed = 17)
    x3 <- mod_sample(2, 24, 2, case = 3, parameter = Inf, seed = 17)
    x4 <- mod_sample(2, 24, 2, case = 4, parameter = 1, seed = 17)
    change <- x2$x - x0$x
    stopifnot(identical(x0$x, x3$x), identical(x0$x[1:8, ], x1$x[1:8, ]),
              max(abs(x1$x[9:24, ] - x0$x[9:24, ] - 2 / sqrt(2))) < 1e-12,
              max(abs(change[, 1] - change[, 2])) < 1e-12,
              max(abs(x4$x[9:24, ] - 20 - sqrt(3) * x0$x[9:24, ])) < 1e-12)
    z <- mod_sample(6, 36, 3, case = 3, setting = "II", seed = 17)
    stopifnot(all(table(z$group) == 6), ncol(z$W) == 2L,
              identical(z$x, leverage_residuals(z$y, z$group, z$W)))

    grid <- d[1:3, ]
    grid$n <- 24L
    grid$p <- 3L
    grid$reps <- 2L
    a <- mod_simulate(grid, reps = NULL, B = 19, seed = 33, keep = TRUE)
    b <- mod_simulate(grid[3:1, ], reps = 2, B = 19, seed = 33)
    stopifnot(nrow(a$trials) == 6L, identical(a$trials$data_seed[1:2],
                                             a$trials$data_seed[3:4]),
              isTRUE(all.equal(a$rates, b[3:1, ], check.attributes = FALSE)))
    curves <- mod_designs("Kim")[c(1, 6, 11), ]
    curves$n <- 24L
    curves$p <- 2L
    base <- mod_simulate(curves, B = 19, keep = TRUE)$trials
    stopifnot(length(unique(base$data_seed)) == 1L, length(unique(base$tau)) == 1L,
              length(unique(base$stat_MOD)) == 1L, length(unique(base$stat_CA)) == 1L)

    dates <- as.Date("2024-01-01") + rep(0:4, 3) + rep(7 * (0:2), each = 5)
    x <- matrix(sin(1:45), 15, 3)
    x[1, 2] <- NA_real_
    m <- cos(1:15)
    fit <- sse50_analysis(returns = x[15:1, ], market = rev(m),
                          dates = rev(dates), B = 19, seed = 17)
    x[1, 2] <- 0
    ref <- sse50_analysis(returns = x, market = m, dates = dates, B = 19, seed = 17)
    stopifnot(sum(fit$days$filled) == 2L, identical(fit$summary, ref$summary),
              all(fit$days$date[1:15] == dates), identical(state, .Random.seed))
})

# Export
local({
    dst <- tempfile("replication-")
    p <- export_replication(dst)
    stopifnot(dir.exists(p), all(file.exists(file.path(p, c(
        "empirical/distances.npz", "empirical/output/treatment.csv",
        "empirical/output/raw_days.csv", "empirical/output/adjusted_days.csv",
        "empirical/compute.py", "empirical/figure.py", "simulation/build.sh",
        "simulation/ca_mod.py", "simulation/regression_tests/mwm.cpp",
        "simulation/plot.py", "audit/identities31.py")))),
        inherits(try(export_replication(dst), silent = TRUE), "try-error"))
    unlink(dst, recursive = TRUE)
})
