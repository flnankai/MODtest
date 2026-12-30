#!/usr/bin/env Rscript
# Front end for the installed MODtest package. See REPLICATION.md.
usage <- function() {
    cat(paste(c(
        "Rscript scripts/reproduce.R demo",
        "Rscript scripts/reproduce.R export DIR",
        "Rscript scripts/reproduce.R grids DIR",
        "Rscript scripts/reproduce.R curves DIR",
        "Rscript scripts/reproduce.R sse50 DIR [B]",
        "Rscript scripts/reproduce.R run DIR SETTING [REPS] [B] [SEED] [METHODS] [ROW]",
        "SETTING: I, II, Kim, S.10, all. REPS: a positive integer or paper.",
        "Legacy S.9 selects S.10. For Table S.9 use the null rows of II.",
        "METHODS: default, all, or comma-separated test names.",
        "ROW: one row of the chosen grid, or all. DIR must be a new directory."
    ), collapse = "\n"), "\n", sep = "")
}

whole <- function(s, label, min.value = 1L) {
    v <- suppressWarnings(as.numeric(s))
    if (!is.finite(v) || v < min.value || v != floor(v) || v > .Machine$integer.max)
        stop("Invalid ", label, ".", call. = FALSE)
    as.integer(v)
}

main <- function(args) {
    if (!length(args) || args[1] %in% c("help", "-h", "--help")) return(usage())
    if (!requireNamespace("MODtest", quietly = TRUE))
        stop("Install MODtest first. See README.md.", call. = FALSE)
    action <- args[1]
    allowed <- list(demo = 1L, export = 2L, grids = 2L, curves = 2L,
                    sse50 = 2:3, run = 3:8)
    if (!action %in% names(allowed) || !length(args) %in% allowed[[action]]) {
        usage()
        stop("Invalid arguments.", call. = FALSE)
    }
    if (action == "demo") {
        source(system.file("examples", "demo.R", package = "MODtest", mustWork = TRUE))
        return(invisible(NULL))
    }
    out <- args[2]
    if (!nzchar(out) || file.exists(out)) stop("Choose a new output directory.")
    if (action == "export") {
        message("Replication files: ", MODtest::export_replication(out))
        return(invisible(NULL))
    }

    arg <- function(i, default) if (length(args) >= i) args[[i]] else default
    if (action == "run") {
        d <- MODtest::mod_designs(args[3])
        reps <- if (arg(4, "1") == "paper") NULL else whole(arg(4, "1"), "REPS")
        B <- whole(arg(5, "9999"), "B")
        seed <- whole(arg(6, "1"), "SEED", 0L)
        methods <- arg(7, "default")
        if (methods == "default") {
            methods <- c("MOD", "CA-MOD", "CA-MOD_Gumbel")
        } else methods <- strsplit(methods, ",", fixed = TRUE)[[1]]
        if (arg(8, "all") != "all") {
            j <- whole(args[8], "ROW")
            if (j > nrow(d)) stop("ROW exceeds the grid length.")
            d <- d[j, , drop = FALSE]
        }
    }
    if (action == "sse50") B <- whole(arg(3, "9999"), "B")
    if (!dir.create(out, recursive = TRUE)) stop("Could not create the output directory.")
    dest <- function(name) file.path(out, name)
    save_csv <- function(x, name) utils::write.csv(x, dest(name), row.names = FALSE)
    writeLines(c(paste("Command arguments", paste(args, collapse = " ")),
                 paste("MODtest", utils::packageVersion("MODtest")),
                 utils::capture.output(utils::sessionInfo())), dest("session.txt"))

    if (action == "grids") {
        for (s in c("I", "II", "Kim", "S.10", "all")) {
            grid <- MODtest::mod_designs(s)
            save_csv(data.frame(row = seq_len(nrow(grid)), grid), paste0(s, ".csv"))
        }
    } else if (action == "curves") {
        grDevices::pdf(dest("JBES_MOD_Kim_Power_v35.pdf"), width = 10, height = 3.8)
        on.exit(grDevices::dev.off(), add = TRUE)
        xy <- MODtest::kim_curves(plot = TRUE)
        save_csv(xy, "archived-curves.csv")
    } else if (action == "sse50") {
        grDevices::pdf(dest("SSE50_Weekdays_v35.pdf"), width = 8, height = 4)
        on.exit(grDevices::dev.off(), add = TRUE)
        fit <- MODtest::sse50_analysis(B = B, plot = TRUE)
        save_csv(fit$summary, "weekday-summary.csv")
        save_csv(fit$days, "weekday-details.csv")
        saveRDS(fit, dest("weekday-tests.rds"))
    } else if (action == "run") {
        save_csv(d, "designs.csv")
        for (i in seq_len(nrow(d))) {
            message("Design ", i, " of ", nrow(d))
            fit <- MODtest::mod_simulate(d[i, , drop = FALSE], reps = reps,
                                        B = B, seed = seed, methods = methods, keep = TRUE)
            save_csv(fit$trials, sprintf("trials-%03d.csv", i))
            if (i == 1L) rates <- fit$rates else {
                # Edge-count columns are absent in six-group-only calls.
                all_cols <- union(names(rates), names(fit$rates))
                for (x in setdiff(all_cols, names(rates))) rates[[x]] <- NA_real_
                for (x in setdiff(all_cols, names(fit$rates))) fit$rates[[x]] <- NA_real_
                rates <- rbind(rates, fit$rates[all_cols])
            }
            save_csv(rates, "rates.csv")
        }
    }
    message("Saved ", normalizePath(out))
}

main(commandArgs(trailingOnly = TRUE))
