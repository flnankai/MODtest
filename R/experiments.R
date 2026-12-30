# Simulation designs and replication routines --------------------------------

.exp_scalar <- function(x, name, lower = 0, integer = FALSE, upper = Inf) {
    if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
        x < lower || x > upper ||
        (integer && (x != trunc(x) || x > .Machine$integer.max))) {
        stop("Invalid ", name, ".", call. = FALSE)
    }
    if (integer) as.integer(x) else as.numeric(x)
}

.exp_defaults <- function(K, setting) {
    if (K == 2L) return(c(0, 2, 0.8, 45, 0.05))
    if (setting == "I") c(0, 2.6, 1, 30) else c(0, 1.8, 0.75, 30)
}

mod_designs <- function(setting = c("all", "I", "II", "Kim", "S.10", "S.9")) {
    # Partial matching would silently turn S.1 (the weekday study) into S.10.
    if (length(setting) == 1L && isTRUE(setting == "S.1"))
        stop("Use sse50_analysis() for Table S.1 or S.10 for the extended grid.",
             call. = FALSE)
    setting <- match.arg(setting)
    block <- function(s, K, n, p, cases, xi = 0.5, reps = 1000L) {
        d <- expand.grid(xi = xi, case = cases, p = p, n = n,
                         KEEP.OUT.ATTRS = FALSE)
        data.frame(setting = s, K = K, n = d$n, p = d$p, case = d$case,
                   parameter = .exp_defaults(K, s)[d$case + 1L],
                   xi = d$xi, reps = reps, stringsAsFactors = FALSE)
    }
    # Keep S.9 as an alias for the grid called S.10 in manuscript revision 35.
    if (setting %in% c("S.10", "S.9"))
        return(block("II", 2L, c(150L, 300L), c(100L, 200L), 0L, reps = 5000L))
    if (setting == "II") {
        p <- c(25L, 50L, 100L, 200L)
        return(rbind(block("II", 2L, c(150L, 300L), p, 0:3),
                     block("II", 6L, c(600L, 900L), p, 0:3)))
    }
    if (setting == "all") return(rbind(mod_designs("I"), mod_designs("II")))

    # The first point in each panel is the same Gaussian null.
    kim <- block("I", 6L, 300L, 50L, rep(1:3, each = 5L))
    kim$parameter <- c(0, 1, 1.8, 2.2, 2.6, 0, 0.5, 1, 1.5, 2,
                       Inf, 100, 60, 30, 15)
    if (setting == "Kim") return(kim)
    n <- c(150L, 300L)
    p <- c(50L, 100L, 200L, 500L)
    xi <- c(0.5, 0.25, 0.75)
    extra <- is.finite(kim$parameter) & kim$parameter != 0 &
        kim$parameter != .exp_defaults(6L, "I")[kim$case + 1L]
    d <- rbind(block("I", 2L, n, p, 0:3, xi),
               block("I", 6L, c(300L, 600L), p, 0:3, xi),
               block("I", 2L, n, c(2L, 5L, 10L), 0L),
               block("I", 2L, n, p, 4L), kim[extra, ])
    rownames(d) <- NULL
    d
}

mod_sample <- function(K, n, p, case = 0L, setting = "I", parameter = NULL,
                       seed = NULL) {
    setting <- match.arg(setting, c("I", "II"))
    K <- .exp_scalar(K, "K", 2, TRUE)
    n <- .exp_scalar(n, "n", 1, TRUE)
    p <- .exp_scalar(p, "p", 1, TRUE)
    case <- .exp_scalar(case, "case", 0, TRUE, 4)
    if (!K %in% c(2L, 6L)) stop("K must be 2 or 6.", call. = FALSE)
    divisor <- if (K == 2L) 3L else 6L
    if (n %% divisor != 0L || n / divisor < if (setting == "II") 4L else 2L)
        stop("Use n divisible by ", divisor, " with sufficiently many rows in each group.",
             call. = FALSE)
    if (case == 4L && (setting != "I" || K != 2L))
        stop("Contamination is defined only for Setting I with K = 2.", call. = FALSE)
    if (is.null(parameter)) parameter <- .exp_defaults(K, setting)[case + 1L]
    if (!(case == 3L && is.numeric(parameter) && length(parameter) == 1L &&
          isTRUE(parameter == Inf))) {
        parameter <- .exp_scalar(parameter, "parameter", if (case == 1L) -Inf else 0)
        if ((case == 0L && parameter != 0) || (case == 3L && parameter <= 2) ||
            (case == 4L && parameter > 1))
            stop("Invalid parameter for this case.", call. = FALSE)
    }
    counts <- if (K == 2L) c(n / 3, 2 * (n / 3)) else rep(n / 6, 6L)
    group <- rep(seq_len(K), counts)
    rows <- which(group > K / 2L)
    .mod_seed(seed, {
        W <- if (setting == "II") matrix(stats::rnorm(2 * n), n, 2L) else NULL
        errors <- matrix(stats::rnorm(n * as.double(p)), n, p)
        if (case == 1L)
            errors[rows, ] <- errors[rows, , drop = FALSE] + parameter / sqrt(p)
        if (case == 2L && parameter > 0) {
            # One common normal component per observation.
            u <- stats::rnorm(length(rows), sd = sqrt(parameter / sqrt(p)))
            errors[rows, ] <- errors[rows, , drop = FALSE] + u
        }
        if (case == 3L && is.finite(parameter)) {
            scale <- sqrt((parameter - 2) / stats::rchisq(length(rows), parameter))
            errors[rows, ] <- errors[rows, , drop = FALSE] * scale
        }
        if (case == 4L) {
            marked <- rows[stats::runif(length(rows)) < parameter]
            if (length(marked)) errors[marked, ] <- 20 + sqrt(3) * errors[marked, ]
        }
        y <- if (is.null(W)) errors else errors + rowSums(W)
        x <- if (is.null(W)) y else leverage_residuals(y, group, W)
        list(x = x, group = group, y = y, W = W, errors = errors)
    })
}

# The stream keys depend on the design rather than its position in the grid.
# All intermediate integers are exactly representable as R doubles.
.exp_stream <- function(seed, ...) {
    h <- as.double(seed)
    for (k in utf8ToInt(paste(..., sep = "|"))) h <- (65599 * h + k) %% 2147483647
    as.integer(h)
}

mod_simulate <- function(designs, reps = 1L, B = 9999L, alpha = 0.05,
                         seed = 1L, methods = c("MOD", "CA-MOD", "CA-MOD_Gumbel"),
                         keep = FALSE) {
    keys <- c("setting", "K", "n", "p", "case", "parameter", "xi")
    if (!is.data.frame(designs) || !nrow(designs) || !all(keys %in% names(designs)))
        stop("Supply at least one row from mod_designs().", call. = FALSE)
    if (is.null(reps)) {
        if (!"reps" %in% names(designs)) stop("Missing reps column.", call. = FALSE)
        reps <- vapply(designs$reps, .exp_scalar, 1L, name = "reps", lower = 1, integer = TRUE)
    } else reps <- rep(.exp_scalar(reps, "reps", 1, TRUE), nrow(designs))
    if (length(keep) != 1L || !is.logical(keep) || is.na(keep))
        stop("keep must be TRUE or FALSE.", call. = FALSE)
    alpha <- .exp_scalar(alpha, "alpha")
    if (alpha <= 0 || alpha >= 1) stop("alpha must be in (0, 1).", call. = FALSE)
    seed <- .exp_scalar(seed, "seed", 0, TRUE)
    B <- .exp_scalar(B, "B", 1, TRUE)
    targets <- c("MOD", "CA-MOD", "CA-MOD_Gumbel")
    edges <- c("EC", "GEC", "WEC")
    choices <- c(targets, edges, "MMCM", "GLP")
    automatic <- identical(methods, "all")
    if (automatic) {
        methods <- if (all(designs$K == 6)) setdiff(choices, edges) else choices
    } else if (!is.character(methods) || !length(methods) || !all(methods %in% choices) ||
               anyDuplicated(methods)) {
        stop("Invalid or duplicated test name.", call. = FALSE)
    } else if (any(designs$K == 6) && any(methods %in% edges)) {
        stop("EC, GEC and WEC require two groups. Use methods = 'all' for a mixed grid.",
             call. = FALSE)
    }

    one <- function(i) {
        d <- designs[i, keys, drop = FALSE]
        d$setting <- as.character(d$setting)
        if (.exp_scalar(d$xi, "xi", 0, FALSE, 1) %in% c(0, 1))
            stop("xi must be in (0, 1).", call. = FALSE)
        # Identical data at all quantiles and common base draws along each curve.
        null <- (d$case %in% c(1, 2, 4) && isTRUE(d$parameter == 0)) ||
            (d$case == 3 && isTRUE(d$parameter == Inf))
        base <- .exp_stream(seed, d$setting, d$K, d$n, d$p, if (null) 0 else d$case)
        strength <- if (null) 0 else d$parameter
        others <- setdiff(methods, targets)
        if (d$K == 6L) others <- setdiff(others, edges)
        if (automatic && d$n %% 2L) others <- setdiff(others, "MMCM")
        out <- matrix(NA_real_, nrow = reps[i], ncol = length(methods),
                      dimnames = list(NULL, methods))
        if (keep) info <- matrix(NA_real_, reps[i], 6L,
            dimnames = list(NULL, c("data_seed", "tau", "stat_MOD", "stat_CA", "m", "rep")))
        for (r in seq_len(reps[i])) {
            data_seed <- .exp_stream(base, "sample", r)
            stream <- .exp_stream(base, strength, r)
            z <- mod_sample(d$K, d$n, d$p, d$case, d$setting, d$parameter, data_seed)
            tau <- stat_mod <- stat_ca <- m <- NA_real_
            if (any(methods %in% targets)) distance <- stats::dist(z$x)
            if ("MOD" %in% methods) {
                a <- mod_test(distance, z$group, xi = d$xi, alpha = alpha, B = B,
                              seed = .exp_stream(stream, "Gaussian", d$xi))
                out[r, "MOD"] <- a$reject
                tau <- a$tau
                stat_mod <- a$statistic
            }
            if (any(methods %in% targets[-1L])) {
                a <- ca_mod_test(distance, z$group, xi = d$xi, alpha = alpha,
                                 seed = .exp_stream(stream, "ties"))
                tau <- a$tau
                stat_ca <- a$statistic
                m <- a$m
                if ("CA-MOD" %in% methods) out[r, "CA-MOD"] <- a$reject
                if ("CA-MOD_Gumbel" %in% methods) {
                    ref <- .ca_calibrate(stat_ca, d$n, m, alpha, "gumbel")
                    out[r, "CA-MOD_Gumbel"] <- stat_ca > ref$crit
                }
            }
            if (length(others)) {
                pv <- comparison_tests(z$x, z$group, methods = others,
                                       seed = .exp_stream(stream, "comparisons"))
                out[r, others] <- pv[others] < alpha
            }
            if (keep) info[r, ] <- c(data_seed, tau, stat_mod, stat_ca, m, r)
        }
        rates <- colMeans(out)
        row <- data.frame(d, reps = reps[i], as.list(rates), check.names = FALSE)
        if (!keep) return(row)
        list(rates = row, trials = data.frame(d[rep(1L, reps[i]), ], info, out,
                                             row.names = NULL, check.names = FALSE))
    }
    ans <- lapply(seq_len(nrow(designs)), one)
    bind <- function(rows) {
        tab <- do.call(rbind, rows)
        rownames(tab) <- NULL
        tab
    }
    if (!keep) return(bind(ans))
    list(rates = bind(lapply(ans, "[[", "rates")),
         trials = bind(lapply(ans, "[[", "trials")))
}

# Weekday comparisons ------------------------------------------------------

# Read only the fixed one-dimensional arrays in the paper's NPZ archive.
# No extraction, Python, or expression evaluation is needed.
.sse_array <- function(path, name, type, n) {
    con <- unz(path, paste0(name, ".npy"), open = "rb")
    on.exit(close(con))
    magic <- readBin(con, "raw", 8L)
    if (!identical(magic, c(as.raw(147), charToRaw("NUMPY"), as.raw(c(1, 0)))))
        stop("Expected a v1 NPY array for ", name, ".")
    size <- readBin(con, "integer", 1L, size = 2L, signed = FALSE, endian = "little")
    header <- rawToChar(readBin(con, "raw", size))
    if (!grepl(paste0("'descr': '<", type, "'"), header, fixed = TRUE) ||
        !grepl(paste0("'shape': (", n, ",)"), header, fixed = TRUE))
        stop("Unexpected type or length in array ", name, ".")
    if (type == "f8") {
        x <- readBin(con, "double", n, size = 8L, endian = "little")
    } else if (type == "U10") {
        y <- readBin(con, "integer", 10L * n, size = 4L, endian = "little")
        if (length(y) != 10L * n || anyNA(y) || any(y < 32 | y > 126))
            stop("Invalid dates array.")
        x <- apply(matrix(y, 10L), 2L, intToUtf8)
    } else {
        y <- readBin(con, "integer", 2L * n, size = 4L, endian = "little")
        if (length(y) != 2L * n || anyNA(y) || any(y[seq(2L, 2L * n, 2L)] != 0L))
            stop("Invalid weekday array.")
        x <- y[seq(1L, 2L * n, 2L)]
    }
    if (length(x) != n) stop("Truncated array ", name, ".")
    x
}

.sse_archive <- function(path) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !file.exists(path))
        stop("Supply the path to distances.npz or provide returns, market and dates.")
    n <- 243L
    dates <- as.Date(.sse_array(path, "dates", "U10", n), format = "%Y-%m-%d")
    g <- .sse_array(path, "weekday", "i8", n) + 1L
    h <- .sse_array(path, "leverage", "f8", n)
    r <- .sse_array(path, "intercept_var_factor", "f8", 5L)
    if (anyNA(dates) || is.unsorted(dates, strictly = TRUE) ||
        any(g != as.integer(format(dates, "%u"))) || any(!g %in% 1:5) ||
        any(!is.finite(h)) || any(h < 0 | h >= 1) ||
        any(!is.finite(r)) || any(r <= 0 | r >= 1) ||
        any(tabulate(g, nbins = 5L) != c(48L, 49L, 50L, 49L, 47L)) ||
        any(abs(rowsum(matrix(h, ncol = 1L), g) - 2) > 1e-10))
        stop("Invalid distance archive for the weekday regressions with intercepts.")
    # scipy.pdist upper triangle by row = R dist lower triangle by column.
    distance <- function(key) {
        d <- .sse_array(path, key, "f8", n * (n - 1L) / 2)
        structure(d, Size = n, Diag = FALSE, Upper = FALSE, class = "dist")
    }
    filled <- dates %in% as.Date(c("2020-06-09", "2020-07-30", "2020-07-31", "2020-09-30"))
    list(dates = dates, g = g, h = h, r = r[g], filled = filled,
         distances = list(raw = distance("raw"), adjusted = distance("adjusted")))
}

.sse_panel <- function(returns, market, dates) {
    if (is.data.frame(returns)) returns <- as.matrix(returns)
    if (!is.matrix(returns) || !is.numeric(returns) || !ncol(returns) ||
        any(is.infinite(returns)) || any(is.nan(returns)))
        stop("returns must be a numeric matrix with finite entries or NA.")
    n <- nrow(returns)
    if (!is.numeric(market) || length(market) != n || any(!is.finite(market)))
        stop("Supply a finite numeric market return for each row.")
    if (is.character(dates)) dates <- as.Date(dates, format = "%Y-%m-%d")
    if (!inherits(dates, "Date") || length(dates) != n || anyNA(dates) || anyDuplicated(dates))
        stop("Supply one distinct calendar date per row.")
    i <- order(dates)
    dates <- dates[i]
    group <- as.integer(format(dates, "%u"))
    if (any(!group %in% 1:5) || any(tabulate(group, nbins = 5L) < 3L))
        stop("Include only weekdays and at least three rows per weekday.")
    filled <- rowSums(is.na(returns))[i] > 0L
    returns[is.na(returns)] <- 0
    x <- returns[i, , drop = FALSE]
    w <- as.numeric(market[i])
    fit <- .mod_regression(x, group, matrix(w, ncol = 1L))
    list(dates = dates, g = group, h = fit$h, r = fit$r, filled = filled,
         distances = list(raw = stats::dist(x), adjusted = stats::dist(fit$x)))
}

.sse_plot <- function(days) {
    previous <- graphics::par(mfrow = c(1, 2), mar = c(3, 4, 3, 1))
    on.exit(graphics::par(previous))
    ymax <- max(0.05, ceiling(20 * max(days$abs_difference)) / 20)
    for (type in c("raw", "adjusted")) {
        z <- days[days$mode == type, ]
        title <- if (type == "raw") "(a) Raw returns" else "(b) Adjusted residuals"
        graphics::boxplot(split(z$abs_difference, z$weekday),
                          names = c("Mon", "Tue", "Wed", "Thu", "Fri"),
                          ylim = c(0, ymax), outline = FALSE, col = "grey92",
                          main = title, ylab = "Absolute difference in proportions")
        x <- z$weekday + ((seq_len(nrow(z)) * 0.618034) %% 1 - 0.5) * 0.42
        graphics::points(x, z$abs_difference, pch = 16, cex = 0.45, col = "grey40")
        graphics::points(x[z$filled], z$abs_difference[z$filled], pch = 23, bg = "white")
    }
}

sse50_analysis <- function(path = system.file("extdata", "distances.npz", package = "MODtest"),
                           returns = NULL, market = NULL, dates = NULL, B = 9999L,
                           alpha = 0.05, seed = 2026122901L, plot = FALSE) {
    seed <- .exp_scalar(seed, "seed", 0, TRUE, .Machine$integer.max - 1)
    if (!is.logical(plot) || length(plot) != 1L || is.na(plot))
        stop("plot must be TRUE or FALSE.")
    custom <- !is.null(returns) || !is.null(market) || !is.null(dates)
    if (custom && !missing(path)) stop("Choose an archive path or a return panel.")
    dat <- if (custom) .sse_panel(returns, market, dates) else .sse_archive(path)
    n <- length(dat$g)
    # Match the chronological ordering within weekdays used by the study.
    ord <- order(dat$g, seq_len(n))
    g <- dat$g[ord]
    nk <- tabulate(g)[g]
    analyse <- function(mode) {
        d <- stats::as.dist(as.matrix(dat$distances[[mode]])[ord, ord])
        s <- seed + as.integer(mode == "adjusted")
        mod <- mod_test(d, g, B = B, alpha = alpha, seed = s)
        ca <- ca_mod_test(d, g, tau = mod$tau, alpha = alpha, seed = 20261229L)
        z <- .mod_prepare(d, g, mod$tau, 0.5, alpha)
        tab <- data.frame(mode = mode, tau = mod$tau, MOD = unname(mod$statistic),
                          MOD_critical = mod$critical.value, MOD_p = mod$p.value,
                          CA_MOD = unname(ca$statistic), CA_critical = ca$critical.value,
                          CA_p = ca$p.value, m = ca$m, B = B, seed = s,
                          stringsAsFactors = FALSE)
        days <- data.frame(mode = mode, date = dat$dates[ord], weekday = g,
                           filled = dat$filled[ord], leverage = if (mode == "adjusted")
                               dat$h[ord] else NA_real_,
                           intercept_variance_factor = if (mode == "adjusted")
                               dat$r[ord] else NA_real_,
                           degree = z$degree, within_count = z$within,
                           within_proportion = z$within / (nk - 1),
                           between_proportion = (z$degree - z$within) / (n - nk),
                           abs_difference = abs(z$delta), MOD_score = z$T,
                           stringsAsFactors = FALSE)
        list(summary = tab, days = days[order(ord), ], tests = list(MOD = mod, CA_MOD = ca))
    }
    raw <- analyse("raw")
    adjusted <- analyse("adjusted")
    days <- rbind(raw$days, adjusted$days)
    rownames(days) <- NULL
    if (plot) .sse_plot(days)
    list(summary = rbind(raw$summary, adjusted$summary), days = days,
         raw = raw$tests, adjusted = adjusted$tests)
}
