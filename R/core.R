# Shared geometry for the two tests. No random draws enter a neighborhood.
.mod_seed <- function(seed, expr) {
    if (is.null(seed)) return(force(expr))
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        seed < 0 || seed > .Machine$integer.max || seed != floor(seed))
        stop("seed must be NULL or a nonnegative integer.")
    saved <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (saved) state <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
        if (saved) assign(".Random.seed", state, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
            rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(seed)
    force(expr)
}

.mod_matrix <- function(x, what = "x") {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (is.numeric(x) && is.null(dim(x))) x <- matrix(x, ncol = 1L)
    if (!is.matrix(x) || !is.numeric(x) || !nrow(x) || !ncol(x) || any(!is.finite(x)))
        stop(what, " must be a finite numeric matrix with observations in rows.")
    storage.mode(x) <- "double"
    x
}

.mod_group <- function(group, n) {
    if (!is.atomic(group) || !is.null(dim(group)) || length(group) != n ||
        anyNA(group) || (is.numeric(group) && any(!is.finite(group))))
        stop("Supply one nonmissing group label per observation.")
    g <- as.integer(factor(group))
    nk <- tabulate(g)
    if (length(nk) < 2L || any(nk < 2L))
        stop("At least two groups with at least two observations each are required.")
    list(g = g, nk = nk)
}

.mod_prepare <- function(x, group, tau, xi, alpha) {
    unit <- function(a) is.numeric(a) && length(a) == 1L &&
        is.finite(a) && a > 0 && a < 1
    if (!unit(alpha)) stop("alpha must be strictly between zero and one.")
    D <- if (inherits(x, "dist")) as.matrix(x) else
        as.matrix(stats::dist(.mod_matrix(x)))
    n <- nrow(D)
    if (any(!is.finite(D)) || any(D < 0)) stop("Distances must be finite and nonnegative.")
    gr <- .mod_group(group, n)
    g <- gr$g
    nk <- gr$nk
    if (is.null(tau)) {
        if (!unit(xi)) stop("xi must be strictly between zero and one.")
        # Generalized inverse, without interpolation, even for an even number of pairs.
        vals <- D[lower.tri(D)]
        pos <- ceiling(length(vals) * xi)
        tau <- sort.int(vals, partial = pos)[pos]
    }
    if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau < 0)
        stop("tau must be NULL or a finite nonnegative radius.")
    A <- 1 * (D <= tau)
    diag(A) <- 0
    d <- rowSums(A)
    w <- rowSums(A * outer(g, g, "=="))
    ng <- nk[g]
    q <- d / (n - 1)
    v <- q * (1 - q)
    use <- (d > 0 & d < n - 1)
    delta <- (d - w) / (n - ng) - w / (ng - 1)
    se <- sqrt((1 / (n - ng) + 1 / (ng - 1)) * (1 + 1/n) * v)
    T <- numeric(n)
    T[use] <- delta[use] / se[use]
    B <- A - q
    diag(B) <- 0
    B <- B / sqrt((n - 1) * ifelse(use, v, 1))
    B[!use, ] <- 0
    list(D = D, A = A, B = B, g = g, nk = nk, T = T, tau = tau,
         degree = d, within = w, delta = delta, se = se, active = use)
}

.mod_gamma <- function(z) {
    pi <- z$nk / length(z$g)
    w <- sqrt(pi / (1 - pi))
    omega <- -tcrossprod(w)
    diag(omega) <- 1
    tcrossprod(z$B) * omega[z$g, z$g, drop = FALSE]
}

mod_test <- function(x, group, tau = NULL, xi = 0.5, alpha = 0.05,
                     B = 9999L, seed = NULL, details = FALSE) {
    nm <- paste(paste(deparse(substitute(x)), collapse = " "), "by",
                paste(deparse(substitute(group)), collapse = " "))
    if (!is.logical(details) || length(details) != 1L || is.na(details))
        stop("details must be TRUE or FALSE.")
    if (!is.numeric(B) || length(B) != 1L || !is.finite(B) ||
        B < 1 || B > .Machine$integer.max || B != floor(B))
        stop("B must be a positive integer.")
    B <- as.integer(B)
    z <- .mod_prepare(x, group, tau, xi, alpha)
    obs <- max(z$T^2)
    G <- .mod_gamma(z)
    keep <- which(z$active)
    draws <- .mod_seed(seed, {
        ans <- numeric(B)
        if (length(keep)) {
            # A spectral square root accepts singular overlap matrices.
            if (length(z$nk) == 2L) {
                F <- z$B[keep, , drop = FALSE] * ifelse(z$g[keep] == 1L, 1, -1)
            } else {
                e <- eigen(G[keep, keep, drop = FALSE], symmetric = TRUE)
                if (min(e$values) < -1e-10 * max(e$values))
                    stop("Numerical breakdown of the Gaussian correlation matrix.")
                F <- sweep(e$vectors, 2L, sqrt(pmax(e$values, 0)), "*")
            }
            step <- max(1L, min(2048L, floor(2e6 / ncol(F))))
            for (lo in seq.int(1L, B, by = step)) {
                idx <- seq.int(lo, min(B, lo + step - 1))
                Y <- F %*% matrix(stats::rnorm(ncol(F) * length(idx)), nrow = ncol(F))
                ans[idx] <- apply(Y * Y, 2L, max)
            }
        }
        ans
    })
    count <- sum(draws >= obs)
    j <- B - floor(B * alpha)
    crit <- sort.int(draws, partial = j)[j]
    result <- list(statistic = c(MOD = unname(obs)), p.value = count / B,
                   critical.value = unname(crit), reject = (count <= floor(B * alpha)),
                   method = "Maximum-of-differences test (Gaussian calibration)",
                   data.name = nm, tau = z$tau, alpha = alpha, B = B,
                   exceedances = count, group.sizes = z$nk)
    if (isTRUE(details)) result <- c(result, list(pointwise = z$T,
        gamma = G, adjacency = z$A, normalized = z$B, difference = z$delta,
        standard.error = z$se, null.draws = draws))
    structure(result, class = "htest")
}


# Section 3. All responses in a group share the same fitted design. The
# internal version also supplies the leverage and intercept variance factor.
.mod_regression <- function(x, group, W) {
    x <- .mod_matrix(x)
    W <- .mod_matrix(W, "W")
    if (nrow(W) != nrow(x)) stop("W and x must have the same number of rows.")
    g <- .mod_group(group, nrow(x))$g
    out <- x
    h <- r <- numeric(nrow(x))
    tol <- 32 * .Machine$double.eps
    fail <- function() {
        warning(paste("The group design is rank deficient, has unit leverage",
                      "or has an intercept variance factor at least one.",
                      "Returning all zeros as in Section 3."), call. = FALSE)
        list(x = x * 0, h = rep(NA_real_, nrow(x)), r = rep(NA_real_, nrow(x)))
    }
    for (k in unique(g)) {
        i <- which(g == k)
        V <- cbind(1, W[i, , drop = FALSE])
        m <- length(i)
        if (m <= ncol(V)) return(fail())
        fit <- qr(V)
        if (fit$rank != ncol(V)) return(fail())
        Q <- qr.Q(fit)
        h[i] <- rowSums(Q^2)
        # V[, pivot] = QR. The first coefficient in the original column
        # order is a' x, where a = Q R^{-T} e_{position of the intercept}.
        coord <- as.numeric(fit$pivot == 1L)
        a <- drop(Q %*% backsolve(qr.R(fit), coord, transpose = TRUE))
        v <- sum(a^2)
        if (!is.finite(v) || 1 - v <= tol || any(1 - h[i] <= tol))
            return(fail())
        r[i] <- v
        # Translation before the fit avoids subtracting large fitted levels.
        anchor <- x[i[1L], ]
        y <- sweep(x[i, , drop = FALSE], 2L, anchor, "-")
        intercept <- anchor + drop(crossprod(a, y))
        e <- matrix(qr.resid(fit, y), nrow = m)
        out[i, ] <- sweep(e * sqrt((1 - v) / (1 - h[i])), 2L, intercept, "+")
    }
    list(x = out, h = h, r = r)
}

leverage_residuals <- function(x, group, W) {
    .mod_regression(x, group, W)$x
}
