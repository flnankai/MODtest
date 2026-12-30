# Leading eigenspace of the hollow, doubly centered adjacency matrix.
# Multiplying a projection by -1 has no effect on the squared coordinates.
.ca_leading <- function(A, degree, key, ties, tol) {
    n <- length(degree)
    z <- (degree - sum(degree) / (2 * (n - 1))) / (n - 2)
    G <- A - outer(z, z, "+")
    diag(G) <- 0
    if (max(abs(G)) <= tol) {
        V <- NULL                         # full space
    } else {
        eig <- eigen(G, symmetric = TRUE)
        keep <- eig$values[1L] - eig$values <= tol * max(1, norm(G, "I"))
        if (sum(keep) == 1L) return(eig$vectors[, 1L])
        V <- eig$vectors[, keep, drop = FALSE]
    }
    for (b in list(key, ties)) {
        scale <- max(abs(b))
        if (scale == 0) next
        b <- b / scale
        u <- if (is.null(V)) b else drop(V %*% crossprod(V, b))
        len <- sqrt(sum(u^2))
        if (len > tol * sqrt(sum(b^2))) return(u / len)
    }
    stop("Both leading projections vanish. Supply fresh normal tie breakers.")
}

# Exact allocation variance coefficients in Section S.7.3. The second
# coefficient multiplies the squared norm of the linear term.
.ca_coefficients <- function(nk) {
    nk <- as.double(nk)
    n <- sum(nk)
    pr <- nk / n
    a <- nk * (nk - 1)
    b <- a * (nk - 2)
    e2 <- sum(a / pr^2) / (n * (n - 1))
    e3 <- sum(b / pr^2) / (n * (n - 1) * (n - 2))
    e4 <- (sum(b * (nk - 3) / pr^2) + sum(a / pr)^2 - sum((a / pr)^2)) /
        (n * (n - 1) * (n - 2) * (n - 3))
    # Count differences give an exact zero for balanced samples.
    c(2 * (e2 - 2 * e3 + e4),
      sum((n - length(nk) * nk)^2 / nk) / (n - 1))
}

.ca_aggregate <- function(a, A, degree, excess, coef, tol) {
    n <- length(a)
    scale <- max(abs(a))
    if (scale == 0) return(0)
    a <- a / scale
    h <- (a * degree + drop(A %*% a)) / 2
    z <- (h - sum(h) / (2 * (n - 1))) / (n - 2)
    ell <- 2 * z - a * degree / (n - 1)
    total <- sum(a * h)
    norm2 <- total - 2 * sum(z * h)
    # Directly sum squared residuals when subtraction loses precision.
    if (norm2 <= tol * max(1, total, sum(degree * a^2))) {
        H <- outer(a, a, "+") * A / 2 - outer(z, z, "+")
        diag(H) <- 0
        norm2 <- sum(H^2)
        if (norm2 <= tol^2 * max(1, total)) norm2 <- 0
    }
    lin <- sum(ell^2)
    if (lin <= tol^2 * sum(a^2)) lin <- 0
    var <- coef[1L] * norm2 + coef[2L] * lin
    if (var > 0) sum(a * excess) / sqrt(var) else 0
}

# Compute Helmert contrasts from running sums. Only a mean row requires
# the pooled mean of the rows of B, since every contrast sums to zero.
.ca_helmert <- function(B, Y, ord, starts) {
    n <- length(Y)
    inv <- 1 / sqrt(log(n))
    center <- colMeans(B)
    sizes <- diff(c(starts, n + 1L))
    numerator <- denom <- numeric(n)
    for (s in seq_along(starts)) {
        pos <- starts[s]
        d <- sizes[s]
        i <- ord[pos]
        sumB <- B[i, ]
        sumY <- Y[i]
        for (j in seq_len(d - 1L)) {
            i <- ord[pos + j]
            f <- sqrt(j / (j + 1))
            row <- B[i, ]
            numerator[pos + j] <- f * (Y[i] - sumY / j)
            denom[pos + j] <- f * max(sqrt(sum((row - sumB / j)^2)), inv)
            sumB <- sumB + row
            sumY <- sumY + Y[i]
        }
        numerator[pos] <- sumY / sqrt(d)
        denom[pos] <- max(sqrt(sum((sumB - d * center)^2) / d),
                          sqrt(d) * inv / 2)
    }
    list(local = numerator / denom, denom = denom)
}

.ca_calibrate <- function(stat, n, m, alpha, calibration) {
    if (calibration == "finite") {
        r <- max(m, 1L)
        p <- -expm1(r * log1p(-2 * stats::pnorm(sqrt(stat), lower.tail = FALSE)))
        # The upper normal tail is (1 - (1-alpha)^(1/r))/2.
        a <- -log1p(-alpha) / r
        logtail <- if (a > 0) log(-expm1(-a)) - log(2) else log(alpha) - log(2 * r)
        crit <- stats::qnorm(logtail, lower.tail = FALSE, log.p = TRUE)^2
    } else {
        b <- 2 * log(n) - log(log(n)) - log(pi)
        p <- -expm1(-exp((b - stat) / 2))
        crit <- b - 2 * log(-log1p(-alpha))
    }
    list(p = p, crit = crit)
}

ca_mod_test <- function(x, group, tau = NULL, xi = 0.5, alpha = 0.05,
                        calibration = c("finite", "gumbel"), ties = NULL,
                        seed = NULL, details = FALSE) {
    name <- paste(paste(deparse(substitute(x)), collapse = " "), "by",
                  paste(deparse(substitute(group)), collapse = " "))
    calibration <- match.arg(calibration)
    if (!is.logical(details) || length(details) != 1L || is.na(details))
        stop("'details' must be TRUE or FALSE.")
    dat <- .mod_prepare(x, group, tau, xi, alpha)
    n <- length(dat$g)
    g <- dat$g
    K <- length(dat$nk)
    if (is.null(ties)) ties <- .mod_seed(seed, stats::rnorm(n))
    if (!is.numeric(ties) || !is.null(dim(ties)) || length(ties) != n ||
        any(!is.finite(ties)))
        stop("'ties' must be a finite numeric vector with one entry per observation.")
    degree <- dat$degree
    peak <- max(dat$D)
    key <- if (peak > sqrt(.Machine$double.xmax / n) ||
               (peak > 0 && peak < sqrt(.Machine$double.xmin)))
        rowMeans((dat$D / peak)^2) else rowMeans(dat$D^2)
    sorted <- order(degree, key, ties, method = "radix")
    if (any(diff(degree[sorted]) == 0 & diff(key[sorted]) == 0 &
            diff(ties[sorted]) == 0))
        stop("Ties remain after sorting. Supply distinct normal tie breakers.")
    block <- (seq_len(n) - 1L) %/% ceiling(K * log(n))
    idx <- order(block, g[sorted], seq_len(n), method = "radix")
    ord <- sorted[idx]
    starts <- c(1L, 1L + which(diff(block[idx]) != 0 | diff(g[ord]) != 0))
    m <- n - length(starts)

    pr <- dat$nk[g] / n
    f <- (dat$nk[g] - 1) / (n - 1)
    Z <- dat$T * sqrt((1 + 1/n) * f * (1 - f) / (pr * (1 - pr)))
    means <- drop(rowsum(matrix(Z, ncol = 1L), g, reorder = TRUE)) / dat$nk
    Y <- Z - means[g]
    local <- .ca_helmert(dat$B, Y, ord, starts)
    tol <- 64 * n * .Machine$double.eps
    u <- .ca_leading(dat$A, degree, key, ties, tol)
    a2 <- n * u^2 - 1
    if (max(abs(a2)) <= tol) a2[] <- 0
    excess <- (dat$within - f * degree) / pr
    coef <- .ca_coefficients(dat$nk)
    ag <- c(.ca_aggregate(rep(1, n), dat$A, degree, excess, coef, tol),
            .ca_aggregate(a2, dat$A, degree, excess, coef, tol))
    scores <- local$local
    scores[starts[1:2]] <- ag
    stat <- max(scores^2)
    ref <- .ca_calibrate(stat, n, m, alpha, calibration)
    out <- list(statistic = c("CA-MOD" = stat), p.value = ref$p,
                method = paste0("Covariance-adjusted MOD test (", calibration, ")"),
                data.name = name, alternative = "at least two distributions differ",
                critical.value = ref$crit, reject = stat > ref$crit,
                alpha = alpha, tau = dat$tau, calibration = calibration,
                m = m, n.cells = length(starts), group.sizes = dat$nk)
    if (details) {
        out <- c(out, list(scores = scores, pointwise = dat$T,
                           adjacency = dat$A, normalized = dat$B,
                           local.scores = local$local, denominators = local$denom,
                           aggregate.scores = ag, leading.vector = u,
                           order = ord, cell.starts = starts, ties = ties))
    }
    structure(out, class = "htest")
}
