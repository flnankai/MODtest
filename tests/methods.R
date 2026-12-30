library(MODtest)

# Core
local({
    g <- rep(1:3, c(2, 4, 5))
    i <- seq_along(g)
    x <- cbind(i %% 3, i %% 4)
    set.seed(4)
    s <- .Random.seed
    ans <- mod_test(x, g, xi = .25, B = 99L, seed = 3, details = TRUE)
    stopifnot(identical(s, .Random.seed), ans$tau == sort(dist(x))[ceiling(.25 * choose(length(g), 2))],
              ans$reject == (ans$statistic > ans$critical.value),
              ans$exceedances == sum(ans$null.draws >= ans$statistic),
              max(abs(rowSums(ans$normalized))) < 1e-12,
              min(eigen(ans$gamma, symmetric = TRUE)$values) > -1e-12)
    for (j in i) {
        inside <- g == g[j] & i != j
        outside <- g != g[j]
        r <- ans$adjacency[j, ]
        q <- sum(r)/(length(g) - 1)
        v <- (1/sum(inside) + 1/sum(outside)) * (1 + 1/length(g)) * q*(1-q)
        score <- if (v == 0) 0 else (mean(r[outside]) - mean(r[inside])) / sqrt(v)
        stopifnot(abs(score - ans$pointwise[j]) < 1e-12)
    }
    a <- mod_test(rep(0, 11), g, B = 1, seed = 2)
    stopifnot(a$statistic == 0, a$p.value == 1, !a$reject)
    h <- rep(1:2, c(4, 7))
    stopifnot(inherits(try(mod_test(x,h,xi=0),silent=TRUE), "try-error"))
})

# A direct projection calculation for unequal groups with nonzero sample
# covariate means. Check the recovered intercept, leverages and row norms.
local({
    g <- rep(1:2, c(7L, 11L))
    i <- seq_along(g)
    w <- cbind(sin(i) + 0.15, cos(0.7 * i) - 0.07)
    x <- cbind(i %% 4, cos(i), sin(3*i))
    y <- leverage_residuals(x, g, w)
    for (k in 1:2) {
        b <- g == k
        v <- cbind(1, w[b, , drop = FALSE])
        A <- solve(crossprod(v), t(v))
        P <- diag(sum(b)) - v %*% A
        r <- sum(A[1L, ]^2)
        F <- outer(rep(1, sum(b)), A[1L, ]) + P * sqrt((1-r)/diag(P))
        stopifnot(r < 1, all(diag(P) > 0),
                  max(abs(rowSums(F) - 1)) < 1e-11,
                  max(abs(F %*% w[b, ])) < 1e-11,
                  max(abs(rowSums(F^2) - 1)) < 1e-11,
                  max(abs(F %*% x[b, ] - y[b, ])) < 1e-11)
    }
    common <- matrix(c(3, -2, 7), nrow(x), ncol(x), byrow = TRUE)
    different <- common * g
    shifted <- leverage_residuals(x + common, g, w)
    stopifnot(max(abs(shifted - y - common)) < 1e-11,
              max(abs(dist(shifted) - dist(y))) < 1e-11,
              max(abs(leverage_residuals(x + different, g, w) - y - different)) < 1e-11,
              max(abs(leverage_residuals(x + w %*% matrix(1:6, 2L), g, w) - y)) < 1e-11,
              max(abs(leverage_residuals(x[, 1L], g, w)[, 1L] - y[, 1L])) < 1e-11)
    # A redundant regressor, a unit leverage and extrapolation with r > 1.
    for (bad in list(cbind(w, w[, 1L]), cbind(1, w),
                     c(1, rep(0, 6), w[g == 2L, 1L]), 100 + w[, 1L])) {
        stopifnot(all(suppressWarnings(leverage_residuals(x, g, bad)) == 0))
    }
})

# Ca
local({
    # Compare the adjusted scores with explicit Helmert rows and the exact
    # second moments over all assignments on one fixed, unequal-group graph.
    x <- cbind(c(1, 4, 2, 7, 9, 2, 3, 8), c(5, 8, 1, 2, 3, 4, 6, 7))
    g <- c(1, 2, 1, 2, 2, 1, 2, 2)
    n <- length(g)
    fit <- ca_mod_test(x, g, seed = 104, details = TRUE)
    D <- as.matrix(stats::dist(x))
    A <- 1 * (D <= fit$tau)
    diag(A) <- 0
    degree <- rowSums(A)
    pos <- order(degree, rowMeans(D^2), fit$ties)
    block <- (seq_len(n) - 1) %/% ceiling(2 * log(n))
    id <- 2 * block + g[pos]
    cells <- split(pos, id)
    H <- matrix(0, n, n)
    j <- 1L
    for (ii in cells) {
        H[j, ii] <- 1 / sqrt(length(ii))
        for (k in seq_len(length(ii) - 1)) {
            H[j + k, ii[seq_len(k + 1)]] <- c(rep(-1, k), k) / sqrt(k * (k + 1))
        }
        j <- j + length(ii)
    }
    q <- degree / (n - 1)
    B <- (A - q) / sqrt((n - 1) * q * (1 - q))
    diag(B) <- 0
    Bc <- sweep(B, 2, colMeans(B), "-")
    den <- pmax(sqrt(rowSums((H %*% Bc)^2)), rowSums(abs(H)) / (2 * sqrt(log(n))))
    nk <- tabulate(g)[g]
    f <- (nk - 1) / (n - 1)
    pr <- nk / n
    Z <- (f * degree - rowSums(A * outer(g, g, "=="))) /
        sqrt((n - 1) * q * (1 - q) * pr * (1 - pr))
    local <- drop(H %*% (Z - stats::ave(Z, g))) / den
    S <- function(labels) {
        nk <- tabulate(labels)[labels]
        w <- rowSums(A * outer(labels, labels, "=="))
        u <- (w - degree * (nk - 1) / (n - 1)) / (nk / n)
        c(sum(u), sum((n * fit$leading.vector^2 - 1) * u))
    }
    s <- utils::combn(n, 3, function(idx) S(2L - (seq_len(n) %in% idx)))
    global <- S(g) / sqrt(rowMeans(s^2))
    check <- local
    check[fit$cell.starts[1:2]] <- global
    stopifnot(fit$m == n - length(cells),
              all(fit$order == unlist(cells, use.names = FALSE)),
              max(abs(fit$scores - check)) < 1e-10,
              max(abs(fit$local.scores - local)) < 1e-10,
              abs(fit$statistic - max(check^2)) < 1e-10,
              abs(fit$p.value - (1 - stats::pchisq(fit$statistic, 1)^fit$m)) < 1e-12,
              abs(stats::pchisq(fit$critical.value, 1)^fit$m - 0.95) < 1e-12)
    gum <- ca_mod_test(stats::dist(x), g, tau = fit$tau, ties = fit$ties,
                       calibration = "gumbel")
    stopifnot(abs(fit$statistic - gum$statistic) < 1e-10,
              abs(gum$p.value - (1 - exp(-n * exp(-gum$statistic / 2) /
                                          sqrt(pi * log(n))))) < 1e-12)

    # The square has a two-dimensional leading eigenspace at radius one.
    # The squared-distance key is constant, so the tie-breaker projection applies.
    square <- rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))
    tie <- c(-2, -1, 2, 1)
    a <- ca_mod_test(square, c(1, 2, 1, 2), tau = 1, ties = tie, details = TRUE)
    stopifnot(max(abs(a$leading.vector - tie / sqrt(sum(tie^2)))) < 1e-10)
    # The same graph with a nonconstant key selects the other projection.
    D <- as.matrix(stats::dist(square))
    D[1, 2] <- D[2, 1] <- 0.9
    a <- ca_mod_test(stats::as.dist(D), c(1, 2, 1, 2), tau = 1, ties = tie,
                     details = TRUE)
    stopifnot(max(abs(a$leading.vector - c(-1, -1, 1, 1) / 2)) < 1e-10)
    b <- ca_mod_test(matrix(0, 6, 1), rep(1:3, each = 2), seed = 3)
    stopifnot(b$statistic == 0, b$p.value == 1, !b$reject)
})

# Compare
local({
    # On a line the single MST joins consecutive order statistics. Enumerate
    # all allocations to verify the exact first and second moments used by EC,
    # GEC and WEC with unequal sample sizes.
    x <- c(0, 1, 4, 10, 17, 26, 41, 64)
    n <- length(x)
    g <- c(1, 1, 2, 2, 1, 2, 2, 2)
    counts <- function(a) {
        left <- a[-n]
        right <- a[-1L]
        tabulate(left[left == right], 2L)
    }
    Z <- combn(n, 3L, function(s) counts(1L + !(seq_len(n) %in% s)))
    y <- counts(g) - rowMeans(Z)
    V <- tcrossprod(Z - rowMeans(Z)) / ncol(Z)
    tail_p <- function(w) pnorm(sum(w * y) / sqrt(sum(w * (V %*% w))), lower.tail = FALSE)
    ref <- c(EC = tail_p(c(1, 1)),
             GEC = pchisq(sum(y * solve(V, y)), 2, lower.tail = FALSE),
             WEC = tail_p(c(5, 3)))
    out <- comparison_tests(x, g, names(ref), mst = 1)
    stopifnot(isTRUE(all.equal(ref, out, tolerance = 1e-11)))

    # Two odd triangles joined by a single optimal bridge. Compare the
    # certificate-based solver with exhaustive enumeration of the 15 pairings.
    x <- rbind(c(0, 0), c(1, 0), c(0, 1), c(10, 9), c(9, 10), c(10, 10))
    D <- as.matrix(dist(x))
    partner <- MODtest:::.mod_perfect(D)
    minimum <- function(v) {
        if (length(v) == 2L) return(D[v[1L], v[2L]])
        min(vapply(v[-1L], function(j)
            D[v[1L], j] + minimum(setdiff(v, c(v[1L], j))), numeric(1L)))
    }
    stopifnot(abs(sum(D[cbind(1:6, partner)]) / 2 - minimum(1:6)) < 1e-10)
    # For two groups of three, there is a single cross edge in this matching.
    # Its null mean is 9/5 and its variance is 24/25.
    p <- comparison_tests(x, rep(1:2, each = 3), "MMCM")
    stopifnot(abs(p - pchisq((1 - 9/5)^2 / (24/25), 1, lower.tail = FALSE)) < 1e-12)

    i <- 1:12
    x <- cbind(sin(i), cos(2 * i), i / 12)
    labels <- rep(letters[1:3], c(3, 4, 5))
    set.seed(100)
    before <- .Random.seed
    p <- comparison_tests(x, labels, starts = 3, seed = 57)
    stopifnot(identical(names(p), c("MMCM", "GLP")), all(is.finite(p)), all(p >= 0 & p <= 1),
              identical(before, .Random.seed),
              identical(p, comparison_tests(x, labels, starts = 3, seed = 57)))
})
