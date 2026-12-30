# Comparison methods for the same pooled rows as MOD. The labels need not
# be consecutive in the data matrix.
comparison_tests <- function(x, group, methods = NULL, mst = 15L,
                             starts = 20L, seed = NULL) {
    dat <- .mod_prepare(x, group, NULL, 0.5, 0.05)
    n <- length(dat$g)
    edges <- c("EC", "GEC", "WEC")
    available <- c(if (length(dat$nk) == 2L) edges,
                   if (n %% 2L == 0L) "MMCM", if (n >= 5L && !inherits(x, "dist")) "GLP")
    if (is.null(methods)) methods <- available
    if (!is.character(methods) || !length(methods) || anyNA(methods))
        stop("Supply one or more method names.")
    methods <- toupper(methods)
    if (anyDuplicated(methods) || any(!methods %in% c(edges, "MMCM", "GLP")))
        stop("Use distinct names from EC, GEC, WEC, MMCM and GLP.")
    if (any(!methods %in% available))
        stop("EC, GEC and WEC need two groups, MMCM an even sample size, and GLP at least five observations with original coordinates.")
    count <- function(v) {
        if (!is.numeric(v) || length(v) != 1L || !is.finite(v) ||
            v < 1 || v != floor(v) || v > .Machine$integer.max - 30)
            stop("mst and starts must be positive integer counts.")
        as.integer(v)
    }
    result <- numeric()
    if (any(methods %in% edges))
        result <- .mod_edges(dat$D, dat$g, dat$nk, count(mst))
    if ("MMCM" %in% methods)
        result["MMCM"] <- .mod_mmcm(dat$D, dat$g, dat$nk)
    if ("GLP" %in% methods)
        result["GLP"] <- .mod_seed(seed, .mod_glp(as.matrix(x), dat$g, dat$nk, count(starts)))
    result[methods]
}

.mod_quadratic_p <- function(y, covariance) {
    e <- eigen((covariance + t(covariance)) / 2, symmetric = TRUE)
    tol <- 128 * length(y) * .Machine$double.eps * max(1, abs(e$values))
    if (any(e$values < -tol)) stop("The computed covariance is indefinite.")
    keep <- e$values > tol
    if (!any(keep)) return(1)
    z <- drop(crossprod(e$vectors[, keep, drop = FALSE], y))
    stats::pchisq(sum(z^2 / e$values[keep]), sum(keep), lower.tail = FALSE)
}

# Repeated Kruskal scans. A rejected edge is available to the next forest.
.mod_edges <- function(D, g, nk, mst) {
    n <- length(g)
    ij <- which(upper.tri(D), arr.ind = TRUE)
    rest <- order(D[ij], method = "radix")
    marked <- logical(nrow(ij))
    for (layer in seq_len(min(mst, n - 1L))) {
        parent <- rep.int(-1L, n)
        added <- 0L
        for (k in rest) {
            i <- ij[k, 1L]
            j <- ij[k, 2L]
            while (parent[i] > 0L) i <- parent[i]
            while (parent[j] > 0L) j <- parent[j]
            if (i == j) next
            if (parent[i] > parent[j]) {
                tmp <- i
                i <- j
                j <- tmp
            }
            parent[i] <- parent[i] + parent[j]
            parent[j] <- i
            marked[k] <- TRUE
            added <- added + 1L
            if (added == n - 1L) break
        }
        rest <- rest[!marked[rest]]
        if (!length(rest)) return(c(EC = 1, GEC = 1, WEC = 1))
    }

    # Complementing a dense graph reverses the centered counts and keeps
    # their covariance. This avoids subtraction of large near-equal terms.
    complement <- sum(marked) > nrow(ij) / 2
    pairs <- ij[marked != complement, , drop = FALSE]
    degree <- as.double(tabulate(pairs, n))
    E <- as.double(nrow(pairs))
    adjacent <- sum(degree * (degree - 1))
    disjoint <- E * (E - 1) - adjacent
    a <- g[pairs[, 1L]]
    b <- g[pairs[, 2L]]
    R <- tabulate(a[a == b], 2L)
    nk <- as.double(nk)
    p2 <- nk * (nk - 1) / (n * (n - 1))
    p3 <- p2 * (nk - 2) / (n - 2)
    p4 <- p3 * (nk - 3) / (n - 3)
    mu <- E * p2
    V <- diag(mu + adjacent * p3 + disjoint * p4 - mu^2, 2L)
    V[1, 2] <- V[2, 1] <- disjoint * prod(nk * (nk - 1)) /
        (n * (n - 1) * (n - 2) * (n - 3)) - prod(mu)
    y <- (R - mu) * (if (complement) -1 else 1)
    upper <- function(w) {
        variance <- sum(w * (V %*% w))
        if (variance <= 128 * .Machine$double.eps * max(1, sum(abs(V))) * sum(w^2))
            return(1)
        stats::pnorm(sum(w * y) / sqrt(variance), lower.tail = FALSE)
    }
    c(EC = upper(c(1, 1)), GEC = .mod_quadratic_p(y, V), WEC = upper(rev(nk)))
}

.mod_mmcm <- function(D, g, nk) {
    n <- length(g)
    k <- length(nk)
    partner <- .mod_perfect(D)
    cells <- which(upper.tri(matrix(FALSE, k, k)), arr.ind = TRUE)
    i <- cells[, 1L]
    j <- cells[, 2L]
    nk <- as.double(nk)
    mu <- nk[i] * nk[j] / (n - 1)
    V <- diag(mu, length(mu))
    for (r in seq_along(mu)) {
        left <- nk
        left[c(i[r], j[r])] <- left[c(i[r], j[r])] - 1
        V[r, ] <- V[r, ] + mu[r] * (left[i] * left[j] / (n - 3) - mu)
    }
    # Each unordered cross-group pair has one orientation in the upper triangle.
    cross <- matrix(tabulate(g + k * (g[partner] - 1L), k * k), k, k)
    .mod_quadratic_p(cross[cells] - mu, V)
}

.mod_glp <- function(x, g, nk, starts) {
    n <- nrow(x)
    k <- length(nk)
    t <- (seq_len(n) - 0.5) / n - 0.5
    scores <- qr.Q(qr(outer(t, 0:4, "^")))[, 2:5] * sqrt(n - 1)
    ranks <- function(y) {
        ans <- matrix(0L, n, ncol(y))
        for (i in seq_len(ncol(y))) {
            v <- y[, i]
            ans[, i] <- rank(v, ties.method = if (anyDuplicated(v)) "random" else "first")
        }
        ans
    }
    raw <- even <- ranks(x)
    logp <- numeric(4L)
    for (j in seq_len(4L)) {
        idx <- if (j %% 2L == 0L) even else raw
        Z <- matrix(scores[, j][idx], n, ncol(x))
        norms <- sqrt(rowSums(Z^2))
        zero <- norms < 64 * .Machine$double.eps * sqrt(ncol(x))
        norms[zero] <- 1
        Z[zero, ] <- 0
        W <- (tcrossprod(Z / norms) + 0.5)^2
        diag(W) <- 0
        degree <- rowSums(W)
        if (any(degree <= 0)) stop("GLP encountered a zero kernel degree.")
        u <- sqrt(degree / sum(degree))
        # Deflate the unit eigenvector before selecting directions by modulus.
        E <- eigen(W / sqrt(outer(degree, degree)) - tcrossprod(u), symmetric = TRUE)
        take <- order(abs(E$values), decreasing = TRUE)[seq_len(k - 1L)]
        embedding <- E$vectors[, take, drop = FALSE] / u
        cl <- .mod_cluster(embedding, g, nk, starts)
        observed <- matrix(tabulate(g + k * (cl - 1L), k * k), k, k)
        expected <- outer(nk, colSums(observed)) / n
        stat <- sum((observed - expected)^2 / expected)
        logp[j] <- stats::pchisq(stat, (k - 1)^2, lower.tail = FALSE, log.p = TRUE)
        if (j == 1L && logp[1L] < log(0.05)) {
            for (a in seq_len(k)) {
                rows <- which(g == a)
                part <- x[rows, , drop = FALSE]
                x[rows, ] <- sweep(part, 2L, apply(part, 2L, stats::median), "-")
            }
            even <- ranks(x)
        }
    }
    stats::pchisq(-2 * sum(logp), 8, lower.tail = FALSE)
}

.mod_cluster <- function(z, g, nk, starts) {
    k <- length(nk)
    best <- Inf
    valid <- 0L
    for (attempt in seq_len(starts + 30L)) {
        centers <- if (attempt == 1L) rowsum(z, g) / nk else
            z[sample.int(nrow(z), k), , drop = FALSE]
        if (anyDuplicated(centers)) next
        fit <- tryCatch(suppressWarnings(stats::kmeans(z, centers, iter.max = 50L,
                                                       algorithm = "Hartigan-Wong")),
                        error = function(e) NULL)
        if (is.null(fit) || any(fit$size == 0L) || !is.finite(fit$tot.withinss) ||
            !isTRUE(fit$ifault == 0L)) next
        valid <- valid + 1L
        if (fit$tot.withinss < best) {
            best <- fit$tot.withinss
            labels <- fit$cluster
        }
        if (valid == starts) return(labels)
    }
    stop("GLP could not obtain the requested number of valid k-means starts.")
}

# Minimum-weight perfect matching. This implements the primal-dual blossom
# algorithm for the rounded Euclidean costs in the paper. Vertex indices
# are 1:n. Higher indices store contracted odd cycles and their dual prices.
.mod_perfect <- function(D) {
    n <- nrow(D)
    if (n %% 2L != 0L) stop("MMCM needs an even number of observations.")
    # Keep the dual arithmetic exact for extreme units of measurement.
    diameter <- max(D)
    if (diameter > 0 && (diameter < 1e-3 || diameter >= 2^46 / 1e11))
        D <- D / diameter
    cost <- 8 * round(D * 1e11)
    diag(cost) <- Inf
    ids <- seq_len(n)
    pool <- seq.int(2L * n, n + 1L)
    mate <- integer(n)
    top <- ids
    base <- c(ids, integer(n))
    members <- arcs <- cycle <- vector("list", 2L * n)
    members[ids] <- as.list(ids)
    price <- numeric(2L * n)
    pred <- matrix(0L, 2L * n, 2L)
    # A feasible initial dual, then a partial matching of tight edges.
    radius <- round(rowMeans(D) * 1e11)
    dual <- 4 * (radius + vapply(ids, function(i) min(cost[, i] / 8 - radius),
                                 numeric(1L)))
    for (i in ids) {
        if (mate[i] != 0L) next
        reduced <- cost[, i] - dual
        dual[i] <- min(reduced)
        j <- which(reduced == dual[i] & mate == 0L)
        if (length(j)) {
            mate[i] <- j[length(j)]
            mate[mate[i]] <- i
        }
    }

    # Each tree has outer (+1), inner (-1) and unreached (0) nodes.
    # slack[j] is the least reduced cost from an outer vertex to j.
    add_outer <- function(vertices) {
        for (u in vertices) {
            gap <- cost[, u] - dual[u] - dual
            take <- which(top != top[u] & gap < slack)
            if (length(take)) {
                slack[take] <<- gap[take]
                from[take] <<- u
            }
        }
    }

    path <- function(b) {
        p <- b
        while (pred[b, 1L] != 0L) {
            b <- top[pred[b, 1L]]
            p <- c(p, b)
        }
        p
    }

    contract <- function(u, v) {
        x <- path(top[u])
        y <- path(top[v])
        i <- which(x %in% y)[1L]
        root <- x[i]
        left <- rev(x[seq_len(i)])
        right <- y[seq_len(match(root, y) - 1L)]
        parts <- c(left, right)
        b <- pool[length(pool)]
        pool <<- pool[-length(pool)]
        base[b] <<- base[root]
        pred[b, ] <<- pred[root, ]
        cycle[[b]] <<- parts
        arcs[[b]] <<- rbind(pred[left[-1L], , drop = FALSE], c(u, v),
                             pred[right, 2:1, drop = FALSE])
        vertices <- unlist(members[parts], use.names = FALSE)
        members[[b]] <<- vertices
        new <- vertices[label[top[vertices]] == -1L]
        top[vertices] <<- b
        label[parts] <<- 0L
        label[b] <<- 1L
        add_outer(new)
    }

    child <- function(parts, v) {
        for (j in seq_along(parts))
            if (v %in% members[[parts[j]]]) return(j)
        stop("Invalid blossom membership.")
    }

    # A zero-price inner blossom can release its even alternating path.
    expand <- function(b) {
        parts <- cycle[[b]]
        m <- length(parts)
        edge <- pred[b, ]
        j <- child(parts, edge[2L])
        direction <- if (j %% 2L == 1L) -1L else 1L
        for (w in parts) top[members[[w]]] <<- w
        s <- -1L
        repeat {
            w <- parts[j]
            label[w] <<- s
            pred[w, ] <<- edge
            if (s == 1L) add_outer(members[[w]])
            if (j == 1L) break
            l <- (j - 1L + direction) %% m + 1L
            edge <- if (direction == 1L) arcs[[b]][j, ] else arcs[[b]][l, 2:1]
            j <- l
            s <- -s
        }
        label[b] <<- base[b] <<- 0L
        pool <<- c(pool, b)
    }

    # Change which vertex of a contracted odd cycle is matched externally.
    expose <- function(b, u) {
        if (base[b] == u) return(invisible(NULL))
        parts <- cycle[[b]]
        m <- length(parts)
        j <- child(parts, u)
        direction <- if (j %% 2L == 1L) -1L else 1L
        expose(parts[j], u)
        k <- j
        while (k != 1L) {
            l <- (k - 1L + direction) %% m + 1L
            k <- (l - 1L + direction) %% m + 1L
            edge <- if (direction == 1L) arcs[[b]][l, ] else arcs[[b]][k, 2:1]
            expose(parts[l], edge[1L])
            expose(parts[k], edge[2L])
            mate[edge] <<- rev(edge)
        }
        rotate <- (seq_len(m) + j - 2L) %% m + 1L
        cycle[[b]] <<- parts[rotate]
        arcs[[b]] <<- arcs[[b]][rotate, , drop = FALSE]
        base[b] <<- u
    }

    augment <- function(u, v) {
        expose(top[v], v)
        repeat {
            b <- top[u]
            previous <- pred[b, 1L]
            expose(b, u)
            mate[c(u, v)] <<- c(v, u)
            if (previous == 0L) break
            w <- top[previous]
            u <- pred[w, 1L]
            v <- pred[w, 2L]
            expose(w, v)
        }
    }

    blossoms <- seq.int(n + 1L, 2L * n)
    for (root in ids) {
        if (mate[root] != 0L) next
        label <- integer(2L * n)
        from <- integer(n)
        slack <- rep(Inf, n)
        b <- top[root]
        pred[b, ] <- 0L
        label[b] <- 1L
        add_outer(members[[b]])
        events <- 0L
        repeat {
            events <- events + 1L
            if (events > 10 * n) stop("MMCM did not complete an augmenting path.")
            state <- label[top]
            inner <- blossoms[label[blossoms] == -1L]
            release <- if (length(inner)) min(price[inner]) else Inf
            # Edges swallowed by contraction are invalid slack witnesses.
            step <- slack / (1 + state)
            step[state == -1L] <- Inf
            repeat {
                v <- which.min(step)
                if (!is.finite(step[v]) || step[v] >= release) break
                if (top[from[v]] != top[v]) break
                eligible <- which(state == 1L & top != top[v])
                slack[v] <- Inf
                if (length(eligible)) {
                    gap <- cost[eligible, v] - dual[eligible] - dual[v]
                    k <- which.min(gap)
                    slack[v] <- gap[k]
                    from[v] <- eligible[k]
                }
                step[v] <- slack[v] / (1 + state[v])
            }
            delta <- min(step[v], release)
            if (!is.finite(delta) || delta < 0 || delta != floor(delta))
                stop("MMCM dual update failed.")
            if (delta > 0) {
                dual <- dual + delta * state
                price[blossoms] <- price[blossoms] + delta * label[blossoms]
                slack <- slack - delta * (1 + state)
            }
            if (release <= step[v]) {
                expand(inner[which.min(price[inner])])
                next
            }
            u <- from[v]
            b <- top[v]
            if (label[b] == 1L) {
                contract(u, v)
                next
            }
            w <- mate[base[b]]
            if (w == 0L) {
                augment(u, v)
                break
            }
            label[b] <- -1L
            pred[b, ] <- c(u, v)
            label[top[w]] <- 1L
            pred[top[w], ] <- c(base[b], w)
            add_outer(members[[top[w]]])
        }
    }

    # Complementary slackness is a certificate without summing large costs:
    # matched edges must be tight and each positive odd set crossed once.
    if (any(mate == 0L) || any(mate == ids) || any(mate[mate] != ids) ||
        any(price < 0) || any(abs(dual) >= 2^52))
        stop("Invalid MMCM matching or dual.")
    gap <- cost - outer(dual, dual, "+")
    for (b in which(price > 0)) {
        v <- members[[b]]
        if (sum(!mate[v] %in% v) != 1L)
            stop("MMCM odd-set certificate failed.")
        gap[v, v] <- gap[v, v] + 2 * price[b]
    }
    if (any(gap < 0) || any(gap[cbind(ids, mate)] != 0))
        stop("MMCM edge certificate failed.")
    mate
}
