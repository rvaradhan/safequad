## First stage of safequad2d() on a finite region. If the integrand is smooth, a small
## grid of Chebyshev points gives the integral. The search for hidden features uses a
## hexagonal lattice, which covers the region with the fewest points. The values on
## the lattice are compared with the polynomial through the grid values.

tables <- new.env(parent = emptyenv())

## stretched Chebyshev points on (0, 1), as in the C code; N0 sets the stretch
cheb.rule <- function(N, N0)
{
    th <- seq_len(N - 1) * pi / N
    al <- 1 / cosh(40 / N0)
    y <- al * cos(th)
    k <- seq(1, N - 1, by = 2)
    slope <- al / (asin(al) * sqrt(1 - y^2))
    n.tail <- 6L
    modes <- c(seq.int(N %/% 2 - n.tail + 1, N %/% 2), seq.int(N - n.tail, N - 1))
    list(N = N, al = al, th = th, x = (1 - asin(y) / asin(al)) / 2,
         w = 2 / N * sin(th) * slope * colSums(sin(outer(k, th)) / k),
         tail = 2 / N * sin(outer(modes, th)) * rep(sin(th), each = length(modes)),
         n.tail = n.tail)
}

## matrix that gives the values at the points x (in (0, 1)) of the polynomial
cheb.values <- function(rule, x)
{
    z <- sin(asin(rule$al) * (1 - 2 * x)) / rule$al
    s <- (-1)^seq_along(rule$th) * sin(rule$th)^2
    d <- outer(z, cos(rule$th), "-")
    d[d == 0] <- 1e-300
    v <- rep(s, each = length(x)) / d
    v / rowSums(v)
}

lattice.tables <- function(scan, N0 = 40L, close = c(2.3e-5, 1.1e-6, 2e-8), n.edge = 20L)
{
    key <- as.character(scan)
    if (!is.null(tables[[key]]))
        return(tables[[key]])
    ## covering radius of the square grid with the gap of the one-dimensional search
    gap <- 1.15 / (4 * floor(0.2875 * scan))
    radius <- gap / sqrt(2)
    nx <- ceiling(1 / (1.5 * radius))
    ny <- ceiling(1 / (sqrt(3) * radius))
    near <- c(close, 1 - close)
    along <- (seq_len(n.edge) - 0.5) / n.edge
    rules <- list(cheb.rule(N0, N0), cheb.rule(2L * N0, N0))
    ## Rows of the lattice have a constant x. Every second row is shifted by half the
    ## distance of the points, and the rows in the upper half of the y range by half
    ## the distance of the rows, so that a thin ridge along y cannot hide between them.
    part <- list()
    low <- seq_len(ny %/% 2)
    for (row in 1:2) for (half in 1:2) {
        k <- seq.int(row, nx, by = 2L)
        m <- if (half == 1L) low else seq_len(ny)[-low]
        x <- (k - 0.5 + c(-0.25, 0.25)[half]) / nx
        y <- (m - 0.5 + c(-0.25, 0.25)[row]) / ny
        part[[length(part) + 1L]] <- list(x = x, y = y)
    }
    part <- c(part, list(list(x = near, y = along), list(x = along, y = near)))
    u <- unlist(lapply(part, function(q) rep(q$x, length(q$y))))
    tables[[key]] <- list(
        rules = rules, n.inside = nx * ny, u = unique(u), k = match(u, unique(u)),
        v = unlist(lapply(part, function(q) rep(q$y, each = length(q$x)))),
        val = lapply(rules, function(r) lapply(part, function(q)
            list(x = cheb.values(r, q$x), ty = t(cheb.values(r, q$y))))))
    tables[[key]]
}

## Returns a list: ok; value and abs.error if ok; the position (x, y) of a hidden
## feature, if the lattice found one; numbers of evaluations and calls.
smooth2d <- function(f, xlim, limits, rel.tol, abs.tol, scan, detect = 100, budget = Inf)
{
    tb <- lattice.tables(scan)
    n.eval <- 0
    n.call <- 0
    infinite <- FALSE
    out <- function(ok, ...) list(ok = ok, evaluations = n.eval, calls = n.call,
                                  infinite = infinite, ...)
    ## the stage is not started if its smallest number of evaluations exceeds the
    ## number that is allowed
    if (length(tb$rules[[1L]]$x)^2 + length(tb$k) > budget) {
        infinite <- !all(is.finite(limits(mean(xlim))))
        return(out(FALSE))
    }
    len.x <- xlim[2L] - xlim[1L]
    ## Values of f times the length of the y range. The points are the pairs
    ## (u[k], v), or all combinations of u and v if k is missing.
    values <- function(u, v, k = NULL) {
        x <- xlim[1L] + len.x * u
        lim <- limits(x)
        ## an infinite range of y: this stage cannot be used, and f is not called
        if (!all(is.finite(lim))) {
            infinite <<- TRUE
            return(list(z = NaN))
        }
        low <- lim[1L, ]
        len <- lim[2L, ] - low
        if (is.null(k)) {
            k <- rep(seq_along(u), length(v))
            v <- rep(v, each = length(u))
        }
        xx <- x[k]
        len <- len[k]
        yy <- low[k] + len * v
        z <- f(xx, yy)
        if (length(z) != length(xx))
            stop("the integrand returned ", length(z), " values for ", length(xx),
                 " points; it must be vectorized", call. = FALSE)
        n.eval <<- n.eval + length(xx)
        n.call <<- n.call + 1
        list(z = as.double(z) * len, x = xx, y = yy)
    }
    size <- function(rule, g) {
        n <- rule$n.tail
        a <- abs(rule$tail %*% g)
        b <- abs(rule$tail %*% t(g))
        c(max(a[seq_len(n), ], b[seq_len(n), ]), max(a[-seq_len(n), ], b[-seq_len(n), ]))
    }
    for (level in 1:2) {
        rule <- tb$rules[[level]]
        n <- length(rule$x)
        z <- values(rule$x, rule$x)$z
        if (!all(is.finite(z)))
            return(out(FALSE))
        g <- matrix(z, n, n)
        scale <- mean(abs(g))
        if (scale == 0)
            return(out(FALSE))
        s <- size(rule, g)
        goal <- rel.tol * scale
        if (s[2L] <= goal)
            break
        ## exponential decay: from n / 2 to n by a factor r, from n to 2 n by r^2
        if (level == 2L || s[2L] * (s[2L] / s[1L])^2 > goal)
            return(out(FALSE))
    }
    value <- sum(rule$w * (g %*% rule$w))
    ## one call of f for the whole lattice and the points very close to the edges
    q <- values(tb$u, tb$v, tb$k)
    if (length(q$z) != length(tb$k))
        return(out(FALSE))
    p <- unlist(lapply(tb$val[[level]], function(v) v$x %*% g %*% v$ty))
    dev <- abs(q$z - p)
    dev[is.na(dev)] <- Inf
    inside <- seq_len(tb$n.inside)
    k <- which.max(dev)
    if (dev[k] > detect * goal)
        return(out(FALSE, where = c(q$x[k], q$y[k])))
    error <- (mean(dev[inside]) + 6 * .Machine$double.eps * scale) * abs(len.x)
    value <- value * len.x
    ## a value that cannot be told from 0 is judged by the integral of |f|
    size.f <- if (abs(value) <= error) scale * abs(len.x) else abs(value)
    if (error > max(abs.tol, rel.tol * size.f))
        return(out(FALSE))
    out(TRUE, value = value, abs.error = error)
}
