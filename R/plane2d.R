## First stage of safequad2d() on a region with an infinite limit. Each variable is
## mapped to the real line by the double-exponential change of variable of safequad1d(),
## and the trapezoidal rule is applied in both directions at once. Halving the step
## reuses all values. The stage succeeds only if the rule has converged, the integrand
## is smooth, the part beyond the points is negligible, and the values at the points of
## a separate search agree with the values interpolated from the rule. In all other
## cases safequad2d() uses nested integrals, as before.

## Change of variable for one direction: 't' is the variable of the trapezoidal rule.
## point(t) gives x and dx/dt, at(x) gives t and dx/dt, and 'edge' has points very close
## to each finite end, as in the search of safequad1d().
axis.map <- function(lower, upper, close = c(2.3e-5, 1.1e-6, 2e-8))
{
    if (lower == -Inf && upper == Inf)
        return(list(type = "line", lower = lower, upper = upper, edge = numeric(0),
                    point = function(t) {
                        v <- pi / 2 * sinh(t)
                        list(x = sinh(v), w = pi / 2 * cosh(t) * cosh(v))
                    },
                    at = function(x) {
                        s <- 2 * asinh(x) / pi
                        list(t = asinh(s), w = pi / 2 * sqrt(1 + s^2) * sqrt(1 + x^2))
                    }))
    if (upper == Inf)
        return(list(type = "right", lower = lower, upper = upper, edge = lower + close,
                    point = function(t) {
                        d <- exp(pi / 2 * sinh(t))
                        list(x = lower + d, w = pi / 2 * cosh(t) * d)
                    },
                    at = function(x) {
                        d <- x - lower
                        s <- 2 * log(d) / pi
                        list(t = asinh(s), w = pi / 2 * sqrt(1 + s^2) * d)
                    }))
    if (lower == -Inf)
        return(list(type = "left", lower = lower, upper = upper, edge = upper - close,
                    point = function(t) {
                        d <- exp(-pi / 2 * sinh(t))
                        list(x = upper - d, w = pi / 2 * cosh(t) * d)
                    },
                    at = function(x) {
                        d <- upper - x
                        s <- -2 * log(d) / pi
                        list(t = asinh(s), w = pi / 2 * sqrt(1 + s^2) * d)
                    }))
    len <- upper - lower
    list(type = "finite", lower = lower, upper = upper,
         edge = c(lower + len * close, upper - len * close),
         point = function(t) {
             e <- pi * sinh(t)
             p <- stats::plogis(e)
             q <- stats::plogis(-e)
             list(x = ifelse(p <= 0.5, lower + len * p, upper - len * q),
                  w = len * p * q * pi * cosh(t))
         },
         at = function(x) {
             s <- (log(x - lower) - log(upper - x)) / pi
             list(t = asinh(s), w = pi * sqrt(1 + s^2) * (x - lower) * (upper - x) / len)
         })
}

## Points of the search for hidden features, in units of the scale of the main part of
## the integrand and around its center. A point reveals a narrow peak if it lies within
## a few standard deviations of the peak, and far from the main part within a distance
## that grows in proportion to the distance from the center, because the tail of the
## peak then stands out against a background that is practically 0. The points
## therefore lie on rings whose spacing is constant near the center and proportional
## to the radius farther out. Alternate rings are turned by half a step, which gives
## an almost hexagonal arrangement. Returns the coordinates (u, v) of each point, the
## numbers of its six neighbors (0 if there is none), and the gap at its radius.
ring.table <- function(scan, core = 9.6, relative = 6, inner = 4.5, reach = exp(10))
{
    key <- paste("rings", scan)
    if (!is.null(tables[[key]]))
        return(tables[[key]])
    ## constant up to the radius 'inner', where the main part is, then growing
    gap <- function(d) (core + relative * pmax(0, d - inner)) / scan
    radius <- gap(0) / 2
    while (radius[length(radius)] < reach)
        radius <- c(radius, radius[length(radius)] + sqrt(0.75) * gap(radius[length(radius)]))
    n.ring <- length(radius)
    count <- pmax(6L, as.integer(ceiling(2 * pi * radius / gap(radius))))
    turn <- (seq_len(n.ring) %% 2) / 2
    first <- cumsum(c(0L, count[-n.ring]))
    ring <- rep(seq_len(n.ring), count)
    j <- sequence(count) - 1L
    angle <- 2 * pi * (j + turn[ring]) / count[ring]
    other <- function(to) {
        ok <- to >= 1L & to <= n.ring
        to[!ok] <- 1L
        pos <- floor(angle * count[to] / (2 * pi) - turn[to])
        a <- first[to] + pos %% count[to] + 1L
        b <- first[to] + (pos + 1L) %% count[to] + 1L
        a[!ok] <- 0L
        b[!ok] <- 0L
        cbind(a, b)
    }
    neighbor <- cbind(first[ring] + (j - 1L) %% count[ring] + 1L,
                      first[ring] + (j + 1L) %% count[ring] + 1L, other(ring - 1L), other(ring + 1L))
    storage.mode(neighbor) <- "integer"
    tables[[key]] <- list(u = radius[ring] * cos(angle), v = radius[ring] * sin(angle),
                          neighbor = neighbor, gap = gap(radius[ring]))
    tables[[key]]
}

## quantiles of the points x with the weights w
weighted.quantile <- function(x, w, p)
{
    o <- order(x)
    cum <- cumsum(w[o]) / sum(w)
    vapply(p, function(q) x[o][which(cum >= q)[1L]], 0)
}

## Sum of the absolute differences between the values at the points added by the last
## halving and the values interpolated from the other points, in each direction. 'step'
## is 1 for the last halving and 2 for the one before.
grid.residual <- function(g, step, weights = c(1225, -245, 49, -5) / 2048)
{
    one <- function(m) {
        n <- nrow(m)
        new <- seq.int(1L + step, n, by = 2L * step)
        pad <- 7L * step
        z <- rbind(matrix(0, pad, ncol(m)), m, matrix(0, pad, ncol(m)))
        r <- z[new + pad, , drop = FALSE]
        for (k in seq_along(weights)) {
            d <- (2L * k - 1L) * step
            r <- r - weights[k] * (z[new + pad - d, , drop = FALSE] + z[new + pad + d, , drop = FALSE])
        }
        sum(abs(r))
    }
    keep.r <- seq.int(1L, nrow(g), by = step)
    keep.c <- seq.int(1L, ncol(g), by = step)
    one(g[, keep.c, drop = FALSE]) + one(t(g[keep.r, , drop = FALSE]))
}

## Returns a list: ok; value and abs.error if ok; the position (x, y) of a hidden
## feature, if the search found one; numbers of evaluations and calls.
plane2d <- function(f, xlim, limits, rel.tol, abs.tol, scan, t.max = 3.5, first.level = 3L,
                    last.level = 5L, band = 0.5, local = 0.05, global = 1e-3, above = 1.5,
                    order = 8L, n.climb = 40L, climb.steps = 200L, n.edge = 20L,
                    max.slope = 0.95, max.high = 2000L, max.scan = 512, join = 4,
                    constant = FALSE, climb.tol = sqrt(.Machine$double.eps), budget = Inf)
{
    n.eval <- 0
    n.call <- 0
    out <- function(ok, ...) list(ok = ok, evaluations = n.eval, calls = n.call, ...)
    sign <- 1
    if (xlim[1L] > xlim[2L]) {
        xlim <- rev(xlim)
        sign <- -1
    }
    ax <- axis.map(xlim[1L], xlim[2L])
    h <- 2^-first.level
    t <- seq(-t.max, t.max, by = h)
    ## the stage is not started if its smallest number of evaluations exceeds the
    ## number that is allowed
    tb <- ring.table(min(scan, max.scan))
    if (length(t)^2 + length(tb$u) > budget)
        return(out(FALSE))
    px <- ax$point(t)
    ## the limits of y: the same for all x, or a region that is cut out of the plane
    lim <- limits(px$x)
    if (anyNA(lim))
        return(out(FALSE))
    fixed <- all(lim[1L, ] == lim[1L, 1L]) && all(lim[2L, ] == lim[2L, 1L])
    ylim <- if (fixed) lim[, 1L] else c(-Inf, Inf)
    if (fixed && ylim[1L] == ylim[2L])
        return(out(FALSE))
    if (fixed && ylim[1L] > ylim[2L]) {
        ylim <- rev(ylim)
        sign <- -sign
    }
    if (!fixed && any(lim[1L, ] > lim[2L, ]))
        return(out(FALSE))
    ay <- axis.map(ylim[1L], ylim[2L])
    ## values of f at the pairs (x[i], y[j]); 0 outside a region that is cut out
    values <- function(x, y, lim) {
        call <- function(x, y) {
            v <- f(x, y)
            if (length(v) != length(x))
                stop("the integrand returned ", length(v), " values for ", length(x),
                     " points; it must be vectorized", call. = FALSE)
            if (!is.numeric(v) && !is.logical(v))
                stop("the integrand must return numeric values", call. = FALSE)
            n.eval <<- n.eval + length(x)
            n.call <<- n.call + 1
            as.double(v)
        }
        if (!length(x))
            return(numeric(0))
        if (fixed)
            return(call(x, y))
        inside <- y > lim[1L, ] & y < lim[2L, ]
        z <- numeric(length(x))
        if (any(inside))
            z[inside] <- call(x[inside], y[inside])
        z
    }
    same.limits <- function(l) !anyNA(l) && (!fixed || (all(l[1L, ] == lim[1L, 1L]) &&
                                                        all(l[2L, ] == lim[2L, 1L])))
    py <- ay$point(t)
    n <- length(t)
    i <- rep(seq_len(n), n)
    j <- rep(seq_len(n), each = n)
    g <- matrix(values(px$x[i], py$x[j], lim[, i, drop = FALSE]) * px$w[i] * py$w[j], n, n)
    level <- first.level
    repeat {
        if (!all(is.finite(g)))
            return(out(FALSE))
        coarse <- seq.int(1L, n, by = 2L)
        coarser <- seq.int(1L, n, by = 4L)
        total <- h^2 * sum(g)
        size <- h^2 * sum(abs(g))
        if (size == 0)
            return(out(FALSE))
        d1 <- abs(total - 4 * h^2 * sum(g[coarse, coarse]))
        d2 <- abs(4 * h^2 * sum(g[coarse, coarse]) - 16 * h^2 * sum(g[coarser, coarser]))
        ## The differences are 0 for any step if the positive and negative parts of g
        ## cancel by symmetry (e.g. the mean of x * y), so they are also taken with a
        ## smooth weight between 0 and 1 that has no symmetry.
        one.sided <- (1 + tanh(t)) / 2
        gw <- g * outer(one.sided, one.sided)
        d1 <- max(d1, abs(h^2 * sum(gw) - 4 * h^2 * sum(gw[coarse, coarse])))
        d2 <- max(d2, abs(4 * h^2 * sum(gw[coarse, coarse]) - 16 * h^2 * sum(gw[coarser, coarser])))
        r1 <- h^2 * grid.residual(g, 1L)
        r2 <- 4 * h^2 * grid.residual(g, 2L)
        tol <- max(abs.tol, rel.tol * abs(total))
        estimate <- if (d1 < d2) d1 * (d1 / d2) else d1
        estimate <- max(estimate, d1 * min(1, 10 * r1 / size))
        ## halving the step reduces the residuals by 2 at a jump, by 4 at a kink and
        ## by 256 for a smooth function that is resolved
        by.ratio <- r1 <= r2 / 12
        smooth <- by.ratio || r1 <= tol
        ## the part beyond the points, from the decrease over the outermost bands
        m <- as.integer(round(band / h))
        tail <- 0
        decays <- TRUE
        sides <- list(g[seq_len(m), , drop = FALSE], g[m + seq_len(m), , drop = FALSE],
                      g[n + 1L - seq_len(m), , drop = FALSE], g[n + 1L - m - seq_len(m), , drop = FALSE],
                      g[, seq_len(m), drop = FALSE], g[, m + seq_len(m), drop = FALSE],
                      g[, n + 1L - seq_len(m), drop = FALSE], g[, n + 1L - m - seq_len(m), drop = FALSE])
        for (k in 1:4) {
            outer <- h^2 * sum(abs(sides[[2L * k - 1L]]))
            inner <- h^2 * sum(abs(sides[[2L * k]]))
            if (outer == 0)
                next
            ratio <- outer / inner
            if (!(ratio < 0.5))
                decays <- FALSE
            else tail <- tail + outer * ratio / (1 - ratio)
        }
        if (!decays)
            return(out(FALSE))
        if (estimate <= tol && smooth && tail <= 0.1 * tol)
            break
        ## go on only if the rule is converging
        if (level == last.level || !(d1 < d2 / 2))
            return(out(FALSE))
        level <- level + 1L
        h <- h / 2
        t <- seq(-t.max, t.max, by = h)
        px <- ax$point(t)
        py <- ay$point(t)
        new <- matrix(0, 2L * n - 1L, 2L * n - 1L)
        old <- seq.int(1L, 2L * n - 1L, by = 2L)
        new[old, old] <- g
        n <- 2L * n - 1L
        i <- rep(seq_len(n), n)
        j <- rep(seq_len(n), each = n)
        add <- !(i %% 2L == 1L & j %% 2L == 1L)
        l <- limits(px$x)
        if (!same.limits(l))
            return(out(FALSE))
        new[cbind(i[add], j[add])] <- values(px$x[i[add]], py$x[j[add]], l[, i[add], drop = FALSE]) *
            px$w[i[add]] * py$w[j[add]]
        g <- new
    }
    ## Center and scale of the main part, from the values of the rule: medians and
    ## half the distance between the 16% and 84% points, which do not depend on the
    ## tails, and the correlation of the central part.
    weight <- abs(g)
    qx <- weighted.quantile(px$x, rowSums(weight), c(0.025, 0.16, 0.5, 0.84, 0.975))
    qy <- weighted.quantile(py$x, colSums(weight), c(0.025, 0.16, 0.5, 0.84, 0.975))
    center <- c(qx[3L], qy[3L])
    scale <- c(qx[4L] - qx[2L], qy[4L] - qy[2L]) / 2
    if (!all(is.finite(scale)) || any(scale <= 0))
        return(out(FALSE))
    mid.x <- px$x >= qx[1L] & px$x <= qx[5L]
    mid.y <- py$x >= qy[1L] & py$x <= qy[5L]
    part <- weight[mid.x, mid.y, drop = FALSE]
    zx <- (px$x[mid.x] - center[1L]) / scale[1L]
    zy <- (py$x[mid.y] - center[2L]) / scale[2L]
    mass <- sum(part)
    mx <- sum(rowSums(part) * zx) / mass
    my <- sum(colSums(part) * zy) / mass
    slope <- sum(part * outer(zx - mx, zy - my)) /
        sqrt(sum(rowSums(part) * (zx - mx)^2) * sum(colSums(part) * (zy - my)^2))
    slope <- if (is.finite(slope)) max(-max.slope, min(max.slope, slope)) else 0
    ## standardized variables (u, v) and back
    place <- function(u, v) list(x = center[1L] + scale[1L] * u,
                                 y = center[2L] + scale[2L] * (slope * u + sqrt(1 - slope^2) * v))
    ## values of f and of the rule variables at points (x, y); f is 0 outside the region
    whole <- matrix(c(-Inf, Inf), 2L, 1L)
    look <- function(x, y) {
        inside <- x > ax$lower & x < ax$upper
        if (fixed)
            inside <- inside & y > ylim[1L] & y < ylim[2L]
        else {
            ux <- unique(x[inside])
            lu <- if (length(ux)) limits(ux) else matrix(0, 2L, 0L)
            l <- matrix(NA_real_, 2L, length(x))
            l[, inside] <- lu[, match(x[inside], ux), drop = FALSE]
            inside <- inside & !is.na(l[1L, ]) & y > l[1L, ] & y < l[2L, ]
        }
        if (all(inside)) {
            v <- values(x, y, whole)
            px <- ax$at(x)
            py <- ay$at(y)
            return(list(f = v, g = v * px$w * py$w, tx = px$t, ty = py$t, inside = inside))
        }
        v <- numeric(length(x))
        tx <- rep(NA_real_, length(x))
        ty <- tx
        w <- numeric(length(x))
        if (any(inside)) {
            v[inside] <- values(x[inside], y[inside], whole)
            px <- ax$at(x[inside])
            py <- ay$at(y[inside])
            tx[inside] <- px$t
            ty[inside] <- py$t
            w[inside] <- px$w * py$w
        }
        list(f = v, g = v * w, tx = tx, ty = ty, inside = inside)
    }
    ## the search for hidden features: one call of f for the rings and the points
    ## very close to the finite ends
    spot <- place(tb$u, tb$v)
    n.ring <- length(spot$x)
    spread <- stats::qnorm((seq_len(n.edge) - 0.5) / n.edge) * 2
    if (length(ax$edge)) {
        spot$x <- c(spot$x, rep(ax$edge, n.edge))
        spot$y <- c(spot$y, rep(center[2L] + scale[2L] * spread, each = length(ax$edge)))
    }
    if (length(ay$edge)) {
        spot$x <- c(spot$x, rep(center[1L] + scale[1L] * spread, length(ay$edge)))
        spot$y <- c(spot$y, rep(ay$edge, each = n.edge))
    }
    ## limits from a function that were the same at all points of the rule must be
    ## the same here
    if (fixed && !constant) {
        check <- unique(spot$x[spot$x > ax$lower & spot$x < ax$upper])
        if (length(check)) {
            l <- limits(check)
            differ <- is.na(l[1L, ]) | is.na(l[2L, ]) | l[1L, ] != lim[1L, 1L] | l[2L, ] != lim[2L, 1L]
            if (any(differ))
                return(out(FALSE, where = c(check[which(differ)[1L]], center[2L])))
        }
    }
    seen <- look(spot$x, spot$y)
    true <- seen$g
    ## The values of the rule, interpolated at the points with the rule variables tx and
    ## ty. Where the values of the rule around a point are negligible, the result is 0.
    largest <- max(abs(g))
    rule.at <- function(tx, ty) .Call(C_plane_fit, g, h, t.max, tx, ty, order, global * largest / 16)
    ## The trapezoidal rule converges long before the interpolation is accurate, so the
    ## comparison is the coarse one of safequad1d(): a value is out of line if it differs
    ## from the interpolated value by a clear fraction of the larger of the two, and by
    ## more than a small fraction of the largest value of all.
    out.of.line <- function(true, fitted) {
        dev <- abs(true - fitted)
        dev[is.na(dev)] <- Inf
        dev > local * pmax(abs(true), abs(fitted)) & dev > global * largest
    }
    fitted <- rule.at(seen$tx, seen$ty)
    bad <- seen$inside & out.of.line(true, fitted)
    if (any(bad)) {
        k <- which.max(ifelse(bad, abs(true - fitted), -1))
        return(out(FALSE, where = c(spot$x[k], spot$y[k])))
    }
    ## A value on the rings that is clearly larger than its six neighbors, however
    ## small it is, can be the tail of a narrow peak that is many standard deviations
    ## away. From such a point we climb to the nearest maximum. It is a hidden feature
    ## if the value there is out of line with the rule.
    high <- .Call(C_plane_high, abs(seen$f[seq_len(n.ring)]), tb$neighbor, above)
    if (length(high) > max.high)
        return(out(FALSE))
    ## Such points can also lie along a ridge that belongs to the main part, as for a
    ## product of two densities with heavy tails. Points that are close to each other
    ## form a group, and we climb once from the largest value of each group.
    hu <- tb$u[high]
    hv <- tb$v[high]
    group <- .Call(C_plane_groups, hu, hv, tb$gap[high], join)
    if (length(unique(group)) > n.climb)
        return(out(FALSE))
    ## the logarithm of the size of f at points (u, v); a very low value outside the
    ## region and where f is 0 or not finite
    heights <- function(u, v) {
        q <- place(u, v)
        inside <- !is.na(q$x) & !is.na(q$y) & q$x > ax$lower & q$x < ax$upper
        if (fixed)
            inside <- inside & q$y > ylim[1L] & q$y < ylim[2L]
        else if (any(inside)) {
            l <- limits(q$x[inside])
            inside[inside] <- !is.na(l[1L, ]) & !is.na(l[2L, ]) & q$y[inside] > l[1L, ] &
                q$y[inside] < l[2L, ]
        }
        h <- rep(-1e300, length(u))
        if (any(inside)) {
            v <- abs(values(q$x[inside], q$y[inside], whole))
            use <- is.finite(v) & v > 0
            v[use] <- log(v[use])
            v[!use] <- -1e300
            h[inside] <- v
        }
        h
    }
    ## all climbs side by side, each from the largest value of its group
    start <- vapply(unique(group), function(id) {
        member <- which(group == id)
        member[which.max(abs(true[high[member]]))]
    }, 0L)
    top <- .Call(C_plane_climb, heights, environment(), hu[start], hv[start],
                 tb$gap[high[start]] / 2, climb.steps, climb.tol)
    if (nrow(top)) {
        q <- place(top[, 1L], top[, 2L])
        peak <- look(q$x, q$y)
        hidden <- peak$inside & out.of.line(peak$g, rule.at(peak$tx, peak$ty))
        if (any(hidden)) {
            k <- which(hidden)[1L]
            return(out(FALSE, where = c(q$x[k], q$y[k])))
        }
    }
    value <- sign * total
    error <- estimate + (if (by.ratio) 0 else r1) + 6 * .Machine$double.eps * size + tail
    ## a value that cannot be told from 0 is judged by the integral of |f|
    size.f <- if (abs(value) <= error) size else abs(value)
    if (error > max(abs.tol, rel.tol * size.f))
        return(out(FALSE))
    out(TRUE, value = value, abs.error = error)
}
