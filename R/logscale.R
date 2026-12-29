## Search for the modes of an integrand that is given on the log scale. The log of a
## density slopes towards a peak also where the density itself is 0 in double
## precision. The result is used only to find the scale and positions at which the
## range is split, so that the modes need not be exact.

## Points in the range at which the search starts. Near a finite end and far out they
## are spaced geometrically.
start.grid <- function(lower, upper, n = 171L)
{
    if (is.finite(lower) && is.finite(upper)) {
        near <- 10^-(3:15)
        u <- c((seq_len(n) - 0.5) / n, near)
        x <- c(lower + (upper - lower) * u, upper - (upper - lower) * near)
    } else {
        far <- 10^seq(-10, 10, length.out = n)
        x <- if (is.finite(lower)) lower + far else
            if (is.finite(upper)) upper - far else c(-far, 0, far)
    }
    x <- unique(sort(x))
    x[x > lower & x < upper]
}

## Returns the largest value found, the positions of the modes, their values and
## scales, and whether the range should be split there. A mode that is wide compared
## with the range needs no split. The search is in C (src/modes.c): it starts at the
## points of start.grid() and at 'extra', continues on an infinite range where the
## integrand has not decayed, narrows the interval around each local maximum until
## the values in it differ by less than 'flat', and then looks for other modes at
## distances that grow by the factor 'ratio'.
find.modes <- function(g, lower, upper, extra = NULL, flat = 0.5, max.modes = 20L,
                       max.round = 60L, n.inner = 5L, ratio = 1.1, narrow = 0.01,
                       limit.exp = 300, decades = 20L, n = 171L)
{
    key <- paste("modes", n)
    if (is.null(tables[[key]]))
        tables[[key]] <- list(unit = (seq_len(n) - 0.5) / n, near = 10^-(3:15),
                              far = 10^seq(-10, 10, length.out = n))
    tb <- tables[[key]]
    m <- .Call(C_find_modes, g, environment(), as.double(lower), as.double(upper),
               as.double(extra), tb$unit, tb$near, tb$far,
               as.double(c(flat, max.modes, max.round, n.inner, ratio, narrow, limit.exp,
                           decades)))
    if (is.null(m))
        stop("log of the integrand is NA or NaN at all points tried", call. = FALSE)
    m
}

## integral of exp(f) on the log scale
log.integral <- function(f, lower, upper, rel.tol, abs.tol, points, scan, max.eval,
                         drop = 50, max.repeat = 3L)
{
    if (!is.numeric(lower) || !is.numeric(upper) || length(lower) != 1L ||
        length(upper) != 1L || is.na(lower) || is.na(upper))
        stop("'lower' and 'upper' must be single numbers and not NA", call. = FALSE)
    if (lower >= upper)
        stop("with 'log.f = TRUE', 'lower' must be smaller than 'upper'", call. = FALSE)
    if (!identical(as.double(abs.tol), 0))
        stop("'abs.tol' cannot be used with 'log.f = TRUE'", call. = FALSE)
    n.eval <- 0
    n.call <- 0
    seen <- -Inf
    seen.at <- NULL
    g <- function(x, nan.ok = FALSE) {
        y <- f(x)
        if (!is.numeric(y) || length(y) != length(x))
            stop("'f' must return a numeric vector of the same length as its argument",
                 call. = FALSE)
        if (!nan.ok && anyNA(y))
            stop("log of the integrand is NA or NaN at x = ",
                 format(x[which(is.na(y))[1L]], digits = 15), call. = FALSE)
        n.eval <<- n.eval + length(x)
        n.call <<- n.call + 1
        k <- which.max(y)
        if (length(k) && y[k] > seen && y[k] < Inf) {
            seen <<- y[k]
            seen.at <<- x[k]
        }
        as.double(y)
    }
    extra <- points[points > lower & points < upper]
    ## The integrand is computed in the variable u, with x = at + width * u. On an
    ## infinite range the rule assumes that the integrand has a scale of about 1 and
    ## lies near the finite end or near 0, so the largest mode is moved to 0 and its
    ## width becomes the unit.
    at <- 0
    width <- 1
    run <- function(split, top) {
        h <- function(u) {
            x <- at + width * u
            ## rounding can move a point onto an end of the range or beyond it
            inside <- x > lower & x < upper
            if (all(inside))
                y <- g(x, nan.ok = TRUE) - top
            else {
                y <- rep(-Inf, length(x))
                if (any(inside))
                    y[inside] <- g(x[inside], nan.ok = TRUE) - top
            }
            ## limited so that a missed mode cannot overflow; Inf marks a singularity
            if (any(y > 600, na.rm = TRUE))
                y[!is.na(y) & y > 600 & y < Inf] <- 600
            exp(y)
        }
        r <- tryCatch(integral(h, (lower - at) / width, (upper - at) / width,
                               if (length(split)) (as.double(split) - at) / width, rel.tol, 0,
                               scan, max.eval),
                      error = function(e) {
                          ## the position in a message refers to u
                          msg <- conditionMessage(e)
                          key <- "non-finite function value at x = "
                          if (startsWith(msg, key))
                              msg <- paste0("log of the integrand is NA, NaN or Inf at x = ",
                                            format(at + width * as.numeric(substring(msg, nchar(key) + 1L)),
                                                   digits = 15))
                          stop(msg, call. = FALSE)
                      })
        r$points <- at + width * r$points
        r
    }
    for (i in seq_len(max.repeat)) {
        m <- find.modes(g, lower, upper, extra)
        top <- if (m$top == -Inf) 0 else m$top
        split <- m$at[m$split & m$value > top - drop]
        at <- 0
        width <- 1
        if (!is.finite(upper - lower) && length(m$at)) {
            k <- which.max(m$value)
            end <- if (is.finite(lower)) lower else upper
            if (is.finite(m$value[k]) && is.finite(m$scale[k]) && m$scale[k] > 0) {
                if (!m$edge[k]) {
                    at <- m$at[k]
                    width <- m$scale[k]
                } else if (is.finite(end) && end == 0 && abs(m$at[k]) < m$scale[k])
                    width <- m$scale[k]
            }
        }
        res <- run(c(points, split), top)
        ## At a singularity or a cusp the position can be too inexact. Then try without
        ## it, and accept the result if the two agree within the error of the first.
        if (length(split) && res$message != "OK") {
            other <- run(points, top)
            if (other$message == "OK" &&
                (!is.finite(res$value) ||
                 abs(other$value - res$value) <= 10 * res$abs.error + other$abs.error))
                res <- other
        }
        ## a much larger value than any seen in the search: search again from there
        if (seen <= top + 1)
            break
        extra <- c(extra, seen.at)
    }
    ## The rounding errors of f are those of its largest value.
    ## The points at + width * u are rounded to the spacing of the numbers near 'at'.
    ## If the mode is narrow compared with its position, the integrand is therefore
    ## evaluated at slightly wrong points. In tests the resulting relative error was up
    ## to 0.04 times the ratio of the spacing to the width.
    relative <- res$abs.error / abs(res$value) + .Machine$double.eps * abs(top) +
        0.25 * .Machine$double.eps * abs(at) / width
    if (res$message == "OK" && !isTRUE(relative <= max(rel.tol, 50 * .Machine$double.eps)))
        res$message <- too.large
    res$value <- top + log(res$value) + log(width)
    res$abs.error <- if (is.na(relative)) Inf else if (relative < 1) -log1p(-relative) else Inf
    res$evaluations <- n.eval
    res$calls <- n.call
    res$log <- TRUE
    res
}

## Position of the largest value of g(x, y), found on a grid and improved with the
## Nelder-Mead method.
find.mode2 <- function(g, xlim, limits, start = NULL, n = 41L, n.best = 3L, n.restart = 3L,
                       lowest = -1e300, maxit = 500L)
{
    x <- start.grid(xlim[1L], xlim[2L], n)
    grid <- lapply(x, function(v) {
        l <- limits(v)
        y <- if (l[1L] < l[2L]) start.grid(l[1L], l[2L], n) else numeric(0)
        cbind(rep(v, length(y)), y)
    })
    grid <- rbind(do.call(rbind, grid), start)
    z <- g(grid[, 1L], grid[, 2L])
    keep <- !is.na(z) & z < Inf
    if (!any(keep) || max(z[keep]) == -Inf)
        return(NULL)
    grid <- grid[keep, , drop = FALSE]
    z <- z[keep]
    inside <- function(p) {
        if (!(p[1L] > xlim[1L] && p[1L] < xlim[2L]))
            return(FALSE)
        l <- limits(p[1L])
        p[2L] > l[1L] && p[2L] < l[2L]
    }
    value <- function(p) {
        if (anyNA(p) || !inside(p))
            return(lowest)
        v <- g(p[1L], p[2L])
        if (is.finite(v)) v else lowest
    }
    ## the best points that are not neighbors
    spacing <- function(p) c(max(abs(p[1L]) * 0.3, 1e-3), max(abs(p[2L]) * 0.3, 1e-3))
    order.z <- order(-z)
    first <- order.z[1L]
    for (k in order.z) {
        if (length(first) >= n.best || z[k] == -Inf)
            break
        near <- vapply(first, function(j) all(abs(grid[k, ] - grid[j, ]) <=
                                              2 * spacing(grid[j, ])), NA)
        if (!any(near))
            first <- c(first, k)
    }
    best <- list(at = grid[first[1L], ], value = z[first[1L]])
    for (k in first) {
        at <- grid[k, ]
        for (i in seq_len(n.restart)) {
            o <- optim(at, value, control = list(fnscale = -1, maxit = maxit,
                                                 parscale = spacing(at)))
            at <- o$par
        }
        if (o$value > best$value)
            best <- list(at = at, value = o$value)
    }
    best$fun <- value
    best
}

## Mode, standard deviations and slope of the normal density that has the same
## curvature at the mode; NULL if there is no such density inside the region.
normal.fit <- function(mode, n.step = 40L, n.newton = 6L)
{
    p <- mode$at
    f <- mode$fun
    h <- pmax(abs(p), 1) * 1e-3
    unit <- diag(2)
    for (i in seq_len(n.newton)) {
        f0 <- f(p)
        for (j in 1:2) {
            ## a step for which f decreases by about 0.5
            for (k in seq_len(n.step)) {
                drop <- f0 - min(f(p + h * unit[j, ]), f(p - h * unit[j, ]))
                if (drop > 2) h[j] <- h[j] / 3 else if (drop < 0.05) h[j] <- h[j] * 2 else break
            }
        }
        up <- c(f(p + h * unit[1L, ]), f(p + h * unit[2L, ]))
        down <- c(f(p - h * unit[1L, ]), f(p - h * unit[2L, ]))
        corner <- c(f(p + h), f(p + h * c(1, -1)), f(p + h * c(-1, 1)), f(p - h))
        ## the mode is at the edge of the region, or the drop is not gradual
        if (min(up, down, corner) < f0 - 1e3)
            return(NULL)
        cross <- (corner[1L] - corner[2L] - corner[3L] + corner[4L]) / 4
        second <- matrix(c(up[1L] + down[1L] - 2 * f0, cross, cross,
                           up[2L] + down[2L] - 2 * f0), 2L)
        d <- second[1L, 1L] * second[2L, 2L] - cross^2
        if (!all(is.finite(second)) || second[1L, 1L] >= 0 || second[2L, 2L] >= 0 ||
            d <= 1e-10 * second[1L, 1L] * second[2L, 2L])
            return(NULL)
        v <- -solve(second)
        move <- drop(v %*% (up - down) / 2)
        q <- p + h * move
        if (!(f(q) >= f0))
            break
        p <- q
        if (all(abs(move) < 1e-3))
            break
    }
    v <- v * outer(h, h)
    list(at = p, slope = v[1L, 2L] / v[1L, 1L],
         sd = sqrt(c(v[1L, 1L], v[2L, 2L] - v[1L, 2L]^2 / v[1L, 1L])))
}

## integral of exp(f) over two variables, on the log scale; run() integrates a function
log.integral2 <- function(f, xlim, ylim, run, rel.tol, abs.tol, max.repeat = 3L)
{
    if (xlim[1L] >= xlim[2L] || (!is.function(ylim) && ylim[1L] >= ylim[2L]))
        stop("with 'log.f = TRUE', the limits must be increasing", call. = FALSE)
    if (!identical(as.double(abs.tol), 0))
        stop("'abs.tol' cannot be used with 'log.f = TRUE'", call. = FALSE)
    n.eval <- 0
    n.call <- 0
    seen <- -Inf
    seen.at <- NULL
    limits <- function(x) {
        if (!is.function(ylim))
            return(as.double(ylim))
        l <- ylim(x)
        if (!is.numeric(l) || length(l) != 2L || anyNA(l))
            stop("'ylim' did not return two numbers at x = ", format(x), call. = FALSE)
        as.double(l)
    }
    g <- function(x, y) {
        z <- f(x, y)
        if (!is.numeric(z) || length(z) != length(x))
            stop("'f' must return a numeric vector of the same length as its arguments",
                 call. = FALSE)
        n.eval <<- n.eval + length(x)
        n.call <<- n.call + 1
        k <- which.max(z)
        if (length(k) && z[k] > seen && z[k] < Inf) {
            seen <<- z[k]
            seen.at <<- c(x[k], y[k])
        }
        as.double(z)
    }
    start <- NULL
    for (i in seq_len(max.repeat)) {
        mode <- find.mode2(g, xlim, limits, start)
        fit <- if (!is.null(mode)) normal.fit(mode)
        top <- if (seen > -Inf) seen else 0
        ## x = at + sd u and y = at + slope (x - at) + sd v; without a mode inside the
        ## region the variables are not changed
        if (is.null(fit))
            fit <- list(at = c(0, 0), slope = 0, sd = c(1, 1))
        a <- fit$at
        s <- fit$sd
        b <- fit$slope
        h <- function(u, v) {
            x <- a[1L] + s[1L] * u
            y <- a[2L] + b * s[1L] * u + s[2L] * v
            z <- g(x, y) - top
            ## where the range of y is very short, y can be outside due to rounding
            for (k in which(is.na(z) | z == Inf)) {
                l <- limits(x[k])
                if (y[k] <= l[1L] || y[k] >= l[2L])
                    z[k] <- -Inf
            }
            if (anyNA(z)) {
                k <- which(is.na(z))[1L]
                stop("log of the integrand is NA or NaN at x = ", format(x[k], digits = 15),
                     ", y = ", format(y[k], digits = 15), call. = FALSE)
            }
            z[z > 600 & z < Inf] <- 600
            exp(z)
        }
        ## the limits of v: infinite limits stay as they are, and from two numbers the
        ## limits are computed for all u at once
        vlim <- if (is.function(ylim)) function(u)
            (limits(a[1L] + s[1L] * u) - a[2L] - b * s[1L] * u) / s[2L] else
            if (all(is.infinite(ylim))) as.double(ylim) else
            structure(function(u) {
                shift <- b * s[1L] * u
                rbind((as.double(ylim[1L]) - a[2L] - shift) / s[2L],
                      (as.double(ylim[2L]) - a[2L] - shift) / s[2L])
            }, safequad.all = TRUE)
        res <- tryCatch(run(h, (xlim - a[1L]) / s[1L], vlim),
            error = function(e) {
                ## the position in a message refers to u and v
                msg <- conditionMessage(e)
                found <- regmatches(msg, regexec("^non-finite function value at x = ([^,;]+), y = ([^,;]+)",
                                                 msg))[[1L]]
                if (length(found) == 3L) {
                    u <- as.numeric(found[2L])
                    v <- as.numeric(found[3L])
                    msg <- paste0("log of the integrand is Inf at x = ",
                                  format(a[1L] + s[1L] * u, digits = 15), ", y = ",
                                  format(a[2L] + b * s[1L] * u + s[2L] * v, digits = 15))
                }
                found <- regmatches(msg, regexec("^non-finite function value at x = ([^,;]+)(;|$)",
                                                 msg))[[1L]]
                if (length(found) == 3L)
                    msg <- paste0("an inner integral is not finite at x = ",
                                  format(a[1L] + s[1L] * as.numeric(found[2L]), digits = 15))
                stop(msg, call. = FALSE)
            })
        if (seen <= top + 1)
            break
        start <- rbind(start, seen.at)
    }
    relative <- res$abs.error / abs(res$value) + .Machine$double.eps * abs(top)
    if (res$message == "OK" && !isTRUE(relative <= max(rel.tol, 50 * .Machine$double.eps)))
        res$message <- too.large
    res$value <- if (is.na(res$value) || res$value < 0) NaN else
        top + log(res$value) + sum(log(s))
    res$abs.error <- if (is.na(relative)) Inf else if (relative < 1) -log1p(-relative) else Inf
    res$evaluations <- n.eval
    res$calls <- n.call
    res$points <- a[1L] + s[1L] * res$points
    res$log <- TRUE
    res
}
