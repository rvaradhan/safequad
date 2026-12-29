safequad2d <- function(f, xlim, ylim, ..., rel.tol = 1e-8, abs.tol = 0,
                       inner.tol = rel.tol / 100, scan = 150L, max.eval = 2e5,
                       max.total = 1e9, tiny = 1e-290, depth = 0.3, log.f = FALSE,
                       stop.on.error = TRUE)
{
    f <- match.fun(f)
    if (!is.numeric(xlim) || length(xlim) != 2L || anyNA(xlim))
        stop("'xlim' must be two numbers and not NA")
    if (!is.function(ylim) && (!is.numeric(ylim) || length(ylim) != 2L || anyNA(ylim)))
        stop("'ylim' must be two numbers, not NA, or a function of x that returns two numbers")
    if (!is.numeric(rel.tol) || length(rel.tol) != 1L || is.na(rel.tol) || rel.tol < 0)
        stop("tolerances must be non-negative numbers")
    if (!is.numeric(max.total) || length(max.total) != 1L || is.na(max.total) || max.total < 1)
        stop("'max.total' must be a number that is at least 1")
    ## as in safequad1d(); 'inner.tol' follows if it was not given
    rel.tol <- max(rel.tol, 50 * .Machine$double.eps)
    fun <- if (...length()) function(x, y) f(x, y, ...) else f
    ## all integrals of one call share the total number of evaluations
    spent <- 0
    run <- function(g, xlim, ylim) {
        one <- function(tol, inner) {
            if (spent >= max.total)
                return(structure(list(value = NaN, abs.error = Inf, message = over.total,
                                      evaluations = 0, calls = 0L, points = numeric(0)),
                                 class = "safequad"))
            r <- integral2(g, xlim, ylim, tol, abs.tol, inner, scan, max.eval,
                           max.total - spent, tiny, depth)
            spent <<- spent + r$evaluations
            r
        }
        first <- one(rel.tol, inner.tol)
        refine(first, function(tol)
            one(tol, max(inner.tol * tol / rel.tol, min(inner.tol, 1e-14))), rel.tol, abs.tol)
    }
    res <- if (isTRUE(log.f)) log.integral2(fun, xlim, ylim, run, rel.tol, abs.tol) else
        run(fun, xlim, ylim)
    if (stop.on.error && res$message != "OK") {
        if (grepl("divergent", res$message, fixed = TRUE) && !is.finite(res$value))
            stop(res$message, call. = FALSE)
        warning(res$message, call. = FALSE)
    }
    res
}

over.total <- "the requested accuracy was not reached within 'max.total' evaluations"

integral2 <- function(fun, xlim, ylim, rel.tol, abs.tol, inner.tol, scan, max.eval, max.total,
                      tiny, depth)
{
    n.eval <- 0
    n.call <- 0
    n.inner <- 0
    n.bad <- 0
    n.cancel <- 0
    first.bad <- NULL
    ## true when the total number of evaluations has reached 'max.total'
    budget.spent <- FALSE
    x.done <- list()
    e.done <- list()

    ## a range of y without length, as for x
    if (!is.function(ylim) && ylim[1L] == ylim[2L])
        return(structure(list(value = 0, abs.error = 0, message = "OK", evaluations = 0,
                              calls = 0L, points = numeric(0)), class = "safequad"))
    env <- environment()
    limits <- function(x) {
        lim <- ylim(x)
        if (!is.numeric(lim) || length(lim) != 2L || anyNA(lim))
            stop("'ylim' did not return two numbers at x = ", format(x), call. = FALSE)
        as.double(lim)
    }
    ## A function 'ylim' of the user is called for one x at a time. The function that
    ## log.integral2() makes from two numbers takes all x at once and is marked.
    all.limits <- function(x) {
        if (!is.function(ylim))
            return(matrix(as.double(ylim), 2L, length(x)))
        if (isTRUE(attr(ylim, "safequad.all")))
            return(ylim(x))
        vapply(x, limits, numeric(2L))
    }
    ## smooth functions: on finite regions a grid of Chebyshev points, on regions with
    ## an infinite limit the double-exponential rule in both directions
    hint <- NULL
    if (length(scan) == 1L && isTRUE(scan >= 30) && xlim[1L] != xlim[2L]) {
        first <- NULL
        finite <- all(is.finite(xlim)) && (is.function(ylim) || all(is.finite(ylim)))
        if (finite && scan < 100)
            first <- list(ok = FALSE, infinite = FALSE, evaluations = 0, calls = 0)
        else if (finite)
            first <- smooth2d(fun, xlim, all.limits, rel.tol, abs.tol, min(scan, 1024),
                              budget = max.total)
        if (is.null(first) || (!first$ok && first$infinite)) {
            if (!is.null(first)) {
                n.eval <- first$evaluations
                n.call <- first$calls
            }
            first <- plane2d(fun, xlim, all.limits, rel.tol, abs.tol, min(scan, 1024),
                             constant = !is.function(ylim), budget = max.total - n.eval)
        }
        n.eval <- n.eval + first$evaluations
        n.call <- n.call + first$calls
        if (first$ok)
            return(structure(list(value = first$value, abs.error = first$abs.error,
                                  message = "OK", evaluations = n.eval,
                                  calls = n.call, points = numeric(0)),
                             class = "safequad"))
        hint <- first$where
    }
    ## all inner integrals that the outer integral asks for
    outer <- function(x) {
        lim <- all.limits(x)
        z <- .Call(C_inner, fun, env, x, lim[1L, ], lim[2L, ], inner.tol, scan, max.eval,
                   hint[2L], max.total - n.eval)
        value <- z[1L, ]
        error <- z[2L, ]
        code <- z[3L, ]
        n.eval <<- n.eval + sum(z[4L, ])
        n.call <<- n.call + sum(z[5L, ])
        if (n.eval >= max.total)
            budget.spent <<- TRUE
        n.inner <<- n.inner + length(x)
        ## a problem in a part that contributes nothing is not a problem
        small <- !is.na(value) & abs(value) <= tiny
        error[small] <- 0
        ## The error is unknown if the limit of evaluations was reached. Such an
        ## integral is not a problem if it is negligible.
        unknown <- is.finite(value) & is.infinite(error) & code %in% c(1, 4)
        error[unknown] <- 1e6 * abs(value[unknown])
        ## a value that is only roundoff would look like noise to the outer rule
        cancel <- !small & code == 0 & !is.na(value) & abs(value) <= error
        value[cancel] <- 0
        n.cancel <<- n.cancel + sum(cancel)
        bad <- !small & code != 0
        if (any(bad)) {
            n.bad <<- n.bad + sum(bad)
            if (is.null(first.bad)) {
                k <- which(bad)[1L]
                first.bad <<- paste0("at x = ", format(x[k]), ", ", .Call(C_message, code[k]))
            }
        }
        x.done[[length(x.done) + 1L]] <<- x
        e.done[[length(e.done) + 1L]] <<- error
        ## this attribute tells the C code to end the outer integral
        if (budget.spent)
            attr(value, "safequad.spent") <- TRUE
        value
    }
    ## 'depth' below 1: an inner integral cannot be computed reliably for extreme x
    res <- tryCatch(.Call(C_quad1d, outer, env, xlim[1L], xlim[2L], hint[1L], rel.tol,
                          abs.tol, scan, max.eval, depth),
                    error = function(e) {
                        note <- if (is.null(first.bad)) "" else
                            paste0("; first problem of an inner integral: ", first.bad)
                        stop(conditionMessage(e), note, call. = FALSE)
                    })

    ## error of the inner integrals, integrated over x by the trapezoidal rule
    inner.error <- 0
    if (length(x.done)) {
        x <- unlist(x.done)
        e <- unlist(e.done)
        keep <- !duplicated(x)
        x <- x[keep]
        e <- e[keep]
        o <- order(x)
        x <- x[o]
        e <- e[o]
        n <- length(x)
        if (n > 1L) {
            part <- diff(x) * (e[-1L] + e[-n]) / 2
            inner.error <- sum(part[!is.nan(part)])
        }
    }
    res$abs.error <- res$abs.error + inner.error
    if (n.cancel > 0 && grepl("integrand is zero", res$message, fixed = TRUE))
        res$message <- "OK"
    ## Problems of inner integrals count only if their estimated errors matter.
    exceeds <- !isTRUE(res$abs.error <= max(abs.tol, rel.tol * abs(res$value))) &&
        !isTRUE(abs(res$value) <= res$abs.error && n.bad == 0)
    if (res$message == "OK" && exceeds) {
        res$message <- too.large
        if (n.bad > 0)
            res$message <- paste0(res$message, "; ", n.bad, " of ", n.inner,
                                  " inner integrals had a problem, the first: ", first.bad)
    }
    if (budget.spent && res$message != "OK")
        res$message <- over.total
    res$evaluations <- n.eval
    res$calls <- n.call
    res
}
