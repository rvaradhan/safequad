safequad1d <- function(f, lower, upper, ..., rel.tol = 1e-8, abs.tol = 0,
                       points = NULL, scan = 150L, max.eval = 2e5,
                       log.f = FALSE, stop.on.error = TRUE)
{
    f <- match.fun(f)
    fun <- if (...length()) function(x) f(x, ...) else f
    res <- if (isTRUE(log.f))
        log.integral(fun, lower, upper, rel.tol, abs.tol, points, scan, max.eval) else
        integral(fun, lower, upper, points, rel.tol, abs.tol, scan, max.eval)
    if (stop.on.error && res$message != "OK") {
        if (grepl("divergent", res$message, fixed = TRUE))
            stop(res$message, call. = FALSE)
        warning(res$message, call. = FALSE)
    }
    res
}

too.large <- "the estimated error exceeds the requested tolerance"

integral <- function(f, lower, upper, points, rel.tol, abs.tol, scan, max.eval)
{
    run <- function(tol)
        .Call(C_quad1d, f, environment(), lower, upper, points, tol, abs.tol, scan,
              max.eval, 1)
    refine(run(rel.tol), run, rel.tol, abs.tol)
}

## If all parts converged but the total error estimate is a little too large, one more
## step usually confirms the result. It is obtained with a smaller tolerance, but the
## error is compared with the tolerance that was requested.
refine <- function(res, run, rel.tol, abs.tol, factor = 100, limit = 1000)
{
    accepted <- function(r, slack = 1)
        is.finite(r$value) && is.finite(r$abs.error) &&
            r$abs.error <= slack * max(abs.tol, rel.tol * abs(r$value))
    if (!startsWith(res$message, too.large) || !accepted(res, limit))
        return(res)
    again <- run(rel.tol / factor)
    again$evaluations <- again$evaluations + res$evaluations
    again$calls <- again$calls + res$calls
    if (startsWith(again$message, too.large) && accepted(again))
        again$message <- "OK"
    if (again$message == "OK")
        return(again)
    res$evaluations <- again$evaluations
    res$calls <- again$calls
    res
}

print.safequad <- function(x, digits = getOption("digits"), ...)
{
    if (isTRUE(x$log))
        cat("log of the integral: ")
    cat(format(x$value, digits = digits), " with estimated error ",
        format(x$abs.error, digits = 2L), " (",
        format(x$evaluations, big.mark = ",", scientific = FALSE), " evaluations)\n", sep = "")
    if (x$message != "OK")
        cat("Note: ", x$message, "\n", sep = "")
    invisible(x)
}
