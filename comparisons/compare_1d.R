## Compares safequad1d() with integrate() and with hcubature() from the package cubature
## on random integrals with known values. With the settings below, it reproduces the
## numbers in the introduction of the vignette.
## Run it from the folder that contains it: source("compare_1d.R")

library(safequad)
source("families_1d.R")

## settings
seed <- 977
n.per.family <- 200
rel.tol <- 1e-8
subdivisions <- 1000L
max.eval <- 1e6
batch <- 1024L
ratios <- c(1, 2, 10, 100, 1000)
sizes <- c(1e-6, 1e-2, 0.5)
rounding <- 2e-15
slack <- 1.0001

failed <- function(e) c(value = NA, reported = NA, ok = 0)

run.safequad <- function(z) {
    r <- safequad1d(z$f, z$a, z$b, rel.tol = rel.tol, stop.on.error = FALSE)
    c(value = r$value, reported = r$abs.error, ok = r$message == "OK")
}

run.integrate <- function(z) {
    r <- integrate(z$f, z$a, z$b, rel.tol = rel.tol, abs.tol = 0,
                   subdivisions = subdivisions, stop.on.error = FALSE)
    c(value = r$value, reported = r$abs.error, ok = r$message == "OK")
}

## The return code of hcubature() is not set when the limit of evaluations is reached.
## Success therefore means that the reported error is within the tolerance.
run.hcubature <- function(z) {
    g <- function(x) matrix(z$f(x[1, ]), nrow = 1)
    r <- cubature::cubintegrate(g, z$a, z$b, method = "hcubature", relTol = rel.tol,
                                absTol = 1e-300, maxEval = max.eval, nVec = batch)
    ok <- is.finite(r$integral) && r$error <= slack * rel.tol * abs(r$integral)
    c(value = r$integral, reported = r$error, ok = ok)
}

routines <- list("safequad1d" = run.safequad, "integrate" = run.integrate)
if (requireNamespace("cubature", quietly = TRUE)) {
    routines[["hcubature"]] <- run.hcubature
} else {
    cat("The package cubature is not installed, so hcubature() is left out.\n")
}

set.seed(seed)
problems <- list()
for (name in names(families)) {
    for (i in seq_len(n.per.family)) {
        problems[[length(problems) + 1]] <- families[[name]]()
    }
}
truth <- vapply(problems, function(z) z$t, 0)

for (name in names(routines)) {
    result <- vapply(problems, function(z) tryCatch(routines[[name]](z), error = failed),
                     numeric(3))
    good <- result["ok", ] == 1
    actual <- abs(result["value", good] - truth[good])
    reported <- result["reported", good]
    size <- abs(truth[good])
    cat("\n", name, ": ", sum(good), " of ", length(good),
        " results reported as successful\n", sep = "")
    for (ratio in ratios) {
        bad <- actual > ratio * reported & actual > rounding * size
        cat(sprintf("  actual error > %4g x reported error: %4d (%.2f%%)\n",
                    ratio, sum(bad), 100 * mean(bad)))
    }
    for (limit in sizes) {
        bad <- actual > limit * size
        cat(sprintf("  relative error > %-5g             : %4d (%.2f%%)\n",
                    limit, sum(bad), 100 * mean(bad)))
    }
    cat(sprintf("  median of reported / actual error  : %.0f\n",
                median(reported / pmax(actual, 1.2e-16 * size))))
}
