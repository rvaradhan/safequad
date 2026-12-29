## One pass of every routine over the problems. Needs the packages safequad, cubature and pracma.
## Usage, in this folder: Rscript run.R 1 results_1d.csv
##                        Rscript run.R 2 results_2d.csv
## The first argument is the number of dimensions. The second run takes about 7 minutes.
args <- commandArgs(TRUE)
library(safequad)
cat("safequad", format(packageVersion("safequad")), "\n")
dimension <- as.integer(args[1])
rel.tol <- 1e-8
inner.tol <- 1e-10
subdivisions <- 1000L
max.eval.1 <- 1e6
max.eval.2 <- 5e6
abs.tol.cubature <- 1e-300
batch <- 1024L
time.limit <- 60
slack <- 1.0001
count <- 0
bad <- c(value = NaN, error = NaN, ok = 0)
within.tol <- function(value, error) is.finite(value) && is.finite(error) && error <= slack * rel.tol * abs(value)

one.dim <- list(
  integrate = function(f, lo, up, I) {
    r <- integrate(f, lo, up, rel.tol = rel.tol, abs.tol = 0, subdivisions = subdivisions)
    c(r$value, r$abs.error, 1)
  },
  hcubature = function(f, lo, up, I) {
    g <- function(x) matrix(f(x[1, ]), nrow = 1)
    r <- cubature::cubintegrate(g, lo, up, method = "hcubature", relTol = rel.tol, absTol = abs.tol.cubature,
                                maxEval = max.eval.1, nVec = batch)
    c(r$integral, r$error, r$returnCode == 0 && within.tol(r$integral, r$error))
  },
  quadinf = function(f, lo, up, I) {
    r <- pracma::quadinf(f, lo, up, tol = rel.tol * abs(I))
    c(r$Q, r$relerr, within.tol(r$Q, r$relerr))
  },
  integral = function(f, lo, up, I) {
    v <- pracma::integral(f, lo, up, reltol = rel.tol)
    c(v, NA, 1)
  },
  safequad = function(f, lo, up, I) {
    r <- safequad1d(f, lo, up, stop.on.error = FALSE)
    c(r$value, r$abs.error, r$message == "OK")
  })
cubature2 <- function(method) function(f, I) {
  g <- function(u) matrix(f(u[1, ], u[2, ]), nrow = 1)
  r <- cubature::cubintegrate(g, c(0, 0), c(1, 1), method = method, relTol = rel.tol, absTol = abs.tol.cubature,
                              maxEval = max.eval.2, nVec = batch)
  c(r$integral, r$error, r$returnCode == 0 && within.tol(r$integral, r$error))
}
two.dim <- list(
  "nested integrate" = function(f, I) {
    inner <- function(x) integrate(function(y) f(rep(x, length(y)), y), 0, 1, rel.tol = inner.tol, abs.tol = 0,
                                   subdivisions = subdivisions)$value
    r <- integrate(function(x) vapply(x, inner, 0), 0, 1, rel.tol = rel.tol, abs.tol = 0, subdivisions = subdivisions)
    c(r$value, r$abs.error, 1)
  },
  hcubature = cubature2("hcubature"),
  cuhre = cubature2("cuhre"),
  integral2 = function(f, I) {
    r <- pracma::integral2(f, 0, 1, 0, 1, reltol = rel.tol)
    c(r$Q, r$error, within.tol(r$Q, r$error))
  },
  safequad = function(f, I) {
    r <- safequad2d(f, c(0, 1), c(0, 1), stop.on.error = FALSE)
    c(r$value, r$abs.error, r$message == "OK")
  })
genz1 <- function(fam, a, u) switch(fam,
  oscillatory = function(x) cos(2 * pi * u + a * x),
  product = function(x) 1 / (a^-2 + (x - u)^2),
  corner = function(x) (1 + a * x)^-2,
  gaussian = function(x) exp(-a^2 * (x - u)^2),
  c0 = function(x) exp(-a * abs(x - u)),
  discontinuous = function(x) ifelse(x > u, 0, exp(a * x)))
genz2 <- function(fam, a, b, u, v) switch(fam,
  oscillatory = function(x, y) cos(2 * pi * u + a * x + b * y),
  product = function(x, y) 1 / ((a^-2 + (x - u)^2) * (b^-2 + (y - v)^2)),
  corner = function(x, y) (1 + a * x + b * y)^-3,
  gaussian = function(x, y) exp(-a^2 * (x - u)^2 - b^2 * (y - v)^2),
  c0 = function(x, y) exp(-a * abs(x - u) - b * abs(y - v)),
  discontinuous = function(x, y) ifelse(x > u | y > v, 0, exp(a * x + b * y)))
book <- function(fam, t) switch(fam,
  f1 = list(function(x) x^t * log(1 / x), 0, 1),
  f2 = list(function(x) 4^-t / ((x - pi / 4)^2 + 16^-t), 0, 1),
  f3 = list(function(x) cos(2^t * sin(x)), 0, pi),
  f7 = list(function(x) abs(x - 1 / 3)^t, 0, 1),
  f8 = list(function(x) abs(x - pi / 4)^t, 0, 1),
  f9 = list(function(x) 1 / ((x + 1 + 2^-t) * sqrt(1 - x^2)), -1, 1),
  f10 = list(function(x) sin(x)^(t - 1), 0, pi / 2),
  f11 = list(function(x) log(1 / x)^(t - 1), 0, 1),
  f12 = list(function(x) exp(20 * (x - 1)) * sin(2^t * x), 0, 1),
  f13 = list(function(x) cos(2^t * x) / sqrt(x * (1 - x)), 0, 1),
  f15 = list(function(x) x^2 * exp(-2^-t * x), 0, Inf),
  f16 = list(function(x) x^(t - 1) / (1 + 10 * x)^2, 0, Inf))
## a bound for the integral of |f| for the families that change sign
bound <- c(oscillatory = 1, f3 = pi, f12 = 1 / 20, f13 = pi)

p <- merge(read.csv("problems.csv", colClasses = c(level = "numeric")), read.csv("exact.csv"), by = "id")
p <- p[p$dim == dimension, ]
routines <- if (dimension == 1) one.dim else two.dim
out <- vector("list", nrow(p) * length(routines))
k <- 0
for (i in seq_len(nrow(p))) {
  z <- p[i, ]
  if (dimension == 1) {
    b <- if (z$set == "genz") list(genz1(z$family, z$a1, z$u1), 0, 1) else book(z$family, z$alpha)
    base <- b[[1]]
    f <- function(x) {
      count <<- count + length(x)
      base(x)
    }
  } else {
    base <- genz2(z$family, z$a1, z$a2, z$u1, z$u2)
    f <- function(x, y) {
      count <<- count + length(x)
      base(x, y)
    }
  }
  for (nm in names(routines)) {
    count <- 0
    note <- ""
    seconds <- system.time({
      setTimeLimit(elapsed = time.limit, transient = TRUE)
      r <- tryCatch(if (dimension == 1) routines[[nm]](f, b[[2]], b[[3]], z$exact) else routines[[nm]](f, z$exact),
                    error = function(e) {
                      note <<- conditionMessage(e)
                      bad
                    }, warning = function(w) {
                      note <<- conditionMessage(w)
                      bad
                    })
      setTimeLimit()
    })[["elapsed"]]
    k <- k + 1
    size <- if (z$family %in% names(bound)) max(abs(z$exact), bound[[z$family]]) else abs(z$exact)
    out[[k]] <- data.frame(id = z$id, set = z$set, family = z$family, level = z$level, alpha = z$alpha, routine = nm,
                           value = r[[1]], reported = r[[2]], ok = r[[3]] == 1, exact = z$exact, size = size,
                           evals = count, seconds = seconds, note = substr(note, 1, 90))
  }
  if (i %% 200 == 0) cat(i, "problems done\n")
}
out <- do.call(rbind, out)
for (v in c("value", "reported", "exact", "size")) {
  out[[v]] <- sprintf("%.17g", out[[v]])
}
write.csv(out, args[2], row.names = FALSE)
cat("finished\n")
