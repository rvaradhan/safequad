library(safequad)

tol <- 1e-9          # largest relative error allowed in these tests
floor_abs <- 1e-13   # for integrals whose exact value is zero

bad <- function(expr) stopifnot(inherits(try(expr, silent = TRUE), "try-error"))
check <- function(f, lower, upper, truth, ...) {
  r <- safequad1d(f, lower, upper, ...)
  err <- abs(r$value - truth)
  stopifnot(r$message == "OK",
            err <= tol * abs(truth) + floor_abs,
            r$abs.error >= 0,
            r$abs.error <= 1e-7 * abs(truth) + floor_abs)
}
diverges <- function(f, lower, upper) {
  r <- safequad1d(f, lower, upper, stop.on.error = FALSE)
  stopifnot(grepl("divergent", r$message), !is.finite(r$value), r$abs.error == Inf)
}

## smooth
check(exp, 0, 1, exp(1) - 1)
check(dnorm, -Inf, Inf, 1)
check(dnorm, 3, Inf, pnorm(-3))
check(dnorm, -Inf, Inf, 1, mean = 3, sd = 2)
check(sin, 0, 2 * pi, 0)
check(dnorm, 0, 20000, 0.5)
check(function(x) (exp(x) - 1 - x) / x^2, 0, 1, 0.599620322995)

## smooth on a finite range: the first stage is enough
r <- safequad1d(exp, 0, 1)
stopifnot(r$calls == 1, r$evaluations < 200, abs(r$value - (exp(1) - 1)) < 1e-14)
check(function(x) 1 + cos(100 * x), 0, 1, 1 + sin(100) / 100)
check(function(x) 0.02 / (0.02^2 + (x - 0.37)^2), 0, 1, atan(0.63 / 0.02) + atan(0.37 / 0.02))
check(sqrt, 0, 1, 2 / 3)
for (scan in c(0, 5, 20, 150, 151, 1024)) check(dnorm, 0, 1.96, pnorm(1.96) - 0.5, scan = scan)
r <- safequad1d(function(x) exp(x) + 1e-3 * sqrt(x), 0, 1)     # a hidden singularity
stopifnot(abs(r$value - (exp(1) - 1 + 2e-3 / 3)) <= r$abs.error)

## limits
check(dnorm, 0, -Inf, -0.5)
check(dnorm, Inf, -Inf, -1)
stopifnot(safequad1d(dnorm, Inf, Inf)$value == 0)

## singularities, kinks, jumps
check(function(x) x^-0.9, 0, 1, 10)
check(function(x) (1 - x)^-0.99, 0, 1, 100)
check(function(x) abs(x - 0.3659)^-0.5, -1, 1, 2 * (sqrt(1.3659) + sqrt(1 - 0.3659)))
check(function(x) abs(x - 0.3659), -1, 1, (1.3659^2 + (1 - 0.3659)^2) / 2)
check(function(x) x > 0.669, 0, 1, 0.331)
check(function(x) 1 / (x * log(x)^2), exp(1), Inf, 1)
check(function(x) sin(x) / x, -1, 1, 1.89216614073437)

## peaks
check(dnorm, 0, 1, 1, mean = 1 / pi, sd = 1e-4)
check(dnorm, 0, 1, 1, mean = 0.5, sd = 1e-6)
check(dnorm, 0, 1, 1, mean = 0.3712, sd = 3e-5)
check(dnorm, 0, 1, 1, mean = 1 / pi, sd = 1e-7, points = 1 / pi)
check(dnorm, -Inf, Inf, 1, mean = 500)
check(function(x) 1 + dnorm(x, 1 / pi, 1e-3), 0, 1, 2)

## oscillation: end probes must not alias with the period
r <- safequad1d(function(x) cos(1e4 * x) * exp(-x), 0, 2 * pi, max.eval = 1e6)
stopifnot(abs(r$value - 9.98132547241e-09) < 1e-13)

## peaks that the first search misses
check(dnorm, -Inf, Inf, 1, mean = 2000)
check(dnorm, -Inf, Inf, 1, mean = 50, sd = 0.01)
check(dnorm, -5, Inf, 1, mean = 3000)
check(dnorm, -1e6, 2e6, 1)
check(function(x) as.numeric(x > 0.9999), 0, 1, 1e-4)
check(dbeta, 0, 1, 1, shape1 = 2e3, shape2 = 5e7)

## zero at all points: value 0, but not "OK"
zero <- function(x) 0 * x
for (scan in c(0, 150)) {
  r <- safequad1d(zero, 0, 1, scan = scan, stop.on.error = FALSE)
  stopifnot(r$value == 0, grepl("zero", r$message))
}
r <- safequad1d(dnorm, -Inf, Inf, mean = 1e9, stop.on.error = FALSE)
stopifnot(r$message != "OK")

## the integrand may call safequad1d() itself, with any setting
inner.scan <- c(0, 10, 40, 100, 150, 200, 400, 1000)
outer.f <- list(function(x) exp(x), function(x) 2 + cos(40 * x), function(x) sqrt(x))
outer.true <- c(exp(1) - 1, 2 + sin(40) / 40, 2 / 3)
for (i in seq_along(outer.f)) {
  for (scan in inner.scan) {
    f <- function(x) {
      safequad1d(function(u) exp(-u), 0, 1, scan = scan)
      outer.f[[i]](x)
    }
    check(f, 0, 1, outer.true[i])
  }
}
f <- function(x) vapply(x, function(z) safequad1d(function(u) exp(-z * u), 0, 1, scan = 60)$value, 0)
check(f, 0.5, 2, safequad1d(function(x) -expm1(-x) / x, 0.5, 2)$value)

## a pole at an end that is not exactly representable
for (f in list(tan, function(x) 1 / cos(x))) {
  r <- safequad1d(f, 0, pi / 2, stop.on.error = FALSE)
  stopifnot(grepl("divergent", r$message), is.nan(r$value))
}
check(function(x) (1 - x)^-0.999, 0, 1, 1000)
check(function(x) sqrt(tan(x)), 0, pi / 2, pi / sqrt(2))

## almost a pole at an end
for (a in c(1e-3, 1e-6, 3e-9, 1e-10, 1e-14)) {
  check(function(x) 1 / (x + a), 0, 1, log1p(1 / a))
  check(function(x) 1 / sqrt(x^2 + a^2), 0, 1, asinh(1 / a))
}

## a thin layer at an end, on top of a visible function
for (a in c(1e3, 1e5, 1e7, 1e9)) {
  check(function(x) 1 + a * exp(-a * x), 0, 1, 2)
  check(function(x) 0.5 * exp(-x) + 0.5 * a * exp(-a * x), 0, Inf, 1)
}
check(function(x) exp(x) + 1e6 * exp(-1e6 * (1 - x)), 0, 1, exp(1))

## roundoff close to an end is not a layer
check(function(x) (1 - cos(x)) / x^2, 0, 1, 0.4863853762007843)
check(function(x) (exp(x) - 1 - x) / x^2, 0, 1, sum(1 / (factorial(2:30) * (1:29))))

## values close to the smallest positive number
r <- safequad1d(function(x) 1e-310 * dnorm(x), -Inf, Inf, stop.on.error = FALSE)
stopifnot(is.finite(r$abs.error), r$abs.error > 0)

## two variables
check2 <- function(f, xlim, ylim, true, tol = 1e-8, ...) {
  r <- safequad2d(f, xlim, ylim, ...)
  stopifnot(r$message == "OK", abs(r$value - true) <= tol * max(1, abs(true)))
  invisible(r)
}
unit <- c(0, 1)
line <- c(-Inf, Inf)
rho <- 0.7
dbvn <- function(x, y, m = 0) {
  x <- x - m
  y <- y - m
  exp(-(x^2 - 2 * rho * x * y + y^2) / (2 * (1 - rho^2))) / (2 * pi * sqrt(1 - rho^2))
}
r1 <- check2(function(x, y) exp(x * y), unit, unit, 1.3179021514544038)
r2 <- check2(function(x, y) exp(x * y), unit, unit, 1.3179021514544038, scan = 30)
stopifnot(r2$evaluations < 1100, r1$evaluations > 10 * r2$evaluations)
check2(function(x, y) x * y, unit, function(x) c(0, 1 - x), 1 / 24)
check2(function(x, y, k) x * y * k, unit, unit, 0.75, k = 3)
check2(function(x, y) x, unit, unit, 0.5)
check2(function(x, y) x * y, c(1, 0), unit, -0.25)
check2(function(x, y) abs(x - y), unit, unit, 1 / 3)
check2(function(x, y) 1 / sqrt(abs(x - y)), unit, unit, 8 / 3)
check2(function(x, y) 1 / sqrt(x^2 + y^2), unit, unit, 2 * log(1 + sqrt(2)))
check2(function(x, y) 1 / (1 - x * y), unit, unit, pi^2 / 6)
check2(dbvn, line, line, 1)
check2(dbvn, line, line, 1, m = 30)
check2(dbvn, c(0, Inf), c(0, Inf), 0.25 + asin(rho) / (2 * pi))
check2(function(x, y) x * dbvn(x, y), line, line, 0)
check2(function(x, y) x * y, c(-1, 1), c(-1, 1), 0)
bad(safequad2d(function(x, y) 1 / (x + y)^2, unit, unit))
bad(safequad2d(function(x, y) 1, unit, unit))
bad(safequad2d(function(x, y) x, unit, 1))

## divergent
diverges(function(x) x, -Inf, Inf)
diverges(function(x) x * dcauchy(x), -Inf, Inf)
diverges(function(x) x^2 * dt(x, 1.5), -Inf, Inf)
diverges(function(x) 1 / x, 0, 1)
diverges(function(x) 1 / (x - 0.3), 0, 1)
diverges(function(x) x^-1.9, 0, 1)
diverges(function(x) 1 / (x * log(x)), exp(1), Inf)

## never OK if the estimated error exceeds the tolerance
peak <- function(x) 4^-15 / ((x - pi / 4)^2 + 16^-15)
for (tol.i in c(1e-3, 1e-5, 1e-8, 1e-10, 0)) {
  r <- safequad1d(peak, 0, 1, rel.tol = tol.i, stop.on.error = FALSE)
  stopifnot(r$message != "OK" || r$abs.error <= max(tol.i, 50 * .Machine$double.eps) * abs(r$value))
}
## a value of zero is not a problem
for (f in list(function(x) x * dnorm(x), function(x) x * dt(x, 1.2)))
  stopifnot(safequad1d(f, -Inf, Inf)$message == "OK")
stopifnot(safequad1d(function(x) (x - 0.2) * dbeta(x, 0.5, 2), 0, 1)$message == "OK",
          safequad1d(exp, 0, 1, rel.tol = 0)$message == "OK")

## not computed, but reported
r <- safequad1d(function(x) sin(x) / x, 0, Inf, stop.on.error = FALSE)
stopifnot(r$message != "OK")

## input errors
bad(safequad1d(function(x) 2, 0, 1))
bad(safequad1d(function(x) factor(x > 0.3), 0, 1))
bad(safequad1d(function(x) ifelse(x > 0.9, NaN, x), 0, 1))
bad(safequad1d(dnorm, NA, 1))
bad(safequad1d(function(x) stop("user"), 0, 1))
bad(safequad1d(function(x) 1 / x, 0, 1))
bad(safequad1d(tan, 0, pi / 2))

## first stage of safequad2d(): few calls, and hidden features are found
unit <- c(0, 1)
r <- safequad2d(function(x, y) exp(x * y), unit, unit)
stopifnot(r$message == "OK", r$calls == 2,
          abs(r$value - 1.3179021514544038) < 1e-14)
r <- safequad2d(function(x, y) x * y, unit, function(x) c(0, 1 - x))
stopifnot(r$calls == 2, abs(r$value - 1 / 24) < 1e-15)
r <- safequad2d(function(x, y) x * y^2, c(1, 0), c(0, 2))
stopifnot(abs(r$value + 4 / 3) < 1e-14)
peak <- function(x, y) 1 + dnorm(x, 0.3137, 0.001) * dnorm(y, 0.7219, 0.001)
r <- safequad2d(peak, unit, unit)
stopifnot(r$message == "OK", abs(r$value - 2) < 1e-10)
ridge.x <- function(x, y) 1 + dnorm(x, 0.41234, 5e-4)
ridge.y <- function(x, y) 1 + dnorm(y, 0.61234, 5e-4)
for (f in list(ridge.x, ridge.y)) {
  r <- safequad2d(f, unit, unit)
  stopifnot(r$message == "OK", abs(r$value - 2) < 1e-10)
}

## the reported error is within the tolerance if the message is "OK"
wave <- function(x, y) sin(9 * x + 7 * y)
for (tol in c(1e-4, 1e-8, 1e-11)) {
  r <- safequad2d(wave, c(-1, 1), c(-1, 1), rel.tol = tol)
  stopifnot(r$message == "OK", r$abs.error <= 4 * tol)
  r <- safequad1d(function(x) abs(x - 0.3), 0, 1, rel.tol = tol)
  stopifnot(r$message == "OK", r$abs.error <= tol * r$value)
}

## integrands on the log scale
n <- 2000
m <- 17.3
prior.sd <- 10
log.lik <- function(t) -n / 2 * log(2 * pi) - (n - 1 + n * (m - t)^2) / 2
exact <- -n / 2 * log(2 * pi) - (n - 1) / 2 + log(2 * pi / n) / 2 +
  dnorm(m, 0, sqrt(prior.sd^2 + 1 / n), log = TRUE)
r <- safequad1d(function(t) log.lik(t) + dnorm(t, 0, prior.sd, log = TRUE), -Inf, Inf,
                log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value - exact) < 1e-9, r$log)
r <- safequad1d(dnorm, -Inf, Inf, mean = 1e4, sd = 0.01, log = TRUE, log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value) < 1e-9)
for (size in 10^c(2, 5, 8)) {
  r <- safequad1d(function(p) dbinom(round(0.3 * size), size, p, log = TRUE), 0, 1,
                  log.f = TRUE)
  stopifnot(r$message == "OK", abs(r$value + log(size + 1)) < 1e-8)
}
## singularities, two narrow modes, a mode at the end
r <- safequad1d(function(x) -0.5 * log(abs(x - 0.3659)), -1, 1, log.f = TRUE)
stopifnot(r$message == "OK",
          abs(r$value - log(2 * (sqrt(0.6341) + sqrt(1.3659)))) < 1e-8)
two <- function(x) {
  a <- dnorm(x, 0.2, 1e-4, log = TRUE)
  b <- dnorm(x, 0.7, 1e-5, log = TRUE)
  top <- pmax(a, b)
  top + log(exp(a - top) + exp(b - top))
}
r <- safequad1d(two, 0, 1, log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value - log(2)) < 1e-8)
r <- safequad1d(function(x) -1e12 * x, 0, 1, log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value + log(1e12)) < 1e-8)
bad(safequad1d(function(x) -log(x), 0, 1, log.f = TRUE))
bad(safequad1d(function(x) x, 1, 0, log.f = TRUE))
bad(safequad1d(function(x) x, 0, 1, log.f = TRUE, abs.tol = 1e-3))
bad(safequad1d(function(x) ifelse(x > 0.5, NaN, x), 0, 1, log.f = TRUE))

## two variables on the log scale
line <- c(-Inf, Inf)
normal2 <- function(x, y, m, s, rho) {
  a <- (x - m[1]) / s[1]
  b <- (y - m[2]) / s[2]
  -(a^2 - 2 * rho * a * b + b^2) / (2 * (1 - rho^2)) -
    log(2 * pi * s[1] * s[2]) - log1p(-rho^2) / 2
}
r <- safequad2d(normal2, line, line, m = c(100, -50), s = c(1e-3, 1e-2), rho = 0.99,
                log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value) < 1e-8, r$log)
a <- c(300, 40, 5)
log.dirichlet <- function(x, y) {
  lgamma(sum(a)) - sum(lgamma(a)) + (a[1] - 1) * log(x) + (a[2] - 1) * log(y) +
    (a[3] - 1) * log1p(-x - y)
}
r <- safequad2d(log.dirichlet, c(0, 1), function(x) c(0, 1 - x), log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value) < 1e-8)
## a mode at a corner
r <- safequad2d(function(x, y) -1e4 * x - 3 * y, c(0, Inf), c(0, Inf), log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value + log(3e4)) < 1e-8)
bad(safequad2d(function(x, y) x + y, c(1, 0), c(0, 1), log.f = TRUE))
bad(safequad2d(function(x, y) x + y, c(0, 1), c(0, 1), log.f = TRUE, abs.tol = 1))
## f is not called with undefined values if a function returns infinite limits
r <- safequad2d(function(x, y) {
  stopifnot(!anyNA(y))
  dnorm(y)
}, c(0, 1), function(x) c(-Inf, Inf))
stopifnot(r$message == "OK", abs(r$value - 1) < 1e-10)
## an estimate that is a little too large is confirmed by one more step
r <- safequad1d(function(g) dpois(0, 1e4 * g, log = TRUE) + dgamma(g, 0.1, 0.1, log = TRUE),
                0, Inf, log.f = TRUE)
stopifnot(r$message == "OK",
          abs(r$value - dnbinom(0, size = 0.1, mu = 1e4, log = TRUE)) < 1e-10)

## a finite range whose length overflows used to end the R session
r <- safequad1d(dnorm, -1e308, 1e308)
stopifnot(r$message == "OK", abs(r$value - 1) < 1e-8)
r <- safequad1d(function(x) rep(1, length(x)), -1e308, 7e307)
stopifnot(r$message == "OK", abs(r$value / 1.7e308 - 1) < 1e-8)

## a half line that starts at a very large number: the points that test the tail
## must differ from the starting point
x0 <- exp(64)
r <- safequad1d(function(x) dlnorm(x, 65, 1), 0, Inf, points = x0)
stopifnot(r$message == "OK", abs(r$value - 1) < 1e-8)
r <- safequad1d(function(x) dnorm(x, 1e30, 1e29), 1e30, Inf)
stopifnot(r$message == "OK", abs(r$value - 0.5) < 1e-8)
## a factor that underflows does not hide a divergent integral
diverges(function(x) x^2 * dt(x, 1.5), -Inf, Inf)

## on the log scale the largest mode is centered and scaled, at any size
for (m in c(-300, -100, 65, 100, 300)) {
  r <- safequad1d(function(x) dlnorm(x, m, 0.5, log = TRUE), 0, Inf, log.f = TRUE)
  stopifnot(r$message == "OK", abs(r$value) < 1e-8)
}
for (rate in c(1e-200, 1e-50, 1e50, 1e200)) {
  r <- safequad1d(function(x) dgamma(x, 5, rate, log = TRUE), 0, Inf, log.f = TRUE)
  stopifnot(r$message == "OK", abs(r$value) < 1e-8)
}
r <- safequad1d(function(x) dnorm(x, 1e40, 1e38, log = TRUE), -Inf, Inf, log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value) < 1e-8)

## regions with an infinite limit: the double-exponential rule in both directions and
## the search on rings
plane <- c(-Inf, Inf)
r <- safequad2d(function(x, y) dnorm(x) * dnorm(y), plane, plane)
stopifnot(r$message == "OK", abs(r$value - 1) < 1e-9, r$evaluations < 2e5, r$calls < 10)
r <- safequad2d(function(x, y) exp(-x - 2 * y), c(0, Inf), c(0, Inf))
stopifnot(r$message == "OK", abs(r$value - 0.5) < 1e-9, r$evaluations < 2e5)
r <- safequad2d(function(x, y) dnorm(x) * y^2, plane, c(0, 1))
stopifnot(r$message == "OK", abs(r$value - 1 / 3) < 1e-9, r$evaluations < 2e5)
r <- safequad2d(function(x, y) dnorm(x) * y^2, plane, c(1, 0))
stopifnot(r$message == "OK", abs(r$value + 1 / 3) < 1e-9)
## heavy tails along the axes are not taken for hidden peaks
r <- safequad2d(function(x, y) dcauchy(x) * dcauchy(y), plane, plane)
stopifnot(r$message == "OK", abs(r$value - 1) < 1e-9, r$evaluations < 2e5)
## a narrow peak far from the main part is found by its tail
r <- safequad2d(function(x, y) 0.5 * dnorm(x) * dnorm(y) +
                    0.5 * dnorm(x, 20, 0.05) * dnorm(y, -15, 0.05), plane, plane)
stopifnot(r$message == "OK", abs(r$value - 1) < 1e-8)
## positive and negative parts that cancel by symmetry: the rule must still be resolved
r <- safequad2d(function(x, y) x * y * dnorm(x) * dnorm(y), plane, plane, abs.tol = 1e-9)
stopifnot(r$message == "OK", abs(r$value) < 1e-9, r$evaluations < 2e5)
## limits of y that differ in a short interval of x
wide <- function(x) cbind(0, ifelse(abs(x - 0.123) < 0.004, 5, 1))
r <- safequad2d(function(x, y) dnorm(x) * dnorm(y), plane, wide)
stopifnot(r$message == "OK",
          abs(r$value - (pnorm(1) - 0.5) - (pnorm(0.127) - pnorm(0.119)) * (pnorm(5) - pnorm(1))) < 1e-8)
## divergent, with a kink, strongly correlated: left to the nested integrals
r <- safequad2d(function(x, y) 1 / (1 + x^2 + y^2), plane, plane, stop.on.error = FALSE)
stopifnot(grepl("divergent", r$message))
r <- safequad2d(function(x, y) abs(x - y) * exp(-x^2 - y^2), plane, plane)
stopifnot(r$message == "OK", abs(r$value - sqrt(2 * pi)) < 1e-8)
r <- safequad2d(function(x, y) exp(-(x^2 - 1.98 * x * y + y^2) / (2 * (1 - 0.99^2))), plane, plane)
stopifnot(r$message == "OK", abs(r$value - 2 * pi * sqrt(1 - 0.99^2)) < 1e-8)
## on the log scale the variables are centered and scaled first
r <- safequad2d(function(x, y) dnorm(x, 3, 0.01, log = TRUE) + dnorm(y, -50, 100, log = TRUE),
                plane, plane, log.f = TRUE)
stopifnot(r$message == "OK", abs(r$value) < 1e-8, r$evaluations < 2e5)

## the total number of evaluations in two dimensions
r <- safequad2d(function(x, y) abs(x - y) * dnorm(x) * dnorm(y), plane, plane, max.total = 1e6,
                stop.on.error = FALSE)
stopifnot(grepl("'max.total'", r$message, fixed = TRUE), r$evaluations < 2e6,
          abs(r$value - 2 / sqrt(pi)) < 0.01, r$abs.error > 1e-6)
r <- safequad2d(function(x, y) dnorm(x) * dnorm(y), plane, plane, max.total = 1e4,
                stop.on.error = FALSE)
stopifnot(grepl("'max.total'", r$message, fixed = TRUE), r$evaluations < 5e5)
r <- safequad2d(function(x, y) 1 + dnorm(x, 0.3, 0.002) * dnorm(y, 0.6, 0.002), c(0, 1), c(0, 1),
                max.total = 1e5, stop.on.error = FALSE)
stopifnot(grepl("'max.total'", r$message, fixed = TRUE), r$evaluations < 1e6)
stopifnot(inherits(try(safequad2d(function(x, y) x + y, c(0, 1), c(0, 1), max.total = 0),
                       silent = TRUE), "try-error"))

## a value that is not finite in an inner integral: both coordinates in the message
e <- tryCatch(safequad2d(function(x, y) ifelse(y < -2, NaN, dnorm(x) * dnorm(y)), plane, plane),
              error = conditionMessage)
at <- as.numeric(regmatches(e, regexec("x = ([^,]+), y = (.+)$", e))[[1L]][2:3])
stopifnot(startsWith(e, "non-finite function value at x = "), is.finite(at[1L]), at[2L] < -2)
e <- tryCatch(safequad2d(function(x, y) ifelse(y > 200, Inf, dnorm(x, 3, 0.5, log = TRUE) +
                                                              dnorm(y, -50, 100, log = TRUE)),
                         plane, plane, log.f = TRUE), error = conditionMessage)
at <- as.numeric(regmatches(e, regexec("x = ([^,]+), y = (.+)$", e))[[1L]][2:3])
stopifnot(startsWith(e, "log of the integrand is Inf at x = "), abs(at[1L] - 3) < 50, at[2L] > 200)

## the climbs of the search end where optim() ends, one climb at a time
set.seed(1)
for (case in 1:20) {
    m <- runif(2, -30, 30)
    s <- 10^runif(2, -2, 1)
    height <- list(function(u, v) -((u - m[1])^2 / s[1]^2 + (v - m[2])^2 / s[2]^2),
                   function(u, v) dt(u, 3, log = TRUE) + dt(v, 3, log = TRUE),
                   function(u, v) ifelse(u > m[1], -(u - m[1]) - v^2, -1e300))[[case %% 3 + 1]]
    k <- sample(c(1, 4, 15), 1)
    u <- rnorm(k, 0, 50)
    v <- rnorm(k, 0, 50)
    unit <- 10^runif(k, -2, 1)
    side <- .Call(safequad:::C_plane_climb, height, environment(), u, v, unit, 200L,
                  sqrt(.Machine$double.eps))
    single <- t(vapply(seq_len(k), function(i)
        optim(c(u[i], v[i]), function(p) height(p[1], p[2]),
              control = list(fnscale = -1, maxit = 200, parscale = rep(unit[i], 2)))$par,
        numeric(2)))
    ## the heights are compared, because rounding can differ between platforms
    stopifnot(dim(side) == c(k, 2L),
              abs(height(side[, 1L], side[, 2L]) - height(single[, 1L], single[, 2L])) <
                  1e-4 * (1 + abs(height(single[, 1L], single[, 2L]))))
}

## the search for the modes on the log scale
value <- function(f) function(x, nan.ok = FALSE) as.double(f(x))
m <- safequad:::find.modes(value(function(x) dnorm(x, 3, 0.01, log = TRUE)), -Inf, Inf)
stopifnot(length(m$at) == 1L, abs(m$at - 3) < 0.01, m$scale > 0.005, m$scale < 0.02, m$split,
          !m$edge, abs(m$top - dnorm(0, 0, 0.01, log = TRUE)) < 0.5)
m <- safequad:::find.modes(value(function(x) log(0.5 * dnorm(x, 0.2, 0.01) + 0.5 * dnorm(x, 0.7, 0.001))),
                           0, 1)
stopifnot(length(m$at) == 2L, min(abs(m$at - 0.2)) < 0.01, min(abs(m$at - 0.7)) < 0.001)
m <- safequad:::find.modes(value(function(x) -x), 0, Inf)
stopifnot(length(m$at) == 1L, m$edge, !m$split)
m <- safequad:::find.modes(value(function(x) dlnorm(x, 65, 1, log = TRUE)), 0, Inf)
stopifnot(abs(log(m$at[which.max(m$value)]) - 64) < 0.5)
e <- tryCatch(safequad:::find.modes(value(function(x) rep(NaN, length(x))), 0, 1),
              error = conditionMessage)
stopifnot(identical(e, "log of the integrand is NA or NaN at all points tried"))

## the printed result
r <- safequad1d(dnorm, -Inf, Inf)
shown <- capture.output(print(r))
stopifnot(length(shown) == 1L,
          grepl("^1 with estimated error [-0-9.e]+ \\([0-9,]+ evaluations\\)$", shown),
          grepl(paste0("(", r$evaluations, " evaluations)"), shown, fixed = TRUE))
r$evaluations <- 1234567
stopifnot(grepl("(1,234,567 evaluations)", capture.output(print(r)), fixed = TRUE))
