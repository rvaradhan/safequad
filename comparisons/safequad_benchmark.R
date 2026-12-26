#!/usr/bin/env Rscript
# safequad_benchmark.R
# Compares safequad::safequad1d() with stats::integrate():
#   1. run time, 2. accuracy on integrands with exact answers,
#   3. narrow peaks, 4. divergent integrals.
library(safequad)

# ---------------------------------------------------------------- settings ----
seed        <- 5555L
n_time      <- 2000L      # calls per timing
n_rep       <- 5L         # the fastest of n_rep timings is reported
n_family    <- 1000L      # random integrands per family
n_peak      <- 1000L      # random peak positions per width
n_diverge   <- 500L       # random divergent integrals per type
tight_tol   <- 1e-8       # integrate() with safequad1d()'s default tolerance
wrong       <- 0.1        # a peak is "missed" if the error of the mass exceeds this
scan_fine   <- 1000L      # denser scan for the peak experiment
peak_sd     <- c(1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5)
rng_split   <- 2^26       # for 53-bit uniforms (runif() has 32 bits)
unit_round  <- .Machine$double.eps / 2

unif <- function(lo, hi) {
  u <- (floor(runif(1) * rng_split) + runif(1)) / rng_split
  lo + (hi - lo) * u
}
logunif <- function(lo, hi) 10^unif(log10(lo), log10(hi))
prob <- function(f, a, b, truth = NA) list(f = f, a = a, b = b, truth = truth)
quiet_int <- function(z, ...) {
  tryCatch(integrate(z$f, z$a, z$b, stop.on.error = FALSE, ...),
           error = function(e) list(value = NA, abs.error = NA, message = "error"))
}
quiet_qc <- function(z, ...) safequad1d(z$f, z$a, z$b, stop.on.error = FALSE, ...)

# ------------------------------------------------------------- 1. run time ----
micros <- function(fun) {
  loop <- function() for (i in seq_len(n_time)) fun()
  loop()
  1e6 / n_time * min(replicate(n_rep, system.time(loop())[["elapsed"]]))
}
timing <- list(
  "dnorm, -Inf to Inf"      = prob(dnorm, -Inf, Inf),
  "dnorm, 3 to Inf"         = prob(dnorm, 3, Inf),
  "dnorm, 0 to 1.96"        = prob(dnorm, 0, 1.96),
  "exp, 0 to 1"             = prob(exp, 0, 1),
  "x^2 dgamma, 0 to Inf"    = prob(function(x) x^2 * dgamma(x, 3, 1), 0, Inf),
  "dbeta(0.5, 2), 0 to 1"   = prob(function(x) dbeta(x, 0.5, 2), 0, 1),
  "x^(-1/2), 0 to 1"        = prob(function(x) x^-0.5, 0, 1),
  "1+cos(100x), 0 to 1"     = prob(function(x) 1 + cos(100 * x), 0, 1),
  "Cauchy peak, width 0.02" = prob(function(x) 0.02 / (0.02^2 + (x - 0.37)^2), 0, 1),
  "dbeta(3, 5), 0 to 1"     = prob(function(x) dbeta(x, 3, 5), 0, 1),
  "|x-0.3659|, -1 to 1"     = prob(function(x) abs(x - 0.3659), -1, 1),
  "|x-0.3659|^(-1/2)"       = prob(function(x) abs(x - 0.3659)^-0.5, -1, 1),
  "step at 0.669, 0 to 1"   = prob(function(x) as.numeric(x > 0.669), 0, 1)
)
cat("\n1. Time per call in microseconds\n")
tab <- t(vapply(timing, function(z) {
  c(integrate = micros(function() quiet_int(z)),
    integrate_tight = micros(function() quiet_int(z, rel.tol = tight_tol, abs.tol = 0)),
    safequad1d = micros(function() quiet_qc(z)),
    quad1d_noscan = micros(function() quiet_qc(z, scan = 0L)))
}, numeric(4L)))
print(round(tab, 1))
cat("geometric mean of safequad1d / integrate:",
    round(exp(mean(log(tab[, "safequad1d"] / tab[, "integrate"]))), 2),
    "; / integrate with tight tolerance:",
    round(exp(mean(log(tab[, "safequad1d"] / tab[, "integrate_tight"]))), 2), "\n")

# ------------------------------------------------------------- 2. accuracy ----
kink <- function(m) ((1 - m)^2 + (1 + m)^2) / 2
families <- list(
  "t density, -b to b" = function() {
    v <- unif(0.5, 20)
    b <- logunif(0.5, 200)
    prob(function(x) dt(x, v), -b, b, 1 - 2 * pt(-b, v))
  },
  "two normals, 0 to 1" = function() {
    m <- c(unif(0.1, 0.9), unif(0.1, 0.9))
    s <- c(logunif(0.003, 0.1), logunif(0.003, 0.1))
    prob(function(x) (dnorm(x, m[1], s[1]) + dnorm(x, m[2], s[2])) / 2, 0, 1,
         mean(pnorm(1, m, s) - pnorm(0, m, s)))
  },
  "Gumbel density, -a to b" = function() {
    a <- unif(1, 4)
    b <- unif(1, 20)
    prob(function(x) exp(-x - exp(-x)), -a, b, exp(-exp(-b)) - exp(-exp(a)))
  },
  "exp(k cos x), -pi to pi" = function() {
    k <- unif(0, 20)
    prob(function(x) exp(k * cos(x) - k), -pi, pi, 2 * pi * besselI(k, 0, TRUE))
  },
  "skew-normal density" = function() {
    al <- unif(-10, 10)
    m <- unif(-10, 10)
    s <- logunif(0.1, 5)
    prob(function(x) 2 / s * dnorm((x - m) / s) * pnorm(al * (x - m) / s), -Inf, Inf, 1)
  },
  "probit-normal mean" = function() {
    a <- unif(-3, 3)
    b <- logunif(0.1, 30)
    prob(function(z) pnorm(a + b * z) * dnorm(z), -Inf, Inf, pnorm(a / sqrt(1 + b^2)))
  },
  "x^a exp(-b x^2), 0 to Inf" = function() {
    a <- unif(-0.8, 4)
    b <- logunif(0.01, 100)
    prob(function(x) x^a * exp(-b * x^2), 0, Inf, gamma((a + 1) / 2) / (2 * b^((a + 1) / 2)))
  },
  "x^p log(x)^2, 0 to 1" = function() {
    p <- unif(-0.9, 2)
    prob(function(x) x^p * log(x)^2, 0, 1, 2 / (p + 1)^3)
  },
  "indicator, width 0.01-0.5" = function() {
    w <- logunif(0.01, 0.5)
    c1 <- unif(0, 1 - w)
    c2 <- c1 + w
    prob(function(x) as.numeric(x > c1 & x < c2), 0, 1, c2 - c1)
  },
  "exp(-k|x-c|), k 1-1000" = function() {
    k <- logunif(1, 1000)
    m <- unif(0.05, 0.95)
    prob(function(x) exp(-k * abs(x - m)), 0, 1, (2 - exp(-k * m) - exp(-k * (1 - m))) / k)
  },
  "logistic upper tail" = function() {
    q <- unif(-10, 20)
    prob(function(x) plogis(-x), q, Inf, log1p(exp(-q)))
  },
  "arcsine kernel" = function() {
    L <- logunif(0.1, 10)
    prob(function(x) 1 / sqrt(x * (L - x)), 0, L, pi)
  },
  "narrow likelihood x prior" = function() {
    m <- unif(-3, 3)
    s <- logunif(0.005, 0.05)
    prob(function(x) dnorm(x, m, s) * dnorm(x), -Inf, Inf, dnorm(m, 0, sqrt(1 + s^2)))
  },
  "sum of three kinks" = function() {
    k <- c(unif(-0.9, 0.9), unif(-0.9, 0.9), unif(-0.9, 0.9))
    prob(function(x) abs(x - k[1L]) + 2 * abs(x - k[2L]) + 0.5 * abs(x - k[3L]), -1, 1,
         kink(k[1L]) + 2 * kink(k[2L]) + 0.5 * kink(k[3L]))
  },
  "Matern kernel (1+r)exp(-r)" = function() {
    m <- unif(-5, 5)
    s <- logunif(0.2, 5)
    prob(function(x) (1 + abs(x - m) / s) * exp(-abs(x - m) / s), -Inf, Inf, 4 * s)
  }
)
summarize <- function(r, truth) {
  err <- pmax(abs(r[1L, ] - truth), unit_round * abs(truth))
  ok <- r[3L, ] == 1
  rel <- (err / abs(truth))[ok]
  c(pct_OK = 100 * mean(ok), median_rel_err = median(rel), max_rel_err = max(rel),
    pct_bound_too_small = 100 * mean(err[ok] > r[2L, ok]))
}
unpack <- function(r) c(r$value, r$abs.error, r$message == "OK")
cat("\n2. Accuracy at default settings (among results with status OK)\n")
set.seed(seed)
for (nm in names(families)) {
  z <- lapply(seq_len(n_family), function(i) families[[nm]]())
  truth <- vapply(z, function(p) p$truth, 0)
  a <- summarize(vapply(z, function(p) unpack(quiet_int(p)), numeric(3L)), truth)
  b <- summarize(vapply(z, function(p) unpack(quiet_qc(p)), numeric(3L)), truth)
  cat("\n", nm, "\n", sep = "")
  print(signif(rbind(integrate = a, safequad1d = b), 2))
}

# --------------------------------------------------------- 3. narrow peaks ----
cat("\n3. N(m, sd) on [0,1], random m: percent reported OK although the peak was missed\n")
missed <- function(r) r$message == "OK" && abs(r$value - 1) > wrong
tab <- t(vapply(peak_sd, function(sd) {
  hit <- vapply(seq_len(n_peak), function(i) {
    m <- unif(0.05, 0.95)
    z <- prob(function(x) dnorm(x, m, sd), 0, 1)
    c(missed(quiet_int(z)), missed(quiet_qc(z)), missed(quiet_qc(z, scan = scan_fine)),
      missed(quiet_qc(z, points = m)))
  }, logical(4L))
  100 * rowMeans(hit)
}, numeric(4L)))
dimnames(tab) <- list(paste("sd =", peak_sd),
                      c("integrate", "safequad1d", paste0("scan=", scan_fine), "points=m"))
print(tab)

# ------------------------------------------------- 4. divergent integrals ----
divergent <- list(
  "x^(-p), p 1-3, 0 to 1" = function() {
    p <- unif(1, 3)
    prob(function(x) x^-p, 0, 1)
  },
  "1/(x-c), -1 to 1" = function() {
    m <- unif(-0.9, 0.9)
    prob(function(x) 1 / (x - m), -1, 1)
  },
  "mean of a Cauchy(m, s)" = function() {
    m <- unif(-3, 3)
    s <- unif(0.3, 3)
    prob(function(x) x * dcauchy(x, m, s), -Inf, Inf)
  },
  "variance of t, df 1-2" = function() {
    v <- unif(1, 2)
    prob(function(x) x^2 * dt(x, v), -Inf, Inf)
  },
  "a x + b x^3, line" = function() {
    a <- unif(-2, 2)
    b <- unif(-2, 2)
    prob(function(x) a * x + b * x^3, -Inf, Inf)
  },
  "1/(x log x), k to Inf" = function() {
    k <- unif(2, 20)
    prob(function(x) 1 / (x * log(x)), k, Inf)
  }
)
cat("\n4. Divergent integrals: percent reported OK, and percent identified as divergent\n")
tab <- t(vapply(divergent, function(g) {
  r <- vapply(seq_len(n_diverge), function(i) {
    z <- g()
    a <- quiet_int(z)$message
    b <- tryCatch(quiet_qc(z)$message, error = function(e) "error")
    c(a == "OK", b == "OK", grepl("divergent", b))
  }, logical(3L))
  100 * rowMeans(r)
}, numeric(3L)))
colnames(tab) <- c("integrate OK", "safequad1d OK", "safequad1d divergent")
print(round(tab, 1))
