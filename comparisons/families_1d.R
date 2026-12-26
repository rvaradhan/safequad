## 82 families of random one-dimensional integrals with known values.
## Each function draws a problem at random: the integrand f, the limits a and b,
## and the exact value t.

## uniform numbers with 53 random bits (runif() has 32)
split <- 2^26
u <- function(lo, hi) {
    lo + (hi - lo) * (floor(runif(1) * split) + runif(1)) / split
}

## uniform on the log scale
lu <- function(lo, hi) {
    10^u(log10(lo), log10(hi))
}

P <- function(f, a, b, t) {
    list(f = f, a = a, b = b, t = t)
}

families <- list()

families[["normal density, finite range"]] <- function() {
    a <- u(-6, 0)
    b <- u(0.5, 9)
    P(f = dnorm, a = a, b = b, t = if (a > -b) 
        pnorm(b) - pnorm(a)
    else pnorm(-a) - pnorm(-b))
}

families[["normal density, real line"]] <- function() {
    m <- u(-3, 3)
    s <- lu(0.3, 3)
    P(f = function(x) dnorm(x, m, s), a = -Inf, b = Inf, t = 1)
}

families[["normal upper tail (q to Inf)"]] <- function() {
    q <- u(0, 6)
    P(f = dnorm, a = q, b = Inf, t = pnorm(-q))
}

families[["gamma mean (0 to Inf)"]] <- function() {
    k <- u(1, 8)
    r <- lu(0.3, 3)
    P(f = function(x) x * dgamma(x, k, r), a = 0, b = Inf, t = k/r)
}

families[["t density tail (q to Inf)"]] <- function() {
    v <- u(1, 10)
    q <- u(0, 5)
    P(f = function(x) dt(x, v), a = q, b = Inf, t = pt(-q, v))
}

families[["exponential, finite range"]] <- function() {
    k <- u(-10, 10)
    P(f = function(x) exp(k * x), a = 0, b = 1, t = expm1(k)/k)
}

families[["Cauchy peak, width 0.03 to 1"]] <- function() {
    w <- lu(0.03, 1)
    c0 <- u(-0.8, 0.8)
    P(f = function(x) w/(w^2 + (x - c0)^2), a = -1, b = 1, t = atan((1 - c0)/w) + atan((1 + 
        c0)/w))
}

families[["cosine, 1 to 20 cycles"]] <- function() {
    w <- u(1, 20) * 2 * pi
    P(f = function(x) 1 + cos(w * x), a = 0, b = 1, t = 1 + sin(w)/w)
}

families[["Gaussian peak, sd 0.003 to 0.1"]] <- function() {
    s <- lu(0.003, 0.1)
    m <- u(0.2, 0.8)
    P(f = function(x) dnorm(x, m, s), a = 0, b = 1, t = pnorm((1 - m)/s) - pnorm(-m/s))
}

families[["endpoint singularity x^-p"]] <- function() {
    p <- u(0.1, 0.9)
    P(f = function(x) x^-p, a = 0, b = 1, t = 1/(1 - p))
}

families[["kink |x-c|"]] <- function() {
    c0 <- u(-0.9, 0.9)
    P(f = function(x) abs(x - c0), a = -1, b = 1, t = ((1 - c0)^2 + (1 + c0)^2)/2)
}

families[["step at c"]] <- function() {
    c0 <- u(-0.9, 0.9)
    P(f = function(x) as.numeric(x > c0), a = -1, b = 1, t = 1 - c0)
}

families[["interior root |x-c|^(1/2)"]] <- function() {
    c0 <- u(-0.9, 0.9)
    P(f = function(x) sqrt(abs(x - c0)), a = -1, b = 1, t = ((1 - c0)^1.5 + (1 + c0)^1.5)/1.5)
}

families[["interior singularity |x-c|^(-1/2)"]] <- function() {
    c0 <- u(-0.9, 0.9)
    P(f = function(x) abs(x - c0)^-0.5, a = -1, b = 1, t = 2 * (sqrt(1 - c0) + sqrt(1 + c0)))
}

families[["beta(p,q) density, p,q in 0.3-5"]] <- function() {
    p <- u(0.3, 5)
    q <- u(1, 5)
    P(f = function(x) dbeta(x, p, q), a = 0, b = 1, t = 1)
}

families[["log|x-c|"]] <- function() {
    c0 <- u(-0.9, 0.9)
    P(f = function(x) log(abs(x - c0)), a = -1, b = 1, t = (1 - c0) * log(1 - c0) + (1 + 
        c0) * log(1 + c0) - 2)
}

families[["|x-c|^(-1/4)"]] <- function() {
    c0 <- u(-0.9, 0.9)
    P(f = function(x) abs(x - c0)^-0.25, a = -1, b = 1, t = ((1 - c0)^0.75 + (1 + c0)^0.75)/0.75)
}

families[["two jumps"]] <- function() {
    c1 <- u(-0.9, 0)
    c2 <- u(0, 0.9)
    P(f = function(x) 1 + (x > c1) - 2 * (x > c2), a = -1, b = 1, t = 2 + (1 - c1) - 2 * 
        (1 - c2))
}

families[["damped cosine on (0,Inf)"]] <- function() {
    w <- u(0.5, 10)
    P(f = function(x) exp(-x) * cos(w * x), a = 0, b = Inf, t = 1/(1 + w^2))
}

families[["logistic density, real line"]] <- function() {
    m <- u(-5, 5)
    s <- lu(0.2, 4)
    P(f = function(x) dlogis(x, m, s), a = -Inf, b = Inf, t = 1)
}

families[["lognormal mean (0 to Inf)"]] <- function() {
    m <- u(-1, 1)
    s <- u(0.2, 1.5)
    P(f = function(x) x * dlnorm(x, m, s), a = 0, b = Inf, t = exp(m + s^2/2))
}

families[["normal mixture, real line"]] <- function() {
    m <- u(1, 8)
    s <- lu(0.1, 1)
    P(f = function(x) 0.5 * dnorm(x) + 0.5 * dnorm(x, m, s), a = -Inf, b = Inf, t = 1)
}

families[["truncated ramp max(x-c,0)"]] <- function() {
    c0 <- u(-0.9, 0.9)
    P(f = function(x) pmax(x - c0, 0), a = -1, b = 1, t = (1 - c0)^2/2)
}

families[["periodic exp(cos(wx))"]] <- function() {
    w <- 2 * pi * sample(1:15, 1)
    P(f = function(x) exp(cos(w * x)), a = 0, b = 1, t = besselI(1, 0))
}

families[["Laplace density, real line"]] <- function() {
    m <- u(-3, 3)
    s <- lu(0.3, 3)
    P(f = function(x) exp(-abs(x - m)/s)/(2 * s), a = -Inf, b = Inf, t = 1)
}

families[["rectified sine |sin(kx)|"]] <- function() {
    k <- u(3, 30)
    n <- floor(k/pi)
    P(f = function(x) abs(sin(k * x)), a = 0, b = 1, t = (2 * n + 1 - cos(k - n * pi))/k)
}

families[["staircase floor(kx)"]] <- function() {
    k <- u(2, 9)
    n <- floor(k)
    P(f = function(x) floor(k * x), a = 0, b = 1, t = (n * (n - 1)/2 + n * (k - n))/k)
}

families[["1/(1+(x/s)^4), real line"]] <- function() {
    s <- lu(0.2, 5)
    P(f = function(x) 1/(1 + (x/s)^4), a = -Inf, b = Inf, t = s * pi/sqrt(2))
}

families[["Weibull density (0 to Inf)"]] <- function() {
    k <- u(0.6, 5)
    s <- lu(0.3, 3)
    P(f = function(x) dweibull(x, k, s), a = 0, b = Inf, t = 1)
}

families[["steep sigmoid tanh(k(x-c))"]] <- function() {
    k <- lu(5, 300)
    c0 <- u(-0.8, 0.8)
    L <- function(z) abs(z) + log1p(exp(-2 * abs(z))) - log(2)
    P(f = function(x) 2 + tanh(k * (x - c0)), a = -1, b = 1, t = 4 + (L(k * (1 - c0)) - L(k * 
        (1 + c0)))/k)
}

families[["cusp |x-c|^(-1/3) + cos(x)"]] <- function() {
    c0 <- u(-0.9, 0.9)
    P(f = function(x) abs(x - c0)^(-1/3) + cos(x), a = -1, b = 1, t = 1.5 * ((1 - c0)^(2/3) + 
        (1 + c0)^(2/3)) + 2 * sin(1))
}

families[["chi-square upper tail"]] <- function() {
    v <- u(1, 20)
    q <- u(1, 40)
    P(f = function(x) dchisq(x, v), a = q, b = Inf, t = pchisq(q, v, lower.tail = FALSE))
}

families[["log-normal density (0 to Inf)"]] <- function() {
    m <- u(-2, 2)
    s <- u(0.15, 1.5)
    P(f = function(x) dlnorm(x, m, s), a = 0, b = Inf, t = 1)
}

families[["x^a log(x), a in -0.7 to 2"]] <- function() {
    a <- u(-0.7, 2)
    P(f = function(x) x^a * log(x), a = 0, b = 1, t = -1/(a + 1)^2)
}

families[["Gumbel density, line"]] <- function() {
    m <- u(-5, 5)
    s <- lu(0.2, 5)
    P(f = function(x) {
        z <- (x - m)/s
        exp(-z - exp(-z))/s
    }, a = -Inf, b = Inf, t = 1)
}

families[["inverse gamma density"]] <- function() {
    a <- u(0.3, 5)
    b <- lu(0.2, 5)
    P(f = function(x) ifelse(x > 0, exp(a * log(b) - lgamma(a) - (a + 1) * log(x) - b/x), 
        0), a = 0, b = Inf, t = 1)
}

families[["F density"]] <- function() {
    a <- u(1, 10)
    b <- u(1, 20)
    P(f = function(x) df(x, a, b), a = 0, b = Inf, t = 1)
}

families[["x^(p-1)/(1+x), (0,Inf)"]] <- function() {
    p <- u(0.05, 0.95)
    P(f = function(x) x^(p - 1)/(1 + x), a = 0, b = Inf, t = pi/sin(p * pi))
}

families[["log(1+x)x^(-1-a), (0,Inf)"]] <- function() {
    a <- u(0.1, 0.9)
    P(f = function(x) log1p(x) * x^(-1 - a), a = 0, b = Inf, t = pi/(a * sin(pi * a)))
}

families[["Pareto mean"]] <- function() {
    a <- u(1.05, 4)
    m <- lu(0.1, 10)
    P(f = function(x) x * a * m^a/x^(a + 1), a = m, b = Inf, t = a * m/(a - 1))
}

families[["erfc(x), (0,Inf)"]] <- function() {
    s <- lu(0.1, 10)
    P(f = function(x) 2 * pnorm(-x * s * sqrt(2)), a = 0, b = Inf, t = 1/(s * sqrt(pi)))
}

families[["sawtooth"]] <- function() {
    k <- u(1.5, 6)
    n <- floor(k)
    r <- k - n
    P(f = function(x) (k * x)%%1, a = 0, b = 1, t = (n/2 + r^2/2)/k)
}

families[["triangular density"]] <- function() {
    c0 <- u(0.05, 0.95)
    P(f = function(x) ifelse(x < c0, 2 * x/c0, 2 * (1 - x)/(1 - c0)), a = 0, b = 1, t = 1)
}

families[["max of two exponentials"]] <- function() {
    a <- u(0.5, 3)
    c0 <- u(0.2, 2)
    k <- exp(-a * c0 + 3 * a * c0)
    P(f = function(x) pmax(exp(-a * x), k * exp(-3 * a * x)), a = 0, b = Inf, t = k * (1 - 
        exp(-3 * a * c0))/(3 * a) + exp(-a * c0)/a)
}

families[["|x-c|^p sign, p -.9 to 2"]] <- function() {
    c0 <- u(-0.9, 0.9)
    p <- u(-0.9, 2)
    P(f = function(x) 3 * (x > c0) * abs(x - c0)^p + 1, a = -1, b = 1, t = 2 + 3 * (1 - c0)^(p + 
        1)/(p + 1))
}

families[["two narrow normals, line"]] <- function() {
    m1 <- u(-20, 20)
    m2 <- u(-20, 20)
    s1 <- lu(0.02, 1)
    s2 <- lu(0.02, 1)
    P(f = function(x) 0.3 * dnorm(x, m1, s1) + 0.7 * dnorm(x, m2, s2), a = -Inf, b = Inf, 
        t = 1)
}

families[["dnorm * polynomial, line"]] <- function() {
    m <- u(-2, 2)
    s <- lu(0.3, 3)
    P(f = function(x) (x^4 + x) * dnorm(x, m, s), a = -Inf, b = Inf, t = m^4 + 6 * m^2 * 
        s^2 + 3 * s^4 + m)
}

families[["Beta(.05-.5,.05-.5) density"]] <- function() {
    a <- u(0.05, 0.5)
    b <- u(0.05, 0.5)
    P(f = function(x) dbeta(x, a, b), a = 0, b = 1, t = 1)
}

families[["exp(k cos x), [-pi,pi]"]] <- function() {
    k <- u(0, 20)
    P(f = function(x) exp(k * cos(x) - k), a = -pi, b = pi, t = 2 * pi * besselI(k, 0, TRUE))
}

families[["skew-normal density, line"]] <- function() {
    al <- u(-10, 10)
    m <- u(-10, 10)
    s <- lu(0.1, 5)
    P(f = function(x) {
        z <- (x - m)/s
        2/s * dnorm(z) * pnorm(al * z)
    }, a = -Inf, b = Inf, t = 1)
}

families[["probit-normal E Phi(a+bZ)"]] <- function() {
    a <- u(-3, 3)
    b <- lu(0.1, 30)
    P(f = function(z) pnorm(a + b * z) * dnorm(z), a = -Inf, b = Inf, t = pnorm(a/sqrt(1 + 
        b^2)))
}

families[["x^a exp(-b x^2), (0,Inf)"]] <- function() {
    a <- u(-0.8, 4)
    b <- lu(0.01, 100)
    P(f = function(x) x^a * exp(-b * x^2), a = 0, b = Inf, t = gamma((a + 1)/2)/(2 * b^((a + 
        1)/2)))
}

families[["x^p log(x)^2, [0,1]"]] <- function() {
    p <- u(-0.9, 2)
    P(f = function(x) x^p * log(x)^2, a = 0, b = 1, t = 2/(p + 1)^3)
}

families[["indicator, width .01-.5"]] <- function() {
    w <- lu(0.01, 0.5)
    c1 <- u(0, 1 - w)
    c2 <- c1 + w
    P(f = function(x) as.numeric(x > c1 & x < c2), a = 0, b = 1, t = c2 - c1)
}

families[["exp(-k|x-c|), k 1-1000"]] <- function() {
    k <- lu(1, 1000)
    c0 <- u(0.05, 0.95)
    P(f = function(x) exp(-k * abs(x - c0)), a = 0, b = 1, t = (2 - exp(-k * c0) - exp(-k * 
        (1 - c0)))/k)
}

families[["logistic tail (q,Inf)"]] <- function() {
    q <- u(-10, 20)
    P(f = function(x) plogis(-x), a = q, b = Inf, t = log1p(exp(-q)))
}

families[["arcsine kernel"]] <- function() {
    L <- lu(0.1, 10)
    P(f = function(x) 1/sqrt(x * (L - x)), a = 0, b = L, t = pi)
}

families[["narrow likelihood, line"]] <- function() {
    m <- u(-3, 3)
    s <- lu(0.005, 0.05)
    P(f = function(x) dnorm(x, m, s) * dnorm(x), a = -Inf, b = Inf, t = dnorm(m, 0, sqrt(1 + 
        s^2)))
}

families[["sum of 3 kinks"]] <- function() {
    c1 <- u(-0.9, 0.9)
    c2 <- u(-0.9, 0.9)
    c3 <- u(-0.9, 0.9)
    g <- function(c) ((1 - c)^2 + (1 + c)^2)/2
    P(f = function(x) abs(x - c1) + 2 * abs(x - c2) + 0.5 * abs(x - c3), a = -1, b = 1, t = g(c1) + 
        2 * g(c2) + 0.5 * g(c3))
}

families[["Matern-type (1+r)e^-r, line"]] <- function() {
    m <- u(-5, 5)
    s <- lu(0.2, 5)
    P(f = function(x) {
        r <- abs(x - m)/s
        (1 + r) * exp(-r)
    }, a = -Inf, b = Inf, t = 4 * s)
}

families[["Bessel J0(kx), [0,1]..k 1-60"]] <- function() {
    k <- lu(1, 60)
    P(function(t) cos(k * sin(pi * t)) + 1, 0, 1, besselJ(k, 0) + 1)
}

families[["polynomial, degree 1-20"]] <- function() {
    n <- 1L + floor(u(0, 20))
    cf <- runif(n + 1)
    P(function(x) {
        s <- 0
        for (j in n:0) s <- s * x + cf[j + 1]
        s
    }, 0, 2, sum(cf * 2^(1:(n + 1))/(1:(n + 1))))
}

families[["1/(1+x)^p, [0,b]"]] <- function() {
    p <- u(1.1, 6)
    b <- lu(0.1, 1000)
    P(function(x) (1 + x)^-p, 0, b, (1 - (1 + b)^(1 - p))/(p - 1))
}

families[["log(1+kx)"]] <- function() {
    k <- lu(0.1, 10000)
    P(function(x) log1p(k * x), 0, 1, ((1 + k) * log1p(k) - k)/k)
}

families[["gamma pdf shape .3-10, [0,q]"]] <- function() {
    a <- u(0.3, 10)
    q <- u(0.5, 15)
    P(function(x) dgamma(x, a), 0, q, pgamma(q, a))
}

families[["Weibull pdf shape .4-6"]] <- function() {
    a <- u(0.4, 6)
    q <- u(0.3, 3)
    P(function(x) dweibull(x, a), 0, q, pweibull(q, a))
}

families[["lognormal pdf, [0,q]"]] <- function() {
    s <- u(0.1, 2)
    q <- lu(0.5, 20)
    P(function(x) dlnorm(x, 0, s), 0, q, plnorm(q, 0, s))
}

families[["t pdf, [-b,b]"]] <- function() {
    v <- u(0.5, 20)
    b <- lu(0.5, 200)
    P(function(x) dt(x, v), -b, b, 1 - 2 * pt(-b, v))
}

families[["damped wave e^-ax sin^2(bx)"]] <- function() {
    a <- u(0.1, 10)
    b <- lu(1, 150)
    P(function(x) exp(-a * x) * sin(b * x)^2, 0, 1, {
        g <- function(c) Re((exp(-a + (0+1i) * c) - 1)/(-a + (0+1i) * c))
        (g(0) - g(2 * b))/2
    })
}

families[["two normals .003-.1, [0,1]"]] <- function() {
    m1 <- u(0.1, 0.9)
    m2 <- u(0.1, 0.9)
    s1 <- lu(0.003, 0.1)
    s2 <- lu(0.003, 0.1)
    P(function(x) 0.5 * dnorm(x, m1, s1) + 0.5 * dnorm(x, m2, s2), 0, 1, 0.5 * (pnorm(1, 
        m1, s1) - pnorm(0, m1, s1)) + 0.5 * (pnorm(1, m2, s2) - pnorm(0, m2, s2)))
}

families[["piecewise hazard, 1 jump"]] <- function() {
    a <- u(0.2, 3)
    b <- u(0.2, 3)
    c0 <- u(0.1, 0.9)
    P(function(x) ifelse(x < c0, a * exp(-a * x), b * exp(-a * c0 - b * (x - c0))), 0, 1, 
        1 - exp(-a * c0 - b * (1 - c0)))
}

families[["sqrt(x(1-x)) power, p .2-2"]] <- function() {
    p <- u(0.2, 2)
    P(function(x) (x * (1 - x))^p, 0, 1, beta(p + 1, p + 1))
}

families[["noncentral bump exp(-(x-m)^4/s)"]] <- function() {
    s <- lu(0.05, 2)
    P(function(x) exp(-(x/s)^4), 0, 2, {
        q <- (2/s)^4
        s * gamma(1.25) * pgamma(q, 0.25)
    })
}

families[["rational 1/(x^2+a^2)^2"]] <- function() {
    a <- lu(0.01, 3)
    P(function(x) 1/(x^2 + a^2)^2, 0, 1, 1/(2 * a^2 * (1 + a^2)) + atan(1/a)/(2 * a^3))
}

families[["x exp(-kx)"]] <- function() {
    k <- lu(0.5, 500)
    P(function(x) x * exp(-k * x), 0, 1, (1 - exp(-k) * (1 + k))/k^2)
}

families[["Gumbel pdf on [-a,b]"]] <- function() {
    a <- u(1, 4)
    b <- u(1, 20)
    P(function(x) exp(-x - exp(-x)), -a, b, exp(-exp(-b)) - exp(-exp(a)))
}

families[["logistic pdf wide [-b,b]"]] <- function() {
    b <- lu(2, 500)
    m <- u(-0.8, 0.8) * b
    P(function(x) dlogis(x, m), -b, b, plogis(b, m) - plogis(-b, m))
}

families[["log(x+a)"]] <- function() {
    a <- lu(1e-06, 1)
    P(function(x) log(x + a) + 20, 0, 1, (1 + a) * log1p(a) - a * log(a) - 1 + 20)
}

families[["sqrt(x+a)"]] <- function() {
    a <- lu(1e-06, 1)
    P(function(x) sqrt(x + a), 0, 1, 2/3 * ((1 + a)^1.5 - a^1.5))
}

families[["chirp 1+x cos(kx^2)"]] <- function() {
    k <- lu(1, 500)
    P(function(x) 1 + x * cos(k * x^2), 0, 1, 1 + sin(k)/(2 * k))
}

families[["F pdf on [0,q]"]] <- function() {
    a <- u(1, 10)
    b <- u(1, 20)
    q <- u(0.5, 10)
    P(function(x) df(x, a, b), 0, q, pf(q, a, b))
}

families[["mixed: exp + |x-c| on [0,1]"]] <- function() {
    c0 <- u(0.05, 0.95)
    k <- u(0.1, 5)
    P(function(x) exp(-k * x) + abs(x - c0), 0, 1, -expm1(-k)/k + (c0^2 + (1 - c0)^2)/2)
}

