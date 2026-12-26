## Families of random two-dimensional integrals with a hidden or narrow feature.
## Each function returns the integrand, the limits of x, the limits of y, and the
## exact value.

split <- 2^26

u <- function(a, b) a + (b - a) * (floor(runif(1) * split) + runif(1))/split

lu <- function(a, b) 10^u(log10(a), log10(b))

U <- c(0, 1)

R <- c(-Inf, Inf)

rot <- function(m, s, th) function(x, y) {
    p <- (cos(th) * (x - m[1]) + sin(th) * (y - m[2]))/s[1]
    q <- (-sin(th) * (x - m[1]) + cos(th) * (y - m[2]))/s[2]
    exp(-(p^2 + q^2)/2)/(2 * pi * prod(s))
}

bg <- function(x, y) exp(x * y)

B0 <- 1.3179021514544038

pk <- function(s1, s2 = s1, w = 1) function() {
    m <- c(u(0.12, 0.88), u(0.12, 0.88))
    th <- u(0, pi)
    g <- rot(m, c(s1, s2), th)
    list(function(x, y) bg(x, y) + w * g(x, y), U, U, B0 + w)
}

features <- list()

features[["round peak sd 1/500"]] <- pk(1/500)

features[["round peak sd 1/1000"]] <- pk(1/1000)

features[["round peak sd 1/1500"]] <- pk(1/1500)

features[["round peak sd 1/2000"]] <- pk(1/2000)

features[["round peak sd 1/4000"]] <- pk(1/4000)

features[["faint (1e-3) sd 1/1000"]] <- pk(1/1000, w = 0.001)

features[["tilted 1/100 x 1/2000"]] <- pk(1/100, 1/2000)

features[["tilted 1/50 x 1/5000"]] <- pk(1/50, 1/5000)

features[["ridge y=c, sd 1/3000"]] <- function() {
    k <- u(0.05, 0.95)
    list(function(x, y) bg(x, y) + dnorm(y, k, 1/3000), U, U, B0 + 1)
}

features[["ridge x=c, sd 1/3000"]] <- function() {
    k <- u(0.05, 0.95)
    list(function(x, y) bg(x, y) + dnorm(x, k, 1/3000), U, U, B0 + 1)
}

features[["diagonal ridge 1/3000"]] <- function() {
    k <- u(-0.3, 0.3)
    s <- 1/3000
    list(function(x, y) bg(x, y) + dnorm(y - 0.5 - 0.5 * (x - 0.5) - k * 0.5, 0, s), U, U, 
        B0 + 1)
}

features[["small jump .001"]] <- function() {
    k <- u(0.1, 0.9)
    list(function(x, y) bg(x, y) + 0.001 * (y > k), U, U, B0 + 0.001 * (1 - k))
}

features[["plane: 2 normals"]] <- function() {
    m <- lapply(1:2, function(i) c(u(-60, 60), u(-60, 60)))
    s <- c(lu(0.05, 5), lu(0.05, 5))
    g1 <- rot(m[[1]], c(s[1], s[1]), 0)
    g2 <- rot(m[[2]], c(s[2], s[2]), 0)
    list(function(x, y) 0.5 * g1(x, y) + 0.5 * g2(x, y), R, R, 1)
}

features[["plane: corr .99, far"]] <- function() {
    m <- c(lu(1, 300), lu(1, 300))
    s <- lu(0.1, 10)
    th <- u(0, pi)
    list(rot(m, c(s, s * 0.07), th), R, R, 1)
}

features[["plane: narrow in y"]] <- function() {
    m <- c(u(-20, 20), u(-200, 200))
    s <- lu(0.005, 1)
    list(function(x, y) dnorm(x, m[1], 2) * dnorm(y, m[2], s), R, R, 1)
}

features[["plane: moving ridge"]] <- function() {
    b <- u(-30, 30)
    s <- lu(0.01, 1)
    k <- u(-100, 100)
    list(function(x, y) dnorm(x) * dnorm(y, k + b * x, s), R, R, 1)
}

features[["plane: 2 narrow normals"]] <- function() {
    m <- lapply(1:2, function(i) c(u(-60, 60), u(-60, 60)))
    s <- c(lu(0.003, 0.3), lu(0.003, 0.3))
    g1 <- rot(m[[1]], c(s[1], s[1]), 0)
    g2 <- rot(m[[2]], c(s[2], s[2]), 0)
    list(function(x, y) 0.5 * g1(x, y) + 0.5 * g2(x, y), R, R, 1)
}

features[["plane: wide + narrow"]] <- function() {
    m <- c(u(-60, 60), u(-60, 60))
    s <- lu(0.003, 0.3)
    g2 <- rot(m, c(s, s), 0)
    list(function(x, y) 0.5 * dnorm(x, 0, 2) * dnorm(y, 0, 2) + 0.5 * g2(x, y), R, R, 1)
}

features[["plane: wide x, thin y"]] <- function() {
    m <- c(u(-20, 20), u(-500, 500))
    s <- lu(5e-04, 0.05)
    list(function(x, y) dnorm(x, m[1], 3) * dnorm(y, m[2], s), R, R, 1)
}

