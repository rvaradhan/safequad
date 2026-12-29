## Parameters of the test problems; no routine is called here.
set.seed(20261229)
n.genz1 <- 40
n.quadpack <- 40
n.genz2 <- 30
levels <- c(5, 50, 500)
genz <- c("oscillatory", "product", "corner", "gaussian", "c0", "discontinuous")
alpha.range <- list(f1 = c(-0.9, 2.6), f2 = c(0, 20), f3 = c(0, 10), f7 = c(-0.8, 2.1), f8 = c(-0.8, 2.1),
                    f9 = c(1, 20), f10 = c(0.1, 2), f11 = c(0.1, 2), f12 = c(0, 9), f13 = c(0, 8),
                    f15 = c(0, 5), f16 = c(0.1, 1.9))
g1 <- expand.grid(draw = seq_len(n.genz1), a1 = levels, family = genz, stringsAsFactors = FALSE)
one <- data.frame(dim = 1, set = "genz", family = g1$family, level = g1$a1, a1 = g1$a1, a2 = NA,
                  u1 = runif(nrow(g1)), u2 = NA, alpha = NA)
alpha <- unlist(lapply(alpha.range, function(r) runif(n.quadpack, r[1], r[2])))
book <- data.frame(dim = 1, set = "quadpack", family = rep(names(alpha.range), each = n.quadpack), level = NA,
                   a1 = NA, a2 = NA, u1 = NA, u2 = NA, alpha = alpha)
g2 <- expand.grid(draw = seq_len(n.genz2), total = levels, family = genz, stringsAsFactors = FALSE)
split <- matrix(runif(2 * nrow(g2)), ncol = 2)
split <- split / rowSums(split)
two <- data.frame(dim = 2, set = "genz", family = g2$family, level = g2$total, a1 = g2$total * split[, 1],
                  a2 = g2$total * split[, 2], u1 = runif(nrow(g2)), u2 = runif(nrow(g2)), alpha = NA)
all <- rbind(one, book, two)
all$id <- seq_len(nrow(all))
for (v in c("a1", "a2", "u1", "u2", "alpha")) all[[v]] <- ifelse(is.na(all[[v]]), NA, sprintf("%.17g", all[[v]]))
write.csv(all, "problems.csv", row.names = FALSE, na = "")
cat(nrow(all), "problems\n")
