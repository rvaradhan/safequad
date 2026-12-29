## Scoring by the rules of PROTOCOL.md. Usage, in this folder: Rscript score.R
severe <- 1e-6
rel.tol <- 1e-8
factor <- 10
rounding <- 1e-14
left.out <- "integral2"   # see README.md
files <- c("results_1d.csv", "results_2d.csv")
r <- do.call(rbind, lapply(seq_along(files), function(k) cbind(dim = k, read.csv(files[k]))))
r <- r[!(r$routine %in% left.out), ]
r$actual <- abs(r$value - r$exact)
r$relative <- r$actual / abs(r$exact)
r$silent <- r$ok & !(r$relative <= severe)
r$too.small <- r$ok & !(r$actual <= factor * r$reported + rounding * r$size)
r$flagged <- !r$ok
r$unnecessary.flag <- r$flagged & is.finite(r$relative) & r$relative < rel.tol
r$accurate <- is.finite(r$relative) & r$relative <= rel.tol
scores <- c("silent", "too.small", "flagged", "unnecessary.flag", "accurate")
options(width = 120)
for (k in seq_along(files)) {
  d <- r[r$dim == k, ]
  shown <- sapply(scores, function(v) tapply(d[[v]], d$routine, sum))
  shown <- cbind(n = c(table(d$routine)), shown, median.evaluations = tapply(d$evals, d$routine, median))
  cat("\nDimension", k, "\n")
  print(shown)
}
