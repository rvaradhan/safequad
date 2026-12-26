## Tests how often safequad2d() misses a narrow feature without a message.
## Run it from the folder that contains it: source("compare_2d.R")
## The diagonal ridge is slow; reduce n.random or remove it from 'selected'.

library(safequad)
source("features_2d.R")

## settings
seed <- 1
n.random <- 20
selected <- c("round peak sd 1/500", "round peak sd 1/1000", "round peak sd 1/2000",
              "ridge y=c, sd 1/3000", "ridge x=c, sd 1/3000", "small jump .001",
              "plane: corr .99, far")
wrong <- 1e-6

set.seed(seed)
for (name in selected) {
    result <- replicate(n.random, {
        z <- features[[name]]()
        time <- system.time(r <- safequad2d(z[[1]], z[[2]], z[[3]], stop.on.error = FALSE))
        c(ok = r$message == "OK", error = abs(r$value / z[[4]] - 1),
          evaluations = r$evaluations, seconds = time[["elapsed"]])
    })
    silent <- result["ok", ] == 1 & result["error", ] > wrong
    cat(sprintf("%-24s silently wrong %3.0f%%, flagged %3.0f%%, median evaluations %8.0f, %.2f s\n",
                name, 100 * mean(silent), 100 * mean(result["ok", ] == 0),
                median(result["evaluations", ]), mean(result["seconds", ])))
}
