# safequad

[![R-CMD-check](https://github.com/rvaradhan/safequad/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/rvaradhan/safequad/actions/workflows/R-CMD-check.yaml)

Numerical integration in R for functions of one or two variables, over finite or
infinite ranges.

Any integration routine sees the integrand only at a finite number of points, so it can
miss an important feature and report a wrong value without a warning. `safequad` is
designed to make such silently wrong results less common. It looks for narrow peaks,
kinks, jumps, singularities and divergence before it reports success, and it gives a
cautious estimate of the error.

## Installation

```r
# install.packages("remotes")
remotes::install_github("rvaradhan/safequad")
```

The package contains C code, so [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
is needed on Windows. To install the vignette as well, use

```r
install.packages(c("cubature", "knitr", "rmarkdown"))
remotes::install_github("rvaradhan/safequad", build_vignettes = TRUE)
vignette("safequad")
```

## Examples

The exact value of this integral is 0.5.

```r
library(safequad)

integrate(dnorm, 0, 20000)
#> 0 with absolute error < 0

safequad1d(dnorm, 0, 20000)
#> 0.5 with estimated error 6.9e-16 (718 evaluations)
```

A divergent integral is reported as such:

```r
safequad1d(function(x) 1/x, 0, 1, stop.on.error = FALSE)
#> Inf with estimated error Inf (323 evaluations)
#> Note: the integral is probably divergent
```

In two dimensions, with exact value 2π:

```r
f <- function(x, y) exp(-(x^2 + y^2) / 2)
safequad2d(f, c(-Inf, Inf), c(-Inf, Inf))
#> 6.283185 with estimated error 2.3e-08 (83,390 evaluations)
```

A likelihood can be given on the log scale. The modes are then located automatically,
and the result is the logarithm of the integral. Here the likelihood itself is too small
for double precision; the exact value is `lbeta(30001, 20001)`, which is -33655.7879.

```r
loglik <- function(p) 30000 * log(p) + 20000 * log(1 - p)
safequad1d(loglik, 0, 1, log.f = TRUE)
#> log of the integral: -33655.79 with estimated error 2e-11 (956 evaluations)
```

## Limitations

No method that uses finitely many points can guarantee a correct result, and `safequad`
can also be silently wrong, for example when a peak is extremely narrow. The positions of
known difficulties can be given with the argument `points`. The additional search also
needs more evaluations of the integrand than `integrate()` usually does. For more than two
variables, or for integrands that are vectors, we recommend the package
[cubature](https://CRAN.R-project.org/package=cubature).

## Contents of the repository

- The R package is at the top level (`R`, `src`, `man`, `tests`, `vignettes`).
- `docs/safequad_vignette.html` is the vignette "Reliable Quadrature Using safequad" as a
  web page. Download it and open it in a browser. `docs/safequad_vignette.pdf` is the same
  document as a PDF file, which GitHub can display.
- `comparisons` contains the scripts that compare `safequad` with `integrate()` and
  `cubature`. They are not part of the installed package. For example,
  `source("compare_1d.R")` in that folder reproduces the comparison on 16,400
  one-dimensional integrals that is reported in the vignette. The folder
  `published_families` has a separate test with 1,740 integrals from published families.
  The folder `python_octave` compares `safequad` with routines in Python and Octave on the
  same 1,740 integrals.

## License

GPL (>= 2)
