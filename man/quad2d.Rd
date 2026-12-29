\name{safequad2d}
\alias{safequad2d}
\title{Integration of a Function of Two Variables}
\description{
  Integrates a function of two variables over a rectangle, or over a region whose
  limits for \code{y} depend on \code{x}. Smooth functions are integrated directly,
  and all others by nested calls of \code{\link{safequad1d}}.
}
\usage{
safequad2d(f, xlim, ylim, \dots, rel.tol = 1e-8, abs.tol = 0,
           inner.tol = rel.tol / 100, scan = 150L, max.eval = 2e5,
           max.total = 1e9, tiny = 1e-290, depth = 0.3, log.f = FALSE,
           stop.on.error = TRUE)
}
\arguments{
  \item{f}{a function of \code{x} and \code{y}. It is called with two vectors of
    the same length and must return a vector of that length.}
  \item{xlim}{the two limits of \code{x}. They can be infinite.}
  \item{ylim}{the two limits of \code{y}, or a function that returns them for a
    single value of \code{x}. They can be infinite.}
  \item{\dots}{further arguments for \code{f}.}
  \item{rel.tol, abs.tol}{relative and absolute accuracy requested. The result is
    accepted when either is met. A relative tolerance below
    \code{50 * .Machine$double.eps} is treated as that value.}
  \item{inner.tol}{relative accuracy of the inner integrals. It must be smaller
    than \code{rel.tol}, because their errors look like noise to the outer
    integral.}
  \item{scan}{number of points used in each direction to look for narrow peaks,
    see \code{\link{safequad1d}}. With \code{scan = 30}, a smooth function on a
    rectangle needs about 1100 evaluations in place of 19000, but narrow peaks
    are more easily missed.}
  \item{max.eval}{largest number of points in each inner integral, and of inner
    integrals.}
  \item{max.total}{the approximate maximum of the total number of evaluations of
    \code{f}. When it is reached, the outer integral ends, and the message of the
    result says so. The first points of the outer and inner integrals are always
    evaluated, which takes 0.1 to 0.5 million evaluations with the default
    \code{scan}. A first stage is not started if its smallest number of
    evaluations exceeds \code{max.total}.}
  \item{tiny}{problems of inner integrals whose absolute value is not larger than
    this number are ignored.}
  \item{depth}{limits how close to an end of the range of \code{x}, or how far out,
    inner integrals are computed: the smallest distance is about
    \code{exp(-345 * depth)} and the largest \code{exp(345 * depth)}. At more
    extreme values \code{f} itself often underflows or overflows.}
  \item{log.f}{logical. If true, \code{f} returns the natural logarithm of the
    integrand, and the result is the logarithm of the integral. See
    \sQuote{Details}.}
  \item{stop.on.error}{logical. If true, a divergent integral gives an error and
    other problems give a warning.}
}
\details{
  If the region is finite and \code{scan} is at least 100, a grid of 39 by 39
  Chebyshev points, or of 79 by 79, is tried first. If it is sufficient, the
  function is also evaluated at the points of a hexagonal lattice, 17466 for the
  default \code{scan}, and at some points very close to the edges. These values
  are compared with the polynomial through the values on the grid. If they agree,
  the integral of the polynomial is the result, and the mean difference gives the
  error estimate. A hexagonal lattice covers a region with the fewest points for a
  given largest gap.

  If a limit is infinite and \code{scan} is at least 30, the double-exponential
  rule of \code{\link{safequad1d}} is first applied in both directions at once,
  with up to 225 points in each direction. The result is accepted only if the rule
  has converged, the integrand is smooth, and the part beyond the points is
  negligible. The function is then also evaluated at the points of a search for
  hidden features, about 70000 for the default \code{scan}. These points lie on
  rings around the main part of the integrand. Their spacing is constant within 4.5
  times the scale of the main part and grows in proportion to the distance from its
  center farther out. Far from the main part the background is practically zero,
  so that a point reveals a narrow peak by its tail, from a distance that is
  proportional to the distance of the peak from the center. A value that is clearly
  larger than its neighbors is followed uphill to the nearest maximum, and the
  maximum must agree with the rule. A smooth integrand then needs about 75000 to
  120000 evaluations, in place of 0.2 to 2 million with nested integrals. In tests
  with a narrow peak inside or far from a broad density, this search missed about
  as many peaks as nested integrals, or fewer. The number of search points is
  proportional to the square of \code{scan}. With \code{scan = 30} a smooth
  integrand needs about 16000 to 55000 evaluations, but narrow peaks are missed
  much more often.

  In all other cases the integrals are nested, and the inner integral is over
  \code{y}. If a search found a hidden feature, the ranges are split there. The
  number of evaluations is the product of the numbers for the two directions, so
  the cost can be large: in our tests, some correct results needed several hundred
  million evaluations. Use \code{max.total} to limit the cost. The following often
  helps.
  \itemize{
    \item Put edges, kinks and jumps into the limits. For a disk, use
      \code{ylim = function(x) c(-1, 1) * sqrt(1 - x^2)} and not an indicator
      function.
    \item If \code{f} is smooth but expensive, use \code{scan = 30}.
    \item Transform a density with a distant or narrow peak to its center and
      scale. If the inner integral is zero for many values of \code{x}, each of
      them needs an extra search.
  }
  A narrow peak or ridge on top of a visible background can be missed, and the
  result is then wrong without a message. In tests on a square with the default
  \code{scan}, this happened for about 1 in 30 round peaks with a standard
  deviation of 1/1000 of the range, for 1 in 4 with 1/2000, and for most with
  1/4000. On infinite ranges, a second peak that is much narrower than the first
  is often missed.

  A peak that is found can still have an error estimate that is too small, because
  some inner integrals see only a faint part of it. In a test with a standard
  deviation of 1/400 of the range, the relative error was \code{4e-7} and the
  estimate \code{1e-9}.

  With \code{log.f = TRUE}, the mode of the integrand is located first. The
  variables are then centered at the mode, and they are scaled and tilted according to the
  curvature of the logarithm there, so that the integrand resembles a standard
  normal density. This is useful for likelihoods and posterior densities that are
  too small to be represented, that have a narrow or distant peak, or whose
  variables are strongly correlated. If the integrand has several modes, the largest one that was found is used,
  and the usual search looks for the others. If the mode is at an edge of
  the region, the variables are not changed. The component \code{abs.error} is the
  error of the logarithm, \code{abs.tol} must be 0, and the limits must be
  increasing. See also \code{\link{safequad1d}}.

  Do not use \code{scan = 0}. A peak can then be missed at some values of
  \code{x}, and the result can be wrong without a message.
}
\value{
  An object of class \code{"safequad"}. The component \code{abs.error} is the
  estimated error of the outer integral plus the estimated errors of the inner
  integrals, integrated over \code{x}. The components \code{evaluations} and
  \code{calls} count the evaluations of \code{f}, and \code{points} has the
  positions at which the range of \code{x} was split.
}
\seealso{\code{\link{safequad1d}}}
\examples{
## the exact value is 1.3179021514544
safequad2d(function(x, y) exp(x * y), c(0, 1), c(0, 1))
safequad2d(function(x, y) exp(x * y), c(0, 1), c(0, 1), scan = 30)

## a triangle; the exact value is 1/24
safequad2d(function(x, y) x * y, c(0, 1), function(x) c(0, 1 - x))

## probability that both components of a bivariate normal are positive
rho <- 0.7
dbvn <- function(x, y) {
  exp(-(x^2 - 2 * rho * x * y + y^2) / (2 * (1 - rho^2))) /
    (2 * pi * sqrt(1 - rho^2))
}
safequad2d(dbvn, c(0, Inf), c(0, Inf))
0.25 + asin(rho) / (2 * pi)

## the marginal likelihood of 10000 normal observations with unknown
## mean and standard deviation, on the log scale
n <- 10000
log.post <- function(mu, sigma) {
  -n / 2 * log(2 * pi * sigma^2) -
    (4 * (n - 1) + n * (3 - mu)^2) / (2 * sigma^2) +
    dnorm(mu, 0, 10, log = TRUE) + dexp(sigma, 1, log = TRUE)
}
safequad2d(log.post, c(-Inf, Inf), c(0, Inf), log.f = TRUE)

## a singularity at a corner; the exact value is 2 * log(1 + sqrt(2))
safequad2d(function(x, y) 1 / sqrt(x^2 + y^2), c(0, 1), c(0, 1))
}
\keyword{math}
