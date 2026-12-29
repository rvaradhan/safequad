\name{safequad1d}
\alias{safequad1d}
\alias{print.safequad}
\title{Safeguarded Integration of One-Dimensional Functions}
\description{
  Integrates a function of one variable over a finite or infinite range. The
  reported error is a cautious estimate of the actual error. Divergent
  integrals are detected, and peaks, kinks, jumps and singularities inside the
  range are located automatically.
}
\usage{
safequad1d(f, lower, upper, \dots, rel.tol = 1e-8, abs.tol = 0,
           points = NULL, scan = 150L, max.eval = 2e5,
           log.f = FALSE, stop.on.error = TRUE)
\method{print}{safequad}(x, digits = getOption("digits"), \dots)
}
\arguments{
  \item{f}{a function that takes a numeric vector and returns a numeric or
    logical vector of the same length. Each value must depend only on the
    corresponding element of the input.}
  \item{lower, upper}{the limits of integration. They can be infinite and can
    be given in either order.}
  \item{\dots}{additional arguments passed to \code{f}, or unused in the
    \code{print} method.}
  \item{rel.tol, abs.tol}{relative and absolute accuracy requested. The result
    is accepted when either is met. A relative tolerance below
    \code{50 * .Machine$double.eps} is treated as that value.}
  \item{points}{optional positions inside the range where the integrand has a
    narrow peak, a kink, a jump or a singularity.}
  \item{scan}{number of points used to look for narrow peaks (per side for the
    whole real line). On a finite range these points also integrate \code{f} if
    it is smooth. Use a larger number to find narrower peaks and 0 to skip this
    stage. The largest value is 1024.}
  \item{max.eval}{the approximate maximum number of function evaluations.}
  \item{log.f}{logical. If true, \code{f} returns the natural logarithm of the
    integrand, and the result is the logarithm of the integral. See
    \sQuote{Details}.}
  \item{stop.on.error}{logical. If true, an integral that is divergent, or too
    close to divergent to decide, gives an error
    and other problems give a warning. If false, problems are described in the
    component \code{message} only.}
  \item{x}{an object of class \code{"safequad"}.}
  \item{digits}{number of digits to print.}
}
\details{
  \code{safequad1d} is safeguarded: it warns when a result may be unreliable. This
  is the case if the integral is probably divergent, if the requested accuracy
  was not reached, or if nothing but zeros was found. No method that uses
  finitely many points can guarantee a correct result. The paragraph
  \dQuote{Peaks that can be missed without a message} describes the known
  exceptions.

  On a finite range without \code{points}, the first stage is a rule of
  Clenshaw-Curtis type. It uses about \code{1.15 * scan} Chebyshev points,
  stretched so that they are almost evenly spaced (Kosloff and Tal-Ezer, 1993).
  The decay of the Chebyshev coefficients shows whether the integrand is smooth
  and how large the error is. If the integrand is smooth, the result is
  accepted. If the decay shows that more points will be enough, the number of
  points is doubled. Otherwise, and on infinite ranges, the method described
  next is used, and the values already computed are kept to look for peaks.

  The range is mapped to the real line by a double-exponential change of
  variable, and the trapezoidal rule is applied with successively halved steps
  (Takahasi and Mori, 1974). All points that are needed at one stage are passed
  to \code{f} in a single call.

  When a step is halved, the new values are compared with values interpolated
  from the old ones. A concentrated discrepancy indicates a difficult point.
  This point is located by zooming in, and the range is split there.

  Near each end of the range, and on each side of each split point, the
  integrand is described by a simple model. The model supplies the contribution
  of the part that is not sampled and shows whether it is finite. The two ends
  are examined separately, so that two divergent parts cannot cancel. For
  example, the mean of a Cauchy distribution is reported as divergent.

  If the integrand is zero at all or nearly all of these points, one extra
  search with about 8000 to 15000 points is made. If this finds nothing either,
  the value 0 is returned and \code{message} says so. This also happens if the
  integral really is 0 because \code{f} is 0 everywhere. With \code{scan = 0}
  the extra search is not made.

  No method that uses a finite set of points can find a peak if the integrand
  is exactly zero, or constant, at all of the points. On a finite range the
  scan finds a peak that is visible over more than about \code{1/scan} of the
  range. If \code{f} has the same value at all points, up to four times as many
  points are used.

  \bold{Number of evaluations.} A simple smooth function on a finite range often
  needs only 20 to 30 points for an accurate result, but \code{safequad1d} uses at
  least 177 by default. The additional evaluations do not make the error estimate smaller;
  they make it more trustworthy, by reducing the chance that a feature of the
  integrand has been missed. If \code{f} is known to be smooth and is expensive,
  \code{scan = 30} reduces this minimum to 33. If the position of a narrow peak is
  known, \code{points} is more effective than additional evaluations.

  \bold{Peaks that can be missed without a message.} The extra search is made
  only if nothing at all was found. If the integrand has a visible part and, in
  addition, a second peak that is very narrow or far away, the second peak can be
  missed and \code{message} is still \code{"OK"}. The same holds for a narrow
  peak on top of a smooth or constant function. In tests with a normal density added to a
  smooth function of similar integral, all peaks were found if their standard
  deviation was at least 1/1000 of the range, about half at 1/3000, and few at
  1/10000. Peaks that contribute little to the integral are missed more often:
  with a weight of 1/1000, about a third were missed at 1/1000 of the range. A
  thin layer at a finite end, as in \code{1 + a * exp(-a * x)}, is found if its
  width is at least about \code{1e-9} of the range with the default \code{scan} (\code{1e-8} at an end that
  is not 0). If such peaks
  are possible, supply their positions in \code{points} or increase
  \code{scan}.

  At an end of the range that is not 0, such as \code{pi/2}, the distance from
  the end is limited by the rounding of the end point. If the integrand behaves
  there almost like a simple pole, the integral cannot be classified. It is then
  reported as divergent or too close to divergent to decide, with value
  \code{NaN}. If the position of a very narrow peak is known, supply it in
  \code{points}.

  \bold{Reported error.} The reported error is usually larger than the actual error.
  It can be too small if a feature of the integrand has been missed, as described
  above.
  In tests with 16400 random integrals from 82 families, which were used to develop
  the package, the median ratio was about 40, and the reported error was too small
  in 0.2\% of the cases. The ratio can be much larger on infinite ranges and if the
  range was split at a kink or a jump. The double-exponential rule then converges
  so fast that the result is already more accurate than the comparison with the
  previous steps can show. A smaller \code{rel.tol} usually reduces the reported
  error at the cost of one more step.

  \bold{Integrands on the log scale.} The likelihood of a large sample is often too
  small to be represented, and it is negligible except in a very narrow range. With
  \code{log.f = TRUE}, the function \code{f} returns the logarithm of the integrand.
  The modes are located first. The logarithm slopes towards a mode also where the
  integrand itself is 0 in double precision, so that a single peak is found
  easily, however narrow or distant it is. The range is then split at narrow modes,
  and the integrand is divided by its largest value. On an infinite range the
  largest mode is also moved to 0, and its width becomes the unit, so that the mode
  can have any position and scale that can be represented. The component \code{value} is the logarithm of the
  integral, and \code{abs.error} is the error of this logarithm. The tolerance
  \code{rel.tol} still refers to the integral, \code{abs.tol} must be 0, and
  \code{lower} must be smaller than \code{upper}. If the logarithm is of the order of
  \code{1e8} or larger, its rounding error alone exceeds the default tolerance, and
  a larger \code{rel.tol} is needed. The same holds if a mode is narrower than about
  \code{1e-8} of its distance from 0, because the points near it are then rounded
  noticeably.

  If the integrand has several modes, the logarithm slopes towards the mode that
  dominates at each point. A second mode that is much narrower than the first is
  therefore visible only very close to it, and it can be missed without a message,
  also when it is far away. In tests with two normal densities that were 8 to 40
  standard deviations of the broad one apart, the narrow one was always found if its
  standard deviation was at least 0.03 of the other, and never below 0.001. Supply
  the positions of such modes in \code{points}. For a smooth integrand of ordinary
  size the search is not needed.

  The argument is not called \code{log} because many density functions have an
  argument of that name, which can be passed through \code{\dots}, as in the example
  below.

  \bold{Relation to \code{integrate}.} The function \code{\link{integrate}} is based on
  QUADPACK (Piessens et al., 1983). It applies Gauss-Kronrod rules, repeatedly
  halves the interval with the largest estimated error, and extrapolates the
  results. It needs fewer evaluations for a simple smooth function. The function
  \code{safequad1d} uses different rules, splits the range at the difficult points
  themselves, and makes a separate search for hidden features. The vignette
  \dQuote{Reliable Quadrature Using safequad} compares the routines.

  Integrals of functions that oscillate and decay slowly, such as
  \code{sin(x)/x} on \code{(0, Inf)}, are not computed. They are reported in
  \code{message}.
}
\value{
  A list of class \code{"safequad"} with components
  \item{value}{the estimate of the integral, or of its logarithm if \code{log.f} is
    true. It is \code{Inf}, \code{-Inf} or
    \code{NaN} if the integral is probably divergent.}
  \item{abs.error}{a cautious estimate of the actual absolute error, see
    \sQuote{Details}.}
  \item{message}{\code{"OK"} or a description of the problem. It is never
    \code{"OK"} if \code{abs.error} exceeds the requested tolerance. If the
    value cannot be distinguished from 0, the relative tolerance refers to the
    integral of the absolute value of \code{f}.}
  \item{evaluations}{the number of points at which \code{f} was evaluated.}
  \item{calls}{the number of calls to \code{f}.}
  \item{points}{the positions at which the range was split.}
}
\references{
  Clenshaw, C. W. and Curtis, A. R. (1960). A method for numerical integration
  on an automatic computer. \emph{Numerische Mathematik} \bold{2}, 197--205.

  Kosloff, D. and Tal-Ezer, H. (1993). A modified Chebyshev pseudospectral
  method with an O(1/N) time step restriction. \emph{Journal of Computational
  Physics} \bold{104}, 457--469.

  Piessens, R., de Doncker-Kapenga, E., Ueberhuber, C. W. and Kahaner, D. K.
  (1983). \emph{QUADPACK: A Subroutine Package for Automatic Integration}.
  Springer, Berlin.

  Takahasi, H. and Mori, M. (1974). Double exponential formulas for numerical
  integration. \emph{Publications of the Research Institute for Mathematical
  Sciences} \bold{9}, 721--741.
}
\seealso{\code{\link{safequad2d}} for functions of two variables,
  \code{\link{integrate}}}
\examples{
safequad1d(dnorm, -Inf, Inf)
safequad1d(dnorm, 0, -Inf)                          # -0.5

## a singularity inside the range; the exact value is 3.930042
safequad1d(function(x) abs(x - 0.3659)^-0.5, -1, 1)

## a narrow peak far from 0
safequad1d(dnorm, -Inf, Inf, mean = 500, sd = 1)

## a very narrow peak at a known position
safequad1d(dnorm, 0, 1, mean = 0.3, sd = 1e-7, points = 0.3)

## the likelihood of 2000 observations, on the log scale; the prior is N(0, 10^2)
set.seed(1)
y <- rnorm(2000, mean = 5)
log.post <- function(mu) {
  log.lik <- vapply(mu, function(m) sum(dnorm(y, m, log = TRUE)), 0)
  log.lik + dnorm(mu, 0, 10, log = TRUE)
}
safequad1d(log.post, -Inf, Inf, log.f = TRUE)

## 'log' is passed to dnorm(); the log of the integral is 0
safequad1d(dnorm, -Inf, Inf, mean = 1e4, sd = 0.01, log = TRUE, log.f = TRUE)

## divergent integrals
safequad1d(function(x) x * dcauchy(x), -Inf, Inf, stop.on.error = FALSE)
try(safequad1d(function(x) 1/(x - 0.3), 0, 1))
}
\keyword{math}
