# safequad 0.10.9

* The vignette has a comparison with routines in Python (SciPy and mpmath) and in Octave,
  on the 1,740 integrals from published families. The code and the results are in the
  folder `comparisons/python_octave` of the GitHub repository. The functions of the
  package are unchanged.

# safequad 0.10.8

* The functions that are used from the package `stats` are imported. The results are the
  same.

# safequad 0.10.7

* Changes for CRAN: references, `URL` and `BugReports` in the DESCRIPTION file, new names
  for two internal functions, and the vignette restores the graphical parameters and
  options that it changes. The results are the same.

# safequad 0.10.6

* The printed result also shows the number of evaluations of the integrand, for example
  "1 with estimated error 5.1e-10 (431 evaluations)".

# safequad 0.10.5

* The vignette describes a separate test with 1,740 integrals from published families
  (Genz, 1984, and the QUADPACK book). The code and the results are in the folder
  `comparisons/published_families` of the GitHub repository. The functions of the
  package are unchanged.

# safequad 0.10.4

* The vignette is updated for versions 0.10.0 to 0.10.3. Table 5 has a smooth integrand
  on the plane. The section on the cost describes the number of evaluations in two
  dimensions, the argument `max.total`, and the time of an integral on the log scale.

# safequad 0.10.3

* `safequad1d()` with `log.f = TRUE` is two to three times faster: for example, 130
  microseconds in place of 410 for a binomial likelihood on (0, 1), and 280 in place
  of 580 for one cluster of a logistic model with a random intercept. The search for
  the modes is now in C. It evaluates the integrand at the same points as before, and
  the results are the same.

# safequad 0.10.2

* `safequad2d()` with `log.f = TRUE` is about four times faster for a smooth integrand
  on a region with an infinite limit (0.04 seconds in place of 0.15). The limits of
  `y` were computed for one point of the search at a time. The results are the same.

# safequad 0.10.1

* `safequad2d()` has a new argument `max.total`, the approximate maximum of the total
  number of evaluations (default 1e9). Before, the only limits were those of each inner
  integral and of the number of inner integrals, and a few integrals ran to more than
  a billion evaluations.
* If the integrand is not finite at a point of an inner integral, the message now gives
  both coordinates, "at x = ..., y = ...". Before, it gave the value of `y` and called
  it `x`. With `log.f = TRUE` the coordinates are those of the original variables.
* The uphill climbs of the search on regions with an infinite limit are made side by
  side, in C. They are the same climbs as before, with fewer calls of the integrand:
  about 150 in place of 1400 for a product of two t densities, which takes 0.025
  seconds in place of 0.033.

# safequad 0.10.0

* `safequad2d()` has a new first stage for regions with an infinite limit. The
  double-exponential rule is applied in both directions at once, and a separate search
  on rings around the main part of the integrand looks for hidden features. A smooth
  integrand on the plane, a half plane or a strip needs about 75,000 to 120,000
  evaluations in place of 0.2 to 2 million. In tests with narrow peaks hidden in or
  far from a broad density, the search missed about as many peaks as the nested
  integrals, or fewer. If the stage does not succeed, the integrals are nested as
  before.
* With `scan` from 30 to 99 the same stage is used on such regions with fewer search
  points (about 16,000 to 55,000 evaluations for a smooth integrand). Narrow peaks
  are then missed much more often than with the default.
* An integral over such a region that is 0 because positive and negative parts cancel,
  such as the mean of `x * y` for independent variables, is computed by the new stage
  when `abs.tol` is given.

# safequad 0.9.1

* A finite range whose length overflows, such as `(-1e308, 1e308)`, ended the R
  session. Such a range is now split at 0.
* On a half line that starts at a very large number (above about 1e27), the points
  that test the infinite tail coincided with the starting point, and the tail was taken
  to be empty. The result was then wrong with the message "OK", for example for
  `safequad1d(function(x) dlnorm(x, 65, 1), 0, Inf, points = exp(64))`. These points are
  now placed at distances that can be represented.
* If the integrand is exactly 0 far out and negligible before that, the tail is no
  longer extrapolated from points nearer to the start.
* With `log.f = TRUE` on an infinite range, `safequad1d()` now moves the largest mode
  to 0 and uses its width as the unit, as `safequad2d()` does. The search for the mode
  continues beyond the distances 1e-10 to 1e10 if the integrand has not decayed there.
  Modes at any location and scale that can be represented are handled, for example
  `dgamma(x, 5, 1e-50, log = TRUE)`, which gave a wrong result with the message "OK".
* With `log.f = TRUE`, a value of `NaN` far out, where the integrand is negligible, is
  no longer an error.
* `safequad2d()` treats a relative tolerance below `50 * .Machine$double.eps` as that
  value, like `safequad1d()`, and returns 0 without a message if the two limits of `y`
  are equal.
* The help page of `safequad1d()` now says that with `log.f = TRUE` a second mode that
  is much narrower than the first can be missed, also when it is far away.
