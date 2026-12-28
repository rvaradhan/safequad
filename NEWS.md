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
