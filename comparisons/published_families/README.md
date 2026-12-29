# Test on published families of integrals

A test of `safequad` 0.10.4 with 1,740 integrals that were not used to develop the package: the six
families of Genz (1984) in one and two dimensions, and twelve families from the QUADPACK book
(Piessens et al., 1983). The rules in `PROTOCOL.md` were written before any routine was run, and the
package was not changed because of the results. The relative tolerance was 1e-8.

"Silently wrong" means that the routine reported success and the relative error was larger than 1e-6.
"Error too small" means that it reported success and the actual error was more than 10 times larger
than the reported error, apart from rounding.

One dimension, 1,200 integrals:

| Routine | Silently wrong | Error too small | Flagged | Accurate to 1e-8 | Median evaluations |
|---|---|---|---|---|---|
| `integrate()` | 13 | 24 | 37 | 1,136 | 357 |
| `hcubature()` | 19 | 24 | 102 | 1,072 | 465 |
| `pracma::quadinf()` | 17 | 31 | 612 | 635 | 769 |
| `safequad1d()` | 0 | 0 | 27 | 1,184 | 412 |

Two dimensions, 540 integrals:

| Routine | Silently wrong | Error too small | Flagged | Accurate to 1e-8 | Median evaluations |
|---|---|---|---|---|---|
| Nested `integrate()` | 10 | 20 | 32 | 484 | 49,749 |
| `hcubature()` | 83 | 104 | 37 | 417 | 31,059 |
| `cuhre()` | 3 | 3 | 128 | 433 | 17,420 |
| `safequad2d()` | 0 | 0 | 0 | 540 | 123,322 |

## Notes

- Of the 27 results that `safequad1d()` flagged, 12 were accurate to 1e-8. For the narrowest peaks of
  the family f2, `safequad1d()` was wrong by 3% to 11% and flagged the results, whereas `hcubature()`
  was accurate.
- These families do not test the most difficult case for `safequad`, which is a narrow peak that the
  rest of the integrand does not reveal.
- `pracma::integral()` does not return an error estimate, so only its accuracy can be compared.
- `pracma::integral2()` was also run, but its results are left out of the scores. They seem to be
  affected by a technical problem, so they do not describe the quality of its method.
- After the protocol was written and before any result was examined, `run.R` was changed to keep the
  value of a result that `safequad` flags. This value is needed to count the unnecessary flags.

## Files

- `PROTOCOL.md`: the problems, the routines and the rules for the scores.
- `problems.R`, `problems.csv`: the random parameters.
- `exact.py`, `exact.csv`: the exact values, computed with the Python package mpmath.
- `run.R`: runs the routines. `results_1d.csv`, `results_2d.csv`: the results.
- `score.R`: computes the scores.
