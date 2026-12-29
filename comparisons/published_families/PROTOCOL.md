# Published-family test of safequad 0.10.4: protocol

Written before any routine was run on these problems. safequad is not changed because of the results.

## Problems (random parameters, seed 20261229)

One dimension, 1200 integrals
- Genz (1984), six families on (0, 1): oscillatory, product peak, corner peak, Gaussian, continuous (C0),
  discontinuous. a = 5, 50, 500; u uniform on (0, 1); 40 draws for each family and value of a (720).
- QUADPACK book, table 4.1 (numbering of the GSL test file): f1, f2, f3, f7, f8, f9, f10, f11, f12, f13, f15, f16;
  alpha uniform on the range given in problems.R; 40 draws for each family (480).

Two dimensions, 540 integrals
- The six Genz families on the unit square. a1 + a2 = 5, 50, 500 with a random split; u uniform on (0, 1)^2;
  30 draws for each family and value of a1 + a2.

Exact values: closed forms in 40-digit arithmetic (mpmath) for the double-precision parameters; a sample is
checked by numerical integration in 30-digit arithmetic.

## Routines (relative tolerance 1e-8)

- 1-D: integrate() (1000 subdivisions), cubature::hcubature() (at most 1e6 evaluations), pracma::quadinf(),
  safequad1d(). pracma::integral() returns no error estimate, so only its accuracy is given.
- 2-D: nested integrate() (inner tolerance 1e-10), hcubature() and cuhre() (at most 5e6 evaluations),
  pracma::integral2(), safequad2d().
- The tolerance of quadinf() is absolute. It is set to 1e-8 times the exact value, which helps quadinf().
- No 'points', no log scale, no other help for safequad.

## Scoring

- OK: no error or warning, and (cubature, pracma) reported error <= 1e-8 |value|. safequad: message "OK".
  Everything else is "flagged". A call of more than 60 seconds is stopped and counts as flagged.
- Silently wrong: OK and relative error > 1e-6.
- Error estimate too small: OK and actual error > 10 x reported error + 1e-14 x size, where size is the exact
  value, or a bound for the integral of |f| for the oscillating families.
- Unnecessary flag: flagged although the relative error is below 1e-8.
- Also: accurate (relative error <= 1e-8) whether or not OK, median number of evaluations.
