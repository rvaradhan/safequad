# Comparison with routines in Python and Octave

The 1,740 integrals of `../published_families`, computed with routines in Python (SciPy 1.18.1 and mpmath
1.3.0) and in Octave 11.3.0. The requested relative error was 1e-8. The integrals were not used to develop
`safequad`, and `safequad` was not changed because of the results.

"Silently wrong" means that the routine reported success and the relative error was larger than 1e-6.
"Error too small" means that it reported success and the actual error was more than 10 times larger
than the reported error, apart from rounding.

One dimension, 1,200 integrals:

| Routine | System | Silently wrong | Error too small | Flagged | Accurate to 1e-8 | Median evaluations |
|---|---|---|---|---|---|---|
| `safequad1d()` | R | 0 | 0 | 27 | 1,184 | 412 |
| `quadcc()` | Octave | 2 | 2 | 138 | 1,083 | 495 |
| `quad_vec()` | SciPy | 5 | 9 | 135 | 1,060 | 567 |
| `quadgk()` | Octave | 9 | 39 | 46 | 1,101 | 390 |
| `quad()` | SciPy | 13 | 24 | 37 | 1,136 | 357 |
| `tanhsinh()` | SciPy | 27 | 124 | 324 | 773 | 1,027 |
| `quad()` | mpmath | 74 | 88 | 595 | 556 | 427 |

Two dimensions, 540 integrals:

| Routine | System | Silently wrong | Error too small | Flagged | Accurate to 1e-8 | Median evaluations |
|---|---|---|---|---|---|---|
| `safequad2d()` | R | 0 | 0 | 0 | 540 | 123,322 |
| `cubature()`, default rule | SciPy | 1 | 1 | 99 | 428 | 85,434 |
| `quad2d()` | Octave | 4 | 5 | 170 | 420 | 65,700 |
| `quadgk()`, nested | Octave | 8 | 24 | 47 | 472 | 162,000 |
| `quad()`, nested | SciPy | 9 | 18 | 60 | 484 | 49,749 |
| `cubature()`, Genz-Malik rule | SciPy | 36 | 40 | 216 | 362 | 312,691 |

## Notes

- MATLAB was not available. The function `quadgk` in Octave follows the method of Shampine (2008, *Journal of
  Computational and Applied Mathematics* 211, 131-140), which is also the reference for `quadgk` in MATLAB. The
  function `quad2d` follows the method of Shampine (2008, *Applied Mathematics and Computation* 202, 266-274),
  which is the reference for `quad2d` in MATLAB. However, Octave uses 15 x 15 points in each subregion in
  place of 7 x 7, so the results of MATLAB can be different.
- `tanhsinh` and `mpmath.quad` do not divide the range, so they are not intended for integrands with kinks,
  jumps or peaks inside the range.
- In two dimensions, the routines of Octave were stopped after about 5 to 6 million evaluations, whereas
  `safequad2d()` used more than 6 million evaluations for 14 of the 540 integrals. A higher limit might reduce the
  number of flagged results of the routines of Octave.
- These families do not test the most difficult case for `safequad`, which is a narrow peak that the
  rest of the integrand does not reveal.
- The comparison was carried out by the author of `safequad`. The rules were written before the routines
  were run. The changes that were made during the runs are listed in `PROTOCOL.md`.

## Files

- `PROTOCOL.md`: the routines, the rules for the scores, and the changes.
- `families.py`: the integrands in Python. `run.py`: runs the routines of Python.
- `run_octave.m`: the integrands in Octave, and the program that runs the routines of Octave.
- `python_1d.csv`, `python_2d.csv`, `octave_1d.csv`, `octave_2d.csv`: the results.
- `score.py`: computes the scores.
