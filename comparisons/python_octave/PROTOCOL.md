# Comparison with routines in Python and Octave: protocol

Written before any of these routines was run on the problems, apart from the section "Changes". The 1,740
integrals, the exact values, the tolerance and the rules for the scores are those of
`../published_families/PROTOCOL.md`. The results of `safequad` are also taken from that folder.

## Routines (relative tolerance 1e-8, absolute tolerance 0 or 1e-300)

Python, one dimension
- `scipy.integrate.quad` (QUADPACK), 1000 subintervals
- `scipy.integrate.quad_vec`, default limit
- `scipy.integrate.tanhsinh`, default maximum level
- `mpmath.quad` (tanh-sinh rule, 15 digits). It has no tolerance. Its own error estimate is compared with
  1e-8 |value|.

Python, two dimensions
- nested `quad` (`scipy.integrate.nquad`, which `dblquad` calls), inner tolerance 1e-10, 1000 subintervals
- `scipy.integrate.cubature`, rules `gk21` (the default) and `genz-malik`

Octave, one dimension
- `quadgk`, at most 1e5 intervals; `quadcc`

Octave, two dimensions
- `quad2d`, at most about 5e6 evaluations; nested `quadgk`, inner tolerance 1e-10

No break points and no other hints for any routine.

## Scores: as in `../published_families/PROTOCOL.md`

- OK: no error or warning, a status of success, and reported error <= 1e-8 |value|. Everything else is
  "flagged". A call of more than 60 seconds is stopped and counts as flagged.
- Silently wrong: OK and relative error > 1e-6.
- Error estimate too small: OK and actual error > 10 x reported error + 1e-14 x size.

## Changes made during the runs

1. The programs first turned on all warnings of Octave, including messages about the language, which could
   have been counted as flags. This was corrected before the results of Octave were scored.
2. `quadcc` does not stop on some integrands with a jump. A limit of 6e6 evaluations was added to the
   integrand in Octave. A result that reaches this limit counts as flagged.
3. `cubature` was planned with a limit of about 5e6 evaluations. The rule `gk21` was run with a limit of 6e6,
   and 164 results were flagged. This limit is lower than the default of SciPy (10,000 subdivisions), so the
   flagged integrals were run again with the default, and 99 were flagged. The rule `genz-malik` was slow with
   the planned limit, and it was also run with the default. `run.py` uses the default for both rules.
   This change was made after the first results of `gk21` were seen, and it helps `gk21`.
4. The results of `quad2d` come from a copy of the function in which the list of subregions is stored as a
   matrix, because the original is slow when the list is long. The value, the reported error and the number of
   evaluations were identical for all of the 119 integrals that were computed with both.
5. After the comparison, the programs were rewritten for this folder and run again: all of the integrals with
   Python, all of the integrals in one dimension with Octave, and every ninth integral in two dimensions with
   Octave. The scores were the same.
