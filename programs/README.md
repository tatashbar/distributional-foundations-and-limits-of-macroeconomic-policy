# Programs

Numbers refer to the text in `../paper`. Only the standard library of Python is needed. The programs were run with Python 3.11.0. Run the programs with assertions enabled, that is, without `-O`.

```
python verify.py
```

This starts nine programs of this folder one after the other, in separate processes. Every program stops with an error if an inequality fails. The last line should be

```
ALL NINE MODULES PASSED
```

The expected output is in `results.txt`.

| Program | What it establishes | Arithmetic | Shared |
| --- | --- | --- | --- |
| `bounds.py`, `core.py` | libraries: intervals, logarithm, roots; formulas of the economy | exact | yes |
| `large_news.py`, `support.py` | Lemma 11 and the slack in Proposition 3(b) | exact | yes |
| `nonlinear.py`, `policy_bounds.py` | functions for the mixed year that the programs below use; the bounds from equation (41) | exact | yes |
| `distribution.py` | the threshold in Lemma 5, the range of the demand factor, Proposition 7 (ends of the curve), Lemmas 7 and 8, Theorem 3 | exact | no |
| `states.py` | Corollary 1 | exact | no |
| `feedback.py` | Theorem 1: both optima and the exclusion of all other rates; bounds in Lemmas 3 and 4; Propositions 5 and 6 | exact | no |
| `saving_check.py` | the household rule on two grids; an illustration | floating point | no |
| `independent_feedback.py` | rebuilds the numbers of Theorem 1 and Proposition 6 | floating point | no |
| `additional_checks/ownership_yields.py` | Theorem 1: yields, and concavity on the whole interval around each optimum | exact | no |
| `additional_checks/rate_slope.py` | the slope in Corollary 2 | exact | no |
| `additional_checks/household_constants.py` | constants in Lemma 10 and Proposition 11 | exact | no |
| `additional_checks/rate_levels.py` | the bounds in Proposition 12 | exact | no |

"Shared" means that the same file, without any change, is in the repository of *The Unobservable Foundations and Limits of Macroeconomic Policy* (https://github.com/tatashbar/unobservable-foundations-and-limits-of-macroeconomic-policy), where it also serves other results. "Exact" means closed intervals with exact rational endpoints that are rounded outward after every operation, or exact fractions. The floating-point programs are comparisons and are not part of a proof. No program proves a theorem alone: each verifies inequalities that a written proof uses.

The programs in `additional_checks` are not started by `verify.py`. They import programs from this folder:

```
cd additional_checks
PYTHONPATH=.. python ownership_yields.py
PYTHONPATH=.. python rate_slope.py
PYTHONPATH=.. python household_constants.py
PYTHONPATH=.. python rate_levels.py
```

In the Windows command prompt write `set PYTHONPATH=..` on a line of its own first. The expected output of all four is in `additional_checks/expected.txt`. They compute with exact numbers and print decimals. `rate_levels.py` stops if one of its bounds fails, and `ownership_yields.py` stops if concavity cannot be shown; the other two, and the bounds and yields in `ownership_yields.py`, are read from the printed output. In `rate_slope.py` the last printed number, `cap r*D0`, is a cruder bound than the one in the text; the bound .093 is computed in `household_constants.py`.

## Differences from the programs as they were rerun

Before this repository was put together, twenty-one programs were run again on a second machine, and all 316 lines of output agreed with the stored ones. The twelve programs that serve only the other text are left out here. In `verify.py` the list of programs is shortened to nine, and the two places that name the number of programs are changed. `results.txt` holds the stored output of these nine programs. All other programs of this folder are unchanged. The shortened `verify.py` was not run. `distribution.py` also prints a lower bound for a saving gap (.0001728) that the text replaces by the exact value .001152.
