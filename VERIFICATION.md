# Verification scope

[Run instructions](REPRODUCE.md) · [Source register](verification/references.csv) · [Attribution and AI use](NOTICE.md)

The main analysis, its separate exclusion check and the power-score checks apply to the same pinned versions. In a clean release test, the two regenerated CSVs matched the reviewed input digests. All 31 numerical outputs and both typeset tables matched byte for byte. The counts below are for the supplied dataset and include repeated constraints on a shared record where specified.

An independent AI reader first saw the manuscript on its own, then checked the code and subsequent revisions. These checks cannot establish scientific priority or substitute for human peer review. The contribution and scope are discussed in Sections 3 and 8 of the preprint.

## Checks against primary records

- The 17 [ITP1](https://phenome.jax.org/projects/ITP1) workbooks and one [C3 study supplement](https://doi.org/10.1016/j.molmet.2024.101902) matched the pinned hashes. An independent extract matched the 5,665 selected ITP records and 309 comparison ages. A workbook extension warning from openpyxl did not prevent reading the cells. No source file was rewritten. The C3 ages do not include a censoring field.
- The 2009 workbook was checked directly against [Miller et al.](https://doi.org/10.1111/acel.12194) and Table S1 using the [three-file manifest](verification/primary2009.json). All 32 reported group sizes matched. At site level, first-crossing product-limit estimates from the archive reproduced 15 of 24 medians and 22 of 24 upper-decile ages. The pooled control female age at 90% mortality was 1,072 in the archive under that rule and 1,159 in the report. The [comparison](verification/primary2009.csv) preserves both. R independently checked the 16 female comparisons. The cause is unresolved. No arm was relabeled.
- Omitting that year from every role gave a positive lower bound on mean days, a whole-day lower bound of 19/180 on the majority margin and a real-time example with margin −1445981/35521200. This is a different cohort selection. Its control denominator differs from the one used in the 80-of-86 result.

## Mathematical and numerical scope

| Claim | Checks | Boundary |
|---|---|---|
| Days and entry | 394 integer cut positions. Feasible examples in all roles of each record. Extract totals and sign checks. | The interval covers censored outcomes in a fixed table. It is not a sampling interval. |
| Matching at given times | Exact equality of primal and dual values for 216 comparisons, 74 distinct transport problems. HiGHS proposed solutions, followed by integer checks. | No exclusion of other calendars by this step. |
| Ratios and counts | The main search and a second implementation using a relaxed selection cost and ordered partitions. Four ratio cases, global and site-specific counts, and strictness checks. | Both use the same data and the same mathematical problem. The comparison is not a second biological sample. |
| Real ages | 33 ordered cells and 3,300 exact simplex checks on a small reciprocal two-date model. The main calculation includes a separate nonattainment argument. | Finite tests support the general proof. They alone cannot establish it. |
| Two fixed plans | Marginals, identical entry flags per control slot and both sign bounds from 9,911 weighted triples in 18 strata. | The sign statements concern aggregate linear days. |
| Theorem 8 | 776 marks compared with an independent R calculation. Exact lower constants 84691/1033344 and 49551389/3788928. The two-window bound also uses a UT cut restriction. | The coefficient 0.031 is rounded down. Include 120 in the secant support even if no observed score equals 120. |
| Theorem 9 | 4,935 fractional-map checks, 47,688 grid identities and 9,108 five-comparison cases. Naive rounding of late times failed in 7,226 test cases. | The theorem needs integer external cuts and the full block of each unknown date. Both omissions have negative controls. |
| Widths | All widths 1 through 300, two dose rules and both time conventions. A separate terminal test covers 114 site cases and 6,004 count vectors. | Neither sign monotonicity nor a biological age of action is assumed. |
| Statistical calculations | The 72-row model table was reproduced. R separately compared 12 KM cells, 48 ITP model rows, four external contrasts and 14,616 split classes. | The dependence model, latent outcomes after removal and post-selection validity remain assumptions. |

### Accounting for the second enumeration

The [audit table](results/independent.csv) has 26 site targets, comprising 12 ratio, 12 count and two strict cases. Counts include multiplicities across targets. Of 96,982,152 age products, the first failed pair test accounted for 37,286,814 and the cost screen accounted for 59,661,529. This left 33,809 roots.

These roots have 138,065,632 candidate count profiles. The cost test excluded 136,258,720. Of 1,806,912 remaining, 415,541 passed the mass test and 6,169 required refinement. The second implementation checked 7,585 orders and 537,440 edges. It reported zero unresolved cases. Increasing each of the 12 ratio targets by one integer grid unit prevented certification. The sharpness argument uses the actual feasible or limiting examples as well.

### Supplement

[power.py](verification/power.py) reads only the pinned ITP extract. It checks the four-point lower bound on 59,100 cut-width combinations, then the rational lower bounds for power scores. An independent calculation recovered the exact residual 2523919/8525088000 without receiving it as an input. The extension to fractional cuts uses a joint rounding argument. The same estimate follows by dividing each unit square into triangles with constant clipping regimes. The finite secant support must include all four evaluation points, zero and 150.

[power_witness.py](verification/power_witness.py) also reads the stratified whole-day calendar. It constructs a different object from the two plans of Theorem 7. It checks the marginals of 10,448 slots, the signs of cumulative weights through day 150, and rigorous enclosures of the power sums at 0.9385 and 0.9386. Floating-point arithmetic only proposes centers. Integer powers certify the intervals. The single crossing applies to this one plan. These checks do not settle the optimal exponent over all plans.

[power_bracket.py](verification/power_bracket.py) recomputes the 150 signed layer coefficients using the empirical tails and matches every coefficient to the slot calculation. To bound the powers it takes 96 successive square roots by integer arithmetic with outward rounding on a fixed scale. An unused binary remainder of an exponent is smaller than the last dyadic unit. Since the base is at least one, one extra copy of the last upper root covers that remainder. The resulting sign change lies strictly between 0.9385853953 and 0.9385853954 **for this plan only**. At 0.9386 the signed share rounds to 49.9995633%. The displayed precision documents a numerical sign, not a biological estimate.

## Formal scope and adversarial checks

Lean 4.37.1 compiled both modules outside the package. The kernel replayed each module with fresh imports. Eleven selected axiom reports used only `propext`, `Classical.choice` and `Quot.sound`. The eight named statements in `Window` include conditional arithmetic on site bounds, a layer inequality, common overlap and ordering. The three in `Horizon` cover a pair price and two grid identities. The data, enumerators, continuous argument, entire numbered theorems and power supplement are not certified end to end by Lean.

The [negative suite](verification/negative_checks.py) corrupted twelve disposable copies, one fault at a time. Each produced the expected assertion failure. The cases span printed results, window boundaries, a layer facet, cut ordering, a formal coefficient, candidate records, matching masses, an unjustified coefficient, a missing precedence cut, root accounting and the omission example. These are separate from the twelve raised-target controls above.

## Reproduction environment

The principal checks used Python 3.14.7 with assertions. Optional checks used Python 3.12.14 with openpyxl 3.1.5, Python 3.13.18 with NumPy 2.4.6 and SciPy 1.17.1, R 4.6.2 with survival 3.8.12 and the Lean SDK above. TeX compilation used Tectonic in cache-only, untrusted mode. Source workbooks must be obtained separately as described in [DATA.md](DATA.md).
