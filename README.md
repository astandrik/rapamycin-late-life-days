# Rapamycin and late-life days in mice

Analysis software and Lean proofs by [Anton Standrik](https://orcid.org/0009-0004-3091-4951) for [*Where do the extra late-life days accrue in mice assigned to rapamycin?*](https://www.alphaxiv.org/abs/2612.rapamycin-late-life-days), including **Supplement G1** on power scores.

[Preprint DOI](https://doi.org/10.83249/ppkz-7w29) · [PDF with G1](https://www.alphaxiv.org/abs/2612.rapamycin-late-life-days.pdf) · [Software DOI, version 1.0.0](https://doi.org/10.5281/zenodo.25636218)

[Reproduction guide](REPRODUCE.md) · [Data sources](DATA.md) · [Checks and limits](VERIFICATION.md) · [AI disclosure](NOTICE.md) · [MIT license](LICENSE)

When one group of mice lives longer, how much of its extra time in an old-age window comes from comparisons where only one animal enters that window? The age threshold is estimated from other control cohorts. A censored mouse keeps a single possible event date in every role.

## Run the analysis

Use Python 3.10 or newer with assertions enabled. In a fresh Python environment install openpyxl for reading spreadsheets. Only the explicit fetch step downloads the original workbooks. Alternatively, provide the 18 files yourself using [the pinned manifests](DATA.md).

```sh
python3 -m pip install openpyxl==3.1.5
python3 -B fetch_inputs.py ../l03-sources
python3 -B code/sources.py ../l03-sources --build
python3 -B replay.py
```

The last command runs offline and verifies all 31 output tables and two typeset tables. To check the supplement separately after preparing the inputs, run

```sh
python3 -B verification/power.py
python3 -B verification/power_witness.py
python3 -B verification/power_bracket.py
```

## Results to inspect

* The [four cohort comparisons](results/cells.csv) include 832 female mice assigned to continuous rapamycin and 1,128 concurrent controls across three sites. Mean days gained in the specified 150-day window range from 13.98 to 40.68 per original mouse over the allowed completions. This is a sensitivity interval on a fixed dataset.
* A contribution at or below half requires at least 80 of 86 censored concurrent controls to survive past their own thresholds on the whole-day grid. The minimum is 79 if missing times may be fractional. [Whole-day examples](results/count_examples.csv) and [real-time examples](results/real_examples.csv) complement the [second exclusion pass](results/independent.csv).
* Two [fixed plans](results/fixed_plans.csv) preserve entry information for every admissible completion but have opposite signs for the aggregate double-entry contribution under linear scoring.
* In [Supplement G1](verification/power.tex) the score is the number of late days raised to a positive power. Through exponent 0.8 the first contribution always exceeds half the gain. One particular plan reverses that inequality from 0.9386 to 1. Its single crossing does not determine a universal tipping point.

This secondary analysis does not identify an individual effect, mechanism of aging or benefit for humans. No new animal experiments were performed. The work was prepared with substantial assistance from GPT-6 in Codex and GPT-6.3 Astra in OpenResearch. See [author contributions and scope](NOTICE.md).
