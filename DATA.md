# Data and attribution

These are published mouse survival studies. No new animal procedures were performed. The code reconstructs the analytical inputs from the sources below. The workbooks, article XML, supplemental DOCX and two individual-level CSV extracts are not part of this release. Original study and data rights remain with their respective holders. Cite the studies and the data providers when reusing their work.

## Interventions Testing Program

The source is the National Institute on Aging Interventions Testing Program, [ITP1 at the Mouse Phenome Database, The Jackson Laboratory](https://phenome.jax.org/projects/ITP1). The [ITP manifest](inputs/itp_sources.json) specifies 17 original XLSX files and their checksums for C2004–C2007 and C2009–C2021. Reports on the selected cohorts include [Harrison et al.](https://doi.org/10.1038/nature08221), [Miller et al. 2011](https://doi.org/10.1093/gerona/glq178), [Miller et al. 2014](https://doi.org/10.1111/acel.12194) and [Strong et al.](https://doi.org/10.1111/acel.13269).

The reader uses stored values. It keeps one instance of a triplicate male, non-index record before selection. Among 36,973 distinct year and identifier pairs it retains 4,833 female control records and 832 female records assigned to continuous single-agent rapamycin in four years. Of the controls, 1,128 are concurrent with those treatment groups. The remaining 3,705 contribute to the age calibration. The CSV is sorted by cohort and source identifier before identifiers are removed. This order is part of the reproduction contract. Calendar references use one-based ordinal positions of removals within a site and year.

The [2009 comparison manifest](verification/primary2009.json) also names the final article XML and its site-specific supplement. [The 32-row comparison](verification/primary2009.csv) retains the published and recalculated values separately. The reason for their differences has not been established. We preserve the pinned cohort workbook without relabeling groups.

## Separate comparison

[Baghdadi et al. 2024](https://doi.org/10.1016/j.molmet.2024.101902), Table S2, contribute 309 ages from two worksheets in the [external source manifest](inputs/c3_source.json). Sex, arm and age are retained. C denotes control, R continuous and A intermittent. The spreadsheets have no censoring field. Treating the ages as events for this comparison is an analytical convention. An event indicator is not inferred from a separate cause of removal.

## Input integrity

Use [the reproduction guide](REPRODUCE.md) or download the files manually into a directory outside the repository under the exact names in the manifests. The [source checksums](input.sha256) cover all 20 downloads, including the two optional report files. If a publisher changes a file, preserve the new snapshot separately. Never alter the checksum to make the check pass.

| Generated file | Rows | SHA-256 |
|---|---:|---|
| `inputs/itp.csv` | 5,665 | `d77160c00135601f7a90e1fabc908e953071a4b27f6d441f0a688913aae90cc1` |
| `inputs/c3.csv` | 309 | `e31980f2195cbea58f809c61959774093379307c0c788945ee547e8ea6f3c16c` |

The other CSVs in `inputs/` are proposed mathematical completions. Their imputed ages are hypothetical. They are kept apart from observations and used to test attainable bounds. The records in `results/` are calculation outputs.
