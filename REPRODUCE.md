# Reproducing the preprint and Supplement G1

Use Python 3.10 or newer with assertions enabled. Run from a fresh unpacked release or checkout. Check integrity **before** generating local inputs. The release contains the references, scripts and numerical certificates. Source workbooks and the two record-level CSVs are reconstructed locally.

## Primary checks

```sh
shasum -a 256 -c SHA256SUMS
python3 -m pip install openpyxl==3.1.5
python3 -B fetch_inputs.py ../l03-sources --report
python3 -B code/sources.py ../l03-sources --build
python3 -B replay.py
```

Use a local Python environment of your choice. Only the third command requests data from the two upstream hosts. It accepts an existing directory of matching downloads. The optional `--report` flag adds the Miller et al. report XML and supplementary DOCX to the 18 workbooks. See [the manifests and manual procedure](DATA.md). If desired, use `python3 -B replay.py --raw ../l03-sources` to build the CSVs inside the temporary replay directory instead. The standalone checks below need the local CSVs from the fourth command.

The full replay recomputes 31 numerical tables and two typeset tables in a fresh directory. Its final message is `PASS 31 tables and manuscript rows FULL`. Only the logarithms and numerical inversion in the exploratory block table allow a cross-platform tolerance. All other comparisons require exact agreement. An unused destination outside the repository can be specified with `--work ../l03-run`. The quick option `--short` checks 16 tables and skips the full count and continuous searches. It does not establish the headline count.

## Three checks for Supplement G1

```sh
python3 -B verification/power.py
python3 -B verification/power.py --csv | cmp - verification/power.csv
python3 -B verification/power_witness.py
python3 -B verification/power_bracket.py
```

The first program uses only the regenerated ITP input. It checks every pair of integer cut and width in the certificate. The written proof handles fractional values. The next two programs also use a constructed control calendar. They check the actual marginals, 150 layer coefficients and the sign change of a single pairing. No calculation identifies a universal critical exponent.

## Optional independent checks

Install the optional Python packages in [requirements.txt](requirements.txt) for transport, negative tests or plots. The R checks use the survival package. Pass a local Lean 4.37.1 SDK directory containing bin/lean and bin/leanchecker. The Lean verification builds in a temporary directory.

```sh
python3 -B verification/primary2009.py ../l03-sources
python3 -B verification/corners.py
python3 -B code/check_transport.py
python3 -B verification/negative_checks.py
Rscript --vanilla code/crosscheck.R
Rscript --vanilla verification/anchors.R
Rscript --vanilla verification/site_quantiles.R
python3 -B verification/check_lean.py /path/to/lean-4.37.1
```

## Figures and typesetting

The TeX files are the public manuscript inputs used for the transcription checks. To typeset a copy, first generate the three plots from the included result tables in a disposable working directory. A local Tectonic bundle must already contain the required packages for the cache-only command.

```sh
mkdir -p figures
python3 -B code/figures.py
tectonic --untrusted -C paper.tex
```

The final three pages are G1, numbered S1 through S3. PDF metadata and rendering can depend on the build environment. The numerical checks do not require TeX.
