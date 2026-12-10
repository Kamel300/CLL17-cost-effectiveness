# CLL17 cost-effectiveness analysis

This repository contains the R code, model inputs, and results for a US payer
cost-effectiveness analysis of fixed-duration venetoclaxâ€“obinutuzumab (VO),
fixed-duration venetoclaxâ€“ibrutinib (VI), and continuous ibrutinib in previously
untreated chronic lymphocytic leukemia, using survival evidence from CLL17.

Model version: **0.5.0**. Reference analysis: **20261208_232817**.

## Repository contents

| File or directory | Contents |
| --- | --- |
| `CLL17_analysis.R` | Single script for survival reconstruction, model estimation, economic analysis, uncertainty analysis, and reporting |
| `inputs/CLL17_inputs.xlsx` | Separate OS and PFS coordinate sheets, with reference sheets for other input categories |
| `inputs/Price_source_ledger.csv` | Drug acquisition-cost sources, product identifiers, package quantities, and calculations |
| `inputs/Subsequent_treatment_evidence.md` | Subsequent-treatment exposure methods and supporting references |
| `renv.lock` | R package versions |
| `results/results/20261208_232817/` | Reference results, sensitivity analyses, survival diagnostics, and figures |
| `results/tables/20261208_232817/` | Tabulated economic results |
| `docs/Clinical_assessment.txt` | External survival comparisons and conditional-tail sensitivity analyses |
| `CITATION.cff` | Software citation metadata |

OS and PFS coordinates are read from Excel. All other executable inputs and
analysis settings are embedded in the R script. The corresponding Excel
sheets provide organized reference copies of those inputs.

## Reproducing the analysis

The reference analysis used R 4.6.1 on Windows. Install R and the required
system libraries, then open the repository directory in R:

```r
install.packages("renv", repos = "https://cloud.r-project.org")
renv::restore(lockfile = "renv.lock", prompt = FALSE)
source("CLL17_analysis.R")
```

With the recorded dependencies available, the script can also be executed
from a terminal:

```sh
Rscript CLL17_analysis.R
```

Each execution reconstructs survival from the supplied coordinates and writes
a dated results directory. Outputs include numerical validation checks,
session information, input checksums, economic results, and figures. The
repository includes summary outputs; fitted R objects and simulation-level
files are generated during execution. The lockfile records the reference
environment; dependency restoration can vary across operating systems.

## Model methods

The analysis uses a three-state partitioned survival model with a 40-year
horizon, monthly cycles, and annual discounting of 3% for costs and QALYs.
Costs are expressed in 2026 US dollars. Net monetary benefit is evaluated
at $150,000 per QALY, with additional thresholds in the uncertainty analysis.

Published PFS and OS curves were digitized using WebPlotDigitizer and
reconstructed with IPDfromKM. Six parametric families were evaluated for
each endpoint. Eligible PFSâ€“OS pairs were ranked by summed marginal AIC;
the selected Gompertz PFS and exponential OS families were refitted under
the constraint PFS â‰¤ OS throughout the model horizon. Population mortality
was incorporated through a common additional cumulative hazard.

First-line dosing and planned treatment durations follow CLL17. Treatment
exposure is limited by progression, death, and regimen-specific stopping
times. Toxicity-related discontinuation is excluded. Subsequent-regimen
shares are taken from CLL17, and exposure is estimated from published
regimen-specific evidence. The reference assumes immediate subsequent
treatment following progression; uptake and initiation delays are varied
in sensitivity analyses.

Drug acquisition costs use wholesale acquisition cost benchmarks, including
manufacturer-reported January 2026 Texas DSHS disclosures for acalabrutinib
and zanubrutinib. Administration and other medical costs use the sources
specified in the input tables. External resource-use estimates and
analyst-specified assumptions are identified in the source records.

The reference probabilistic analysis uses 5,000 iterations sampled from
1,000 constrained marginal bootstrap refits per arm. Separate analyses vary
drug prices and subsequent-treatment exposure rates using mean-one
lognormal multipliers. Price coefficients of variation are 10% or 20%,
and exposure-rate coefficients of variation are 25% or 50%; these are
prespecified sensitivity assumptions.

## Survival extrapolation and sensitivity analyses

The AIC-selected analysis is the reference specification. External survival
comparisons use CLL14, CLL13, GLOW, and RESONATE-2, with interpretation
accounting for differences in eligibility, case mix, and follow-up.
The reference ibrutinib PFS projection at year 9 is approximately zero,
compared with 50% in RESONATE-2. This discrepancy demonstrates the sensitivity
of long-term predictions to extrapolation beyond the CLL17 observation period.

Structural scenarios retain the fitted survival segment through year 3 or 4
and subsequently apply conditional interval hazards from external trials.
In these scenarios, VI has lower costs and fewer QALYs than VO, with positive
incremental net monetary benefit at $150,000 per QALY. These results are
reported separately from the reference probabilistic analysis. The reference
89.2% probability of highest net monetary benefit is conditional on the
reference survival specification and included uncertainties.

Reconstructed PFS and OS records represent separate marginal endpoints;
the original patient-level dependence is unidentified. External treatment
exposure and utility estimates require transfer across populations.
The uncertainty analyses assess specified parameter and structural
assumptions; model-family and cross-endpoint dependence uncertainty are
not fully propagated. Methods and source-specific qualifications accompany
the input and results files.

## Citation

Citation metadata are provided in `CITATION.cff`.

Repository: https://github.com/Kamel300/CLL17-cost-effectiveness

## License and data sources

Original code and documentation are distributed under the MIT License.
Published evidence and third-party source materials retain their original
rights. The Texas DSHS workbook is included as the source record for the
manufacturer-reported acquisition costs.

## File integrity

`SHA256SUMS.txt` provides checksums for repository files other than itself
and the GitHub-created license. Numerical results correspond to the dated reference execution.
