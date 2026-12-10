# CLL17 cost-effectiveness model

Reproducible R analysis of fixed-duration venetoclax–obinutuzumab (VO),
venetoclax–ibrutinib (VI), and continuous ibrutinib using CLL17 survival
data from a US payer perspective.

Model version **0.5.0**. Reference results: **20261208_232817**.
Public code publication: **10 December 2026**.

## Start here

- `CLL17_analysis.R`: the single executable analysis script.
- `inputs/CLL17_inputs.xlsx`: digitized OS and PFS on separate tabs.
  Other workbook tabs are reference copies; non-survival inputs are embedded
  in the R script. There are no original patient-level trial records.
- `renv.lock`: package versions from the tested R environment.
- `results/results/20261208_232817/`: latest numeric summaries, reconstruction
  diagnostics, clinical benchmark comparisons, and selected PDF figures.
- `docs/Clinical_assessment.txt`: external plausibility assessment,
  transferred-hazard assumptions, and primary clinical references.
- `inputs/Price_source_ledger.csv`: verified manufacturer-reported BTKi WACs,
  source row locators, exact NDCs, and source-file checksum.

The manuscript, author title page, private review correspondence, historical
runs, generated R objects, and large per-draw simulation files are not included
in this public repository. A full run regenerates model outputs from Excel.

## Reproduce

Use R 4.6.1 for closest replication. Install R and required operating-system
libraries first. In R, set this package folder as the working directory:

```r
install.packages("renv", repos = "https://cloud.r-project.org")
renv::restore(lockfile = "renv.lock", prompt = FALSE)
source("CLL17_analysis.R")
```

Alternatively run `Rscript CLL17_analysis.R` from a configured R environment.
Execution installs nothing and downloads no clinical data. It starts from the
Excel coordinates and does not depend on private folders or saved fits.
`renv.lock` records the tested package versions; this release was rerun in the
available Windows R environment. A clean-machine restoration has not been
verified. Check `RUN_STATUS.txt`, `validation_checks.csv`, `peer_review_validation.csv`,
`sessionInfo.txt`, and `input_md5.txt` in the new run before interpreting results.
Public-file SHA256 hashes are in `SHA256SUMS.txt`.

## Scientific specification

Monthly three-state partitioned survival, 40-year horizon, 3% annual discounting,
2026 USD, and $150,000/QALY analytic benchmark. First-line schedules follow
CLL17. Early treatment stopping follows progression only; toxicity
discontinuation is not modeled. Death ends exposure. Finite planned completion
does not itself trigger a later regimen.

The selected Gompertz PFS/exponential OS pairs use a sum of marginal
likelihoods under an exact cumulative-hazard ordering constraint. The default
`ordered_bootstrap` method builds 1,000 refits per arm and samples whole
endpoint-parameter pairs in 5,000 PSA draws. Original endpoint linkage is
unknown; this is not a patient-level joint likelihood. The prior sampler is
available with `survival_method = "independent_screened"`. Method references and assumptions are recorded in the script and
`docs/Clinical_assessment.txt`.

The downstream cost overlay uses the observed first subsequent-regimen mix
and external exposure proxies. Immediate 100% uptake is a reference assumption;
joint 50/75/100% uptake and 0/6/12-month delay scenarios are reported. TLS is
charged at entry. Antibody acquisition and administration/support follow a
six-cycle retained-dose calendar proxy. Other medical bundles retain assumed
within-course allocation. Later lines and state-specific switch hazards are
not identified from these aggregate data.

The reference PSA fixes drug prices and external exposure rates. **Separate
expanded economic PSAs** use mean-one lognormal multipliers: moderate price/
rate CV 10%/25% and broad 20%/50%. These CVs are assumptions, not empirical
standard errors. Drug-specific prices and regimen-specific rates are shared
across arms. Original linkage, model-family selection, correlated price
changes, net rebates, and all structural uncertainty are not propagated.


## Interpretation and limits

The reference selection uses the lowest summed marginal PFS/OS AIC among
eligible pairs, followed by ordering-constrained refitting of the selected
families. Numerical consistency does not establish clinical tail validity.
External long-term trial benchmarks challenge the original PFS extrapolation,
particularly for ibrutinib. Population differences limit cross-trial inference.
The reference is retained as the AIC-based analysis; externally informed tails
after years 3 or 4 are separate structural sensitivity analyses.

In those external-tail scenarios, VI costs less but produces fewer QALYs than
VO; its net monetary benefit remains positive at $150,000/QALY. No CEAC was
estimated for those alternatives. The reference 89.2% conditional probability
must not be attributed to them. Independent clinician appraisal has not been
performed. This exploratory comparison is not a validated reimbursement rule.

Both previously unresolved BTKi bottle WACs match the manufacturer-reported
January 2026 Texas DSHS disclosures. These are list prices, not net payer
expenditure. Some supportive-care costs and downstream treatment assumptions
remain proxies. See the source ledger and clinical assessment for detail.

All 21 core and four review-specific numerical checks passed in the archived
reference run. A clean-machine dependency restoration has not been verified.
Read the checks and run status produced by your own execution.

## Citation and licensing

Repository: https://github.com/Kamel300/CLL17-cost-effectiveness

Use `CITATION.cff` for software attribution. No Zenodo DOI or published
manuscript DOI has been assigned to this repository.

The MIT license applies to original project code and documentation. Published
trial evidence and third-party source materials retain their original rights;
their inclusion or citation does not relicense them under MIT. The unchanged
Texas DSHS source workbook is supplied for input provenance.

## Published checksums

`SHA256SUMS.txt` covers the public files except itself and the GitHub-created
`LICENSE`. The analysis script and digitized workbook are unchanged from the
verified model run. Generated `.rds` files, per-draw CSVs, and local run logs
are excluded; the single R script can regenerate them.
