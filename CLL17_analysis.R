# CLL17 cost effectiveness analysis ----
# One executable script. No external R modules, saved fits or private paths.
# Run from a terminal: Rscript CLL17_analysis.R
# Or open this folder as the working directory in RStudio and source the script.
#
# Reading order:
# 1. Run settings and dependency checks
# 2. Embedded non-survival input tables
# 3. Read the OS and PFS Excel sheets
# 4. Survival reconstruction, candidate fitting and paired selection
# 5. State occupancy, treatment exposure and economic calculations
# 6. Scenario, one-way and conditional probabilistic analyses
# 7. Numerical validation and reporting
# 8. Run the workflow
#
# Scientific scope: exploratory CLL17 comparison, not a validated policy model.
# Reconstructed records are pseudo-IPD. The two-event tolerance, conditional
# survival sampling and provisional costs remain disclosed in README.md.

# ==========================================================================
# 1. Run settings and dependency checks ----
# ==========================================================================
options(stringsAsFactors = FALSE, width = 100)
options(contrasts = c("contr.treatment", "contr.poly"))
Sys.setenv(TZ = "UTC")

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
source_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
project_dir <- if (!is.null(source_file)) {
  dirname(normalizePath(source_file, mustWork = TRUE))
} else if (length(script_argument)) {
  dirname(normalizePath(sub("^--file=", "", script_argument[1]),
    mustWork = TRUE
  ))
} else {
  normalizePath(getwd(), mustWork = TRUE)
}

# Install packages explicitly in your own R library before running. This script
# does not install software, fetch clinical data or silently reuse old fits.
required_packages <- c(
  "tidyverse", "readxl", "survival", "flexsurv",
  "IPDfromKM", "dampack", "gt", "ragg", "jsonlite"
)
missing_packages <- required_packages[!vapply(required_packages,
  requireNamespace, logical(1),
  quietly = TRUE
)]
if (length(missing_packages)) {
  stop("Install the packages listed in README.md. Missing: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}
suppressPackageStartupMessages(library(tidyverse))

# Change these controls for a new analysis; keep the published reference values
# for replication. A full run starts from the supplied Excel coordinates.
run_settings <- list(
  horizon_years = 40,
  cycle_years = 1 / 12,
  discount_cost = 0.03,
  discount_qaly = 0.03,
  wtp = 150000,
  wtp_grid = seq(0, 250000, 5000),
  psa_draws = 5000,
  # Use "independent_screened" to reproduce the prior survival sampler.
  survival_method = "ordered_bootstrap",
  bootstrap_refits = 1000,
  seed = 20261012,
  candidate_families = c(
    "exp", "weibull", "gompertz", "lnorm", "llogis",
    "gengamma"
  )
)

# Each run gets its own directory. A failed run leaves its log and diagnostics
# for inspection and cannot overwrite a previous successful run.
run_id <- format(Sys.time(), "%Y%m%d_%H%M%S", tz = "UTC")
result_dir <- file.path(project_dir, "results", "results", run_id)
table_dir <- file.path(project_dir, "results", "tables", run_id)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# ==========================================================================
# 2. Embedded non-survival inputs ----
# ==========================================================================
# Values are frozen to the analysis reported in the manuscript. Source URLs,
# units, uncertainty assumptions and provenance are retained. EXTRACTED means
# extracted from a source; it does not imply clinical or economic validation.
# The matching non-survival Excel tabs are reference copies, not model controls.
# Input table: adverse_events ----
adverse_events <- tibble::tribble(
  ~strategy, ~event, ~grade, ~probability_parameter, ~cost_parameter,
  ~disutility_parameter, ~duration_parameter, ~data_status, ~onset_years,

  "VO", "neutropenia", "3-4", "ae_prob_neutropenia_VO", "ae_cost_neutropenia",
  "ae_disutility_neutropenia", "ae_days_neutropenia", "PROXY", 0.0,

  "VI", "neutropenia", "3-4", "ae_prob_neutropenia_VI", "ae_cost_neutropenia",
  "ae_disutility_neutropenia", "ae_days_neutropenia", "PROXY", 0.0,

  "I", "neutropenia", "3-4", "ae_prob_neutropenia_I", "ae_cost_neutropenia",
  "ae_disutility_neutropenia", "ae_days_neutropenia", "PROXY", 0.0,

  "VO", "febrile_neutropenia", "3-4", "ae_prob_febrile_neutropenia_VO",
  "ae_cost_febrile_neutropenia", "ae_disutility_febrile_neutropenia",
  "ae_days_febrile_neutropenia", "PROXY", 0.0,

  "VI", "febrile_neutropenia", "3-4", "ae_prob_febrile_neutropenia_VI",
  "ae_cost_febrile_neutropenia", "ae_disutility_febrile_neutropenia",
  "ae_days_febrile_neutropenia", "PROXY", 0.0,

  "I", "febrile_neutropenia", "3-4", "ae_prob_febrile_neutropenia_I",
  "ae_cost_febrile_neutropenia",
  "ae_disutility_febrile_neutropenia", "ae_days_febrile_neutropenia", "PROXY",
  0.0,

  "VO", "thrombocytopenia", "3-4", "ae_prob_thrombocytopenia_VO",
  "ae_cost_thrombocytopenia",
  "ae_disutility_thrombocytopenia", "ae_days_thrombocytopenia", "PROXY", 0.0,

  "VI", "thrombocytopenia", "3-4", "ae_prob_thrombocytopenia_VI",
  "ae_cost_thrombocytopenia",
  "ae_disutility_thrombocytopenia", "ae_days_thrombocytopenia", "PROXY", 0.0,

  "I", "thrombocytopenia", "3-4", "ae_prob_thrombocytopenia_I",
  "ae_cost_thrombocytopenia",
  "ae_disutility_thrombocytopenia", "ae_days_thrombocytopenia", "PROXY", 0.0,

  "VO", "anemia", "3-4", "ae_prob_anemia_VO", "ae_cost_anemia",
  "ae_disutility_anemia",
  "ae_days_anemia", "PROXY", 0.0,

  "VI", "anemia", "3-4", "ae_prob_anemia_VI", "ae_cost_anemia",
  "ae_disutility_anemia",
  "ae_days_anemia", "PROXY", 0.0,

  "I", "anemia", "3-4", "ae_prob_anemia_I", "ae_cost_anemia",
  "ae_disutility_anemia",
  "ae_days_anemia", "PROXY", 0.0,

  "VO", "pneumonia", "3-4", "ae_prob_pneumonia_VO", "ae_cost_pneumonia",
  "ae_disutility_pneumonia",
  "ae_days_pneumonia", "PROXY", 0.0,

  "VI", "pneumonia", "3-4", "ae_prob_pneumonia_VI", "ae_cost_pneumonia",
  "ae_disutility_pneumonia",
  "ae_days_pneumonia", "PROXY", 0.0,

  "I", "pneumonia", "3-4", "ae_prob_pneumonia_I", "ae_cost_pneumonia",
  "ae_disutility_pneumonia",
  "ae_days_pneumonia", "PROXY", 0.0,

  "VO", "sepsis", "3-4", "ae_prob_sepsis_VO", "ae_cost_sepsis",
  "ae_disutility_sepsis",
  "ae_days_sepsis", "PROXY", 0.0,

  "VI", "sepsis", "3-4", "ae_prob_sepsis_VI", "ae_cost_sepsis",
  "ae_disutility_sepsis",
  "ae_days_sepsis", "PROXY", 0.0,

  "I", "sepsis", "3-4", "ae_prob_sepsis_I", "ae_cost_sepsis",
  "ae_disutility_sepsis",
  "ae_days_sepsis", "PROXY", 0.0,

  "VO", "infusion_reaction", "3-4", "ae_prob_infusion_reaction_VO",
  "ae_cost_infusion_reaction",
  "ae_disutility_infusion_reaction", "ae_days_infusion_reaction", "PROXY", 0.0,

  "VI", "infusion_reaction", "3-4", "ae_prob_infusion_reaction_VI",
  "ae_cost_infusion_reaction",
  "ae_disutility_infusion_reaction", "ae_days_infusion_reaction", "PROXY", 0.0,

  "I", "infusion_reaction", "3-4", "ae_prob_infusion_reaction_I",
  "ae_cost_infusion_reaction",
  "ae_disutility_infusion_reaction", "ae_days_infusion_reaction", "PROXY", 0.0,

  "VO", "diarrhea", "3-4", "ae_prob_diarrhea_VO", "ae_cost_diarrhea",
  "ae_disutility_diarrhea",
  "ae_days_diarrhea", "PROXY", 0.0,

  "VI", "diarrhea", "3-4", "ae_prob_diarrhea_VI", "ae_cost_diarrhea",
  "ae_disutility_diarrhea",
  "ae_days_diarrhea", "PROXY", 0.0,

  "I", "diarrhea", "3-4", "ae_prob_diarrhea_I", "ae_cost_diarrhea",
  "ae_disutility_diarrhea",
  "ae_days_diarrhea", "PROXY", 0.0,

  "VO", "atrial_fibrillation", "3-4", "ae_prob_atrial_fibrillation_VO",
  "ae_cost_atrial_fibrillation", "ae_disutility_atrial_fibrillation",
  "ae_days_atrial_fibrillation", "PROXY", 0.0,

  "VI", "atrial_fibrillation", "3-4", "ae_prob_atrial_fibrillation_VI",
  "ae_cost_atrial_fibrillation", "ae_disutility_atrial_fibrillation",
  "ae_days_atrial_fibrillation", "PROXY", 0.0,

  "I", "atrial_fibrillation", "3-4", "ae_prob_atrial_fibrillation_I",
  "ae_cost_atrial_fibrillation",
  "ae_disutility_atrial_fibrillation", "ae_days_atrial_fibrillation", "PROXY",
  0.0,

  "VO", "cardiac_arrest", "3-4", "ae_prob_cardiac_arrest_VO",
  "ae_cost_cardiac_arrest",
  "ae_disutility_cardiac_arrest", "ae_days_cardiac_arrest", "PROXY", 0.0,

  "VI", "cardiac_arrest", "3-4", "ae_prob_cardiac_arrest_VI",
  "ae_cost_cardiac_arrest",
  "ae_disutility_cardiac_arrest", "ae_days_cardiac_arrest", "PROXY", 0.0,

  "I", "cardiac_arrest", "3-4", "ae_prob_cardiac_arrest_I",
  "ae_cost_cardiac_arrest",
  "ae_disutility_cardiac_arrest", "ae_days_cardiac_arrest", "PROXY", 0.0,

  "VO", "cardiac_failure", "3-4", "ae_prob_cardiac_failure_VO",
  "ae_cost_cardiac_failure",
  "ae_disutility_cardiac_failure", "ae_days_cardiac_failure", "PROXY", 0.0,

  "VI", "cardiac_failure", "3-4", "ae_prob_cardiac_failure_VI",
  "ae_cost_cardiac_failure",
  "ae_disutility_cardiac_failure", "ae_days_cardiac_failure", "PROXY", 0.0,

  "I", "cardiac_failure", "3-4", "ae_prob_cardiac_failure_I",
  "ae_cost_cardiac_failure",
  "ae_disutility_cardiac_failure", "ae_days_cardiac_failure", "PROXY", 0.0,

  "VO", "myocardial_infarction", "3-4", "ae_prob_myocardial_infarction_VO",
  "ae_cost_myocardial_infarction", "ae_disutility_myocardial_infarction",
  "ae_days_myocardial_infarction", "PROXY", 0.0,

  "VI", "myocardial_infarction", "3-4", "ae_prob_myocardial_infarction_VI",
  "ae_cost_myocardial_infarction", "ae_disutility_myocardial_infarction",
  "ae_days_myocardial_infarction", "PROXY", 0.0,

  "I", "myocardial_infarction", "3-4", "ae_prob_myocardial_infarction_I",
  "ae_cost_myocardial_infarction", "ae_disutility_myocardial_infarction",
  "ae_days_myocardial_infarction", "PROXY", 0.0,

  "VO", "deterioration", "3-4", "ae_prob_deterioration_VO",
  "ae_cost_deterioration",
  "ae_disutility_deterioration", "ae_days_deterioration", "PROXY", 0.0,

  "VI", "deterioration", "3-4", "ae_prob_deterioration_VI",
  "ae_cost_deterioration",
  "ae_disutility_deterioration", "ae_days_deterioration", "PROXY", 0.0,

  "I", "deterioration", "3-4", "ae_prob_deterioration_I",
  "ae_cost_deterioration",
  "ae_disutility_deterioration", "ae_days_deterioration", "PROXY", 0.0,

  "VO", "pyrexia", "3-4", "ae_prob_pyrexia_VO", "ae_cost_pyrexia",
  "ae_disutility_pyrexia",
  "ae_days_pyrexia", "PROXY", 0.0,

  "VI", "pyrexia", "3-4", "ae_prob_pyrexia_VI", "ae_cost_pyrexia",
  "ae_disutility_pyrexia",
  "ae_days_pyrexia", "PROXY", 0.0,

  "I", "pyrexia", "3-4", "ae_prob_pyrexia_I", "ae_cost_pyrexia",
  "ae_disutility_pyrexia",
  "ae_days_pyrexia", "PROXY", 0.0,

  "VO", "covid", "3-4", "ae_prob_covid_VO", "ae_cost_covid",
  "ae_disutility_covid", "ae_days_covid",
  "PROXY", 0.0,

  "VI", "covid", "3-4", "ae_prob_covid_VI", "ae_cost_covid",
  "ae_disutility_covid", "ae_days_covid",
  "PROXY", 0.0,

  "I", "covid", "3-4", "ae_prob_covid_I", "ae_cost_covid",
  "ae_disutility_covid", "ae_days_covid",
  "PROXY", 0.0,

  "VO", "fungal_infection", "3-4", "ae_prob_fungal_infection_VO",
  "ae_cost_fungal_infection",
  "ae_disutility_fungal_infection", "ae_days_fungal_infection", "PROXY", 0.0,

  "VI", "fungal_infection", "3-4", "ae_prob_fungal_infection_VI",
  "ae_cost_fungal_infection",
  "ae_disutility_fungal_infection", "ae_days_fungal_infection", "PROXY", 0.0,

  "I", "fungal_infection", "3-4", "ae_prob_fungal_infection_I",
  "ae_cost_fungal_infection",
  "ae_disutility_fungal_infection", "ae_days_fungal_infection", "PROXY", 0.0,

  "VO", "neutropenic_sepsis", "3-4", "ae_prob_neutropenic_sepsis_VO",
  "ae_cost_neutropenic_sepsis",
  "ae_disutility_neutropenic_sepsis", "ae_days_neutropenic_sepsis", "PROXY",
  0.0,

  "VI", "neutropenic_sepsis", "3-4", "ae_prob_neutropenic_sepsis_VI",
  "ae_cost_neutropenic_sepsis",
  "ae_disutility_neutropenic_sepsis", "ae_days_neutropenic_sepsis", "PROXY",
  0.0,

  "I", "neutropenic_sepsis", "3-4", "ae_prob_neutropenic_sepsis_I",
  "ae_cost_neutropenic_sepsis",
  "ae_disutility_neutropenic_sepsis", "ae_days_neutropenic_sepsis", "PROXY",
  0.0,

  "VO", "pulmonary_sepsis", "3-4", "ae_prob_pulmonary_sepsis_VO",
  "ae_cost_pulmonary_sepsis",
  "ae_disutility_pulmonary_sepsis", "ae_days_pulmonary_sepsis", "PROXY", 0.0,

  "VI", "pulmonary_sepsis", "3-4", "ae_prob_pulmonary_sepsis_VI",
  "ae_cost_pulmonary_sepsis",
  "ae_disutility_pulmonary_sepsis", "ae_days_pulmonary_sepsis", "PROXY", 0.0,

  "I", "pulmonary_sepsis", "3-4", "ae_prob_pulmonary_sepsis_I",
  "ae_cost_pulmonary_sepsis",
  "ae_disutility_pulmonary_sepsis", "ae_days_pulmonary_sepsis", "PROXY", 0.0,

  "VO", "septic_shock", "3-4", "ae_prob_septic_shock_VO",
  "ae_cost_septic_shock",
  "ae_disutility_septic_shock", "ae_days_septic_shock", "PROXY", 0.0,

  "VI", "septic_shock", "3-4", "ae_prob_septic_shock_VI",
  "ae_cost_septic_shock",
  "ae_disutility_septic_shock", "ae_days_septic_shock", "PROXY", 0.0,

  "I", "septic_shock", "3-4", "ae_prob_septic_shock_I", "ae_cost_septic_shock",
  "ae_disutility_septic_shock", "ae_days_septic_shock", "PROXY", 0.0,

  "VO", "hemorrhage", "3-4", "ae_prob_hemorrhage_VO", "ae_cost_hemorrhage",
  "ae_disutility_hemorrhage", "ae_days_hemorrhage", "PROXY", 0.0,

  "VI", "hemorrhage", "3-4", "ae_prob_hemorrhage_VI", "ae_cost_hemorrhage",
  "ae_disutility_hemorrhage", "ae_days_hemorrhage", "PROXY", 0.0,

  "I", "hemorrhage", "3-4", "ae_prob_hemorrhage_I", "ae_cost_hemorrhage",
  "ae_disutility_hemorrhage", "ae_days_hemorrhage", "PROXY", 0.0,

  "VO", "tls", "3-4", "ae_prob_tls_VO", "ae_cost_tls", "ae_disutility_tls",
  "ae_days_tls", "PROXY",
  0.0,

  "VI", "tls", "3-4", "ae_prob_tls_VI", "ae_cost_tls", "ae_disutility_tls",
  "ae_days_tls", "PROXY",
  0.0,

  "I", "tls", "3-4", "ae_prob_tls_I", "ae_cost_tls", "ae_disutility_tls",
  "ae_days_tls", "PROXY",
  0.0,

  "VO", "cerebral_hemorrhage", "3-4", "ae_prob_cerebral_hemorrhage_VO",
  "ae_cost_cerebral_hemorrhage", "ae_disutility_cerebral_hemorrhage",
  "ae_days_cerebral_hemorrhage", "PROXY", 0.0,

  "VI", "cerebral_hemorrhage", "3-4", "ae_prob_cerebral_hemorrhage_VI",
  "ae_cost_cerebral_hemorrhage", "ae_disutility_cerebral_hemorrhage",
  "ae_days_cerebral_hemorrhage", "PROXY", 0.0,

  "I", "cerebral_hemorrhage", "3-4", "ae_prob_cerebral_hemorrhage_I",
  "ae_cost_cerebral_hemorrhage",
  "ae_disutility_cerebral_hemorrhage", "ae_days_cerebral_hemorrhage", "PROXY",
  0.0,

  "VO", "stroke", "3-4", "ae_prob_stroke_VO", "ae_cost_stroke",
  "ae_disutility_stroke",
  "ae_days_stroke", "PROXY", 0.0,

  "VI", "stroke", "3-4", "ae_prob_stroke_VI", "ae_cost_stroke",
  "ae_disutility_stroke",
  "ae_days_stroke", "PROXY", 0.0,

  "I", "stroke", "3-4", "ae_prob_stroke_I", "ae_cost_stroke",
  "ae_disutility_stroke",
  "ae_days_stroke", "PROXY", 0.0,

  "VO", "pleural_effusion", "3-4", "ae_prob_pleural_effusion_VO",
  "ae_cost_pleural_effusion",
  "ae_disutility_pleural_effusion", "ae_days_pleural_effusion", "PROXY", 0.0,

  "VI", "pleural_effusion", "3-4", "ae_prob_pleural_effusion_VI",
  "ae_cost_pleural_effusion",
  "ae_disutility_pleural_effusion", "ae_days_pleural_effusion", "PROXY", 0.0,

  "I", "pleural_effusion", "3-4", "ae_prob_pleural_effusion_I",
  "ae_cost_pleural_effusion",
  "ae_disutility_pleural_effusion", "ae_days_pleural_effusion", "PROXY", 0.0,

  "VO", "hypertension", "3-4", "ae_prob_hypertension_VO",
  "ae_cost_hypertension",
  "ae_disutility_hypertension", "ae_days_hypertension", "PROXY", 0.0,

  "VI", "hypertension", "3-4", "ae_prob_hypertension_VI",
  "ae_cost_hypertension",
  "ae_disutility_hypertension", "ae_days_hypertension", "PROXY", 0.0,

  "I", "hypertension", "3-4", "ae_prob_hypertension_I", "ae_cost_hypertension",
  "ae_disutility_hypertension", "ae_days_hypertension", "PROXY", 0.0
)

# Input table: ae_scope ----
ae_scope <- tibble::tribble(
  ~preferred_term, ~included, ~reason,
  "Neutropenia", "yes", paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Febrile neutropenia", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Thrombocytopenia", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Anemia", "yes", paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Pneumonia", "yes", paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Sepsis", "yes", paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Infusion-related reaction", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Diarrhea", "yes", paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Atrial fibrillation", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Cardiac arrest", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Cardiac failure", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Myocardial infarction", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "General physical health deterioration", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Pyrexia", "yes", paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "COVID-19", "yes", paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Fungal infection", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Neutropenic sepsis", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Pulmonary sepsis", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Septic shock", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Post-procedural hemorrhage", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Tumor lysis syndrome", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Cerebral hemorrhage", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Cerebrovascular accident", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Pleural effusion", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Hypertension", "yes",
  paste0(
    "Cumulative grade3+4 once;source or explicit proxy cost/",
    "decrement/duration"
  ),
  "Neutrophil count decreased", "no", "Overlapping cytopenia laboratory term",
  "Platelet count decreased", "no", "Overlapping cytopenia laboratory term",
  "Lung adenocarcinoma", "no",
  paste0(
    "Persistent second cancer/Richter: missing joint utilities ",
    "and valid episode costing; captured survival, extra costs ",
    "require separate scenario"
  ),
  "Oesophageal adenocarcinoma", "no",
  paste0(
    "Persistent second cancer/Richter: missing joint utilities ",
    "and valid episode costing; captured survival, extra costs ",
    "require separate scenario"
  ),
  "Richter's syndrome", "no",
  paste0(
    "Persistent second cancer/Richter: missing joint utilities ",
    "and valid episode costing; captured survival, extra costs ",
    "require separate scenario"
  ),
  "Transitional cell carcinoma", "no",
  paste0(
    "Persistent second cancer/Richter: missing joint utilities ",
    "and valid episode costing; captured survival, extra costs ",
    "require separate scenario"
  )
)

# Input table: background_mortality ----
background_mortality <- tibble::tribble(
  ~time_years, ~cumulative_hazard, ~data_status,
  0.0, 0.0, "PROXY",
  1.0, 0.015115906255017804, "PROXY",
  2.0, 0.03131355637406303, "PROXY",
  3.0, 0.048700304092035324, "PROXY",
  4.0, 0.06732080693773095, "PROXY",
  5.0, 0.08719004097906241, "PROXY",
  6.0, 0.10857327494781703, "PROXY",
  7.0, 0.13173633368976836, "PROXY",
  8.0, 0.15683402965283563, "PROXY",
  9.0, 0.18423156160540066, "PROXY",
  10.0, 0.21426067781138444, "PROXY",
  11.0, 0.2472165856493711, "PROXY",
  12.0, 0.282798218984545, "PROXY",
  13.0, 0.32337706807668876, "PROXY",
  14.0, 0.3680059824410585, "PROXY",
  15.0, 0.41828058957932834, "PROXY",
  16.0, 0.4739564714970133, "PROXY",
  17.0, 0.5369664460819422, "PROXY",
  18.0, 0.6065757633429821, "PROXY",
  19.0, 0.6847157142944297, "PROXY",
  20.0, 0.7713969299409924, "PROXY",
  21.0, 0.8683891914668956, "PROXY",
  22.0, 0.9780346441350082, "PROXY",
  23.0, 1.101745793512579, "PROXY",
  24.0, 1.2410320842420812, "PROXY",
  25.0, 1.3974918338927933, "PROXY",
  26.0, 1.5728002044347693, "PROXY",
  27.0, 1.7686929594509502, "PROXY",
  28.0, 1.9869458973787348, "PROXY",
  29.0, 2.2293500686679466, "PROXY",
  30.0, 2.4976831222116926, "PROXY",
  31.0, 2.793677501672515, "PROXY",
  32.0, 3.1189862609220063, "PROXY",
  33.0, 3.475147900554138, "PROXY",
  34.0, 3.863551175767969, "PROXY",
  35.0, 4.250987257200272, "PROXY",
  36.0, 4.637459811165428, "PROXY",
  37.0, 5.022974337152595, "PROXY",
  38.0, 5.407538125820698, "PROXY",
  39.0, 5.7911602038695085, "PROXY",
  40.0, 6.1738512666633865, "PROXY",
  41.0, 6.55562359966008, "PROXY",
  42.0, 6.936490989845042, "PROXY",
  43.0, 7.316468628489062, "PROXY",
  44.0, 7.6955730066317605, "PROXY",
  45.0, 8.073821804745087, "PROXY",
  46.0, 8.45123377804978, "PROXY",
  47.0, 8.827828638945435, "PROXY",
  48.0, 9.203626937973791, "PROXY",
  49.0, 9.578649944668154, "PROXY",
  50.0, 9.952919529553487, "PROXY",
  51.0, 10.326458048455406, "PROXY",
  52.0, 10.699288230156467, "PROXY",
  53.0, 11.071433068309055, "PROXY",
  54.0, 11.442915718379634, "PROXY",
  55.0, 11.813759400263162, "PROXY",
  56.0, 12.183987307072204, "PROXY",
  57.0, 12.553622520475743, "PROXY",
  58.0, 12.922687932840276, "PROXY",
  59.0, 13.29120617631227, "PROXY",
  60.0, 13.659199558877981, "PROXY"
)

# Input table: infusion_schedule ----
infusion_schedule <- tibble::tribble(
  ~strategy, ~day, ~dose_1000mg, ~additional_hours, ~data_status,

  "VO", 0.0, 0.1, 3.0, "EXTRACTED",

  "VO", 1.0, 0.9, 3.0, "EXTRACTED",

  "VO", 7.0, 1.0, 2.0, "EXTRACTED",

  "VO", 14.0, 1.0, 2.0, "EXTRACTED",

  "VO", 28.0, 1.0, 2.0, "EXTRACTED",

  "VO", 56.0, 1.0, 2.0, "EXTRACTED",

  "VO", 84.0, 1.0, 2.0, "EXTRACTED",

  "VO", 112.0, 1.0, 2.0, "EXTRACTED",

  "VO", 140.0, 1.0, 2.0, "EXTRACTED"
)

# Input table: numbers_at_risk ----
numbers_at_risk <- tibble::tribble(
  ~strategy, ~endpoint, ~time_months, ~n_at_risk, ~source_location,
  ~data_status,

  "VO", "PFS", 0.0, 303.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VO", "PFS", 12.0, 278.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VO", "PFS", 24.0, 256.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VO", "PFS", 36.0, 77.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VO", "PFS", 48.0, 0.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VI", "PFS", 0.0, 305.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VI", "PFS", 12.0, 278.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VI", "PFS", 24.0, 267.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VI", "PFS", 36.0, 82.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VI", "PFS", 48.0, 0.0, "Article Figure 1 PDF7", "EXTRACTED",

  "I", "PFS", 0.0, 301.0, "Article Figure 1 PDF7", "EXTRACTED",

  "I", "PFS", 12.0, 267.0, "Article Figure 1 PDF7", "EXTRACTED",

  "I", "PFS", 24.0, 243.0, "Article Figure 1 PDF7", "EXTRACTED",

  "I", "PFS", 36.0, 94.0, "Article Figure 1 PDF7", "EXTRACTED",

  "I", "PFS", 48.0, 1.0, "Article Figure 1 PDF7", "EXTRACTED",

  "VO", "OS", 0.0, 303.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VO", "OS", 12.0, 284.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VO", "OS", 24.0, 269.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VO", "OS", 36.0, 102.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VO", "OS", 48.0, 0.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VI", "OS", 0.0, 305.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VI", "OS", 12.0, 281.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VI", "OS", 24.0, 279.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VI", "OS", 36.0, 114.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "VI", "OS", 48.0, 1.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "I", "OS", 0.0, 301.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "I", "OS", 12.0, 284.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "I", "OS", 24.0, 276.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "I", "OS", 36.0, 141.0, "Appendix Figure S6 PDF24", "EXTRACTED",

  "I", "OS", 48.0, 2.0, "Appendix Figure S6 PDF24", "EXTRACTED"
)

# Input table: oral_schedule ----
oral_schedule <- tibble::tribble(
  ~strategy, ~drug, ~start_day, ~end_day, ~dose_fraction, ~price_parameter,
  ~rdi_parameter, ~data_status,

  "I", "ibrutinib", 0.0, 36525.0, 1.0, "cost_ibrutinib_day", "rdi_ibr_I",
  "EXTRACTED",

  "VI", "ibrutinib", 0.0, 420.0, 1.0, "cost_ibrutinib_day", "rdi_ibr_VI",
  "EXTRACTED",

  "VO", "venetoclax", 21.0, 28.0, 0.05, "cost_venetoclax_day", "rdi_ven_VO",
  "EXTRACTED",

  "VO", "venetoclax", 28.0, 35.0, 0.125, "cost_venetoclax_day", "rdi_ven_VO",
  "EXTRACTED",

  "VO", "venetoclax", 35.0, 42.0, 0.25, "cost_venetoclax_day", "rdi_ven_VO",
  "EXTRACTED",

  "VO", "venetoclax", 42.0, 49.0, 0.5, "cost_venetoclax_day", "rdi_ven_VO",
  "EXTRACTED",

  "VO", "venetoclax", 49.0, 336.0, 1.0, "cost_venetoclax_day", "rdi_ven_VO",
  "EXTRACTED",

  "VI", "venetoclax", 84.0, 91.0, 0.05, "cost_venetoclax_day", "rdi_ven_VI",
  "EXTRACTED",

  "VI", "venetoclax", 91.0, 98.0, 0.125, "cost_venetoclax_day", "rdi_ven_VI",
  "EXTRACTED",

  "VI", "venetoclax", 98.0, 105.0, 0.25, "cost_venetoclax_day", "rdi_ven_VI",
  "EXTRACTED",

  "VI", "venetoclax", 105.0, 112.0, 0.5, "cost_venetoclax_day", "rdi_ven_VI",
  "EXTRACTED",

  "VI", "venetoclax", 112.0, 420.0, 1.0, "cost_venetoclax_day", "rdi_ven_VI",
  "EXTRACTED"
)

# Input table: parameters ----
parameters <- tibble::tribble(
  ~parameter, ~label, ~value, ~distribution, ~sd, ~low, ~high, ~unit, ~source,
  ~data_status, ~uncertainty_note, ~alpha, ~beta,

  # cost_ibrutinib_day: Ibrutinib 420mg full dose day
  "cost_ibrutinib_day", "Ibrutinib 420mg full dose day", 353.9771428571429,
  "fixed", 0.0,
  283.18171428571435, 424.77257142857144, "USD/day",
  paste0(
    "https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "EXTRACTED",
  paste0(
    "Observed list price fixed in PSA; +/-20% net-price OWSA ",
    "is a scenario, not sampling CI"
  ),
  NA_real_, NA_real_,

  # cost_venetoclax_day: Venetoclax 400mg full dose day
  "cost_venetoclax_day", "Venetoclax 400mg full dose day", 536.308, "fixed",
  0.0, 429.0464,
  643.5695999999999, "USD/day",
  paste0(
    "https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "EXTRACTED", paste0(
    "Full-dose linear tablet proration; separate pack-wastage ",
    "scenario"
  ), NA_real_,
  NA_real_,

  # cost_acalabrutinib_day: Acalabrutinib100mgBID quoted full dose price
  "cost_acalabrutinib_day", "Acalabrutinib100mgBID quoted full dose price",
  543.4676666666667,
  "fixed", 0.0, 434.77413333333334, 652.1612, "USD/day",
  paste0(
    "https://www.dshs.texas.gov/sites/default/files/CP-TexasRX/",
    "files/2026-annual-wac-report_1126.xlsx"
  ),
  "EXTRACTED", paste0(
    "Manufacturer-reported Jan2026 WAC; Texas DSHS row6211. ",
    "NDC00310351260; 60x100mg tablets. List, not net price."
  ), NA_real_,
  NA_real_,

  # cost_zanubrutinib_day: Zanubrutinib320mg quoted full dose price
  "cost_zanubrutinib_day", "Zanubrutinib320mg quoted full dose price",
  555.7666666666667, "fixed",
  0.0, 444.61333333333334, 666.92, "USD/day",
  paste0(
    "https://www.dshs.texas.gov/sites/default/files/CP-TexasRX/",
    "files/2026-annual-wac-report_1126.xlsx"
  ),
    "EXTRACTED", paste0("Manufacturer-reported Jan2026 WAC; ",
    "Texas DSHS row9963. NDC72579012201; 60x160mg. List price."),
  NA_real_, NA_real_,

  # cost_obinutuzumab_1000mg: cost_obinutuzumab_1000mg
  "cost_obinutuzumab_1000mg", "cost_obinutuzumab_1000mg", 8503.9, "fixed",
  0.0, 6803.12,
  10204.679999999998, "USD/1000mg",
  paste0(
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip"
  ),
  "EXTRACTED",
  "2026 Q4 allowed-payment benchmark;price variation scenario only", NA_real_,
  NA_real_,

  # cost_infusion_visit: cost_infusion_visit
  "cost_infusion_visit", "cost_infusion_visit", 133.27, "fixed", 0.0,
  106.61600000000001, 159.924,
  "USD/initial hour",
  "https://www.cms.gov/files/zip/rvu26d-updated-08-26-2026.zip", "EXTRACTED",
  "2026 Q4 allowed-payment benchmark;price variation scenario only", NA_real_,
  NA_real_,

  # cost_infusion_extra_hour: cost_infusion_extra_hour
  "cost_infusion_extra_hour", "cost_infusion_extra_hour", 28.39, "fixed", 0.0,
  22.712000000000003,
  34.068, "USD/additional billable hour",
  "https://www.cms.gov/files/zip/rvu26d-updated-08-26-2026.zip", "EXTRACTED",
  "2026 Q4 allowed-payment benchmark;price variation scenario only", NA_real_,
  NA_real_,

  # cost_pf_on_month: cost_pf_on_month
  "cost_pf_on_month", "cost_pf_on_month", 179.5966666666667, "gamma",
  35.91933333333334,
  143.67733333333337, 215.51600000000002, "USD/month",
  paste0(
    "https://doi.org/10.1007/s40273-020-00919-1 ; https://",
    "www.cms.gov/files/zip/rvu26d-updated-08-26-2026.zip"
  ),
  "PROXY",
  paste0(
    "Visit99214 plus CBC/CMP panel assumption; external annual ",
    "visit/test quantities; gamma20% CV assumed"
  ),
  NA_real_, NA_real_,

  # cost_pf_on_later_month: cost_pf_on_later_month
  "cost_pf_on_later_month", "cost_pf_on_later_month", 51.31333333333334,
  "gamma",
  10.262666666666668, 41.05066666666667, 61.57600000000001, "USD/month",
  paste0(
    "https://doi.org/10.1007/s40273-020-00919-1 ; https://",
    "www.cms.gov/files/zip/rvu26d-updated-08-26-2026.zip"
  ),
  "PROXY",
  paste0(
    "Visit99214 plus CBC/CMP panel assumption; external annual ",
    "visit/test quantities; gamma20% CV assumed"
  ),
  NA_real_, NA_real_,

  # cost_pf_off_month: cost_pf_off_month
  "cost_pf_off_month", "cost_pf_off_month", 51.31333333333334, "gamma",
  10.262666666666668,
  41.05066666666667, 61.57600000000001, "USD/month",
  paste0(
    "https://doi.org/10.1007/s40273-020-00919-1 ; https://",
    "www.cms.gov/files/zip/rvu26d-updated-08-26-2026.zip"
  ),
  "PROXY",
  paste0(
    "Visit99214 plus CBC/CMP panel assumption; external annual ",
    "visit/test quantities; gamma20% CV assumed"
  ),
  NA_real_, NA_real_,

  # cost_pd_month: PD routine visits and labs, excluding antileukemic drugs
  "cost_pd_month", "PD routine visits and labs, excluding antileukemic drugs",
  69.56273214285716,
  "gamma", 13.912546428571432, 55.650185714285726, 83.47527857142859,
  "USD/month",
  paste0(
    "https://doi.org/10.1007/s41669-025-00610-1 ; https://",
    "www.cms.gov/files/zip/october-2026-medicare-part-b-payment",
    "-limit-files-final.zip"
  ),
  "PROXY",
  paste0(
    "Canadian quantities repricedUS; CMP covers renal and ",
    "liver testing once; inpatient/imaging omitted here"
  ),
  NA_real_, NA_real_,

  # cost_subsequent_month: Legacy flat PD-month cost (unused in episode
  # reference)
  "cost_subsequent_month",
  "Legacy flat PD-month cost (unused in episode reference)", 0.0, "fixed",
  0.0, 0.0, 0.0, "USD/month", "Episode model in R/11_subsequent.R",
  "ASSUMPTION", NA_character_,
  NA_real_, NA_real_,

  # subsequent_cost_multiplier: Subsequent course cost uncertainty multiplier
  "subsequent_cost_multiplier",
  "Subsequent course cost uncertainty multiplier", 1.0, "gamma", 0.2,
  0.5, 1.5, "ratio", "Assumed gamma20% CV; not empirical uncertainty",
  "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # cost_subsequent_fixed_multiplier: Fixed medical/experimental course price
  # scaling
  "cost_subsequent_fixed_multiplier",
  "Fixed medical/experimental course price scaling", 1.0,
  "fixed", 0.0, 1.0, 1.0, "ratio",
  paste0(
    "Allows explicit sensitivity and zero-price accounting of ",
    "fixed subsequent components"
  ),
  "ASSUMPTION", NA_character_, NA_real_, NA_real_,

  # cost_future_medical_month: Unrelated future medical costs excluded in
  # reference
  "cost_future_medical_month",
  "Unrelated future medical costs excluded in reference", 0.0, "fixed",
  0.0, 0.0, 0.0, "USD/month",
  paste0(
    "Explicit exclusion; inclusion scenario uses age-sex ",
    "general-population values"
  ), "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # cost_terminal: Terminal care cost per death
  "cost_terminal", "Terminal care cost per death", 24007.962183077947,
  "gamma", 4801.59243661559,
  19206.36974646236, 28809.554619693536, "August2026 USD/death",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  paste0(
    "Historical model terminal estimate; medical-services CPI;",
    "20% CV assumed;window unresolved"
  ),
  NA_real_, NA_real_,

  # utility_pf: PF no-change CLL utility
  "utility_pf", "PF no-change CLL utility", 0.78, "beta",
  0.014839970320089041, 0.75, 0.82,
  "utility", "https://doi.org/10.1186/1477-7525-8-50", "PROXY",
  "UK general-public SG; SE=SD/sqrt89;external to CLL17", NA_real_, NA_real_,

  # utility_pd_ratio: PD/PF utility ratio
  "utility_pd_ratio", "PD/PF utility ratio", 0.8717948717948718, "beta",
  0.031840712930197676,
  0.8093870744516843, 0.9342026691380593, "ratio",
  "https://doi.org/10.1186/1477-7525-8-50",
  "ASSUMPTION",
  paste0(
    "Delta-method ratio SE assuming independent source means; ",
    "sampled ordered ratio is an uncertainty assumption"
  ),
  NA_real_, NA_real_,

  # utility_off_bonus: No extra off-treatment utility in reference
  "utility_off_bonus", "No extra off-treatment utility in reference", 0.0,
  "fixed", 0.0, 0.0, 0.0,
  "utility", "Common PF utility reference;off-treatment alternatives tested",
  "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # discontinue_VO: Additional nonprogression discontinuation hazard VO
  "discontinue_VO", "Additional nonprogression discontinuation hazard VO",
  0.0, "fixed", 0.0, 0.0,
  0.0, "per year",
  "PFS-based exposure with protocol caps; trueTTD unavailable", "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # discontinue_VI: Additional nonprogression discontinuation hazard VI
  "discontinue_VI", "Additional nonprogression discontinuation hazard VI",
  0.0, "fixed", 0.0, 0.0,
  0.0, "per year",
  "PFS-based exposure with protocol caps; trueTTD unavailable", "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # discontinue_I: Additional nonprogression discontinuation hazard I
  "discontinue_I", "Additional nonprogression discontinuation hazard I", 0.0,
  "fixed", 0.0, 0.0,
  0.0, "per year",
  "PFS-based exposure with protocol caps; trueTTD unavailable", "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # rdi_VO: Full dose intensity rdi_VO
  "rdi_VO", "Full dose intensity rdi_VO", 1.0, "fixed", 0.0, 1.0, 1.0,
  "proportion",
  paste0(
    "Full-dose prescription cost reference; trial medians only ",
    "in scenario"
  ), "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # rdi_VI: Full dose intensity rdi_VI
  "rdi_VI", "Full dose intensity rdi_VI", 1.0, "fixed", 0.0, 1.0, 1.0,
  "proportion",
  paste0(
    "Full-dose prescription cost reference; trial medians only ",
    "in scenario"
  ), "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # rdi_I: Full dose intensity rdi_I
  "rdi_I", "Full dose intensity rdi_I", 1.0, "fixed", 0.0, 1.0, 1.0,
  "proportion",
  paste0(
    "Full-dose prescription cost reference; trial medians only ",
    "in scenario"
  ), "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # rdi_ven_VO: Full dose intensity rdi_ven_VO
  "rdi_ven_VO", "Full dose intensity rdi_ven_VO", 1.0, "fixed", 0.0, 1.0, 1.0,
  "proportion",
  paste0(
    "Full-dose prescription cost reference; trial medians only ",
    "in scenario"
  ), "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # rdi_ven_VI: Full dose intensity rdi_ven_VI
  "rdi_ven_VI", "Full dose intensity rdi_ven_VI", 1.0, "fixed", 0.0, 1.0, 1.0,
  "proportion",
  paste0(
    "Full-dose prescription cost reference; trial medians only ",
    "in scenario"
  ), "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # rdi_ibr_VI: Full dose intensity rdi_ibr_VI
  "rdi_ibr_VI", "Full dose intensity rdi_ibr_VI", 1.0, "fixed", 0.0, 1.0, 1.0,
  "proportion",
  paste0(
    "Full-dose prescription cost reference; trial medians only ",
    "in scenario"
  ), "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # rdi_ibr_I: Full dose intensity rdi_ibr_I
  "rdi_ibr_I", "Full dose intensity rdi_ibr_I", 1.0, "fixed", 0.0, 1.0, 1.0,
  "proportion",
  paste0(
    "Full-dose prescription cost reference; trial medians only ",
    "in scenario"
  ), "ASSUMPTION",
  NA_character_, NA_real_, NA_real_,

  # cost_tls_VO: TLS prevention bundle VO
  "cost_tls_VO", "TLS prevention bundle VO", 23519.872930431437, "gamma",
  4703.974586086288,
  18815.89834434515, 28223.847516517722, "August2026USD/bundle",
  paste0(
    "https://doi.org/10.1007/s40273-020-00919-1 ; https://",
    "doi.org/10.1056/NEJMoa2515458"
  ), "PROXY",
  paste0(
    "Medicare2019 risk bundle;CLL17 BASELINE rather than ",
    "postdebulking risk;20%CVassumed"
  ), NA_real_,
  NA_real_,

  # cost_tls_VI: TLS prevention bundle VI
  "cost_tls_VI", "TLS prevention bundle VI", 21761.319787234817, "gamma",
  4352.263957446964,
  17409.055829787856, 26113.58374468178, "August2026USD/bundle",
  paste0(
    "https://doi.org/10.1007/s40273-020-00919-1 ; https://",
    "doi.org/10.1056/NEJMoa2515458"
  ), "PROXY",
  paste0(
    "Medicare2019 risk bundle;CLL17 BASELINE rather than ",
    "postdebulking risk;20%CVassumed"
  ), NA_real_,
  NA_real_,

  # cost_acetaminophen: 650mg acetaminophen tablet reported acquisition price
  "cost_acetaminophen",
  "650mg acetaminophen tablet reported acquisition price", 4.333, "gamma",
  2.1665, 0.0, 8.666, "USD/tablet", "label", "PROVISIONAL",
  paste0(
    "Extractor quotation unverified; package prorated once;",
    "50%CVassumed"
  ), NA_real_, NA_real_,

  # cost_dexamethasone: 20mgIV dexamethasone total allowed drug payment
  "cost_dexamethasone", "20mgIV dexamethasone total allowed drug payment",
  1.98, "fixed", 0.0, 1.98,
  1.98, "USD/dose",
  paste0(
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip"
  ),
  "EXTRACTED", NA_character_, NA_real_, NA_real_,

  # cost_diphenhydramine: 50mgIV diphenhydramine total allowed drug payment
  "cost_diphenhydramine", "50mgIV diphenhydramine total allowed drug payment",
  0.855, "fixed", 0.0,
  0.855, 0.855, "USD/dose",
  paste0(
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip"
  ),
  "EXTRACTED", NA_character_, NA_real_, NA_real_,

  # ae_cost_neutropenia: Neutropenia cost
  "ae_cost_neutropenia", "Neutropenia cost", 16536.408860490414, "gamma",
  3307.281772098083,
  8268.204430245207, 24804.613290735622, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_neutropenia: Neutropenia decrement
  "ae_disutility_neutropenia", "Neutropenia decrement", 0.09, "beta", 0.018,
  0.045, 0.135,
  "utility decrement",
  "https://doi.org/10.1007/s41669-022-00375-x ; Table S9", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_neutropenia: Neutropenia decrement duration
  "ae_days_neutropenia", "Neutropenia decrement duration", 3.5, "gamma",
  0.875, 1.75, 5.25, "days",
  "https://doi.org/10.1007/s41669-022-00375-x ; Table S9", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_neutropenia_VO: Neutropenia probability VO
  "ae_prob_neutropenia_VO", "Neutropenia probability VO", 0.36610169491525424,
  "beta",
  0.02796054094977442, 0.0, 0.5491525423728814, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 108/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 108.5,
  187.5,

  # ae_prob_neutropenia_VI: Neutropenia probability VI
  "ae_prob_neutropenia_VI", "Neutropenia probability VI", 0.22112211221122113,
  "beta",
  0.02379819154241225, 0.0, 0.3316831683168317, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 67/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 67.5, 236.5,

  # ae_prob_neutropenia_I: Neutropenia probability I
  "ae_prob_neutropenia_I", "Neutropenia probability I", 0.08389261744966443,
  "beta",
  0.016125639249510566, 0.0, 0.12583892617449666, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 25/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 25.5, 273.5,

  # ae_cost_febrile_neutropenia: Febrile neutropenia cost
  "ae_cost_febrile_neutropenia", "Febrile neutropenia cost",
  16512.382613492267, "gamma",
  3302.4765226984537, 8256.191306746134, 24768.5739202384,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_febrile_neutropenia: Febrile neutropenia decrement
  "ae_disutility_febrile_neutropenia", "Febrile neutropenia decrement", 0.15,
  "beta", 0.03, 0.075,
  0.22499999999999998, "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_febrile_neutropenia: Febrile neutropenia decrement duration
  "ae_days_febrile_neutropenia", "Febrile neutropenia decrement duration",
  3.5, "gamma", 0.875,
  1.75, 5.25, "days", "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6",
  "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_febrile_neutropenia_VO: Febrile neutropenia probability VO
  "ae_prob_febrile_neutropenia_VO", "Febrile neutropenia probability VO",
  0.04745762711864407,
  "beta", 0.012524294321161707, 0.0, 0.0711864406779661, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 14/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 14.5, 281.5,

  # ae_prob_febrile_neutropenia_VI: Febrile neutropenia probability VI
  "ae_prob_febrile_neutropenia_VI", "Febrile neutropenia probability VI",
  0.019801980198019802,
  "beta", 0.008282790182668979, 0.0, 0.0398019801980198, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 6/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 6.5, 297.5,

  # ae_prob_febrile_neutropenia_I: Febrile neutropenia probability I
  "ae_prob_febrile_neutropenia_I", "Febrile neutropenia probability I", 0.0,
  "beta",
  0.002358985949776904, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 298.5,

  # ae_cost_thrombocytopenia: Thrombocytopenia cost
  "ae_cost_thrombocytopenia", "Thrombocytopenia cost", 12210.599501796994,
  "gamma",
  2442.119900359399, 6105.299750898497, 18315.89925269549,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_thrombocytopenia: Thrombocytopenia decrement
  "ae_disutility_thrombocytopenia", "Thrombocytopenia decrement", 0.108,
  "beta", 0.0216, 0.054,
  0.162, "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_thrombocytopenia: Thrombocytopenia decrement duration
  "ae_days_thrombocytopenia", "Thrombocytopenia decrement duration", 23.2,
  "gamma", 5.8, 11.6, 34.8,
  "days", "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_thrombocytopenia_VO: Thrombocytopenia probability VO
  "ae_prob_thrombocytopenia_VO", "Thrombocytopenia probability VO",
  0.09152542372881356, "beta",
  0.016844904618977016, 0.0, 0.13728813559322034, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 27/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 27.5, 268.5,

  # ae_prob_thrombocytopenia_VI: Thrombocytopenia probability VI
  "ae_prob_thrombocytopenia_VI", "Thrombocytopenia probability VI",
  0.0231023102310231, "beta",
  0.008882178102693242, 0.0, 0.0431023102310231, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 7/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 7.5, 296.5,

  # ae_prob_thrombocytopenia_I: Thrombocytopenia probability I
  "ae_prob_thrombocytopenia_I", "Thrombocytopenia probability I",
  0.006711409395973154, "beta",
  0.00525715204295526, 0.0, 0.026711409395973156, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 2/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 2.5, 296.5,

  # ae_cost_anemia: Anemia cost
  "ae_cost_anemia", "Anemia cost", 27552.699582893492, "gamma",
  5510.5399165786985,
  13776.349791446746, 41329.04937434024, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC12308542/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_anemia: Anemia decrement
  "ae_disutility_anemia", "Anemia decrement", 0.09, "beta", 0.018, 0.045, 0.135,
  "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_anemia: Anemia decrement duration
  "ae_days_anemia", "Anemia decrement duration", 14.0, "gamma", 3.5, 7.0,
  21.0, "days",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_anemia_VO: Anemia probability VO
  "ae_prob_anemia_VO", "Anemia probability VO", 0.061016949152542375, "beta",
  0.01404583046798421,
  0.0, 0.09152542372881356, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED", paste0(
    "Safety maximum-grade3+4 patients 18/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ),
  18.5, 277.5,

  # ae_prob_anemia_VI: Anemia probability VI
  "ae_prob_anemia_VI", "Anemia probability VI", 0.039603960396039604, "beta",
  0.01136974652640313,
  0.0, 0.0596039603960396, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED", paste0(
    "Safety maximum-grade3+4 patients 12/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ),
  12.5, 291.5,

  # ae_prob_anemia_I: Anemia probability I
  "ae_prob_anemia_I", "Anemia probability I", 0.0436241610738255, "beta",
  0.011987762353192495, 0.0,
  0.06543624161073826, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED", paste0(
    "Safety maximum-grade3+4 patients 13/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ),
  13.5, 285.5,

  # ae_cost_pneumonia: Pneumonia cost
  "ae_cost_pneumonia", "Pneumonia cost", 11026.962473121253, "gamma",
  2205.392494624251,
  5513.481236560627, 16540.44370968188, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_pneumonia: Pneumonia decrement
  "ae_disutility_pneumonia", "Pneumonia decrement", 0.195, "beta",
  0.03900000000000001, 0.0975,
  0.2925, "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_pneumonia: Pneumonia decrement duration
  "ae_days_pneumonia", "Pneumonia decrement duration", 18.2, "gamma", 4.55,
  9.1, 27.299999999999997,
  "days", "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_pneumonia_VO: Pneumonia probability VO
  "ae_prob_pneumonia_VO", "Pneumonia probability VO", 0.0847457627118644,
  "beta",
  0.0162811017033745, 0.0, 0.1271186440677966, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 25/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 25.5, 270.5,

  # ae_prob_pneumonia_VI: Pneumonia probability VI
  "ae_prob_pneumonia_VI", "Pneumonia probability VI", 0.06930693069306931,
  "beta",
  0.014679286700655882, 0.0, 0.10396039603960397, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 21/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 21.5, 282.5,

  # ae_prob_pneumonia_I: Pneumonia probability I
  "ae_prob_pneumonia_I", "Pneumonia probability I", 0.0738255033557047, "beta",
  0.015230249262961505, 0.0, 0.11073825503355705, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 22/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 22.5, 276.5,

  # ae_cost_sepsis: Sepsis cost
  "ae_cost_sepsis", "Sepsis cost", 21528.541259981703, "gamma",
  4305.708251996341,
  10764.270629990851, 32292.811889972552, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_sepsis: Sepsis decrement
  "ae_disutility_sepsis", "Sepsis decrement", 0.195, "beta",
  0.03900000000000001, 0.0975, 0.2925,
  "utility decrement",
  "https://doi.org/10.1007/s41669-022-00375-x ; Table S9", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_sepsis: Sepsis decrement duration
  "ae_days_sepsis", "Sepsis decrement duration", 7.0, "gamma", 1.75, 3.5,
  10.5, "days",
  "https://doi.org/10.1007/s41669-022-00375-x ; Table S9", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_sepsis_VO: Sepsis probability VO
  "ae_prob_sepsis_VO", "Sepsis probability VO", 0.0, "beta",
  0.0023828341139040506, 0.0, 0.02,
  "probability", "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 295.5,

  # ae_prob_sepsis_VI: Sepsis probability VI
  "ae_prob_sepsis_VI", "Sepsis probability VI", 0.009900990099009901, "beta",
  0.006108474384948032,
  0.0, 0.0299009900990099, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED", paste0(
    "Safety maximum-grade3+4 patients 3/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ),
  3.5, 300.5,

  # ae_prob_sepsis_I: Sepsis probability I
  "ae_prob_sepsis_I", "Sepsis probability I", 0.003355704697986577, "beta",
  0.0040790337517225645,
  0.0, 0.023355704697986576, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 297.5,

  # ae_cost_infusion_reaction: Infusion-related reaction cost
  "ae_cost_infusion_reaction", "Infusion-related reaction cost",
  8885.201134930448, "gamma",
  1777.0402269860897, 4442.600567465224, 13327.801702395673,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_infusion_reaction: Infusion-related reaction decrement
  "ae_disutility_infusion_reaction", "Infusion-related reaction decrement",
  0.2, "beta",
  0.04000000000000001, 0.1, 0.30000000000000004, "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_infusion_reaction: Infusion-related reaction decrement duration
  "ae_days_infusion_reaction", "Infusion-related reaction decrement duration",
  3.5, "gamma", 0.875,
  1.75, 5.25, "days", "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6",
  "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_infusion_reaction_VO: Infusion-related reaction probability VO
  "ae_prob_infusion_reaction_VO", "Infusion-related reaction probability VO",
  0.11186440677966102,
  "beta", 0.018383031089123193, 0.0, 0.16779661016949152, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 33/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 33.5, 262.5,

  # ae_prob_infusion_reaction_VI: Infusion-related reaction probability VI
  "ae_prob_infusion_reaction_VI", "Infusion-related reaction probability VI",
  0.0033003300330033004,
  "beta", 0.004012220714062649, 0.0, 0.023300330033003303, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 302.5,

  # ae_prob_infusion_reaction_I: Infusion-related reaction probability I
  "ae_prob_infusion_reaction_I", "Infusion-related reaction probability I",
  0.0, "beta",
  0.002358985949776904, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 298.5,

  # ae_cost_diarrhea: Diarrhea cost
  "ae_cost_diarrhea", "Diarrhea cost", 6305.396577115925, "gamma",
  1261.079315423185,
  3152.6982885579623, 9458.094865673887, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_diarrhea: Diarrhea decrement
  "ae_disutility_diarrhea", "Diarrhea decrement", 0.08, "beta", 0.016, 0.04,
  0.12,
  "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_diarrhea: Diarrhea decrement duration
  "ae_days_diarrhea", "Diarrhea decrement duration", 3.5, "gamma", 0.875,
  1.75, 5.25, "days",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_diarrhea_VO: Diarrhea probability VO
  "ae_prob_diarrhea_VO", "Diarrhea probability VO", 0.01694915254237288, "beta",
  0.007835820474905443, 0.0, 0.03694915254237288, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 5/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 5.5, 290.5,

  # ae_prob_diarrhea_VI: Diarrhea probability VI
  "ae_prob_diarrhea_VI", "Diarrhea probability VI", 0.013201320132013201,
  "beta",
  0.006914824577812446, 0.0, 0.0332013201320132, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 4/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 4.5, 299.5,

  # ae_prob_diarrhea_I: Diarrhea probability I
  "ae_prob_diarrhea_I", "Diarrhea probability I", 0.02348993288590604, "beta",
  0.009028551830563938,
  0.0, 0.04348993288590604, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED", paste0(
    "Safety maximum-grade3+4 patients 7/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ),
  7.5, 291.5,

  # ae_cost_atrial_fibrillation: Atrial fibrillation cost
  "ae_cost_atrial_fibrillation", "Atrial fibrillation cost",
  34319.224294556065, "gamma",
  6863.844858911213, 17159.612147278032, 51478.83644183409,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC12308542/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_atrial_fibrillation: Atrial fibrillation decrement
  "ae_disutility_atrial_fibrillation", "Atrial fibrillation decrement", 0.121,
  "beta", 0.0242,
  0.0605, 0.1815, "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6",
  "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_atrial_fibrillation: Atrial fibrillation decrement duration
  "ae_days_atrial_fibrillation", "Atrial fibrillation decrement duration",
  14.0, "gamma", 3.5, 7.0,
  21.0, "days", "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6",
  "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_atrial_fibrillation_VO: Atrial fibrillation probability VO
  "ae_prob_atrial_fibrillation_VO", "Atrial fibrillation probability VO",
  0.006779661016949152,
  "beta", 0.005310117381895505, 0.0, 0.026779661016949154, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 2/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 2.5, 293.5,

  # ae_prob_atrial_fibrillation_VI: Atrial fibrillation probability VI
  "ae_prob_atrial_fibrillation_VI", "Atrial fibrillation probability VI",
  0.036303630363036306,
  "beta", 0.010924167539191362, 0.0, 0.0563036303630363, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 11/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 11.5, 292.5,

  # ae_prob_atrial_fibrillation_I: Atrial fibrillation probability I
  "ae_prob_atrial_fibrillation_I", "Atrial fibrillation probability I",
  0.040268456375838924,
  "beta", 0.01155541384706125, 0.0, 0.060402684563758385, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 12/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 12.5, 286.5,

  # ae_cost_cardiac_arrest: Cardiac arrest cost
  "ae_cost_cardiac_arrest", "Cardiac arrest cost", 27939.42326875639, "gamma",
  5587.884653751278,
  13969.711634378195, 41909.13490313458, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC11099996/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_cardiac_arrest: Cardiac arrest decrement
  "ae_disutility_cardiac_arrest", "Cardiac arrest decrement", 0.2, "beta",
  0.04000000000000001, 0.1,
  0.30000000000000004, "utility decrement",
  paste0(
    "https://doi.org/10.1007/s41669-025-00610-1 ; ",
    "maximumCVproxy,not directcardiac-arrestestimate"
  ),
  "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_cardiac_arrest: Cardiac arrest decrement duration
  "ae_days_cardiac_arrest", "Cardiac arrest decrement duration", 14.0,
  "gamma", 3.5, 7.0, 21.0,
  "days",
  paste0(
    "https://doi.org/10.1007/s41669-025-00610-1 ; ",
    "maximumCVproxy,not directcardiac-arrestestimate"
  ),
  "PROXY", paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_,
  NA_real_,

  # ae_prob_cardiac_arrest_VO: Cardiac arrest probability VO
  "ae_prob_cardiac_arrest_VO", "Cardiac arrest probability VO", 0.0, "beta",
  0.0023828341139040506,
  0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 295.5,

  # ae_prob_cardiac_arrest_VI: Cardiac arrest probability VI
  "ae_prob_cardiac_arrest_VI", "Cardiac arrest probability VI",
  0.0033003300330033004, "beta",
  0.004012220714062649, 0.0, 0.023300330033003303, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 302.5,

  # ae_prob_cardiac_arrest_I: Cardiac arrest probability I
  "ae_prob_cardiac_arrest_I", "Cardiac arrest probability I",
  0.003355704697986577, "beta",
  0.0040790337517225645, 0.0, 0.023355704697986576, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 297.5,

  # ae_cost_cardiac_failure: Cardiac failure cost
  "ae_cost_cardiac_failure", "Cardiac failure cost", 20526.923217861837,
  "gamma", 4105.384643572367,
  10263.461608930918, 30790.384826792753, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC11099996/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_cardiac_failure: Cardiac failure decrement
  "ae_disutility_cardiac_failure", "Cardiac failure decrement", 0.2, "beta",
  0.04000000000000001,
  0.1, 0.30000000000000004, "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_cardiac_failure: Cardiac failure decrement duration
  "ae_days_cardiac_failure", "Cardiac failure decrement duration", 14.0,
  "gamma", 3.5, 7.0, 21.0,
  "days", "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_cardiac_failure_VO: Cardiac failure probability VO
  "ae_prob_cardiac_failure_VO", "Cardiac failure probability VO",
  0.003389830508474576, "beta",
  0.004120200432555433, 0.0, 0.023389830508474575, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 294.5,

  # ae_prob_cardiac_failure_VI: Cardiac failure probability VI
  "ae_prob_cardiac_failure_VI", "Cardiac failure probability VI",
  0.009900990099009901, "beta",
  0.006108474384948032, 0.0, 0.0299009900990099, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 3/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 3.5, 300.5,

  # ae_prob_cardiac_failure_I: Cardiac failure probability I
  "ae_prob_cardiac_failure_I", "Cardiac failure probability I",
  0.02348993288590604, "beta",
  0.009028551830563938, 0.0, 0.04348993288590604, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 7/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 7.5, 291.5,

  # ae_cost_myocardial_infarction: Myocardial infarction cost
  "ae_cost_myocardial_infarction", "Myocardial infarction cost",
  33641.34638482912, "gamma",
  6728.269276965824, 16820.67319241456, 50462.019577243685,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC11099996/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_myocardial_infarction: Myocardial infarction decrement
  "ae_disutility_myocardial_infarction", "Myocardial infarction decrement",
  0.2, "beta",
  0.04000000000000001, 0.1, 0.30000000000000004, "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_myocardial_infarction: Myocardial infarction decrement duration
  "ae_days_myocardial_infarction", "Myocardial infarction decrement duration",
  14.0, "gamma", 3.5,
  7.0, 21.0, "days", "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6",
  "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_myocardial_infarction_VO: Myocardial infarction probability VO
  "ae_prob_myocardial_infarction_VO", "Myocardial infarction probability VO",
  0.006779661016949152,
  "beta", 0.005310117381895505, 0.0, 0.026779661016949154, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 2/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 2.5, 293.5,

  # ae_prob_myocardial_infarction_VI: Myocardial infarction probability VI
  "ae_prob_myocardial_infarction_VI", "Myocardial infarction probability VI",
  0.0, "beta",
  0.0023202824042545755, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 303.5,

  # ae_prob_myocardial_infarction_I: Myocardial infarction probability I
  "ae_prob_myocardial_infarction_I", "Myocardial infarction probability I",
  0.006711409395973154,
  "beta", 0.00525715204295526, 0.0, 0.026711409395973156, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 2/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 2.5, 296.5,

  # ae_cost_deterioration: General physical health deterioration cost
  "ae_cost_deterioration", "General physical health deterioration cost",
  11008.862614048874,
  "gamma", 2201.7725228097747, 5504.431307024437, 16513.29392107331,
  "August2026USD/event",
  paste0(
    "https://www.ispor.org/docs/default-source/euro2024/",
    "isporeurope24grahamee210handout144970-pdf.pdf?sfvrsn=ca50e",
    "7aa_0 ; https://doi.org/10.1007/s40273-023-01346-8"
  ),
  "PROXY", "Empirical cost uncertainty not generally available;assumedCV",
  NA_real_, NA_real_,

  # ae_disutility_deterioration: General physical health deterioration decrement
  "ae_disutility_deterioration",
  "General physical health deterioration decrement", 0.115, "beta",
  0.023000000000000003, 0.0575, 0.17250000000000001, "utility decrement",
  "https://doi.org/10.1007/s41669-022-00375-x ; Table S9", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_deterioration: General physical health deterioration decrement
  # duration
  "ae_days_deterioration",
  "General physical health deterioration decrement duration", 35.33,
  "gamma", 8.8325, 17.665, 52.995, "days",
  "https://doi.org/10.1007/s41669-022-00375-x ; Table S9", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_deterioration_VO: General physical health deterioration probability
  # VO
  "ae_prob_deterioration_VO",
  "General physical health deterioration probability VO",
  0.003389830508474576, "beta", 0.004120200432555433, 0.0,
  0.023389830508474575, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 294.5,

  # ae_prob_deterioration_VI: General physical health deterioration probability
  # VI
  "ae_prob_deterioration_VI",
  "General physical health deterioration probability VI", 0.0, "beta",
  0.0023202824042545755, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 303.5,

  # ae_prob_deterioration_I: General physical health deterioration probability I
  "ae_prob_deterioration_I",
  "General physical health deterioration probability I", 0.0, "beta",
  0.002358985949776904, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 298.5,

  # ae_cost_pyrexia: Pyrexia cost
  "ae_cost_pyrexia", "Pyrexia cost", 10705.531708120037, "gamma",
  2141.1063416240077,
  5352.765854060019, 16058.297562180056, "August2026USD/event",
  paste0(
    "https://www.ispor.org/docs/default-source/euro2024/",
    "isporeurope24grahamee210handout144970-pdf.pdf?sfvrsn=ca50e",
    "7aa_0"
  ),
  "PROXY", "Empirical cost uncertainty not generally available;assumedCV",
  NA_real_, NA_real_,

  # ae_disutility_pyrexia: Pyrexia decrement
  "ae_disutility_pyrexia", "Pyrexia decrement", 0.11, "beta",
  0.022000000000000002, 0.055, 0.165,
  "utility decrement",
  "https://doi.org/10.1186/1477-7525-8-50 ; DanishCLLmodel Table2", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_pyrexia: Pyrexia decrement duration
  "ae_days_pyrexia", "Pyrexia decrement duration", 7.0, "gamma", 1.75, 3.5,
  10.5, "days",
  "https://doi.org/10.1186/1477-7525-8-50 ; DanishCLLmodel Table2", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_pyrexia_VO: Pyrexia probability VO
  "ae_prob_pyrexia_VO", "Pyrexia probability VO", 0.023728813559322035, "beta",
  0.009118714210918573, 0.0, 0.04372881355932204, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 7/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 7.5, 288.5,

  # ae_prob_pyrexia_VI: Pyrexia probability VI
  "ae_prob_pyrexia_VI", "Pyrexia probability VI", 0.009900990099009901, "beta",
  0.006108474384948032, 0.0, 0.0299009900990099, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 3/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 3.5, 300.5,

  # ae_prob_pyrexia_I: Pyrexia probability I
  "ae_prob_pyrexia_I", "Pyrexia probability I", 0.003355704697986577, "beta",
  0.0040790337517225645,
  0.0, 0.023355704697986576, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 297.5,

  # ae_cost_covid: COVID-19 cost
  "ae_cost_covid", "COVID-19 cost", 47266.56124556099, "gamma",
  23633.280622780494,
  23633.280622780494, 70899.84186834148, "August2026USD/event",
  "https://ascopubs.org/doi/10.1200/JCO.2023.41.16_suppl.e18789", "PROVISIONAL",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_covid: COVID-19 decrement
  "ae_disutility_covid", "COVID-19 decrement", 0.27, "beta",
  0.054000000000000006, 0.135, 0.405,
  "utility decrement", "https://doi.org/10.1007/s40121-023-00816-y", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_covid: COVID-19 decrement duration
  "ae_days_covid", "COVID-19 decrement duration", 13.0, "gamma", 3.25, 6.5,
  19.5, "days",
  "https://doi.org/10.1007/s40121-023-00816-y", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_covid_VO: COVID-19 probability VO
  "ae_prob_covid_VO", "COVID-19 probability VO", 0.13559322033898305, "beta",
  0.019941279842138507,
  0.0, 0.2033898305084746, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED", paste0(
    "Safety maximum-grade3+4 patients 40/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ),
  40.5, 255.5,

  # ae_prob_covid_VI: COVID-19 probability VI
  "ae_prob_covid_VI", "COVID-19 probability VI", 0.07920792079207921, "beta",
  0.015586566077025283,
  0.0, 0.1188118811881188, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED", paste0(
    "Safety maximum-grade3+4 patients 24/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ),
  24.5, 279.5,

  # ae_prob_covid_I: COVID-19 probability I
  "ae_prob_covid_I", "COVID-19 probability I", 0.06711409395973154, "beta",
  0.014590081390315967,
  0.0, 0.10067114093959731, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED", paste0(
    "Safety maximum-grade3+4 patients 20/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ),
  20.5, 278.5,

  # ae_cost_fungal_infection: Fungal infection cost
  "ae_cost_fungal_infection", "Fungal infection cost", 29822.435911817367,
  "gamma",
  5964.487182363474, 14911.217955908684, 44733.653867726054,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC12308542/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_fungal_infection: Fungal infection decrement
  "ae_disutility_fungal_infection", "Fungal infection decrement", 0.195, "beta",
  0.03900000000000001, 0.0975, 0.2925, "utility decrement",
  paste0(
    "https://doi.org/10.1007/s41669-022-00375-x ; https://",
    "pubmed.ncbi.nlm.nih.gov/22941034/ ; https://",
    "pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; infection/",
    "sepsis terminology proxy"
  ),
  "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_fungal_infection: Fungal infection decrement duration
  "ae_days_fungal_infection", "Fungal infection decrement duration", 7.0,
  "gamma", 1.75, 3.5, 10.5,
  "days",
  paste0(
    "https://doi.org/10.1007/s41669-022-00375-x ; https://",
    "pubmed.ncbi.nlm.nih.gov/22941034/ ; https://",
    "pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; infection/",
    "sepsis terminology proxy"
  ),
  "PROXY", paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_,
  NA_real_,

  # ae_prob_fungal_infection_VO: Fungal infection probability VO
  "ae_prob_fungal_infection_VO", "Fungal infection probability VO", 0.0, "beta",
  0.0023828341139040506, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 295.5,

  # ae_prob_fungal_infection_VI: Fungal infection probability VI
  "ae_prob_fungal_infection_VI", "Fungal infection probability VI",
  0.0033003300330033004, "beta",
  0.004012220714062649, 0.0, 0.023300330033003303, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 302.5,

  # ae_prob_fungal_infection_I: Fungal infection probability I
  "ae_prob_fungal_infection_I", "Fungal infection probability I", 0.0, "beta",
  0.002358985949776904,
  0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 298.5,

  # ae_cost_neutropenic_sepsis: Neutropenic sepsis cost
  "ae_cost_neutropenic_sepsis", "Neutropenic sepsis cost", 21528.541259981703,
  "gamma",
  4305.708251996341, 10764.270629990851, 32292.811889972552,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_neutropenic_sepsis: Neutropenic sepsis decrement
  "ae_disutility_neutropenic_sepsis", "Neutropenic sepsis decrement", 0.195,
  "beta",
  0.03900000000000001, 0.0975, 0.2925, "utility decrement",
  paste0(
    "https://doi.org/10.1007/s41669-022-00375-x ; https://",
    "pubmed.ncbi.nlm.nih.gov/22941034/ ; https://",
    "pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; infection/",
    "sepsis terminology proxy"
  ),
  "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_neutropenic_sepsis: Neutropenic sepsis decrement duration
  "ae_days_neutropenic_sepsis", "Neutropenic sepsis decrement duration", 10.0,
  "gamma", 2.5, 5.0,
  15.0, "days",
  paste0(
    "https://doi.org/10.1007/s41669-022-00375-x ; https://",
    "pubmed.ncbi.nlm.nih.gov/22941034/ ; https://",
    "pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; infection/",
    "sepsis terminology proxy"
  ),
  "PROXY", paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_,
  NA_real_,

  # ae_prob_neutropenic_sepsis_VO: Neutropenic sepsis probability VO
  "ae_prob_neutropenic_sepsis_VO", "Neutropenic sepsis probability VO",
  0.003389830508474576,
  "beta", 0.004120200432555433, 0.0, 0.023389830508474575, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 294.5,

  # ae_prob_neutropenic_sepsis_VI: Neutropenic sepsis probability VI
  "ae_prob_neutropenic_sepsis_VI", "Neutropenic sepsis probability VI", 0.0,
  "beta",
  0.0023202824042545755, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 303.5,

  # ae_prob_neutropenic_sepsis_I: Neutropenic sepsis probability I
  "ae_prob_neutropenic_sepsis_I", "Neutropenic sepsis probability I",
  0.003355704697986577, "beta",
  0.0040790337517225645, 0.0, 0.023355704697986576, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 297.5,

  # ae_cost_pulmonary_sepsis: Pulmonary sepsis cost
  "ae_cost_pulmonary_sepsis", "Pulmonary sepsis cost", 21528.541259981703,
  "gamma",
  4305.708251996341, 10764.270629990851, 32292.811889972552,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_pulmonary_sepsis: Pulmonary sepsis decrement
  "ae_disutility_pulmonary_sepsis", "Pulmonary sepsis decrement", 0.195, "beta",
  0.03900000000000001, 0.0975, 0.2925, "utility decrement",
  paste0(
    "https://doi.org/10.1007/s41669-022-00375-x ; https://",
    "pubmed.ncbi.nlm.nih.gov/22941034/ ; https://",
    "pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; infection/",
    "sepsis terminology proxy"
  ),
  "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_pulmonary_sepsis: Pulmonary sepsis decrement duration
  "ae_days_pulmonary_sepsis", "Pulmonary sepsis decrement duration", 10.0,
  "gamma", 2.5, 5.0, 15.0,
  "days",
  paste0(
    "https://doi.org/10.1007/s41669-022-00375-x ; https://",
    "pubmed.ncbi.nlm.nih.gov/22941034/ ; https://",
    "pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; infection/",
    "sepsis terminology proxy"
  ),
  "PROXY", paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_,
  NA_real_,

  # ae_prob_pulmonary_sepsis_VO: Pulmonary sepsis probability VO
  "ae_prob_pulmonary_sepsis_VO", "Pulmonary sepsis probability VO", 0.0, "beta",
  0.0023828341139040506, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 295.5,

  # ae_prob_pulmonary_sepsis_VI: Pulmonary sepsis probability VI
  "ae_prob_pulmonary_sepsis_VI", "Pulmonary sepsis probability VI", 0.0, "beta",
  0.0023202824042545755, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 303.5,

  # ae_prob_pulmonary_sepsis_I: Pulmonary sepsis probability I
  "ae_prob_pulmonary_sepsis_I", "Pulmonary sepsis probability I",
  0.006711409395973154, "beta",
  0.00525715204295526, 0.0, 0.026711409395973156, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 2/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 2.5, 296.5,

  # ae_cost_septic_shock: Septic shock cost
  "ae_cost_septic_shock", "Septic shock cost", 21528.541259981703, "gamma",
  4305.708251996341,
  10764.270629990851, 32292.811889972552, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC10391182/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_septic_shock: Septic shock decrement
  "ae_disutility_septic_shock", "Septic shock decrement", 0.195, "beta",
  0.03900000000000001,
  0.0975, 0.2925, "utility decrement",
  paste0(
    "https://doi.org/10.1007/s41669-022-00375-x ; https://",
    "pubmed.ncbi.nlm.nih.gov/22941034/ ; https://",
    "pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; infection/",
    "sepsis terminology proxy"
  ),
  "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_septic_shock: Septic shock decrement duration
  "ae_days_septic_shock", "Septic shock decrement duration", 10.0, "gamma",
  2.5, 5.0, 15.0, "days",
  paste0(
    "https://doi.org/10.1007/s41669-022-00375-x ; https://",
    "pubmed.ncbi.nlm.nih.gov/22941034/ ; https://",
    "pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; infection/",
    "sepsis terminology proxy"
  ),
  "PROXY", paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_,
  NA_real_,

  # ae_prob_septic_shock_VO: Septic shock probability VO
  "ae_prob_septic_shock_VO", "Septic shock probability VO", 0.0, "beta",
  0.0023828341139040506, 0.0,
  0.02, "probability", "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 295.5,

  # ae_prob_septic_shock_VI: Septic shock probability VI
  "ae_prob_septic_shock_VI", "Septic shock probability VI", 0.0, "beta",
  0.0023202824042545755, 0.0,
  0.02, "probability", "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458",
  "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 303.5,

  # ae_prob_septic_shock_I: Septic shock probability I
  "ae_prob_septic_shock_I", "Septic shock probability I",
  0.003355704697986577, "beta",
  0.0040790337517225645, 0.0, 0.023355704697986576, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 297.5,

  # ae_cost_hemorrhage: Post-procedural hemorrhage cost
  "ae_cost_hemorrhage", "Post-procedural hemorrhage cost", 29730.664720332905,
  "gamma",
  5946.132944066581, 14865.332360166452, 44595.99708049936,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC12308542/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_hemorrhage: Post-procedural hemorrhage decrement
  "ae_disutility_hemorrhage", "Post-procedural hemorrhage decrement", 0.131,
  "beta", 0.0262, 0.0655,
  0.1965, "utility decrement",
  paste0(
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; ",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC10415699/"
  ),
  "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_hemorrhage: Post-procedural hemorrhage decrement duration
  "ae_days_hemorrhage", "Post-procedural hemorrhage decrement duration", 14.0,
  "gamma", 3.5, 7.0,
  21.0, "days",
  paste0(
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC10415699/ ; ",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC10415699/"
  ),
  "PROXY", paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_,
  NA_real_,

  # ae_prob_hemorrhage_VO: Post-procedural hemorrhage probability VO
  "ae_prob_hemorrhage_VO", "Post-procedural hemorrhage probability VO",
  0.003389830508474576,
  "beta", 0.004120200432555433, 0.0, 0.023389830508474575, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 294.5,

  # ae_prob_hemorrhage_VI: Post-procedural hemorrhage probability VI
  "ae_prob_hemorrhage_VI", "Post-procedural hemorrhage probability VI",
  0.009900990099009901,
  "beta", 0.006108474384948032, 0.0, 0.0299009900990099, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 3/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 3.5, 300.5,

  # ae_prob_hemorrhage_I: Post-procedural hemorrhage probability I
  "ae_prob_hemorrhage_I", "Post-procedural hemorrhage probability I",
  0.003355704697986577, "beta",
  0.0040790337517225645, 0.0, 0.023355704697986576, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 297.5,

  # ae_cost_tls: Tumor lysis syndrome cost
  "ae_cost_tls", "Tumor lysis syndrome cost", 51022.3552563095, "gamma",
  25511.17762815475,
  25511.17762815475, 76533.53288446425, "August2026USD/event",
  paste0(
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC12101563/ ; ",
    "https://www.sciencedirect.com/science/article/pii/",
    "S1098301522001966 ; Extractor original43925/2020USD not ",
    "independentlyconfirmed"
  ),
  "PROVISIONAL",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_tls: Tumor lysis syndrome decrement
  "ae_disutility_tls", "Tumor lysis syndrome decrement", 0.218, "beta",
  0.0436, 0.109, 0.327,
  "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_tls: Tumor lysis syndrome decrement duration
  "ae_days_tls", "Tumor lysis syndrome decrement duration", 5.0, "gamma",
  1.25, 2.5, 7.5, "days",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_tls_VO: Tumor lysis syndrome probability VO
  "ae_prob_tls_VO", "Tumor lysis syndrome probability VO",
  0.04067796610169491, "beta",
  0.011669751346414821, 0.0, 0.06101694915254237, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 12/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 12.5, 283.5,

  # ae_prob_tls_VI: Tumor lysis syndrome probability VI
  "ae_prob_tls_VI", "Tumor lysis syndrome probability VI",
  0.013201320132013201, "beta",
  0.006914824577812446, 0.0, 0.0332013201320132, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 4/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 4.5, 299.5,

  # ae_prob_tls_I: Tumor lysis syndrome probability I
  "ae_prob_tls_I", "Tumor lysis syndrome probability I", 0.003355704697986577,
  "beta",
  0.0040790337517225645, 0.0, 0.023355704697986576, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 297.5,

  # ae_cost_cerebral_hemorrhage: Cerebral hemorrhage cost
  "ae_cost_cerebral_hemorrhage", "Cerebral hemorrhage cost",
  29730.664720332905, "gamma",
  5946.132944066581, 14865.332360166452, 44595.99708049936,
  "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC12308542/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_cerebral_hemorrhage: Cerebral hemorrhage decrement
  "ae_disutility_cerebral_hemorrhage", "Cerebral hemorrhage decrement",
  0.0524, "beta",
  0.010480000000000001, 0.0262, 0.0786, "utility decrement",
  paste0(
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC2634296/ ; ",
    "assumed acute14days"
  ), "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_cerebral_hemorrhage: Cerebral hemorrhage decrement duration
  "ae_days_cerebral_hemorrhage", "Cerebral hemorrhage decrement duration",
  14.0, "gamma", 3.5, 7.0,
  21.0, "days", paste0(
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC2634296/ ; ",
    "assumed acute14days"
  ),
  "PROXY", paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_,
  NA_real_,

  # ae_prob_cerebral_hemorrhage_VO: Cerebral hemorrhage probability VO
  "ae_prob_cerebral_hemorrhage_VO", "Cerebral hemorrhage probability VO", 0.0,
  "beta",
  0.0023828341139040506, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 295.5,

  # ae_prob_cerebral_hemorrhage_VI: Cerebral hemorrhage probability VI
  "ae_prob_cerebral_hemorrhage_VI", "Cerebral hemorrhage probability VI",
  0.0033003300330033004,
  "beta", 0.004012220714062649, 0.0, 0.023300330033003303, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 302.5,

  # ae_prob_cerebral_hemorrhage_I: Cerebral hemorrhage probability I
  "ae_prob_cerebral_hemorrhage_I", "Cerebral hemorrhage probability I", 0.0,
  "beta",
  0.002358985949776904, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 298.5,

  # ae_cost_stroke: Cerebrovascular accident cost
  "ae_cost_stroke", "Cerebrovascular accident cost", 25430.57709768439,
  "gamma", 5086.115419536878,
  12715.288548842194, 38145.86564652658, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC11099996/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_stroke: Cerebrovascular accident decrement
  "ae_disutility_stroke", "Cerebrovascular accident decrement", 0.0524, "beta",
  0.010480000000000001, 0.0262, 0.0786, "utility decrement",
  paste0(
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC2634296/ ; ",
    "assumed acute14days"
  ), "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_stroke: Cerebrovascular accident decrement duration
  "ae_days_stroke", "Cerebrovascular accident decrement duration", 14.0,
  "gamma", 3.5, 7.0, 21.0,
  "days", paste0(
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC2634296/ ; ",
    "assumed acute14days"
  ), "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_stroke_VO: Cerebrovascular accident probability VO
  "ae_prob_stroke_VO", "Cerebrovascular accident probability VO", 0.0, "beta",
  0.0023828341139040506, 0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 295.5,

  # ae_prob_stroke_VI: Cerebrovascular accident probability VI
  "ae_prob_stroke_VI", "Cerebrovascular accident probability VI",
  0.0033003300330033004, "beta",
  0.004012220714062649, 0.0, 0.023300330033003303, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 302.5,

  # ae_prob_stroke_I: Cerebrovascular accident probability I
  "ae_prob_stroke_I", "Cerebrovascular accident probability I", 0.0, "beta",
  0.002358985949776904,
  0.0, 0.02, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 0/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 0.5, 298.5,

  # ae_cost_pleural_effusion: Pleural effusion cost
  "ae_cost_pleural_effusion", "Pleural effusion cost", 8176.955105882354,
  "gamma",
  1635.3910211764708, 4088.477552941177, 12265.43265882353,
  "August2026USD/event",
  paste0(
    "https://www.sciencedirect.com/science/article/pii/",
    "S0006497118469534 ; Outpatient catheter procedure ",
    "proxy,not generic severeAE"
  ),
  "PROXY", "Empirical cost uncertainty not generally available;assumedCV",
  NA_real_, NA_real_,

  # ae_disutility_pleural_effusion: Pleural effusion decrement
  "ae_disutility_pleural_effusion", "Pleural effusion decrement", 0.15,
  "beta", 0.03, 0.075,
  0.22499999999999998, "utility decrement",
  paste0(
    "https://www.dmp.no/globalassets/documents/",
    "Offentlig-finansiering-og-pris/Metodevurderinger/T/",
    "Trodelvy_inoper.el.metas.3neg.brystkreft-subgru_2022.pdf ;",
    " Table14"
  ),
  "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_pleural_effusion: Pleural effusion decrement duration
  "ae_days_pleural_effusion", "Pleural effusion decrement duration", 7.0,
  "gamma", 1.75, 3.5, 10.5,
  "days",
  paste0(
    "https://www.dmp.no/globalassets/documents/",
    "Offentlig-finansiering-og-pris/Metodevurderinger/T/",
    "Trodelvy_inoper.el.metas.3neg.brystkreft-subgru_2022.pdf ;",
    " Table14"
  ),
  "PROXY", paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_,
  NA_real_,

  # ae_prob_pleural_effusion_VO: Pleural effusion probability VO
  "ae_prob_pleural_effusion_VO", "Pleural effusion probability VO",
  0.003389830508474576, "beta",
  0.004120200432555433, 0.0, 0.023389830508474575, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 294.5,

  # ae_prob_pleural_effusion_VI: Pleural effusion probability VI
  "ae_prob_pleural_effusion_VI", "Pleural effusion probability VI",
  0.0033003300330033004, "beta",
  0.004012220714062649, 0.0, 0.023300330033003303, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 1/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 1.5, 302.5,

  # ae_prob_pleural_effusion_I: Pleural effusion probability I
  "ae_prob_pleural_effusion_I", "Pleural effusion probability I",
  0.020134228187919462, "beta",
  0.008419529013494385, 0.0, 0.040134228187919466, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 6/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 6.5, 292.5,

  # ae_cost_hypertension: Hypertension cost
  "ae_cost_hypertension", "Hypertension cost", 35910.280649246, "gamma",
  7182.0561298492,
  17955.140324623, 53865.420973869, "August2026USD/event",
  "https://pmc.ncbi.nlm.nih.gov/articles/PMC12308542/", "PROXY",
  "Empirical cost uncertainty not generally available;assumedCV", NA_real_,
  NA_real_,

  # ae_disutility_hypertension: Hypertension decrement
  "ae_disutility_hypertension", "Hypertension decrement", 0.15, "beta", 0.03,
  0.075,
  0.22499999999999998, "utility decrement",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "20%CV assumed; cardiac-arrest .20 is maximum-severe-CV ",
    "proxy; source-pair applicability external"
  ),
  NA_real_, NA_real_,

  # ae_days_hypertension: Hypertension decrement duration
  "ae_days_hypertension", "Hypertension decrement duration", 5.0, "gamma",
  1.25, 2.5, 7.5, "days",
  "https://doi.org/10.1007/s41669-025-00610-1 ; Table S6", "PROXY",
  paste0(
    "25%CV assumed; LOSproxy13days forCOVID;acute14day ",
    "assumption forstroke"
  ), NA_real_, NA_real_,

  # ae_prob_hypertension_VO: Hypertension probability VO
  "ae_prob_hypertension_VO", "Hypertension probability VO",
  0.03389830508474576, "beta",
  0.010733164118346114, 0.0, 0.05389830508474576, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 10/295;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 10.5, 285.5,

  # ae_prob_hypertension_VI: Hypertension probability VI
  "ae_prob_hypertension_VI", "Hypertension probability VI",
  0.07590759075907591, "beta",
  0.015292442656200158, 0.0, 0.11386138613861387, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 23/303;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 23.5, 280.5,

  # ae_prob_hypertension_I: Hypertension probability I
  "ae_prob_hypertension_I", "Hypertension probability I", 0.09395973154362416,
  "beta",
  0.016954080817498184, 0.0, 0.14093959731543626, "probability",
  "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458", "EXTRACTED",
  paste0(
    "Safety maximum-grade3+4 patients 28/298;",
    "JeffreysBeta(c+.5,n-c+.5);no recurrence"
  ), 28.5, 270.5,

  # cost_premedication: Unused legacy bundle (itemized medications used)
  "cost_premedication", "Unused legacy bundle (itemized medications used)",
  0.0, "fixed", 0.0, 0.0,
  0.0, "USD", "Itemized supportive-care schedule", "ASSUMPTION",
  NA_character_, NA_real_, NA_real_
)

# Input table: run_decisions ----
run_decisions <- tibble::tribble(
  ~item, ~reference_run, ~reason, ~status,
  "Run interpretation", "Exploratory CLL17-based model",
  paste0(
    "CLL survival/AE counts extracted;external utility/cost ",
    "proxies and provisional price/AE entries remain"
  ),
  "ASSUMPTION",
  "Survival method",
  paste0(
    "IPDfromKM; six candidate families; noncrossing AIC ",
    "selection; constrained marginal bootstrap"
  ),
  paste0(
    "Gompertz PFS / exponential OS;1,000 refits per arm; ",
    "censor allocation calibrated to trial totals"
  ),
  "ASSUMPTION",
  "Firstline exposure",
  paste0(
    "PFS until regimen-specific protocol cap;no additional ",
    "discontinuation in reference"
  ),
  paste0(
    "User-specified progression-only stopping; no ",
    "toxicity-discontinuation mechanism; median RDI scenario ",
    "retained"
  ),
  "ASSUMPTION",
  "Subsequent therapy",
  paste0(
    "Observed Table S7 mix; fixed courses and sourced ",
    "continuous progression-exposure proxies"
  ),
  paste0(
    "PFS/OS entry proxy; ALPINE/ASCEND/VENICE-1 exposure ",
    "sources; no later lines; legacy-cap and hazard-rate ",
    "scenarios; separate expanded economic PSA varies rates"
  ),
  "ASSUMPTION",
  "Experimental and Other",
  paste0(
    "EpcorVen provisional13cycleDLBCL-dose proxy;Other ",
    "weighted mean named courses"
  ),
  paste0(
    "CLL17 recipients lack actualCLLschedule/exposure/",
    "payer-price data;excluded-experimental and ",
    "historical-price scenarios mandatory"
  ),
  "ASSUMPTION",
  "Cost perspective", paste0(
    "US healthcare price benchmarks,August2026 inflation and ",
    "Q42026 tariffs"
  ),
  paste0(
    "WAC is not net payer payment;Medicare price scenario uses ",
    "proper NDC-specificMFP;several underlying years remain ",
    "provisional"
  ),
  "ASSUMPTION",
  "TLS costs",
  "BaselineCLL17 risk weights times2019Medicare prevention bundles",
  paste0(
    "Rampup risk afterdebulking unavailable;alllow-risk ",
    "andCLL14-mix scenarios"
  ), "ASSUMPTION",
  "AE effects", "25 preferred terms,grade3+4 once atinitiation",
  paste0(
    "No recurrence;laboratoryduplicates and persistent second ",
    "cancers excluded;absence notzero;costs severeproxy;",
    "onset6months scenario"
  ),
  "ASSUMPTION",
  "Utilities", "PF0.78;PD0.68;off bonus0",
  paste0(
    "External UK SG;historical USmodel0.67/0.60 andremission ",
    "scenarios"
  ), "ASSUMPTION",
  "Mortality", "Age66 as median-age proxy;67.77%male;CDC2024qx",
  paste0(
    "Mix sex-specificsurvivors;age99qxheldconstant afterage99;",
    "common additional mortality floor forOS/PFS"
  ),
  "ASSUMPTION",
  "PSA uncertainty",
  paste0(
    "Reference prices/rates fixed; source-count beta; ",
    "utility source SE; separate expanded economic PSA"
  ),
  paste0(
    "Survival sampler set in run_settings; original patient ",
    "endpoint dependence not recovered; arm independence assumed"
  ),
  "ASSUMPTION"
)

# Input table: strategies ----
strategies <- tibble::tribble(
  ~strategy, ~label, ~treatment_end_day, ~data_status,

  "VO", "Venetoclax + obinutuzumab", 336.0, "EXTRACTED",

  "VI", "Venetoclax + ibrutinib", 420.0, "EXTRACTED",

  "I", "Continuous ibrutinib", 36525.0, "EXTRACTED"
)

# Input table: subsequent_treatment ----
subsequent_treatment <- tibble::tribble(
  ~strategy, ~regimen, ~patients, ~share, ~quantity_basis_years, ~course_cost,
  ~cost_per_year, ~ibrutinib_days, ~venetoclax_equivalent_days,
  ~acalabrutinib_days, ~zanubrutinib_days, ~obinutuzumab_1000mg_doses,
  ~tls_bundles, ~fixed_medical_course, ~epcoritamab_course, ~source,
  ~data_status, ~note,

  "VO", "Bendamustine/rituximab", 0.0, 0.0, 0.459958932238193, 45132.5702,
  98123.04324732143, 0.0,
  0.0, 0.0, 0.0, 0.0, 0.0, 45132.5702, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY",
  paste0(
    "MURANO BR70mg/m2x2,6cycles;BSA1.88 external assumption;",
    "current CMS originator rituximab/NOSbenda"
  ),

  "VO", "Acalabrutinib", 5.0, 0.3333333333333333, 3.0, 595504.69575,
  198501.56524999999, 0.0, 0.0,
  1095.75, 0.0, 0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL", paste0(
    "Price corroborated with qualifications;legacy quantity ",
    "normalization; exposure from subsequent_exposure"
  ),

  "VO", "Ibrutinib", 1.0, 0.06666666666666667, 3.0, 387870.4542857143,
  129290.15142857144, 1095.75,
  0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "Current WAC;legacy quantity normalization; exposure from ",
    "subsequent_exposure"
  ),

  "VO", "Ibrutinib/obinutuzumab", 0.0, 0.0, 3.0, 457668.8842857143,
  152556.29476190478, 1095.75,
  0.0, 0.0, 0.0, 8.0, 0.0, 1767.23, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "Current firstline schedule proxy;legacy quantity ",
    "normalization; exposure from subsequent_exposure Ibr"
  ),

  "VO", "Zanubrutinib", 4.0, 0.26666666666666666, 3.0, 608981.325, 202993.775,
  0.0, 0.0, 0.0,
  1095.75, 0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL", paste0(
    "Price corroborated with qualifications;legacy quantity ",
    "normalization; exposure from subsequent_exposure"
  ),

  "VO", "Epcoritamab/venetoclax", 0.0, 0.0, 0.9965776865160849,
  671288.8349304314,
  673594.0850503849, 0.0, 364.0, 0.0, 0.0, 0.0, 1.0, 0.0, 452552.85000000003,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL",
  paste0(
    "Experimental CLL regimen:DLBCLlabel-dose proxy ",
    "over13x28daycycles,26full48mg plus0.16/0.8mg steps;",
    "Ven400mg/day;actualCLLschedule/payerfunding unknown;",
    "https://dailymed.nlm.nih.gov/dailymed/",
    "drugInfo.cfm?setid=d7836711-b677-412d-bf2d-0f7c8444103a"
  ),

  "VO", "Obinutuzumab/venetoclax", 1.0, 0.06666666666666667,
  0.919917864476386, 250711.29323043147,
  272536.6067036164, 0.0, 293.475, 0.0, 0.0, 8.0, 1.0, 1767.23, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "CLL17 VO schedule as subsequent-course proxy",

  "VO", "Rituximab/venetoclax", 0.0, 0.0, 2.076659822039699,
  459042.90823043144, 221048.67795802912,
  0.0, 736.975, 0.0, 0.0, 0.0, 1.0, 40277.447, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "24months full-dose Ven after4week ramp;6rituximab doses;",
    "label-course proxy"
  ),

  "VO", "Venetoclax", 1.0, 0.06666666666666667, 3.0, 599635.3342304314,
  199878.44474347713, 0.0,
  1074.225, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "Continuous Venetoclax;assumed36month episode",

  "VO", "Ibrutinib/venetoclax", 0.0, 0.0, 1.1498973305954825,
  340845.73123043147, 296414.0555521788,
  420.0, 314.475, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "CLL17 VI fixed-course schedule proxy",

  "VO", "Other", 3.0, 0.2, 2.826659822039699, 554305.4883747149,
  196099.11459905768, 91.3125,
  113.97499999999998, 456.5625, 365.25, 0.6666666666666666, 0.16666666666666666,
  147.26916666666665, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL",
  paste0(
    "Imputed weighted mean of named regimens in same prior arm;",
    "unknown actual regimen"
  ),

  "VI", "Bendamustine/rituximab", 3.0, 0.21428571428571427, 0.459958932238193,
  45132.5702,
  98123.04324732143, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 45132.5702, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY",
  paste0(
    "MURANO BR70mg/m2x2,6cycles;BSA1.88 external assumption;",
    "current CMS originator rituximab/NOSbenda"
  ),

  "VI", "Acalabrutinib", 0.0, 0.0, 3.0, 595504.69575, 198501.56524999999, 0.0,
  0.0, 1095.75, 0.0,
  0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL", paste0(
    "Price corroborated with qualifications;legacy quantity ",
    "normalization; exposure from subsequent_exposure"
  ),

  "VI", "Ibrutinib", 3.0, 0.21428571428571427, 3.0, 387870.4542857143,
  129290.15142857144, 1095.75,
  0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "Current WAC;legacy quantity normalization; exposure from ",
    "subsequent_exposure"
  ),

  "VI", "Ibrutinib/obinutuzumab", 0.0, 0.0, 3.0, 457668.8842857143,
  152556.29476190478, 1095.75,
  0.0, 0.0, 0.0, 8.0, 0.0, 1767.23, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "Current firstline schedule proxy;legacy quantity ",
    "normalization; exposure from subsequent_exposure Ibr"
  ),

  "VI", "Zanubrutinib", 2.0, 0.14285714285714285, 3.0, 608981.325, 202993.775,
  0.0, 0.0, 0.0,
  1095.75, 0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL", paste0(
    "Price corroborated with qualifications;legacy quantity ",
    "normalization; exposure from subsequent_exposure"
  ),

  "VI", "Epcoritamab/venetoclax", 2.0, 0.14285714285714285,
  0.9965776865160849, 671288.8349304314,
  673594.0850503849, 0.0, 364.0, 0.0, 0.0, 0.0, 1.0, 0.0, 452552.85000000003,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL",
  paste0(
    "Experimental CLL regimen:DLBCLlabel-dose proxy ",
    "over13x28daycycles,26full48mg plus0.16/0.8mg steps;",
    "Ven400mg/day;actualCLLschedule/payerfunding unknown;",
    "https://dailymed.nlm.nih.gov/dailymed/",
    "drugInfo.cfm?setid=d7836711-b677-412d-bf2d-0f7c8444103a"
  ),

  "VI", "Obinutuzumab/venetoclax", 0.0, 0.0, 0.919917864476386,
  250711.29323043147,
  272536.6067036164, 0.0, 293.475, 0.0, 0.0, 8.0, 1.0, 1767.23, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "CLL17 VO schedule as subsequent-course proxy",

  "VI", "Rituximab/venetoclax", 2.0, 0.14285714285714285, 2.076659822039699,
  459042.90823043144,
  221048.67795802912, 0.0, 736.975, 0.0, 0.0, 0.0, 1.0, 40277.447, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "24months full-dose Ven after4week ramp;6rituximab doses;",
    "label-course proxy"
  ),

  "VI", "Venetoclax", 0.0, 0.0, 3.0, 599635.3342304314, 199878.44474347713,
  0.0, 1074.225, 0.0, 0.0,
  0.0, 1.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "Continuous Venetoclax;assumed36month episode",

  "VI", "Ibrutinib/venetoclax", 1.0, 0.07142857142857142, 1.1498973305954825,
  340845.73123043147,
  296414.0555521788, 420.0, 314.475, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "CLL17 VI fixed-course schedule proxy",

  "VI", "Other", 1.0, 0.07142857142857142, 1.8212499341862791,
  393729.3031545616,
  216186.31016202449, 285.17307692307696, 193.57115384615386, 0.0,
  168.5769230769231, 0.0,
  0.38461538461538464, 16611.73881538462, 69623.5153846154,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL",
  paste0(
    "Imputed weighted mean of named regimens in same prior arm;",
    "unknown actual regimen"
  ),

  "I", "Bendamustine/rituximab", 2.0, 0.06451612903225806, 0.459958932238193,
  45132.5702,
  98123.04324732143, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 45132.5702, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY",
  paste0(
    "MURANO BR70mg/m2x2,6cycles;BSA1.88 external assumption;",
    "current CMS originator rituximab/NOSbenda"
  ),

  "I", "Acalabrutinib", 3.0, 0.0967741935483871, 3.0, 595504.69575,
  198501.56524999999, 0.0, 0.0,
  1095.75, 0.0, 0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL", paste0(
    "Price corroborated with qualifications;legacy quantity ",
    "normalization; exposure from subsequent_exposure"
  ),

  "I", "Ibrutinib", 1.0, 0.03225806451612903, 3.0, 387870.4542857143,
  129290.15142857144, 1095.75,
  0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "Current WAC;legacy quantity normalization; exposure from ",
    "subsequent_exposure"
  ),

  "I", "Ibrutinib/obinutuzumab", 1.0, 0.03225806451612903, 3.0,
  457668.8842857143,
  152556.29476190478, 1095.75, 0.0, 0.0, 0.0, 8.0, 0.0, 1767.23, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "Current firstline schedule proxy;legacy quantity ",
    "normalization; exposure from subsequent_exposure Ibr"
  ),

  "I", "Zanubrutinib", 2.0, 0.06451612903225806, 3.0, 608981.325, 202993.775,
  0.0, 0.0, 0.0,
  1095.75, 0.0, 0.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL", paste0(
    "Price corroborated with qualifications;legacy quantity ",
    "normalization; exposure from subsequent_exposure"
  ),

  "I", "Epcoritamab/venetoclax", 0.0, 0.0, 0.9965776865160849,
  671288.8349304314, 673594.0850503849,
  0.0, 364.0, 0.0, 0.0, 0.0, 1.0, 0.0, 452552.85000000003,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL",
  paste0(
    "Experimental CLL regimen:DLBCLlabel-dose proxy ",
    "over13x28daycycles,26full48mg plus0.16/0.8mg steps;",
    "Ven400mg/day;actualCLLschedule/payerfunding unknown;",
    "https://dailymed.nlm.nih.gov/dailymed/",
    "drugInfo.cfm?setid=d7836711-b677-412d-bf2d-0f7c8444103a"
  ),

  "I", "Obinutuzumab/venetoclax", 9.0, 0.2903225806451613, 0.919917864476386,
  250711.29323043147,
  272536.6067036164, 0.0, 293.475, 0.0, 0.0, 8.0, 1.0, 1767.23, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "CLL17 VO schedule as subsequent-course proxy",

  "I", "Rituximab/venetoclax", 7.0, 0.22580645161290322, 2.076659822039699,
  459042.90823043144,
  221048.67795802912, 0.0, 736.975, 0.0, 0.0, 0.0, 1.0, 40277.447, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", paste0(
    "24months full-dose Ven after4week ramp;6rituximab doses;",
    "label-course proxy"
  ),

  "I", "Venetoclax", 3.0, 0.0967741935483871, 3.0, 599635.3342304314,
  199878.44474347713, 0.0,
  1074.225, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "Continuous Venetoclax;assumed36month episode",

  "I", "Ibrutinib/venetoclax", 0.0, 0.0, 1.1498973305954825,
  340845.73123043147, 296414.0555521788,
  420.0, 314.475, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROXY", "CLL17 VI fixed-course schedule proxy",

  "I", "Other", 3.0, 0.0967741935483871, 1.9191356213943482,
  400317.47198570095, 208592.59112435745,
  78.26785714285714, 393.67053571428573, 117.40178571428571,
  78.26785714285714, 2.857142857142857,
  0.6785714285714286, 13924.270335714285, 0.0,
  paste0(
    "https://www.nejm.org/doi/suppl/10.1056/NEJMoa2515458 ; ",
    "https://www.cms.gov/files/zip/",
    "october-2026-medicare-part-b-payment-limit-files-final.zip",
    " ; https://www.e-abbvie.com/Upload_Images/PriceList/",
    "Pharmaceutical%20Product%20Wholesaler%20Acquisition%20Cost",
    "%20Price%20List.pdf"
  ),
  "PROVISIONAL",
  paste0(
    "Imputed weighted mean of named regimens in same prior arm;",
    "unknown actual regimen"
  )
)

# Input table: supportive_care ----
supportive_care <- tibble::tribble(
  ~strategy, ~day, ~cost_parameter, ~units, ~data_status,

  "VO", 21.0, "cost_tls_VO", 1.0, "PROXY",

  "VI", 84.0, "cost_tls_VI", 1.0, "PROXY",

  "VO", 0.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 0.0, "cost_diphenhydramine", 1.0, "ASSUMPTION",

  "VO", 0.0, "cost_dexamethasone", 1.0, "EXTRACTED",

  "VO", 1.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 1.0, "cost_diphenhydramine", 1.0, "ASSUMPTION",

  "VO", 1.0, "cost_dexamethasone", 1.0, "EXTRACTED",

  "VO", 7.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 7.0, "cost_diphenhydramine", 1.0, "ASSUMPTION",

  "VO", 14.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 14.0, "cost_diphenhydramine", 1.0, "ASSUMPTION",

  "VO", 28.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 28.0, "cost_diphenhydramine", 1.0, "ASSUMPTION",

  "VO", 56.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 56.0, "cost_diphenhydramine", 1.0, "ASSUMPTION",

  "VO", 84.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 84.0, "cost_diphenhydramine", 1.0, "ASSUMPTION",

  "VO", 112.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 112.0, "cost_diphenhydramine", 1.0, "ASSUMPTION",

  "VO", 140.0, "cost_acetaminophen", 1.0, "PROVISIONAL",

  "VO", 140.0, "cost_diphenhydramine", 1.0, "ASSUMPTION"
)

# Input table: survival_events ----
survival_events <- tibble::tribble(
  ~strategy, ~endpoint, ~n, ~total_events, ~source, ~data_status,

  "VO", "PFS", 303.0, 46.0,
  "CLL17 article Results PFS components / OS deaths", "EXTRACTED",

  "VO", "OS", 303.0, 22.0, "CLL17 article Results PFS components / OS deaths",
  "EXTRACTED",

  "VI", "PFS", 305.0, 50.0,
  "CLL17 article Results PFS components / OS deaths", "EXTRACTED",

  "VI", "OS", 305.0, 13.0, "CLL17 article Results PFS components / OS deaths",
  "EXTRACTED",

  "I", "PFS", 301.0, 57.0, "CLL17 article Results PFS components / OS deaths",
  "EXTRACTED",

  "I", "OS", 301.0, 14.0, "CLL17 article Results PFS components / OS deaths",
  "EXTRACTED"
)

# Input table: inflation_factors ----
inflation_factors <- tibble::tribble(
  ~source_year, ~source_annual_index, ~target_index, ~factor, ~source,
  2006.0, 350.625, 653.532, 1.8639058823529413,
  "https://fred.stlouisfed.org/series/CUSR0000SAM2",
  2019.0, 536.1268333333334, 653.532, 1.2189876711387635,
  "https://fred.stlouisfed.org/series/CUSR0000SAM2",
  2020.0, 562.6238333333333, 653.532, 1.16157894721251,
  "https://fred.stlouisfed.org/series/CUSR0000SAM2",
  2021.0, 573.0803333333333, 653.532, 1.1403846232145465,
  "https://fred.stlouisfed.org/series/CUSR0000SAM2",
  2022.0, 597.7065833333334, 653.532, 1.0933993672201758,
  "https://fred.stlouisfed.org/series/CUSR0000SAM2",
  2023.0, 595.6375, 653.532, 1.0971975404503578,
  "https://fred.stlouisfed.org/series/CUSR0000SAM2",
  2024.0, 612.4335, 653.532, 1.0671068777263164,
  "https://fred.stlouisfed.org/series/CUSR0000SAM2"
)
# ==========================================================================
# 3. Read OS and PFS coordinates from Excel ----
# ==========================================================================
# These are the previously cleaned Hatem coordinates in probability units.
# Cleaning is not repeated here. The correction audit is in the workbook. Edit
# OS/PFS only when deliberately replacing the survival input version.
input_workbook <- file.path(project_dir, "inputs", "CLL17_inputs.xlsx")
if (!file.exists(input_workbook)) {
  stop(
    "Missing input workbook: ",
    input_workbook
  )
}


# --------------------------------------------------------------------------
# Read endpoint ----
# Read one cleaned endpoint without changing its coordinates.
# --------------------------------------------------------------------------
read_endpoint <- function(endpoint) {
  x <- readxl::read_excel(input_workbook,
    sheet = endpoint, skip = 4,
    col_types = c("text", "numeric", "numeric", "text")
  )
  required <- c("strategy", "time_months", "survival", "data_status")
  if (!identical(names(x), required)) {
    stop(
      "Unexpected columns on sheet ",
      endpoint
    )
  }
  if (anyNA(x)) stop("Missing values on sheet ", endpoint)
  if (!setequal(x$strategy, c("VO", "VI", "I"))) {
    stop(
      "Unexpected arm on ",
      endpoint
    )
  }
  x |>
    mutate(endpoint = endpoint) |>
    select(strategy, endpoint, time_months, survival, data_status)
}
# Second-line progression exposure: sourced landmarks, derived exponential
# proxies. PFS/OS removes the external mortality component before applying
# modeled CLL17 OS. No additional toxicity-discontinuation hazard is included.
subsequent_exposure <- tibble::tribble(
  ~regimen, ~trial, ~landmark_months, ~pfs, ~os, ~source, ~location, ~note,
  ~hazard_per_year, ~data_status,
  "Ibrutinib", "ALPINE", 36.0, 0.544, 0.797,
  "https://doi.org/10.1182/blood.2024024667",
  "Results and Figure 2A/E", paste0(
    "R/R CLL; exponential PFS/OS ratio is a conditional ",
    "exposure
    proxy, not observed TTP or mean ToT."
  ), 0.12730181064475746, "PROXY",
  "Zanubrutinib", "ALPINE", 36.0, 0.654, 0.826,
  "https://doi.org/10.1182/blood.2024024667",
  "Results and Figure 2A/E", paste0(
    "R/R CLL; use overall population, not del17p subgroup; no ",
    "modeled
    toxicity discontinuation."
  ), 0.07782914068792644, "PROXY",
  "Acalabrutinib", "ASCEND", 42.0, 0.62, 0.78,
  "https://doi.org/10.1097/HS9.0000000000000801",
  "Abstract and efficacy results", paste0(
    "R/R CLL; constant conditional progression hazard derived
 ",
    "   from PFS and OS landmarks."
  ), 0.06559269761271436, "PROXY",
  "Venetoclax", "VENICE-1", 28.3, NA_real_, NA_real_,
  "https://doi.org/10.1016/S1470-2045(24)00070-6", paste0(
    "Results: overall time to progression,
    median 28.3 ",
    "months (95% CI 23.4-32.6)"
  ), paste0(
    "Overall-cohort median TTP, not mean duration.
    ",
    "Exponential TTP proxy transferred to all arms; subgroup ",
    "applicability uncertain."
  ),
  0.29391399882400504, "PROXY"
)

inputs <- list(
  parameters = parameters,
  survival_points = bind_rows(read_endpoint("OS"), read_endpoint("PFS")),
  numbers_at_risk = numbers_at_risk,
  survival_events = survival_events,
  survival_selection = NULL,
  background_mortality = background_mortality,
  supportive_care = supportive_care,
  oral_schedule = oral_schedule,
  infusion_schedule = infusion_schedule,
  adverse_events = adverse_events,
  strategies = strategies,
  subsequent_treatment = subsequent_treatment,
  subsequent_exposure = subsequent_exposure
)

config <- modifyList(list(
  demo_mode = FALSE, data_status = "EXPLORATORY_CLL17",
  reconstruction_rmse_limit = 0.02, mortality_floor = TRUE,
  require_dampack = TRUE, equal_os = FALSE, ae_timing_shift_years = 0,
  subsequent_delay_years = 0, subsequent_uptake = 1,
  legacy_subsequent_caps = FALSE, subsequent_rate_multiplier = 1,
  exclude_experimental_drug = FALSE, historical_btki_prices = FALSE,
  subsequent_flat_pd = FALSE, flat_pd_drug_month = 16000,
  coherence_review_trigger = 0.20, maximum_rejection = 0.99,
  result_dir = result_dir, clinical_inputs_reviewed = FALSE,
  uncertainty_empirically_validated = FALSE
), run_settings)
config$subsequent_input <- inputs$subsequent_treatment
config$background_mortality <- inputs$background_mortality


# --------------------------------------------------------------------------
# Factor for year ----
# Look up the medical-services inflation factor.
# --------------------------------------------------------------------------
factor_for_year <- function(year) {
  inflation_factors$factor[
    match(year, inflation_factors$source_year)
  ]
}
config$tls_low <- 2474 * factor_for_year(2019)
config$tls_cll14 <- 17362 * factor_for_year(2019)
config$background_medical_month <- (616 / 909 * 14091 +
  (1 - 616 / 909) * 13337) * factor_for_year(2021) / 12


# ==========================================================================
# 4. Survival reconstruction and extrapolation ----
# ==========================================================================

# Validate units, survival ordering, risk counts and input provenance. Curves
# may have different digitized time grids. Coherence is assessed on a common
# grid after fitting, without requiring matching coordinate rows.


# --------------------------------------------------------------------------
# Validate inputs ----
# Check input keys, risk anchors and required model settings.
# --------------------------------------------------------------------------
validate_inputs <- function(x, config) {
  allowed <- c(
    "EXTRACTED", "RECONSTRUCTED", "PROXY", "ASSUMPTION",
    "PROVISIONAL"
  )
  stopifnot(all(map_lgl(x, ~ all(.x$data_status %in% allowed))))
  if (any(map_lgl(x, ~ any(.x$data_status == "SYNTHETIC")))) {
    stop("Synthetic inputs cannot enter this run")
  }
  stopifnot(setequal(x$strategies$strategy, c("VO", "VI", "I")))
  stopifnot(!anyDuplicated(x$parameters$parameter))
  stopifnot(
    all(x$parameters$value >= x$parameters$low),
    all(x$parameters$value <= x$parameters$high)
  )
  p <- x$survival_points
  stopifnot(all(p$survival >= 0 & p$survival <= 1), all(p$time_months >= 0))
  groups <- p |>
    group_by(strategy, endpoint) |>
    arrange(time_months, .by_group = TRUE)
  v <- groups |>
    summarise(valid = first(time_months) == 0 & first(survival) == 1 & all(
      diff(time_months) > 0
    ) & all(diff(survival) <= 0), .groups = "drop")
  stopifnot(nrow(v) == 6, all(v$valid))
  stopifnot(
    nrow(x$survival_events) == 6, nrow(x$survival_selection) == 6,
    !anyDuplicated(paste(
      x$survival_events$strategy,
      x$survival_events$endpoint
    )), !anyDuplicated(paste(
      x$survival_selection$strategy,
      x$survival_selection$endpoint
    ))
  )
  stopifnot(all(x$survival_selection$family %in% config$candidate_families))
  bg <- x$background_mortality
  stopifnot(
    bg$time_years[1] == 0, bg$cumulative_hazard[1] == 0,
    all(diff(bg$time_years) > 0), all(diff(bg$cumulative_hazard) >=
      0), max(bg$time_years) >= config$horizon_years
  )
  risk <- x$numbers_at_risk |>
    group_by(strategy, endpoint) |>
    arrange(time_months, .by_group = TRUE) |>
    summarise(
      valid = all(n_at_risk >= 0) & all(diff(n_at_risk) <= 0),
      .groups = "drop"
    )
  stopifnot(all(risk$valid), all(x$adverse_events$grade == "3-4"))
  for (dist in c("gamma", "lognormal")) {
    stopifnot(all(x$parameters$value[x$parameters$distribution == dist] > 0))
  }
  invisible(TRUE)
}

# Reconstruct one curve; calibrate censor allocation without changing its
# ordinates.  The package cannot adjust prior intervals from a total when its
# final risk count is zero. Zero-risk rows remain in the independent validation
# table.  Warp the censoring-heavy final follow-up interval starting at36months
# only.  Earlier event/risk reconstruction remains the same modified-iKM
# calculation.  Closest-to-uniform exponent with exact totals is preferred,
# rather than tuning the allocation to the best economic result or extrapolation
# AIC.


# --------------------------------------------------------------------------
# Reconstruct checked ----
# Reconstruct pseudo-IPD and check the reported risk/event totals.
# --------------------------------------------------------------------------
reconstruct_checked <- function(
  points, risk, event_total, arm_id, key,
  directory
) {
  gt <- sort(unique(c(points$time_months, seq(0, max(points$time_months),
    by = 0.05
  ))))
  dense <- tibble(time_months = gt, survival = approx(points$time_months,
    points$survival,
    xout = gt,
    method = "constant", f = 0, rule = 2
  )$y)
  write_csv(dense, file.path(directory, paste0(key, "_preprocessing_grid.csv")))
  observed_risk <- risk
  risk <- risk |>
    filter(n_at_risk > 0, time_months <= max(points$time_months))
  if (key == "VI_PFS") {
    terminal <- max(points$time_months[points$survival == 0])
    risk <- bind_rows(risk, tibble(
      time_months = terminal - 1e-05,
      n_at_risk = 1L
    )) |>
      arrange(time_months)
    write_csv(
      tibble(
        strategy = "VI", endpoint = "PFS", time_months = terminal - 1e-05,
        n_at_risk = 1,
        source = paste0(
          "CLL17 Figure1 caption: only one patient remained at risk ",
          "at final event"
        ), status = "Source-derived preterminal constraint"
      ),
      file.path(directory, "VI_PFS_terminal_constraint.csv")
    )
  }
  a <- 36
  b <- max(c(risk$time_months, max(points$time_months)))
  transform <- function(t, alpha, inverse = FALSE) {
    power <- if (inverse) {
      1 / alpha
    } else {
      alpha
    }
    ifelse(t > a, a + (b - a) * pmax((t - a) / (b - a), 0)^power, t)
  }
  candidates <- c(1, seq(0.2, 3, by = 0.05), 0.1, 4, 5, 8)
  candidates <- unique(candidates[order(abs(log(candidates)))])
  results <- list()
  best <- NULL
  best_score <- Inf
  for (alpha in candidates) {
    warped <- dense |>
      mutate(time_months = transform(time_months, alpha))
    tr <- transform(risk$time_months, alpha)
    trial <- tryCatch(
      {
        prep <- IPDfromKM::preprocess(as.data.frame(warped),
          trisk = tr, nrisk = risk$n_at_risk,
          maxy = 1
        )
        capture.output(
          rebuilt <- IPDfromKM::getIPD(prep,
            armID = arm_id,
            tot.events = event_total
          ),
          file = file.path(directory, paste0(key, "_reconstruction_log.txt"))
        )
        ipd <- as_tibble(rebuilt$IPD) |>
          mutate(time = transform(time, alpha, inverse = TRUE))
        km <- survival::survfit(survival::Surv(time, status) ~ 1, data = ipd)
        estimates <- summary(km, times = points$time_months, extend = TRUE)$surv
        rmse <- sqrt(mean((estimates - points$survival)^2))
        error <- sum(ipd$status) - event_total
        risks <- map_int(observed_risk$time_months, ~ sum(ipd$time >= .x))
        risk_error <- max(abs(risks - observed_risk$n_at_risk))
        trial_summary <- tibble(alpha,
          n = nrow(ipd), events = sum(ipd$status), target_events = event_total,
          event_error = error, rmse,
          max_error = max(abs(estimates - points$survival)), risk_error,
          valid = nrow(ipd) == observed_risk$n_at_risk[1] && risk_error ==
            0 && rmse <= 0.02, note = ""
        )
        list(summary = trial_summary, ipd = ipd)
      },
      error = function(e) {
        list(summary = tibble(alpha,
          n = NA_integer_, events = NA_real_, target_events = event_total,
          event_error = NA_real_, rmse = NA_real_, max_error = NA_real_,
          risk_error = NA_real_, valid = FALSE,
          note = conditionMessage(e)
        ))
      }
    )
    r <- trial$summary
    results[[as.character(alpha)]] <- r
    score <- if (r$valid) {
      abs(r$event_error) * 100 + abs(log(alpha)) + r$rmse
    } else {
      Inf
    }
    if (score < best_score) {
      best <- trial
      best_score <- score
    }
    if (r$valid && r$event_error == 0) {
      break
    }
  }
  audit <- bind_rows(results)
  audit$selected <- if (is.null(best)) {
    rep(FALSE, nrow(audit))
  } else {
    audit$alpha == best$summary$alpha
  }
  write_csv(audit, file.path(directory, paste0(
    key,
    "_censoring_calibration.csv"
  )))
  if (is.null(best) || abs(best$summary$event_error) > 2) {
    stop(paste0(
      "Could not reconcile event total within two-event ",
      "exploratory tolerance for "
    ), key)
  }
  if (abs(best$summary$event_error) > 1) {
    warning(key, paste0(
      ": retained supplied coordinates; event discrepancy ",
      "exceeds prior one-event trigger. Exploratory run only."
    ))
  }
  list(IPD = as.data.frame(best$ipd), audit = best$summary)
}

# Reconstruct all six curves and fit the six candidate parametric families.


# --------------------------------------------------------------------------
# Reconstruct and fit ----
# Reconstruct each curve and fit all candidate distributions.
# --------------------------------------------------------------------------
reconstruct_and_fit <- function(inputs, config, directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  bank <- list()
  ipd_list <- diagnostics <- risk_checks <- candidate_rows <- list()
  coordinates <- list()
  for (arm in inputs$strategies$strategy) {
    for (endpoint in c("OS", "PFS")) {
      key <- paste(arm, endpoint, sep = "_")
      points <- inputs$survival_points |>
        filter(strategy == arm, .data$endpoint == .env$endpoint)
      risk <- inputs$numbers_at_risk |>
        filter(strategy == arm, .data$endpoint == .env$endpoint) |>
        arrange(time_months)
      events <- inputs$survival_events |>
        filter(strategy == arm, .data$endpoint == .env$endpoint)
      rebuilt <- reconstruct_checked(
        points, risk, events$total_events, match(
          arm,
          inputs$strategies$strategy
        ),
        key, directory
      )
      d <- as_tibble(rebuilt$IPD) |>
        transmute(
          time_years = time / 12, status, strategy = arm,
          endpoint = endpoint, reconstructed_id = row_number()
        )
      km <- survival::survfit(survival::Surv(time_years, status) ~ 1, data = d)
      estimate <- summary(km,
        times = points$time_months / 12,
        extend = TRUE
      )$surv
      delta <- estimate - points$survival
      diagnostics[[key]] <- tibble(
        strategy = arm, endpoint, n = nrow(d),
        reconstructed_events = sum(d$status),
        reported_events = events$total_events, rmse = sqrt(mean(delta^2)),
        mae = mean(abs(delta)),
        max_error = max(abs(delta))
      )
      risk_checks[[key]] <- risk |>
        mutate(reconstructed_at_risk = map_int(
          time_months,
          ~ sum(d$time_years >= .x / 12)
        ), difference = reconstructed_at_risk - n_at_risk)
      coordinates[[key]] <- points |>
        mutate(reconstructed_survival = estimate)
      ipd_list[[key]] <- d
      for (family in config$candidate_families) {
        warnings <- character()
        fit <- tryCatch(withCallingHandlers(flexsurv::flexsurvreg(
          survival::Surv(time_years, status) ~
            1,
          data = d, dist = family
        ), warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }), error = function(e) e)
        valid <- inherits(
          fit,
          "flexsurvreg"
        ) && isTRUE(fit$opt$convergence == 0) && !is.null(
          fit$cov
        ) && all(is.finite(fit$cov)) && min(eigen(fit$cov,
          symmetric = TRUE
        )$values) > 0
        candidate_rows[[paste(key, family)]] <- tibble(
          strategy = arm, endpoint, family, fit_valid = valid,
          aic = if (valid) {
            AIC(fit)
          } else {
            NA_real_
          }, bic = if (valid) {
            BIC(fit)
          } else {
            NA_real_
          }, note = if (inherits(fit, "error")) {
            conditionMessage(fit)
          } else {
            paste(warnings, collapse = "; ")
          }
        )
        if (valid) {
          bank[[paste(key, family, sep = "_")]] <- fit
        }
      }
    }
  }
  saveRDS(bank, file.path(directory, "candidate_fits.rds"))
  diagnostics <- bind_rows(diagnostics)
  walk2(
    list(
      bind_rows(ipd_list), diagnostics, bind_rows(risk_checks),
      bind_rows(candidate_rows), bind_rows(coordinates)
    ),
    c(
      "reconstructed_ipd", "reconstruction_diagnostics", "risk_table_checks",
      "candidate_model_fit",
      "reconstruction_coordinates"
    ), ~ write_csv(mutate(.x, data_status = config$data_status), file.path(
      directory,
      paste0(.y, ".csv")
    ))
  )
  if (any(diagnostics$rmse > config$reconstruction_rmse_limit)) {
    stop(paste0(
      "Reconstruction discrepancy exceeds the project review ",
      "trigger; inspect survival diagnostics."
    ))
  }
  list(
    bank = bank, diagnostics = diagnostics,
    candidates = bind_rows(candidate_rows), ipd = bind_rows(ipd_list),
    coordinates = bind_rows(coordinates)
  )
}

# Test PFS <= OS over the horizon using a grid and local peak refinement.
# Infinite log survival means numerical underflow or an unusable tail.  Reject
# it rather than treating two zero probabilities as proof of ordering.  Refine
# local maxima so a narrow crossing between grid points is less likely to be
# missed. This is a numerical check over the stated horizon, not infinity.


# --------------------------------------------------------------------------
# Check survival pair ----
# Screen a PFS/OS pair for coherent lifetime state occupancy.
# --------------------------------------------------------------------------
check_survival_pair <- function(
  pfs_model, os_model, horizon,
  step = 1 / 365.25
) {
  times <- sort(unique(c(
    0, 10^seq(-8, log10(horizon), length.out = 150), seq(0, horizon, by = step),
    horizon
  )))
  log_survival <- function(t, model) {
    args <- map2(as.list(model$theta), model$fit$dlist$inv.transforms, ~ .y(.x))
    names(args) <- model$fit$dlist$pars
    args$q <- t
    args$lower.tail <- FALSE
    args$log.p <- TRUE
    fun <- switch(model$family,
      exp = stats::pexp,
      weibull = stats::pweibull,
      gompertz = flexsurv::pgompertz,
      lnorm = stats::plnorm,
      llogis = flexsurv::pllogis,
      gengamma = flexsurv::pgengamma
    )
    do.call(fun, args)
  }
  lp <- log_survival(times, pfs_model)
  lo <- log_survival(times, os_model)
  valid <- all(is.finite(c(lp, lo))) && all(c(
    lp,
    lo
  ) <= 1e-10) && all(diff(lp) <= 1e-10) && all(diff(lo) <= 1e-10)
  if (!valid) {
    return(tibble(
      eligible = FALSE, maximum_log_ratio = NA_real_,
      maximum_excess = NA_real_, first_crossing_year = NA_real_,
      reason = "Invalid, increasing or numerically unresolved survival tail"
    ))
  }
  difference <- function(t) {
    log_survival(t, pfs_model) - log_survival(
      t,
      os_model
    )
  }
  delta <- lp - lo
  n <- length(times)
  peaks <- which(delta[2:(n - 1)] >= delta[1:(n - 2)] & delta[2:(n - 1)] >=
    delta[3:n] & (delta[2:(n -
    1)] > delta[1:(n - 2)] | delta[2:(n - 1)] > delta[3:n])) + 1L
  peaks <- unique(c(2L, peaks, n - 1L))
  refined <- map_dbl(peaks, function(j) {
    optimize(difference, c(times[j - 1], times[j + 1]),
      maximum = TRUE,
      tol = 1e-10
    )$maximum
  })
  points <- sort(unique(c(times, refined)))
  ratios <- difference(points)
  crossing <-
    ratios > 1e-10 # Log-scale roundoff tolerance, not probability clipping.
  tibble(
    eligible = !any(crossing), maximum_log_ratio = max(ratios),
    maximum_excess = max(exp(log_survival(
      points,
      pfs_model
    )) - exp(log_survival(points, os_model))),
    first_crossing_year = if (any(crossing)) {
      min(points[crossing])
    } else {
      NA_real_
    }, reason = if (any(crossing)) {
      "PFS exceeds OS"
    } else {
      "Passed daily grid and local peak refinement"
    }
  )
}

# Select the eligible pair with the lowest sum of marginal AIC within each arm.


# --------------------------------------------------------------------------
# Select cll pairs ----
# Select eligible PFS/OS pairs using the stated AIC rule.
# --------------------------------------------------------------------------
select_cll_pairs <- function(analysis, config, directory) {
  ranked <- analysis$candidates |>
    filter(fit_valid, is.finite(aic)) |>
    group_by(strategy, endpoint) |>
    arrange(aic, family, .by_group = TRUE) |>
    mutate(delta_aic = aic - min(aic), rank = row_number()) |>
    ungroup()
  audits <- selections <- list()
  for (arm in c("VO", "VI", "I")) {
    pf <- ranked |>
      filter(strategy == arm, endpoint == "PFS")
    os <- ranked |>
      filter(strategy == arm, endpoint == "OS")
    model <- function(endpoint, family) {
      fit <- analysis$bank[[paste(arm, endpoint, family, sep = "_")]]
      list(fit = fit, family = family, theta = fit$res.t[, "est"])
    }
    audit <- expand_grid(pfs_family = pf$family, os_family = os$family) |>
      mutate(
        pfs_aic = pf$aic[match(pfs_family, pf$family)],
        os_aic = os$aic[match(os_family, os$family)],
        pair_aic = pfs_aic + os_aic
      ) |>
      pmap_dfr(function(pfs_family, os_family, pfs_aic, os_aic, pair_aic) {
        check <- tryCatch(check_survival_pair(
          model("PFS", pfs_family), model("OS", os_family),
          config$horizon_years
        ), error = function(e) {
          tibble(
            eligible = FALSE, maximum_log_ratio = NA_real_,
            maximum_excess = NA_real_, first_crossing_year = NA_real_,
            reason = conditionMessage(e)
          )
        })
        bind_cols(tibble(
          strategy = arm, pfs_family, os_family, pfs_aic,
          os_aic, pair_aic
        ), check)
      }) |>
      arrange(pair_aic, pfs_family, os_family) |>
      mutate(delta_pair_aic = pair_aic - min(pair_aic), selected = FALSE)
    good <- which(audit$eligible)
    if (!length(good)) {
      write_csv(bind_rows(audits, audit), file.path(
        directory,
        "aic_pair_ranking.csv"
      ))
      stop("No noncrossing pair: ", arm)
    }
    best <- good[1]
    audit$selected[best] <- TRUE
    audits[[arm]] <- audit
    win <- audit[best, ]
    selections[[arm]] <- bind_rows(pf |>
      filter(family == win$pfs_family), os |>
      filter(family == win$os_family)) |>
      mutate(
        pair_aic = win$pair_aic, delta_pair_aic = win$delta_pair_aic,
        rationale = paste(
          paste0(
            "Lowest sum of marginal AIC among noncrossing pairs; daily/",
            "log-spaced screen and local peak refinement over"
          ),
          config$horizon_years, paste0(
            "years. User-directed statistical rule; clinical ",
            "extrapolation review remains separate."
          )
        ),
        data_status = "RECONSTRUCTED", approved = "no"
      )
  }
  selected <- bind_rows(selections)
  write_csv(ranked, file.path(directory, "aic_ranking.csv"))
  write_csv(bind_rows(audits), file.path(directory, "aic_pair_ranking.csv"))
  write_csv(selected, file.path(directory, "aic_selected.csv"))
  saveRDS(selected, file.path(directory, "aic_selected.rds"))
  selected
}

# Retrieve selected fitted models and parameter names from the fit bank.
# Explicit, editable selections: lowest AIC never automatically determines the
# lifetime base case. The selection sheet records the clinical rationale.


# --------------------------------------------------------------------------
# Select survival models ----
# Retrieve the selected distributions for each treatment arm.
# --------------------------------------------------------------------------
select_survival_models <- function(analysis, selections) {
  models <- list()
  for (i in seq_len(nrow(selections))) {
    row <- selections[i, ]
    key <- paste(row$strategy, row$endpoint, sep = "_")
    fit <- analysis$bank[[paste(key, row$family, sep = "_")]]
    if (is.null(fit)) {
      stop(
        "Selected fit unavailable or covariance invalid: ", key, " / ",
        row$family
      )
    }
    models[[key]] <- list(
      fit = fit, family = row$family,
      columns = paste0("surv_", key, "_", fit$dlist$pars)
    )
  }
  models
}

# Combine economic inputs with fitted, transformed survival coefficients.


# --------------------------------------------------------------------------
# Assemble parameters ----
# Combine economic inputs and fitted survival coefficients.
# --------------------------------------------------------------------------
assemble_parameters <- function(inputs, models) {
  survival <- imap_dfr(models, function(model, key) {
    value <- model$fit$res.t[, "est"]
    sd <- sqrt(diag(model$fit$cov))
    tibble(
      parameter = model$columns, label = paste(
        key, names(value),
        "transformed"
      ), value = as.numeric(value),
      distribution = "normal", sd = as.numeric(sd), low = value - 1.96 * sd,
      high = value + 1.96 * sd, unit = "transformed coefficient",
      source =
        "Reconstructed marginal fit; uncertainty per survival_method",
      data_status = "RECONSTRUCTED"
    )
  })
  bind_rows(inputs$parameters, survival)
}

# Evaluate a fitted survival family for one or several parameter draws.


# --------------------------------------------------------------------------
# Raw survival ----
# Evaluate an unadjusted parametric survival curve.
# --------------------------------------------------------------------------
raw_survival <- function(time, p, model) {
  n <- nrow(p)
  nt <- length(time)
  values <- map2(model$columns, model$fit$dlist$inv.transforms, ~ .y(p[[.x]]))
  names(values) <- model$fit$dlist$pars
  args <- map(values, ~ rep(.x, each = nt))
  args$q <- rep(time, times = n)
  args$lower.tail <- FALSE
  fun <- switch(model$family,
    exp = stats::pexp,
    weibull = stats::pweibull,
    lnorm = stats::plnorm,
    llogis = flexsurv::pllogis,
    gompertz = flexsurv::pgompertz,
    gengamma = flexsurv::pgengamma
  )
  matrix(do.call(fun, args), nrow = nt, ncol = n)
}

# Apply only the additional background hazard and derive state occupancy. Fixed
# support grid keeps the mortality correction consistent across all evaluations,
# including daily infusion visits and numerical convergence runs.  Floor the
# all-cause hazard; do not add general-population mortality twice.


# --------------------------------------------------------------------------
# Survival matrices ----
# Apply background mortality consistently to OS and PFS.
# --------------------------------------------------------------------------
survival_matrices <- function(time, p, strategy, config, check = TRUE) {
  if (!is.null(config$curve_cache[[strategy]])) {
    cached <- config$curve_cache[[strategy]]
    pos <- findInterval(time, cached$time, all.inside = TRUE)
    w <- (time - cached$time[pos]) / (cached$time[pos + 1] - cached$time[pos])
    interpolate <- function(x) {
      x[pos, , drop = FALSE] * (1 - w) + x[pos + 1, ,
        drop = FALSE
      ] * w
    }
    os <- interpolate(cached$os)
    pfs <- interpolate(cached$pfs)
    return(list(
      os = os, pfs = pfs, pd = os - pfs, dead = 1 - os,
      valid = cached$valid
    ))
  }
  os_arm <- if (config$equal_os) {
    "I"
  } else {
    strategy
  }
  os_model <- config$survival_models[[paste0(os_arm, "_OS")]]
  pf_model <- config$survival_models[[paste0(strategy, "_PFS")]]
  grid <- sort(unique(c(
    0, seq(0, config$horizon_years, by = 1 / 12),
    config$horizon_years
  )))
  os0 <- raw_survival(grid, p, os_model)
  pf0 <- raw_survival(grid, p, pf_model)
  os_h <- -log(pmax(os0, .Machine$double.xmin))
  pf_h <- -log(pmax(pf0, .Machine$double.xmin))
  # External conditional-tail scenarios preserve the fitted trial segment.
  # Rates are transferred assumptions, not validated CLL17 treatment effects.
  # CLL14: doi:10.1200/JCO.21.01181;10.1182/blood.2024024631.
  # GLOW: doi:10.1038/s41375-026-03150-7.
  # RESONATE-2: doi:10.1038/s41375-019-0602-x;
  # doi:10.1182/blood.2024028205.
  if (!is.null(config$external_tail_start)) {
    anchor <- config$external_tail_start
    rates <- list(
      VO = c(pfs = -log(.531 / .740) / 2,
        os = -log(.787 / .854) / 2),
      VI = c(pfs = -log(.517 / .746) / 2,
        os = -log(.790 / .875) / 2),
      I = c(pfs = -log(.50 / .70) / 4,
        os = -log(.68 / .83) / 4)
    )
    rate <- rates[[strategy]]
    stopifnot(rate['pfs'] >= rate['os'])
    after <- grid > anchor
    h_os <- -log(raw_survival(anchor, p, os_model))
    h_pf <- -log(raw_survival(anchor, p, pf_model))
    os_h[after, ] <- outer(grid[after] - anchor,
      rep(rate['os'], ncol(os_h))) +
      matrix(rep(h_os, each = sum(after)), nrow = sum(after))
    pf_h[after, ] <- outer(grid[after] - anchor,
      rep(rate['pfs'], ncol(pf_h))) +
      matrix(rep(h_pf, each = sum(after)), nrow = sum(after))
  }
  increments <- os_h[-1, , drop = FALSE] - os_h[-nrow(os_h), , drop = FALSE]
  mortality <- config$background_mortality
  bg <- approx(mortality$time_years, mortality$cumulative_hazard,
    xout = grid,
    rule = 1
  )$y
  if (anyNA(bg)) {
    stop("Background mortality table does not cover the horizon.")
  }
  extra <- pmax(diff(bg) - increments, 0)
  if (!config$mortality_floor) {
    extra[, ] <- 0
  }
  correction <- rbind(0, apply(extra, 2, cumsum))
  os_grid <- exp(-os_h - correction)
  pf_grid <- exp(-pf_h - correction)
  interpolate <- function(x) {
    pos <- findInterval(time, grid, all.inside = TRUE)
    w <- (time - grid[pos]) / (grid[pos + 1] - grid[pos])
    x[pos, , drop = FALSE] * (1 - w) + x[pos + 1, , drop = FALSE] * w
  }
  os <- interpolate(os_grid)
  pfs <- interpolate(pf_grid)
  valid <- colSums(!is.finite(os_grid) | !is.finite(pf_grid) |
    pf_grid > os_grid + 1e-10 | os_grid <
    0 | pf_grid < 0) == 0
  if (check && !all(valid)) {
    stop(paste0(
      "Incoherent OS/PFS curves. Review fit, scenario or bounds; ",
      "no clipping applied."
    ))
  }
  list(os = os, pfs = pfs, pd = os - pfs, dead = 1 - os, valid = valid)
}


# ==========================================================================
# 5. Economic model and subsequent treatment ----
# ==========================================================================

# Calculate per-patient costs, QALYs and life-years for every strategy and draw.
# Cache each projected curve once per model evaluation, including all PSA draws.
# Daily dosing and infusion lookups then use the same curve grid.  This exposure
# exposure follows PFS with protocol caps. Keep occupancy
# allocation exact despite within-cycle midpoint differences. Drug-specific RDI
# factors; reference1, trial-median scenario remains a proxy.  Integrate oral
# doses by exact calendar overlap, not by a rounded cycle count.  Each infusion
# visit is an explicit event, including split first dosing.  Subsequent episodes
# use explicit regimen mixture and finite duration caps.  Progression entry
# requires a documented common-mortality proxy. Extracted grade3-4
# preferred-term probabilities: one-off at initiation. No recurrence or grade 5
# events; these simplifications must be revisited.  No assumed off-treatment
# utility bonus in the base case.


# --------------------------------------------------------------------------
# Evaluate psm ----
# Calculate health states, treatment exposure, costs and QALYs.
# --------------------------------------------------------------------------
evaluate_psm <- function(p, inputs, config) {
  stopifnot(config$horizon_years > 0, config$cycle_years > 0)

  # Cycle grid and midpoint discount weights.
  time <- seq(0, config$horizon_years, by = config$cycle_years)
  if (tail(time, 1) < config$horizon_years) {
    time <- c(time, config$horizon_years)
  }
  left <- head(time, -1)
  right <- tail(time, -1)
  mid <- (left + right) / 2
  dt <- right - left
  dc <- (1 + config$discount_cost)^(-mid)
  dq <- (1 + config$discount_qaly)^(-mid)
  n <- nrow(p)
  grid <- sort(unique(c(
    seq(0, config$horizon_years, by = 1 / 12),
    config$horizon_years
  )))
  config$curve_cache <- set_names(map(
    inputs$strategies$strategy,
    function(arm) {
      s <- survival_matrices(grid, p, arm, config)
      c(list(time = grid), s)
    }
  ), inputs$strategies$strategy)
  average <- function(x) {
    (x[-nrow(x), , drop = FALSE] + x[-1, ,
      drop = FALSE
    ]) / 2
  }
  integrate <- function(x, discount = rep(
                          1,
                          length(dt)
                        )) {
    colSums(x * (dt * discount))
  }


  # Evaluate each randomized strategy using its own survival curves.
  map_dfr(inputs$strategies$strategy, function(arm) {
    s <- survival_matrices(time, p, arm, config)
    m <- survival_matrices(mid, p, arm, config)
    pf <- average(s$pfs)
    pd <- average(s$pd)
    alive <- average(s$os)
    stop_rate <- rep(
      0,
      n
    ) # Progression-only stopping; no toxicity-discontinuation mechanism.
    duration <- inputs$strategies$treatment_end_day[match(
      arm,
      inputs$strategies$strategy
    )] / 365.25
    on <- m$pfs * exp(-outer(mid, stop_rate)) * as.numeric(mid < duration)
    off <- pmax(pf - on, 0)
    on <- pmin(on, pf)
    off <- pf - on


    # First-line oral acquisition costs follow the calendar schedule.
    drug <- rep(0, n)
    schedule <- inputs$oral_schedule |>
      filter(strategy == arm)
    for (i in seq_len(nrow(schedule))) {
      row <- schedule[i, ]
      a <- pmax(left * 365.25, row$start_day)
      b <- pmin(right * 365.25, row$end_day)
      days <- pmax(b - a, 0)
      exposure_time <- (a + pmax(a, b)) / (2 * 365.25)
      ep <- survival_matrices(
        exposure_time, p, arm,
        config
      )$pfs * exp(-outer(exposure_time, stop_rate))
      weight <- days * row$dose_fraction * (1 + config$discount_cost)^(
        -exposure_time)
      drug <- drug + colSums(ep * weight) * p[[row$price_parameter]] *
        p[[row$rdi_parameter]]
    }


    # Infusion acquisition and administration costs.
    infusion_drug <- administration <- rep(0, n)
    infusion <- inputs$infusion_schedule |>
      filter(strategy == arm, day / 365.25 <= config$horizon_years)
    for (i in seq_len(nrow(infusion))) {
      t <- infusion$day[i] / 365.25
      exposure <- as.numeric(survival_matrices(
        t, p, arm,
        config
      )$pfs) * exp(-t * stop_rate)
      discount <- (1 + config$discount_cost)^(-t)
      infusion_drug <- infusion_drug + exposure * infusion$dose_1000mg[i] *
        p$cost_obinutuzumab_1000mg * discount
      administration <- administration + exposure * (p$cost_infusion_visit +
        infusion$additional_hours[i] * p$cost_infusion_extra_hour) * discount
    }

    # Supportive treatment at its scheduled administration times.
    supportive <- rep(0, n)
    care <- inputs$supportive_care |>
      filter(strategy == arm, day / 365.25 < config$horizon_years)
    for (i in seq_len(nrow(care))) {
      t <- care$day[i] / 365.25
      exposed <- as.numeric(survival_matrices(
        t, p, arm,
        config
      )$pfs) * exp(-t * stop_rate)
      supportive <- supportive + exposed * care$units[i] *
        p[[care$cost_parameter[i]]] * (1 + config$discount_cost)^(-t)
    }

    # Routine care, subsequent treatment and terminal care.
    monitoring <- integrate(
      on * as.numeric(mid < 1),
      dc
    ) * 12 * p$cost_pf_on_month + integrate(
      on * as.numeric(mid >= 1),
      dc
    ) * 12 * p$cost_pf_on_later_month + integrate(
      off,
      dc
    ) * 12 * p$cost_pf_off_month
    progressed_care <- integrate(pd, dc) * 12 * p$cost_pd_month
    subsequent <- subsequent_episode_cost(s, dt, dc, p, arm, inputs, config)
    future_medical <- integrate(alive, dc) * 12 * p$cost_future_medical_month
    deaths <- s$os[-nrow(s$os), , drop = FALSE] - s$os[-1, , drop = FALSE]
    terminal <- colSums(deaths * dc) * p$cost_terminal


    # Adverse-event costs and temporary quality-of-life losses.
    ae <- inputs$adverse_events |>
      filter(strategy == arm)
    ae_cost <- ae_loss <- rep(0, n)
    for (i in seq_len(nrow(ae))) {
      pr <- p[[ae$probability_parameter[i]]]
      t <- ae$onset_years[i] + config$ae_timing_shift_years
      if (t < config$horizon_years) {
        ae_cost <- ae_cost + pr * p[[ae$cost_parameter[i]]] * (1 +
          config$discount_cost)^(-t)
        duration <- pmin(
          p[[ae$duration_parameter[i]]] / 365.25,
          config$horizon_years - t
        )
        ae_loss <- ae_loss + pr * p[[ae$disutility_parameter[i]]] * duration *
          (1 + config$discount_qaly)^(-(t + duration / 2))
      }
    }

    # State utilities and discounted QALYs.
    u_pf <- p$utility_pf
    u_pd <- u_pf * p$utility_pd_ratio # Ordered utilities by construction.
    q_pf <- integrate(pf, dq) * u_pf
    q_pd <- integrate(pd, dq) * u_pd
    q_off_bonus <- integrate(off, dq) * p$utility_off_bonus
    tibble(
      draw = seq_len(n), strategy = arm, cost_drug = drug + infusion_drug,
      cost_administration = administration,
      cost_supportive = supportive, cost_monitoring = monitoring,
      cost_progressed = progressed_care,
      cost_subsequent = subsequent, cost_future_medical = future_medical,
      cost_terminal = terminal,
      cost_ae = ae_cost,
      cost = drug + infusion_drug + administration + supportive + monitoring +
        progressed_care + subsequent + future_medical + terminal + ae_cost,
      qaly_pf = q_pf, qaly_pd = q_pd,
      qaly_off_bonus = q_off_bonus, qaly_ae_loss = ae_loss,
      qaly = q_pf + q_pd + q_off_bonus - ae_loss, life_years = integrate(alive),
      life_years_discounted = integrate(alive, dq),
      pf_years = integrate(pf), pd_years = integrate(pd),
      survival_at_horizon = as.numeric(tail(
        s$os,
        1
      )), data_status = config$data_status
    )
  })
}

# Cost the first subsequent regimen using finite-course cohort overlays.
# Positive falls in the PF fraction among survivors estimate new PD entrants.
# Increases are diagnosed separately; no survival probabilities are altered.
# Average cohort mass at both interval edges for cycle convergence. Uniform
# entry within each cycle and constant progression hazard give an exact
# recurrence for the conditional mass on continuous subsequent treatment.
# Mortality enters once through the CLL17 OS multiplier in the caller.


# --------------------------------------------------------------------------
# Exponential exposure mass ----
# Propagate subsequent-treatment entry with exponential decay.
# --------------------------------------------------------------------------
exponential_exposure_mass <- function(weights, rate, cycle) {
  decay <- exp(-rate * cycle)
  entry_factor <- rep(1, length(rate))
  positive <- which(rate != 0)
  entry_factor[positive] <- -expm1(-rate[positive] * cycle) /
    (rate[positive] * cycle)
  out <- weights * 0
  previous <- rep(0, ncol(weights))
  for (j in seq_len(nrow(weights))) {
    current <- previous * decay + weights[j, ] * entry_factor
    out[j, ] <- (previous + current) / 2
    previous <- current
  }
  out
}


# --------------------------------------------------------------------------
# Subsequent episode cost ----
# Cost the first subsequent regimen while patients remain exposed.
# --------------------------------------------------------------------------
subsequent_episode_cost <- function(s, dt, dc, p, arm, inputs, config) {
  if (isTRUE(config$subsequent_flat_pd)) {
    pd <- (s$pd[-nrow(s$pd), , drop = FALSE] + s$pd[-1, , drop = FALSE]) / 2
    return(colSums(pd * (dt * dc)) * 12 * config$flat_pd_drug_month *
      p$subsequent_cost_multiplier)
  }
  n <- nrow(p)
  nr <- nrow(s$os)
  ratio <- s$pfs / pmax(s$os, .Machine$double.xmin)
  weights <- pmax(ratio[-nr, , drop = FALSE] - ratio[-1, , drop = FALSE], 0)
  # Entry is a conditional-occupancy proxy, not observed treatment uptake.
  # The reference assumes universal uptake; scenarios vary uptake and delay.
  weights <- weights * config$subsequent_uptake
  cum <- apply(weights, 2, cumsum)
  if (n == 1) cum <- matrix(cum, ncol = 1)
  delay <- max(0, round(config$subsequent_delay_years / config$cycle_years))
  alive <- (s$os[-nr, , drop = FALSE] + s$os[-1, , drop = FALSE]) / 2
  cumulative_at <- function(ix) {
    at_integer <- function(j) {
      out <- matrix(0, length(j), n)
      good <- which(j > 0)
      if (length(good)) {
        out[good, ] <- cum[pmin(j[good], nrow(cum)), ,
          drop = FALSE
        ]
      }
      out
    }
    lo <- floor(ix)
    fraction <- ix - lo
    at_integer(lo) * (1 - fraction) + at_integer(ceiling(ix)) * fraction
  }
  finite_mass <- function(years) {
    cap <- years / config$cycle_years
    ix <- seq_len(nrow(cum)) - delay
    (cumulative_at(ix) - cumulative_at(ix - cap) +
      cumulative_at(ix - 1) - cumulative_at(ix - cap - 1)) / 2
  }
  delayed_weights <- weights * 0
  if (delay < nrow(weights)) {
    ix <- seq_len(nrow(weights) - delay)
    delayed_weights[ix + delay, ] <- weights[ix, , drop = FALSE]
  }
  rows <- inputs$subsequent_treatment |> filter(strategy == arm)
  value <- rep(0, n)
  exposure_audit <- list()
  for (i in seq_len(nrow(rows))) {
    r <- rows[i, ]
    key <- if (r$regimen == "Ibrutinib/obinutuzumab") "Ibrutinib" else r$regimen
    exposure <- inputs$subsequent_exposure |> filter(regimen == key)
    oral_yearcost <- (r$ibrutinib_days * p$cost_ibrutinib_day +
      r$venetoclax_equivalent_days * p$cost_venetoclax_day +
      r$acalabrutinib_days * p$cost_acalabrutinib_day +
      r$zanubrutinib_days * p$cost_zanubrutinib_day) / r$quantity_basis_years
    initiation_cost <- r$tls_bundles * p$cost_tls_VO
    course_cost <- (r$fixed_medical_course + r$epcoritamab_course) *
      p$cost_subsequent_fixed_multiplier
    if (isTRUE(config$exclude_experimental_drug) && r$regimen ==
      "Epcoritamab/venetoclax") {
      course_cost <- course_cost - r$epcoritamab_course *
        p$cost_subsequent_fixed_multiplier
    }
    if (isTRUE(config$historical_btki_prices)) {
      if (r$regimen == "Acalabrutinib") oral_yearcost <- 9770 * 12
      if (r$regimen == "Zanubrutinib") oral_yearcost <- 9578 * 12
    }
    sharekey <- paste0("mix_", arm, "_", i)
    share <- if (sharekey %in% names(p)) p[[sharekey]] else rep(r$share, n)
    if (nrow(exposure) == 1 && !isTRUE(config$legacy_subsequent_caps)) {
      # Legacy quantity_basis_years and drug-day quantities normalize annual
      # prices only. They no longer impose a three-year cap on continuous drug
      # exposure.
      rate_key <- paste0("rate_", make.names(key))
      rate_scale <- if (rate_key %in% names(p)) p[[rate_key]] else 1
      rate <- exposure$hazard_per_year * config$subsequent_rate_multiplier *
        rate_scale
      active <- alive * exponential_exposure_mass(
        delayed_weights, rate,
        config$cycle_years
      )
      oral_cost <- colSums(active * (dt * dc)) * oral_yearcost
    } else {
      # Finite oral courses accrue only while alive and inside their window.
      rate <- 0
      active <- alive * finite_mass(r$quantity_basis_years)
      oral_cost <- colSums(active * (dt * dc)) * oral_yearcost
    }
    # TLS is incurred once on entry. Subsequent ramp timing is unavailable;
    # entry timing is an explicit assumption, shared across these regimens.
    entry_cost <- colSums(alive * delayed_weights * rep(dc, n)) *
      initiation_cost
    # Eight 1000-mg-equivalent antibody doses over six 28-day cycles are a
    # CLL schedule proxy, not patient-specific subsequent-treatment records.
    # Future doses incur costs only for survivors still receiving treatment.
    antibody_cost <- rep(0, n)
    if (r$obinutuzumab_1000mg_doses > 0) {
      dose_days <- c(0, 7, 14, 28, 56, 84, 112, 140)
      for (day in dose_days) {
        mass <- shifted_entry_mass(delayed_weights,
          day / 365.25 / config$cycle_years)
        retained <- exp(-rate * day / 365.25)
        antibody_cost <- antibody_cost +
          colSums(alive * mass * rep(dc, n)) * retained *
          (p$cost_obinutuzumab_1000mg *
            r$obinutuzumab_1000mg_doses + course_cost) / length(dose_days)
      }
    }
    # Antibody administration/support bundles follow the same retained dose
    # calendar above. Other unknown medical/epcoritamab timing remains uniform
    # over its quantity window, rather than being called an initiation cost.
    medical_cost <- rep(0, n)
    if (r$obinutuzumab_1000mg_doses == 0) {
      medical_cost <- colSums(active * (dt * dc)) *
        course_cost / r$quantity_basis_years
    }
    total <- oral_cost + entry_cost + antibody_cost + medical_cost
    if (isTRUE(config$collect_exposure)) {
      exposure_audit[[i]] <- tibble(strategy = arm, regimen = r$regimen,
        share = share, exposure_years_per_starting_patient =
          colSums(active * dt), discounted_exposure_years =
          colSums(active * (dt * dc)), proxy_hazard = rate,
        regimen_weighted_exposure_years = share * colSums(active * dt),
        regimen_weighted_discounted_years =
          share * colSums(active * (dt * dc)),
        proxy_mean_before_mortality_years =
          ifelse(rate > 0, 1 / rate, r$quantity_basis_years))
    }
    value <- value + total * share * p$subsequent_cost_multiplier
  }
  if (isTRUE(config$collect_exposure)) {
    write_csv(bind_rows(exposure_audit), file.path(config$result_dir,
      paste0("subsequent_exposure_diagnostic_", arm, ".csv")))
  }
  value
}


# Shift entry mass with linear interpolation between monthly bins. This keeps
# the antibody calendar separate from oral exposure and one-time TLS costs.
shifted_entry_mass <- function(weights, offset_cycles) {
  nr <- nrow(weights)
  n <- ncol(weights)
  at <- function(ix) {
    out <- matrix(0, nr, n)
    good <- which(ix > 0 & ix <= nr)
    out[good, ] <- weights[ix[good], , drop = FALSE]
    out
  }
  ix <- seq_len(nr) - offset_cycles
  lo <- floor(ix)
  fraction <- ix - lo
  at(lo) * (1 - fraction) + at(ceiling(ix)) * fraction
}


# --------------------------------------------------------------------------
# Validate subsequent exposure ----
# Verify the published exposure anchors and recurrence equation.
# --------------------------------------------------------------------------
validate_subsequent_exposure <- function(inputs) {
  exposure <- inputs$subsequent_exposure
  derived <- exposure |> filter(!is.na(pfs))
  anchor_error <- max(abs(exp(-derived$hazard_per_year *
    derived$landmark_months / 12) - derived$pfs / derived$os))
  # A single entry spread uniformly over the first cycle has a known closed
  # form.
  cycle <- 1 / 12
  rate <- 0.3
  weights <- matrix(c(1, rep(0, 119)), ncol = 1)
  mass <- exponential_exposure_mass(weights, rate, cycle)
  factor <- -expm1(-rate * cycle) / (rate * cycle)
  expected <- factor * (exp(-rate * 118 * cycle) + exp(-rate * 119 * cycle)) / 2
  zero <- exponential_exposure_mass(weights, 0, cycle)
  tibble(
    check = c(
      "Subsequent exposure source anchors reproduce exactly",
      "Subsequent exposure recurrence agrees with closed form",
      "No-hazard subsequent exposure conserves entered mass",
      "Subsequent exposure hazards are positive and sources unique"
    ),
    passed = c(
      anchor_error < 1e-12, abs(mass[120, 1] - expected) < 1e-12,
      max(abs(zero[-1, 1] - 1)) < 1e-12 && zero[1, 1] == 0.5,
      all(exposure$hazard_per_year > 0) && !anyDuplicated(exposure$regimen)
    ),
    detail = c(
      paste0(
        "Three BTKi landmark PFS/OS ratios; no external death ",
        "hazard added"
      ),
      "Uniform first-cycle entry with exponential progression decay",
      "Zero progression hazard retains all living entrants",
      "Four sourced continuous-drug exposure proxies"
    )
  )
}


# ==========================================================================
# 6. Uncertainty and incremental analysis ----
# ==========================================================================

# Remove strong and extended dominance and compute sequential ICERs. Explicit
# fallback also used to cross-check dampack when installed.  Identical points do
# not create undefined ICERs on the frontier.


# --------------------------------------------------------------------------
# Incremental frontier ----
# Identify dominance and the efficient cost-effectiveness frontier.
# --------------------------------------------------------------------------
incremental_frontier <- function(cost, effect, strategy) {
  d <- tibble(strategy, cost, effect) |>
    arrange(effect, cost) |>
    mutate(
      status = "Frontier", incremental_cost = NA_real_,
      incremental_qaly = NA_real_, icer = NA_real_,
      comparator = NA_character_
    )
  for (i in seq_len(nrow(d))) {
    dominant <- (d$cost <= d$cost[i] & d$effect >= d$effect[i]) & (
      d$cost < d$cost[i] | d$effect >
        d$effect[i])
    if (any(dominant)) {
      d$status[i] <- "Strongly dominated"
    }
  }
  d$status[duplicated(d[c("cost", "effect")])] <- "Equivalent"
  keep <- which(d$status == "Frontier")
  repeat {
    if (length(keep) < 3) {
      break
    }
    slopes <- diff(d$cost[keep]) / diff(d$effect[keep])
    remove <- which(head(slopes, -1) >= tail(slopes, -1))
    if (!length(remove)) {
      break
    }
    j <- keep[remove[1] + 1]
    d$status[j] <- "Extendedly dominated"
    keep <- setdiff(keep, j)
  }
  if (length(keep)) {
    d$status[keep[1]] <- "Reference"
    if (length(keep) > 1) {
      for (i in 2:length(keep)) {
        current <- keep[i]
        previous <- keep[i - 1]
        d$incremental_cost[current] <- d$cost[current] - d$cost[previous]
        d$incremental_qaly[current] <- d$effect[current] - d$effect[previous]
        d$icer[current] <- d$incremental_cost[current] /
          d$incremental_qaly[current]
        d$comparator[current] <- d$strategy[previous]
      }
    }
  }
  d
}

# Calculate named pairwise increments, INMB and economic quadrants.  A negative
# ratio can mislead: report dominance/less-effectiveness instead.


# --------------------------------------------------------------------------
# Pairwise results ----
# Compare each strategy pair at the specified QALY threshold.
# --------------------------------------------------------------------------
pairwise_results <- function(results, wtp) {
  pairs <- tribble(~intervention, ~comparator, "VO", "I", "VI", "I", "VI", "VO")
  pmap_dfr(pairs, function(intervention, comparator) {
    a <- filter(results, strategy == intervention)
    b <- filter(results, strategy == comparator)
    stopifnot(identical(a$draw, b$draw))
    tibble(
      draw = a$draw, comparison = paste(intervention, "vs", comparator),
      delta_cost = a$cost - b$cost, delta_qaly = a$qaly - b$qaly,
      delta_ly = a$life_years - b$life_years, inmb = wtp *
        delta_qaly - delta_cost, conclusion = case_when(
        delta_cost < 0 & delta_qaly > 0 ~ "Dominant",
        delta_cost > 0 & delta_qaly < 0 ~ "Dominated",
        delta_qaly > 0 ~ "More effective; more costly",
        delta_qaly < 0 ~ "Less effective; less costly", TRUE ~ "Equal QALYs"
      ), icer = if_else(delta_qaly >
        0 & delta_cost >= 0, delta_cost / delta_qaly, NA_real_)
    )
  })
}

# Evaluate the evaluated structural alternatives; retain excluded cases with
# reasons.  Plausible structural alternatives reselect noncrossing pairs at each
# horizon rather than clipping an invalid alternate curve to force a result.
# Same strict daily/log-grid screen used for reference selection.


# --------------------------------------------------------------------------
# Run cll scenarios ----
# Evaluate the evaluated structural sensitivity scenarios.
# --------------------------------------------------------------------------
run_cll_scenarios <- function(base, inputs, config, analysis) {
  cfgs <- list(
    Reference = list(),
    `External conditional tails after year3` = list(
      external_tail_start = 3),
    `External conditional tails after year4` = list(
      external_tail_start = 4),
    `20-year horizon` = list(horizon_years = 20),
    `30-year horizon` = list(horizon_years = 30),
    `60-year horizon` = list(horizon_years = 60),
    `No discounting` = list(discount_cost = 0, discount_qaly = 0),
    `5% discounting` = list(discount_cost = 0.05, discount_qaly = 0.05),
    `Common OS from I` = list(equal_os = TRUE),
    `AE at six months` = list(ae_timing_shift_years = 0.5),
    `Subsequent start delayed six months` = list(
      subsequent_delay_years = 0.5
    ),
    `Double subsequent progression proxy hazards` = list(
      subsequent_rate_multiplier = 2
    ),
    `Halve subsequent progression proxy hazards` = list(
      subsequent_rate_multiplier = 0.5
    ),
    `Legacy 36-month subsequent caps` = list(legacy_subsequent_caps = TRUE),
    `No payer cost for experimental epcoritamab` = list(
      exclude_experimental_drug = TRUE
    ),
    `Historical published BTKi subsequent prices` = list(
      historical_btki_prices = TRUE
    ),
    `Flat lifelong PD drug-cost alternative` = list(subsequent_flat_pd = TRUE)
  )
  run <- function(b, cfg, label) {
    tryCatch(
      evaluate_psm(b, inputs, cfg) |>
        mutate(
          scenario = label, nmb = config$wtp * qaly - cost,
          scenario_status = "Evaluated", reason = NA_character_
        ),
      error = function(e) {
        tibble(
          scenario = label,
          scenario_status = "Not evaluable", reason = conditionMessage(e)
        )
      }
    )
  }
  result <- imap_dfr(cfgs, ~ run(base, modifyList(config, .x), .y))
  # These post-review alternatives are sensitivity assumptions, not estimates
  # from the small treated subset or from the composite TTNT endpoint.
  for (uptake in c(0.5, 0.75, 1)) {
    for (delay in c(0, 0.5, 1)) {
      label <- paste0("Subsequent uptake ", uptake * 100,
        "%; delay ", delay * 12, " months")
      cfg <- modifyList(config, list(subsequent_uptake = uptake,
        subsequent_delay_years = delay))
      result <- bind_rows(result, run(base, cfg, label))
    }
  }
  b <- base
  b$utility_pf <- 0.67
  b$utility_pd_ratio <- 0.6 / 0.67
  result <- bind_rows(result, run(
    b, config,
    "Historical US-model utility0.67/0.60"
  ))
  b <- base
  b$utility_off_bonus <- 0.82 - 0.78
  result <- bind_rows(result, run(b, config, "Off-treatment0.82 utility proxy"))
  b <- base
  b$rdi_ven_VO <- 0.969
  b$rdi_ven_VI <- 0.957
  b$rdi_ibr_VI <- 0.982
  b$rdi_ibr_I <- 0.965
  result <- bind_rows(result, run(
    b, config,
    "Trial median drug-specific RDI proxy"
  ))
  b <- base
  b$cost_tls_VO <- config$tls_low
  b$cost_tls_VI <- config$tls_low
  result <- bind_rows(result, run(
    b, config,
    "TLS all low risk after debulking"
  ))
  b <- base
  b$cost_tls_VO <- config$tls_cll14
  b$cost_tls_VI <- config$tls_cll14
  result <- bind_rows(result, run(b, config, "TLS external CLL14 risk mix"))
  b <- base
  b$cost_ibrutinib_day <- 353.977199 # Eligible Medicare NDC-specific MFP.
  result <- bind_rows(result, run(b, config, "Medicare eligible Ibrutinib MFP"))
  b <- base
  b$cost_future_medical_month <- config$background_medical_month
  result <- bind_rows(result, run(
    b, config,
    "Include unrelated medical costs age-sex proxy"
  ))
  b <- base
  b[grep("^ae_cost_|^ae_disutility_", names(b), value = TRUE)] <- 0
  result <- bind_rows(result, run(
    b, config,
    "Exclude modeled AE costs and disutility"
  ))
  for (f in config$candidate_families) {
    tryCatch(
      {
        cfg <- config
        sel <- inputs$survival_selection |>
          mutate(family = f)
        cfg$survival_models <- select_survival_models(analysis, sel)
        pp <- assemble_parameters(inputs, cfg$survival_models)
        bb <- as_tibble(as.list(setNames(pp$value, pp$parameter)))
        for (a in c("VO", "VI", "I")) {
          mm <- function(ep) {
            m <- cfg$survival_models[[paste(a, ep, sep = "_")]]
            list(fit = m$fit, family = m$family, theta = m$fit$res.t[, "est"])
          }
          if (!check_survival_pair(
            mm("PFS"), mm("OS"),
            cfg$horizon_years
          )$eligible) {
            stop("PFS/OS pair crosses or has unresolved tail")
          }
        }
        result <- bind_rows(result, run(bb, cfg, paste("All six curves", f)))
      },
      error = function(e) {
        result <<- bind_rows(result, tibble(scenario = paste(
          "All six curves",
          f
        ), scenario_status = "Not evaluable", reason = conditionMessage(e)))
      }
    )
  }
  result
}

# Change one input at a time and report excluded survival bounds explicitly. An
# invalid survival bound is reported as excluded rather than silently clipped or
# dropped. Cycle-varying prices are varied in every affected cycle.


# --------------------------------------------------------------------------
# Run owsa ----
# Vary one parameter at a time and record ineligible alternatives.
# --------------------------------------------------------------------------
run_owsa <- function(parameters, base, inputs, config) {
  ranges <- parameters |>
    filter(low != high) |>
    select(parameter, label, low, high) |>
    pivot_longer(c(low, high), names_to = "bound", values_to = "input_value")
  map_dfr(seq_len(nrow(ranges)), function(i) {
    b <- base
    b[[ranges$parameter[i]]] <- ranges$input_value[i]
    tryCatch(
      evaluate_psm(b, inputs, config) |>
        pairwise_results(config$wtp) |>
        mutate(
          parameter = ranges$parameter[i], label = ranges$label[i],
          bound = ranges$bound[i],
          input_value = ranges$input_value[i], analysis_status = "Evaluated",
          reason = NA_character_
        ),
      error = function(e) {
        ranges[i, ] |>
          mutate(
            analysis_status = "Not evaluable",
            reason = conditionMessage(e)
          )
      }
    )
  })
}

# Sample economic inputs and observed-support regimen shares, then combine
# survival draws. Dirichlet uncertainty for each observed first
# subsequent-treatment mix.


# --------------------------------------------------------------------------
# Sample parameters ----
# Sample economic inputs using the stated distributions.
# --------------------------------------------------------------------------
sample_parameters <- function(parameters, uncertainty = NULL, config) {
  set.seed(config$seed)
  n <- config$psa_draws
  economic <- parameters |>
    filter(!startsWith(parameter, "surv_"))
  draw <- function(row) {
    v <- row$value
    sd <- row$sd
    switch(row$distribution,
      fixed = rep(v, n),
      normal = rnorm(n, v, sd),
      gamma = rgamma(n, (v / sd)^2,
        scale = sd^2 / v
      ),
      beta = {
        if (!is.na(row$alpha) && !is.na(row$beta)) {
          rbeta(n, row$alpha, row$beta)
        } else {
          precision <- v * (1 - v) / sd^2 - 1
          if (precision <= 0) stop("Invalid utility beta")
          rbeta(n, v * precision, (1 - v) * precision)
        }
      },
      lognormal = exp(rnorm(n, log(v), sd)),
      stop("Unknown distribution")
    )
  }
  costs <- as_tibble(set_names(map(
    seq_len(nrow(economic)),
    ~ draw(economic[.x, ])
  ), economic$parameter))
  survival <- sample_survival(n, config)
  result <- bind_cols(costs, survival)
  for (a in c("VO", "VI", "I")) {
    rows <- config$subsequent_input |>
      filter(strategy == a)
    z <- matrix(0, n, nrow(rows))
    present <- which(rows$patients > 0)
    z[, present] <- sapply(rows$patients[present] + 0.5, function(shape) {
      rgamma(n,
        shape = shape,
        rate = 1
      )
    })
    z <- z / rowSums(z)
    for (j in seq_len(ncol(z))) result[[paste0("mix_", a, "_", j)]] <- z[, j]
  }
  attr(result, "coherence_audit") <- attr(survival, "coherence_audit")
  result
}

# --------------------------------------------------------------------------
# Ordered Gompertz PFS / exponential OS fitting ----
# Fit the existing families under PFS(t) <= OS(t), 0 <= t <= horizon.
# --------------------------------------------------------------------------
# Method references:
# Woods et al. NICE DSU TSD 19 (2017), sections 4.1 and 4.2:
# https://sheffield.ac.uk/sites/default/files/2022-02/
# TSD19-Partitioned-Survival-Analysis-final-report.pdf
# Applied constrained marginal fitting and bootstrap precedent:
# https://doi.org/10.3389/fphar.2026.1951956 (sections 2.4 and 2.7).
#
# This is constrained marginal estimation, not a patient-level joint likelihood.
# Endpoint records are independently reconstructed and independently resampled.
# The ordering constraint couples the fitted parameters; it does not identify
# their original patient-level dependence. Bootstrap inference remains
# conditional on the reconstructed data, chosen families and stated horizon.
#
# For Gompertz PFS, H_P(t) = rate_P * expm1(shape * t) / shape.
# For exponential OS, H_O(t) = rate_O * t.
# Ordering is equivalent to H_P >= H_O. The ratio
# expm1(shape * t) / (shape * t) increases in t for shape >= 0 and
# decreases for shape < 0. Therefore the exact finite-horizon constraint is
# rate_P >= rate_O * max(1, horizon / integral(shape, horizon)).
# This constrains cumulative hazards, not instantaneous hazard ordering.
# With shape fixed, the two rate estimates have closed-form constrained MLEs.
# Only shape requires a one-dimensional numerical optimization.

gompertz_integral <- function(shape, time) {
  if (abs(shape) < 1e-8) {
    return(time * (1 + shape * time / 2 + (shape * time)^2 / 6))
  }
  expm1(shape * time) / shape
}


fit_ordered_pair <- function(pfs, os, horizon, constrain = TRUE) {
  np <- sum(pfs$status)
  no <- sum(os$status)
  if (np == 0 || no == 0) stop("An endpoint has no bootstrap events")
  os_time <- sum(os$time_years)
  event_time <- sum(pfs$time_years[pfs$status == 1])

  profile <- function(shape, details = FALSE) {
    pfs_time <- sum(gompertz_integral(shape, pfs$time_years))
    ratio <- max(1, horizon / gompertz_integral(shape, horizon))
    rp <- np / pfs_time
    ro <- no / os_time
    boundary <- constrain && rp < ratio * ro
    if (boundary) {
      ro <- (np + no) / (ratio * pfs_time + os_time)
      rp <- ratio * ro
    }
    ll <- np * log(rp) + shape * event_time - rp * pfs_time +
      no * log(ro) - ro * os_time
    if (!details) return(-ll)
    list(shape = shape, pfs_rate = rp, os_rate = ro,
      objective = -ll, boundary = boundary)
  }

  # A wide, fixed search interval is audited; an edge solution is a failure.
  opt <- optimize(profile, interval = c(-3, 3), tol = 1e-10)
  if (abs(opt$minimum) > 2.99) stop("Shape reached optimization boundary")
  answer <- profile(opt$minimum, details = TRUE)
  answer$convergence <- 0L
  answer
}


ordered_coefficients <- function(fit, arm) {
  values <- c(fit$shape, log(fit$pfs_rate), log(fit$os_rate))
  names(values) <- c(paste0("surv_", arm, "_PFS_shape"),
    paste0("surv_", arm, "_PFS_rate"),
    paste0("surv_", arm, "_OS_rate"))
  values
}


fit_ordered_survival <- function(analysis, models, config, directory) {
  set.seed(config$seed + 2L)
  banks <- diagnostics <- fit_rows <- list()
  for (arm in c("VO", "VI", "I")) {
    pf_key <- paste0(arm, "_PFS")
    os_key <- paste0(arm, "_OS")
    if (models[[pf_key]]$family != "gompertz" ||
        models[[os_key]]$family != "exp") {
      stop("Ordered comparison requires Gompertz PFS / exponential OS")
    }
    pf <- filter(analysis$ipd, strategy == arm, endpoint == "PFS")
    os <- filter(analysis$ipd, strategy == arm, endpoint == "OS")
    fitted <- fit_ordered_pair(pf, os, config$horizon_years)
    unrestricted <- fit_ordered_pair(pf, os, config$horizon_years, FALSE)
    bank <- matrix(NA_real_, config$bootstrap_refits, 3)
    colnames(bank) <- names(ordered_coefficients(fitted, arm))
    audit <- vector("list", config$bootstrap_refits)

    for (i in seq_len(config$bootstrap_refits)) {
      # The endpoints have no genuine patient linkage: do not pair IDs.
      bp <- pf[sample.int(nrow(pf), replace = TRUE), ]
      bo <- os[sample.int(nrow(os), replace = TRUE), ]
      b <- fit_ordered_pair(bp, bo, config$horizon_years)
      u <- fit_ordered_pair(bp, bo, config$horizon_years, FALSE)
      bank[i, ] <- ordered_coefficients(b, arm)
      sample_times <- sort(unique(c(10^seq(-8, 0, length.out = 30),
        seq(1 / 12, config$horizon_years, by = 1 / 12))))
      gap <- u$os_rate * sample_times - u$pfs_rate *
        gompertz_integral(u$shape, sample_times)
      crossing <- which(gap > 1e-10)
      margin <- b$pfs_rate / b$os_rate - max(1,
        config$horizon_years /
          gompertz_integral(b$shape, config$horizon_years))
      stopifnot(is.finite(margin), margin >= -1e-10)
      audit[[i]] <- tibble(strategy = arm, bootstrap_id = i,
        constrained_boundary = b$boundary,
        unconstrained_crossing = length(crossing) > 0,
        unconstrained_first_crossing_year = if (length(crossing)) {
          sample_times[crossing[1]]
        } else NA_real_, constraint_margin = margin,
        shape = b$shape, pfs_rate = b$pfs_rate, os_rate = b$os_rate,
        convergence = b$convergence)
    }
    banks[[arm]] <- as_tibble(bank)
    diagnostics[[arm]] <- bind_rows(audit)
    point <- ordered_coefficients(fitted, arm)
    joint_cov <- cov(bank)
    for (key in c(pf_key, os_key)) {
      columns <- models[[key]]$columns
      models[[key]]$fit$res.t[, "est"] <- point[columns]
      models[[key]]$fit$res.t[, "se"] <- sqrt(diag(joint_cov))[columns]
      models[[key]]$fit$cov <- joint_cov[columns, columns, drop = FALSE]
    }
    # Keep the full pair together when drawing from the bootstrap bank.
    pair_check <- check_survival_pair(
      modifyList(models[[pf_key]], list(theta = point[
        models[[pf_key]]$columns])),
      modifyList(models[[os_key]], list(theta = point[
        models[[os_key]]$columns])), config$horizon_years)
    stopifnot(pair_check$eligible)
    fit_rows[[arm]] <- tibble(strategy = arm, pfs_family = "gompertz",
      os_family = "exp", shape = fitted$shape,
      pfs_rate = fitted$pfs_rate, os_rate = fitted$os_rate,
      objective = fitted$objective,
      unconstrained_objective = unrestricted$objective,
      objective_penalty = fitted$objective - unrestricted$objective,
      constraint_active = fitted$boundary, convergence = fitted$convergence)
    message("Ordered bootstrap complete: ", arm, " / ", nrow(bank))
  }
  fit_rows <- bind_rows(fit_rows)
  diagnostics <- bind_rows(diagnostics)
  write_csv(fit_rows, file.path(directory, "ordered_fit_summary.csv"))
  write_csv(diagnostics, file.path(directory, "ordered_bootstrap_audit.csv"))
  write_csv(bind_rows(banks, .id = "strategy"),
    file.path(directory, "ordered_bootstrap_coefficients.csv"))
  saveRDS(banks, file.path(directory, "ordered_bootstrap_banks.rds"))
  list(models = models, banks = banks, fit_summary = fit_rows)
}


sample_ordered_survival <- function(n, config) {
  set.seed(config$seed + 1L)
  draws <- bind_cols(lapply(config$ordered_bootstrap_banks, function(bank) {
    bank[sample.int(nrow(bank), n, replace = TRUE), ]
  }))
  attr(draws, "coherence_audit") <- tibble(proposed = n, accepted = n,
    rejected = 0L, rejection_fraction = 0, retained = n,
    review_trigger = NA_real_, review_trigger_exceeded = FALSE,
    method = paste0("Constrained marginal bootstrap refits; entire PFS/OS ",
      "pair sampled together; original patient dependence not recovered"))
  draws
}



# Sample fitted coefficients conditional on noncrossing survival; record all
# rejections.  Cheap exponential/Gompertz screens first. Skipping already
# rejected proposals preserves the same conjunction and random-number stream.


# --------------------------------------------------------------------------
# Sample survival ----
# Sample fitted survival coefficients and retain coherent draws.
# --------------------------------------------------------------------------
sample_survival <- function(n, config) {
  if (identical(config$survival_method, "ordered_bootstrap")) {
    return(sample_ordered_survival(n, config))
  }
  signature <- list(
    n = n, seed = config$seed, horizon = config$horizon_years, screen = paste0(
      "daily plus150 log points;finite log survival and1e-10 ",
      "ordering;version1"
    ),
    models = map(config$survival_models, ~ list(
      family = .x$family,
      columns = .x$columns, theta = .x$fit$res.t[
        ,
        "est"
      ], covariance = .x$fit$cov
    ))
  )
  cachefile <- file.path(config$result_dir, paste0(
    "survival_draws_", n,
    ".rds"
  ))
  if (file.exists(cachefile)) {
    cached <- readRDS(cachefile)
    if (identical(signature, cached$signature)) {
      assign(".Random.seed", cached$rng_state, envir = .GlobalEnv)
      message("Using checkpointed survival draws: ", n)
      return(cached$draws)
    }
  }
  set.seed(config$seed + 1L)
  accepted <- list()
  proposed <- total <- 0L
  grid <- sort(unique(c(0, 10^seq(-8, log10(config$horizon_years),
    length.out = 150
  ), seq(0, config$horizon_years,
    by = 1 / 365.25
  ), config$horizon_years)))
  logcurve <- function(p, m) {
    nt <- length(grid)
    nn <- nrow(p)
    values <- map2(m$columns, m$fit$dlist$inv.transforms, ~ .y(p[[.x]]))
    names(values) <- m$fit$dlist$pars
    args <- map(values, ~ rep(.x, each = nt))
    args$q <- rep(grid, times = nn)
    args$lower.tail <- FALSE
    args$log.p <- TRUE
    fun <- switch(m$family,
      exp = stats::pexp,
      weibull = stats::pweibull,
      gompertz = flexsurv::pgompertz,
      lnorm = stats::plnorm,
      llogis = flexsurv::pllogis,
      gengamma = flexsurv::pgengamma
    )
    suppressWarnings(matrix(do.call(fun, args), nrow = nt, ncol = nn))
  }
  while (total < n) {
    batch <- min(max(n - total, 100), 100)
    p <- imap(config$survival_models, function(m, key) {
      z <- matrix(rnorm(batch * length(m$columns)), nrow = batch)
      x <- sweep(z %*% chol(m$fit$cov), 2, m$fit$res.t[, "est"], "+")
      as_tibble(x, .name_repair = ~ m$columns)
    }) |>
      bind_cols()
    good <- rep(TRUE, batch)
    for (a in c("I", "VI", "VO")) {
      ix <- which(good)
      if (!length(ix)) {
        break
      }
      lp <- logcurve(p[ix, ], config$survival_models[[paste0(a, "_PFS")]])
      lo <- logcurve(p[ix, ], config$survival_models[[paste0(a, "_OS")]])
      good[ix] <- colSums(!is.finite(lp) | !is.finite(lo) | lp > lo + 1e-10 |
        lp > 1e-10 | lo >
        1e-10) == 0
    }
    accepted[[length(accepted) + 1]] <- p[good, ]
    total <- total + sum(good)
    proposed <- proposed + batch
    audit <- tibble(proposed,
      accepted = total, rejected = proposed - total,
      rejection_fraction = (proposed -
        total) / proposed, review_trigger = config$coherence_review_trigger,
      review_trigger_exceeded = (proposed -
        total) / proposed > config$coherence_review_trigger, method = paste0(
        "Independent fitted coefficient draws, conditional on ",
        "daily/log-grid PFS<=OS;conditional distribution,not ",
        "recovered joint IPD"
      )
    )
    write_csv(audit, file.path(config$result_dir, "survival_draw_progress.csv"))
    if (proposed %% 1000 == 0) {
      message("Survival PSA: ", total, " accepted / ", proposed, " proposed")
    }
    if (proposed > max(
      1000,
      n
    ) && (proposed - total) / proposed > config$maximum_rejection) {
      stop("Survival draws are unusable; inspect rejection audit")
    }
    if (proposed > 1e+05) {
      stop("Survival PSA reached proposal limit")
    }
  }
  result <- bind_rows(accepted)[seq_len(n), ]
  attr(result, "coherence_audit") <- audit |>
    mutate(retained = n)
  saveRDS(list(
    signature = signature, draws = result,
    rng_state = .Random.seed
  ), cachefile)
  result
}

# Summarize conditional costs, effects, CEACs, EVPI and Monte Carlo precision.


# --------------------------------------------------------------------------
# Summarise psa ----
# Summarize the conditional probabilistic results, CEAC and EVPI.
# --------------------------------------------------------------------------
summarise_psa <- function(results, config) {
  strategies <- c("VO", "VI", "I")
  to_matrix <- function(outcome) {
    results |>
      select(draw, strategy, all_of(outcome)) |>
      pivot_wider(names_from = strategy, values_from = all_of(outcome)) |>
      arrange(draw) |>
      select(all_of(strategies)) |>
      as.matrix()
  }
  costs <- to_matrix("cost")
  effects <- to_matrix("qaly")
  ce <- map(config$wtp_grid, function(wtp) {
    nmb <- wtp * effects - costs
    winner <- max.col(nmb, ties.method = "first")
    probability <- tabulate(winner, nbins = 3) / nrow(costs)
    means <- colMeans(nmb)
    list(ceac = tibble(wtp,
      strategy = strategies, probability,
      mcse = sqrt(probability * (1 - probability) / nrow(costs)),
      optimal_expected_nmb = seq_along(strategies) == which.max(means)
    ), evpi = tibble(wtp, evpi = mean(apply(
      nmb,
      1, max
    )) - max(means)))
  })
  pairwise <- pairwise_results(results, config$wtp)
  summary <- results |>
    group_by(strategy) |>
    summarise(
      mean_cost = mean(cost), cost_low = quantile(cost, 0.025),
      cost_high = quantile(
        cost,
        0.975
      ), mean_qaly = mean(qaly), qaly_low = quantile(qaly, 0.025),
      qaly_high = quantile(
        qaly,
        0.975
      ), mean_ly = mean(life_years), .groups = "drop"
    )
  incremental <- pairwise |>
    group_by(comparison) |>
    summarise(
      mean_delta_cost = mean(delta_cost), mean_delta_qaly = mean(delta_qaly),
      mean_inmb = mean(inmb),
      inmb_low = quantile(inmb, 0.025), inmb_high = quantile(inmb, 0.975),
      inmb_mcse = sd(inmb) / sqrt(n()),
      .groups = "drop"
    )
  checkpoints <- sort(unique(c(250, 500, 1000, 2000, nrow(costs))))
  checkpoints <- checkpoints[checkpoints <= nrow(costs)]
  convergence <- map_dfr(checkpoints, function(k) {
    nmb <- config$wtp * effects[seq_len(k), ,
      drop = FALSE
    ] - costs[seq_len(k), , drop = FALSE]
    winner <- max.col(nmb, ties.method = "first")
    pr <- tabulate(winner, nbins = 3) / k
    tibble(
      draws = k, strategy = strategies, probability = pr,
      mean_nmb = colMeans(nmb), probability_mcse = sqrt(pr * (1 - pr) / k)
    )
  })
  list(
    costs = costs, effects = effects, ceac = map_dfr(ce, "ceac"),
    evpi = map_dfr(ce, "evpi"), pairwise = pairwise,
    summary = summary, incremental = incremental, convergence = convergence,
    frontier = incremental_frontier(
      summary$mean_cost,
      summary$mean_qaly, summary$strategy
    )
  )
}

# Cross-check the economic frontier, acceptability and EVPI with dampack.


# --------------------------------------------------------------------------
# Run darth ----
# Cross-check economic results against the independent dampack package.
# --------------------------------------------------------------------------
run_darth <- function(deterministic, draws, results, config) {
  if (!requireNamespace("dampack", quietly = TRUE)) {
    if (config$require_dampack) {
      stop("dampack is required. Run setup_packages.R.")
    }
    warning(paste0(
      "dampack unavailable: explicit tidyverse fallback used. ",
      "DARTH adapter was not executed."
    ))
    return(list(
      engine = "Explicit tidyverse fallback; dampack not installed",
      executed = FALSE
    ))
  }
  strategies <- c("VO", "VI", "I")
  wide <- function(column) {
    results |>
      select(draw, strategy, all_of(column)) |>
      pivot_wider(names_from = strategy, values_from = all_of(column)) |>
      arrange(draw) |>
      select(all_of(strategies)) |>
      as.data.frame()
  }
  obj <- dampack::make_psa_obj(
    cost = wide("cost"), effectiveness = wide("qaly"),
    parameters = as.data.frame(draws),
    strategies = strategies, currency = "$"
  )
  list(
    engine = paste("DARTH dampack", packageVersion("dampack")),
    executed = TRUE, psa_object = obj,
    deterministic = dampack::calculate_icers(
      cost = deterministic$cost, effect = deterministic$qaly,
      strategies = deterministic$strategy
    ), ceac = dampack::ceac(config$wtp_grid, obj), evpi = dampack::calc_evpi(
      psa = obj,
      wtp = config$wtp_grid
    )
  )
}


# ==========================================================================
# 7. Validation and reporting ----
# ==========================================================================

# Run accounting, state, integration, reproducibility and DARTH checks.
# Coherence rejection is reported separately; this tests the accepted draws.
# Closed-form exponential area checks the integration convention independently.
# dampack 1.0.2.1000 uses max.col() with random near-tie handling. Base R treats
# differences within 1e-5 of the largest absolute row value as ties.  Our
# reported calculation uses the exact maximum. Derive tolerances from only those
# affected draws, rather than relaxing precision arbitrarily.


# --------------------------------------------------------------------------
# Validate model ----
# Run numerical checks; these do not establish clinical validity.
# --------------------------------------------------------------------------
validate_model <- function(
  inputs, parameters, base, deterministic, draws,
  psa, darth, config
) {
  checks <- tibble(
    check = character(), passed = logical(),
    detail = character()
  )
  record <- function(name, condition, detail) {
    checks <<- add_row(checks,
      check = name, passed = isTRUE(condition),
      detail = detail
    )
  }
  cost_columns <- grep("^cost_", names(deterministic), value = TRUE)
  record(
    "Cost components reconcile",
    max(abs(rowSums(deterministic[cost_columns]) - deterministic$cost)) <
      1e-06, paste0(
      "Drug + administration + monitoring + PD + subsequent + ",
      "unrelated + terminal + AE"
    )
  )
  record(
    "QALY components reconcile", max(abs(with(
      deterministic,
      qaly_pf + qaly_pd + qaly_off_bonus - qaly_ae_loss - qaly
    ))) < 1e-10,
    "PF + PD + off-treatment increment - AE decrement"
  )
  record("No nonfinite PSA outputs", all(is.finite(as.matrix(select(
    draws,
    where(is.numeric)
  )))), paste(
    config$psa_draws,
    "draws per strategy"
  ))
  record(
    "QALYs do not exceed discounted LY",
    all(draws$qaly <= draws$life_years_discounted + 1e-08 &
      draws$qaly >= 0), "Checked in every PSA draw"
  )
  record(
    "CEAC probabilities sum to one", all(abs((psa$ceac |>
      group_by(wtp) |>
      summarise(p = sum(probability)))$p - 1) < 1e-12),
    "All three mutually exclusive strategies at every WTP"
  )
  record(
    "EVPI nonnegative", all(psa$evpi$evpi >= -1e-06),
    "Per-patient expected value of perfect information"
  )
  sample <- sample_parameters(parameters, NULL, modifyList(
    config,
    list(psa_draws = 40)
  ))
  state_valid <- TRUE
  for (arm in c("VO", "VI", "I")) {
    s <- survival_matrices(
      seq(0, config$horizon_years, by = 1 / 12), sample,
      arm, config
    )
    state_valid <- state_valid && all(s$pfs >= -1e-10 & s$pd >= -1e-10 &
      s$dead >= -1e-10) && max(abs(s$pfs +
      s$pd + s$dead - 1)) < 1e-12 && all(apply(
      s$os, 2,
      diff
    ) <= 1e-12) && all(apply(
      s$pfs, 2,
      diff
    ) <= 1e-12)
  }
  record(
    "State occupancy and monotonic survival", state_valid,
    "All time points for 40 fitted-covariance PSA draws per arm"
  )
  zero <- base
  zero[grep("^cost_|^ae_cost_", names(zero), value = TRUE)] <- 0
  zero_results <- evaluate_psm(zero, inputs, config)
  record(
    "Zero prices yield zero cost", all(zero_results$cost == 0),
    "Every monetary input set to zero"
  )
  zero_u <- base
  zero_u$utility_pf <- 0
  zero_u$utility_off_bonus <- 0
  zero_u[grep("^ae_disutility_", names(zero_u), value = TRUE)] <- 0
  record("Zero utility yields zero QALYs", all(evaluate_psm(
    zero_u, inputs,
    config
  )$qaly == 0), "Health-state utilities and AE decrements set to zero")
  finer <- evaluate_psm(base, inputs, modifyList(
    config,
    list(cycle_years = config$cycle_years / 2)
  ))
  error <- max(
    abs(finer$cost / deterministic$cost - 1),
    abs(finer$qaly / deterministic$qaly - 1)
  )
  record("Cycle-length convergence", error < 0.01, paste0(
    "Maximum relative change with half-cycle length: ",
    signif(error * 100, 4), "% (<1%)"
  ))
  t <- seq(0, 40, by = 1 / 12)
  s <- exp(-0.1 * t)
  numeric_area <- sum((head(s, -1) + tail(s, -1)) / 2 * diff(t))
  exact <- (1 - exp(-0.1 * 40)) / 0.1
  record(
    "Analytical exponential integral",
    abs(numeric_area / exact - 1) < 1e-04,
    "Trapezoid compared with closed-form survival area"
  )
  fixture <- incremental_frontier(c(0, 100, 150, 200), c(0, 1, 2, 1), c(
    "A",
    "B", "C", "D"
  ))
  record("Strong/extended dominance fixture", fixture$status[match(
    "B",
    fixture$strategy
  )] == "Extendedly dominated" && fixture$status[match(
      "D",
      fixture$strategy
    )] == "Strongly dominated" && fixture$icer[match(
    "C",
    fixture$strategy
  )] == 75, "Known four-strategy example; efficient ICER = 75")
  sample_again <- sample_parameters(parameters, NULL, modifyList(
    config,
    list(psa_draws = 40)
  ))
  record(
    "PSA seed reproducibility", identical(sample, sample_again),
    "Repeated draws with the same seed are identical"
  )
  if (darth$executed) {
    f <- incremental_frontier(
      deterministic$cost, deterministic$qaly,
      deterministic$strategy
    )
    ref <- as_tibble(darth$deterministic)
    expected <- f$strategy[f$status %in% c("Reference", "Frontier")]
    record("Frontier agrees with DARTH", setequal(
      expected,
      ref$Strategy[ref$Status == "ND"]
    ), darth$engine)
    own_icers <- f |>
      filter(!is.na(icer)) |>
      select(strategy, icer)
    matched <- left_join(own_icers, ref |>
      transmute(strategy = Strategy, darth_icer = ICER), by = "strategy")
    record(
      "Incremental ICERs agree with DARTH",
      all(abs(matched$icer - matched$darth_icer) < 1e-05),
      "Independent frontier implementation cross-check"
    )
    cc <- left_join(psa$ceac, as_tibble(darth$ceac) |>
      transmute(
        wtp = WTP, strategy = Strategy,
        darth_probability = Proportion
      ), by = c(
      "wtp",
      "strategy"
    ))
    ties <- map_dfr(config$wtp_grid, function(wtp) {
      nmb <- wtp * psa$effects - psa$costs
      loss <- sweep(-nmb, 1, apply(nmb, 1, max), "+")
      near <- loss <= (1e-05 * apply(abs(nmb), 1, max))
      tibble(wtp,
        probability_tolerance = mean(rowSums(near) > 1) + 1e-12,
        evpi_tolerance = mean(apply(ifelse(near,
          loss, 0
        ), 1, max)) + 1e-08
      )
    })
    cc <- left_join(cc, ties, by = "wtp")
    record(
      "CEAC agrees within DARTH near-tie tolerance",
      all(abs(cc$probability - cc$darth_probability) <=
        cc$probability_tolerance), paste(
        paste0(
          "Exact maximization vs dampack random near-ties; max ",
          "probability difference"
        ),
        signif(max(abs(cc$probability - cc$darth_probability)), 4)
      )
    )
    vv <- left_join(psa$evpi, as_tibble(darth$evpi) |>
      transmute(wtp = WTP, darth_evpi = EVPI), by = "wtp")
    vv <- left_join(vv, ties, by = "wtp")
    record(
      "EVPI agrees within DARTH near-tie tolerance",
      all(abs(vv$evpi - vv$darth_evpi) <= vv$evpi_tolerance),
      paste("Exact maximum vs random near-ties; max USD difference", signif(
        max(abs(vv$evpi - vv$darth_evpi)),
        4
      ))
    )
  }
  checks |>
    mutate(data_status = config$data_status)
}

arm_colours <- c(VO = "#0072B2", VI = "#D55E00", I = "#009E73")

demo_note <- "EXPLORATORY CLL17: extracted survival; economic assumptions."


# --------------------------------------------------------------------------
# Publication theme ----
# Define consistent styling for the scientific figures.
# --------------------------------------------------------------------------
publication_theme <- function() {
  theme_classic(base_size = 11, base_family = "sans") + theme(
    plot.title = element_text(
      face = "bold",
      size = 15, margin = margin(b = 7)
    ), plot.subtitle = element_text(
      size = 10, colour = "#46525E",
      margin = margin(b = 12)
    ), plot.caption = element_text(
      size = 8, colour = "#8A3528", hjust = 0,
      margin = margin(t = 13)
    ), plot.title.position = "plot", plot.caption.position = "plot",
    axis.title = element_text(size = 11),
    axis.text = element_text(colour = "#263645"),
    axis.line = element_line(linewidth = 0.4),
    strip.background = element_rect(
      fill = "#EDF1F4",
      colour = NA
    ), strip.text = element_text(face = "bold", size = 11),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.grid.major.y = element_line(colour = "#E5E9ED", linewidth = 0.25),
    plot.margin = margin(16, 22, 14, 16)
  )
}


# --------------------------------------------------------------------------
# Save figure ----
# Export the same figure in the required output formats.
# --------------------------------------------------------------------------
save_figure <- function(plot, name, directory, width = 8, height = 5.5) {
  ggsave(file.path(directory, paste0(name, ".pdf")), plot,
    width = width, height = height, device = grDevices::cairo_pdf,
    bg = "white"
  )
  ggsave(file.path(directory, paste0(name, ".png")), plot,
    width = width, height = height, dpi = 600,
    device = ragg::agg_png, bg = "white"
  )
}


# --------------------------------------------------------------------------
# Nice table ----
# Apply consistent table styling for the model report.
# --------------------------------------------------------------------------
nice_table <- function(data, title, subtitle) {
  gt::gt(data) |>
    gt::tab_header(title = title, subtitle = subtitle) |>
    gt::tab_source_note(demo_note) |>
    gt::tab_options(
      table.font.names = c("Arial", "sans-serif"), table.font.size = 13,
      heading.align = "left",
      heading.title.font.size = 20, column_labels.font.weight = "bold",
      table.width = gt::pct(100),
      data_row.padding = gt::px(9), table.border.top.width = gt::px(2),
      table.border.top.color = "#243D50"
    )
}

# Export numeric tables, figures and the standalone exploratory report. TABLE 1:
# base-case totals; LY are explicitly undiscounted.  gt's grid conversion
# provides vector table PDFs without a browser dependency.  FIGURE 1: imported
# points versus coherent extrapolated survival.  FIGURE 2: costs by component,
# with no hidden totals.  FIGURE 3: true low/high OWSA, not PSA regression
# coefficients.  FIGURE 4: two pairwise planes on common axes, including the WTP
# line.  FIGURE 5: multi-strategy acceptability (not separate pairwise
# probabilities).  Embed images so the report can be emailed as a single
# standalone HTML file.


# --------------------------------------------------------------------------
# Write outputs ----
# Write the numeric results and the exploratory HTML report.
# --------------------------------------------------------------------------
write_outputs <- function(
  inputs, parameters, fit, deterministic, frontier, pairwise, scenarios, owsa,
  psa_inputs, psa_results, psa, darth, checks, config, directory
) {
  demo_note <<- paste0(
    "EXPLORATORY CLL17: external proxies and provisional ",
    "prices.\nNot a final validated CEA; survival PSA is ",
    "conditional."
  )
  old_options <- options(sass.cache = file.path(tempdir(), "cll17-sass-cache"))
  on.exit(options(old_options), add = TRUE)
  wtp_label <- scales::dollar(config$wtp, accuracy = 1)
  horizon_label <- paste0(
    config$horizon_years, "-year horizon; cost discount ",
    100 * config$discount_cost,
    "%; QALY discount ", 100 * config$discount_qaly, "% annually"
  )
  figure_dir <- file.path(directory, "figures")
  table_dir <- config$table_dir
  dir.create(figure_dir, showWarnings = FALSE)
  dir.create(table_dir, showWarnings = FALSE)
  csv <- function(x, name) {
    write_csv(mutate(as_tibble(x), run_status = config$data_status), file.path(
      directory,
      paste0(name, ".csv")
    ))
  }
  csv(parameters, "parameter_values_and_ranges")
  csv(inputs$subsequent_exposure, "subsequent_exposure_sources")
  csv(fit, "candidate_survival_fit")
  csv(deterministic, "deterministic_results")
  csv(frontier, "deterministic_frontier")
  csv(pairwise, "deterministic_pairwise")
  csv(scenarios, "scenario_results")
  csv(owsa, "one_way_sensitivity")
  csv(psa_inputs, "psa_parameter_draws")
  csv(psa_results, "psa_results")
  csv(psa$summary, "psa_summary")
  csv(psa$incremental, "psa_incremental")
  csv(psa$frontier, "psa_mean_frontier")
  csv(psa$ceac, "ceac")
  csv(psa$evpi, "evpi")
  csv(psa$convergence, "psa_convergence")
  if (darth$executed) {
    csv(darth$deterministic, "darth_deterministic_frontier")
    csv(darth$ceac, "darth_ceac")
    csv(darth$evpi, "darth_evpi")
    saveRDS(darth$psa_object, file.path(directory, "darth_psa_object.rds"))
  }

  totals <- deterministic |>
    select(strategy, cost, life_years, qaly) |>
    mutate(nmb = config$wtp * qaly - cost)
  t1 <- nice_table(
    totals, "Deterministic outcomes per patient",
    horizon_label
  ) |>
    gt::cols_label(
      strategy = "Strategy", cost = "Cost, USD",
      life_years = "LY, undiscounted", qaly = "QALYs, discounted",
      nmb = paste0("NMB at ", wtp_label, "/QALY")
    ) |>
    gt::fmt_currency(c(cost, nmb), decimals = 0) |>
    gt::fmt_number(c(life_years, qaly), decimals = 3)
  t2 <- nice_table(
    frontier, "Fully incremental cost-effectiveness analysis",
    paste0(
      "Ordered by QALYs; dominated strategies excluded from the ",
      "efficient frontier"
    )
  ) |>
    gt::cols_label(
      strategy = "Strategy", cost = "Cost, USD", effect = "QALYs",
      status = "Status",
      incremental_cost = "Incremental USD",
      incremental_qaly = "Incremental QALYs", icer = "USD/QALY gained",
      comparator = "Comparator"
    ) |>
    gt::fmt_currency(c(cost, incremental_cost, icer), decimals = 0) |>
    gt::fmt_number(c(effect, incremental_qaly), decimals = 3) |>
    gt::sub_missing(missing_text = "-")
  t3 <- nice_table(
    psa$summary, "Probabilistic outcomes per patient",
    paste(format(config$psa_draws,
      big.mark = ","
    ), "draws; 2.5th-97.5th percentiles of model uncertainty")
  ) |>
    gt::cols_label(
      strategy = "Strategy", mean_cost = "Mean cost", cost_low = "Cost: 2.5%",
      cost_high = "Cost: 97.5%",
      mean_qaly = "Mean QALYs", qaly_low = "QALYs: 2.5%",
      qaly_high = "QALYs: 97.5%", mean_ly = "Mean LY"
    ) |>
    gt::fmt_currency(c(mean_cost, cost_low, cost_high), decimals = 0) |>
    gt::fmt_number(c(mean_qaly, qaly_low, qaly_high, mean_ly), decimals = 3)
  t4 <- nice_table(pairwise |>
    select(-draw), "Pairwise deterministic comparisons", paste0(
    "Incremental outcomes versus the named comparator; ",
    "negative ICERs are not reported"
  )) |>
    gt::cols_label(
      comparison = "Comparison", delta_cost = "Incremental USD",
      delta_qaly = "Incremental QALYs",
      delta_ly = "Incremental LY", inmb = paste0(
        "INMB at ", wtp_label,
        "/QALY"
      ), conclusion = "Quadrant",
      icer = "USD/QALY gained"
    ) |>
    gt::fmt_currency(c(delta_cost, inmb, icer), decimals = 0) |>
    gt::fmt_number(c(delta_qaly, delta_ly), decimals = 3) |>
    gt::sub_missing(missing_text = "-")
  tables <- list(deterministic = t1, frontier = t2, psa = t3, pairwise = t4)
  iwalk(tables, ~ gt::gtsave(.x, file.path(table_dir, paste0(.y, ".html"))))
  iwalk(tables, function(table, name) {
    width <- if (name == "deterministic") {
      10
    } else {
      14
    }
    grDevices::cairo_pdf(file.path(table_dir, paste0(name, ".pdf")),
      width = width, height = 2.8
    )
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(width = 0.96, height = 0.9))
    grid::grid.draw(gt::as_gtable(table))
    grDevices::dev.off()
    ragg::agg_png(file.path(table_dir, paste0(name, ".png")),
      width = width, height = 2.8, units = "in",
      res = 300
    )
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(width = 0.96, height = 0.9))
    grid::grid.draw(gt::as_gtable(table))
    grDevices::dev.off()
  })

  base <- as_tibble(as.list(setNames(parameters$value, parameters$parameter)))
  times <- seq(0, config$horizon_years, by = 1 / 12)
  curves <- map_dfr(c("VO", "VI", "I"), function(arm) {
    s <- survival_matrices(times, base, arm, config)
    tibble(
      time_years = times, strategy = arm, OS = as.numeric(s$os),
      PFS = as.numeric(s$pfs), progressed = as.numeric(s$pd),
      dead = as.numeric(s$dead)
    )
  })
  csv(curves, "state_trace")
  surv <- curves |>
    pivot_longer(c(OS, PFS), names_to = "endpoint", values_to = "survival")
  pts <- inputs$survival_points |>
    mutate(time_years = time_months / 12)
  p_surv <- ggplot(surv, aes(time_years, survival, colour = strategy)) +
    geom_vline(
      xintercept = max(inputs$survival_points$time_months) / 12,
      linetype = "dashed", colour = "#8A949C", linewidth = 0.4
    ) + geom_line(linewidth = 0.9) + geom_point(
      data = pts,
      aes(time_years, survival), size = 1.2, alpha = 0.75
    ) + facet_wrap(~endpoint, nrow = 1) +
    scale_colour_manual(values = arm_colours) + scale_y_continuous(
      labels = scales::percent, limits = c(0, 1),
      expand = expansion(mult = c(
        0,
        0.02
      ))
    ) + labs(
      title = "Survival reconstruction and lifetime extrapolation",
      subtitle = paste(
        config$data_status,
        paste0(
          "| Points: imported KM coordinates | Dashed line: longest ",
          "input follow-up"
        )
      ), x = "Years from treatment initiation",
      y = "Survival probability", caption = demo_note
    ) + publication_theme()
  save_figure(p_surv, "01_survival", figure_dir, 9, 5)

  costs <- deterministic |>
    select(strategy, starts_with("cost_")) |>
    pivot_longer(-strategy, names_to = "component", values_to = "cost") |>
    mutate(component = recode(component,
      cost_drug = "Study drugs", cost_administration = "Administration",
      cost_supportive = "Supportive care", cost_monitoring = "PF monitoring",
      cost_progressed = "PD care",
      cost_subsequent = "Subsequent therapy",
      cost_future_medical = "Unrelated medical",
      cost_terminal = "Terminal care",
      cost_ae = "Grade 3-4 AEs"
    ))
  p_cost <- ggplot(costs, aes(strategy, cost / 1000, fill = component)) +
    geom_col(width = 0.6) + scale_fill_manual(values = c(
      `Supportive care` = "#B7A469",
      `Study drugs` = "#243D50", Administration = "#999999",
      `PF monitoring` = "#56B4E9", `PD care` = "#009E73",
      `Subsequent therapy` = "#0072B2", `Unrelated medical` = "#E69F00",
      `Terminal care` = "#CC79A7",
      `Grade 3-4 AEs` = "#D55E00"
    )) + geom_text(data = deterministic, aes(strategy, cost / 1000,
      label = scales::dollar(cost,
        accuracy = 1
      )
    ), inherit.aes = FALSE, vjust = -0.5, size = 3.4) +
    scale_y_continuous(expand = expansion(mult = c(
      0,
      0.12
    )), labels = scales::comma) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) + labs(
      title = "Deterministic cost composition",
      subtitle = "Discounted lifetime cost per initial patient", x = NULL,
      y = "Cost (USD thousands)",
      caption = demo_note
    ) + publication_theme()
  save_figure(p_cost, "02_cost_components", figure_dir, 8.5, 5.8)

  for (comparison in na.omit(unique(owsa$comparison))) {
    base_nmb <- pairwise$inmb[match(comparison, pairwise$comparison)]
    d <- owsa |>
      filter(
        .data$comparison == .env$comparison,
        analysis_status == "Evaluated"
      ) |>
      mutate(change = inmb - base_nmb)
    ranking <- d |>
      group_by(parameter, label) |>
      summarise(impact = max(abs(change)), .groups = "drop") |>
      slice_max(impact, n = 12, with_ties = FALSE) |>
      arrange(impact)
    d <- d |>
      filter(parameter %in% ranking$parameter) |>
      mutate(
        label = factor(label, levels = ranking$label),
        y = as.numeric(label) + if_else(bound == "low", 0.16, -0.16)
      )
    tornado <- ggplot(d, aes(y = y, colour = bound)) + geom_segment(aes(
        x = 0, xend = change / 1000,
        yend = y
      ), linewidth = 5, lineend = "butt") + geom_vline(
        xintercept = 0, colour = "#273A48",
        linewidth = 0.5
      ) + scale_y_continuous(
        breaks = seq_len(nrow(ranking)), labels = ranking$label,
        expand = expansion(add = 0.7)
      ) + scale_colour_manual(
        values = c(low = "#0072B2", high = "#D55E00"),
        labels = c(low = "Lower input", high = "Upper input")
      ) + scale_x_continuous(labels = scales::comma) + labs(
        title = paste("One-way sensitivity:", comparison), subtitle = paste0(
          "Top 12 inputs | WTP ",
          wtp_label, "/QALY | Base INMB ", scales::dollar(base_nmb,
            accuracy = 1
          )
        ), x = paste0(
          "Change from base incremental net monetary benefit (USD ",
          "thousands)"
        ),
        y = NULL, caption = paste(demo_note, paste0(
          "\nBounds and any excluded incoherent survival bounds are ",
          "recorded in one_way_sensitivity.csv."
        ))
      ) + publication_theme() + theme(
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 10)
      )
    save_figure(
      tornado, paste0("03_tornado_", gsub(" ", "_", comparison)),
      figure_dir, 10, 7
    )
  }

  pp <- psa$pairwise |>
    filter(comparison != "VI vs VO")
  p_plane <- ggplot(pp, aes(delta_qaly, delta_cost / 1000,
    colour = comparison
  )) + geom_hline(
      yintercept = 0,
      colour = "#A0A8B0", linewidth = 0.35
    ) + geom_vline(xintercept = 0, colour = "#A0A8B0", linewidth = 0.35) +
    geom_abline(
      slope = config$wtp / 1000, intercept = 0, linetype = "dashed",
      linewidth = 0.5
    ) + geom_point(
      alpha = 0.16,
      size = 0.8, stroke = 0
    ) + geom_point(
      data = pairwise |>
        filter(comparison != "VI vs VO"), shape = 23, fill = "white",
      colour = "#142B3D", size = 3, stroke = 0.8
    ) + facet_wrap(~comparison, nrow = 1) + scale_colour_manual(values = c(
      `VO vs I` = unname(arm_colours["VO"]),
      `VI vs I` = unname(arm_colours["VI"])
    )) + labs(
      title = "Probabilistic cost-effectiveness plane",
      subtitle = paste0(
        paste0(
          "Each point is one draw | Diamond: deterministic result | ",
          "Dashed line: "
        ), wtp_label,
        "/QALY"
      ), x = "Incremental QALYs", y = "Incremental cost (USD thousands)",
      caption = demo_note
    ) + publication_theme() + theme(legend.position = "none")
  save_figure(p_plane, "04_psa_plane", figure_dir, 9, 5.5)

  p_ceac <- ggplot(psa$ceac, aes(wtp / 1000, probability, colour = strategy)) +
    geom_vline(
      xintercept = config$wtp / 1000,
      linetype = "dotted", colour = "#84909B"
    ) + geom_line(linewidth = 1) + scale_colour_manual(values = arm_colours) +
    scale_y_continuous(
      labels = scales::percent, limits = c(0, 1),
      expand = expansion(mult = c(
        0,
        0.01
      ))
    ) + scale_x_continuous(breaks = seq(0, 250, 50)) + labs(
      title = "Cost-effectiveness acceptability curves",
      subtitle = paste(
        format(config$psa_draws, big.mark = ","),
        "draws; probability of the highest NMB among all three strategies"
      ),
      x = "Willingness to pay (USD thousands per QALY)",
      y = "Probability cost-effective", caption = demo_note
    ) + publication_theme()
  save_figure(p_ceac, "05_ceac", figure_dir)

  p_evpi <- ggplot(psa$evpi, aes(wtp / 1000, evpi)) +
    geom_line(colour = "#243D50", linewidth = 1) +
    scale_y_continuous(labels = scales::dollar) + labs(
      title = "Expected value of perfect information",
      subtitle = paste0(
        "Per patient; conditional on the uncertainty and survival ",
        "models specified"
      ), x = "Willingness to pay (USD thousands per QALY)",
      y = "EVPI (USD/patient)", caption = demo_note
    ) + publication_theme()
  save_figure(p_evpi, "06_evpi", figure_dir)

  p_conv <- ggplot(psa$convergence, aes(draws, probability,
    colour = strategy
  )) + geom_line(linewidth = 0.8) + geom_point(size = 2) + geom_errorbar(aes(
      ymin = pmax(0, probability - 1.96 * probability_mcse),
      ymax = pmin(1, probability + 1.96 * probability_mcse)
    ), width = 60) + scale_colour_manual(values = arm_colours) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) + labs(
      title = "PSA Monte Carlo convergence",
      subtitle = paste0("At ", wtp_label, paste0(
        "/QALY | Bars: approximate 95% Monte Carlo intervals, not ",
        "parameter uncertainty"
      )),
      x = "Number of PSA draws", y = "Probability cost-effective",
      caption = demo_note
    ) + publication_theme()
  save_figure(p_conv, "07_psa_convergence", figure_dir, 8.5, 5.5)

  image_tag <- function(name) {
    file <- file.path(figure_dir, paste0(name, ".png"))
    raw <- readBin(file, "raw", n = file.info(file)$size)
    paste0(
      "<img alt=\"", name, "\" src=\"data:image/png;base64,",
      jsonlite::base64_enc(raw), "\">"
    )
  }
  refs <- paste0(
    "<ul><li><a href=\"https://github.com/DARTH-git/",
    "dampack\">DARTH dampack</a></li><li><a href=\"https://",
    "icer.org/wp-content/uploads/2024/02/",
    "RefCase_Sep2023_For-Publication_100124.pdf\">ICER US ",
    "reference case</a></li><li><a href=\"https://",
    "www.nice.org.uk/process/pmg36/chapter/",
    "economic-evaluation-2\">NICE economic evaluation methods</",
    "a></li><li><a href=\"https://www.ispor.org/heor-resources/",
    "good-practices/cheers\">CHEERS 2022 reporting guidance</",
    "a></li></ul>"
  )
  html <- paste0(
    paste0(
      "<!doctype html><html lang=\"en\"><meta ",
      "charset=\"utf-8\"><title>CLL17 | Exploratory ",
      "evidence-based model</title>"
    ),
    paste0(
      "<style>body{font:16px/1.6 Arial,sans-serif;color:#263645;",
      "max-width:1160px;margin:44px auto;padding:0 ",
      "28px}h1{font-size:34px;line-height:1.2}h2{margin-top:42px}",
      "img{width:100%;height:auto}a{color:#0072B2}.notice{backgro",
      "und:#fff1e8;border-left:5px solid #bd5439;",
      "padding:18px}.meta{color:#586773}table{margin:20px 0} ",
      "@media print{body{margin:0;",
      "font-size:10pt}h2{break-after:avoid}img{break-inside:avoid",
      "}.notice{border:1px solid #bd5439}}</style>"
    ),
    paste0(
      "<body><p class=\"meta\">CLL17 \342\200\242 US payer model ",
      "\342\200\242 R / tidyverse / DARTH</p><h1>CLL17 ",
      "partitioned survival model<br>Exploratory run</h1>"
    ),
    paste0(
      "<div class=\"notice\"><b>CLL17-based estimates with ",
      "unresolved evidence gaps.</b> Survival and severe-event ",
      "frequencies come from CLL17; utilities, costs, exposure ",
      "and subsequent treatment include documented proxies and ",
      "provisional inputs. Review the workbook Decisions tab and ",
      "the accompanying README before interpreting the ranking. ",
      "This is not a validated final cost-effectiveness ",
      "analysis.</div>"
    ),
    paste0(
      "<p>VO: venetoclax\342\200\223obinutuzumab. VI: ",
      "venetoclax\342\200\223ibrutinib. I: continuous ",
      "ibrutinib.</p>"
    ),
    "<p>Engine: ", darth$engine, ". Seed: ", config$seed, ". PSA: ",
    config$psa_draws, " draws. ",
    sum(checks$passed), "/", nrow(checks), " numerical checks passed.</p>",
    "<h2>Deterministic results</h2>",
    gt::as_raw_html(t1), gt::as_raw_html(t2), gt::as_raw_html(t4),
    image_tag("02_cost_components"),
    "<h2>Survival inputs and extrapolation</h2>", paste0(
      "<p>Imported KM coordinates and risk tables are ",
      "reconstructed using IPDfromKM. Six parametric families ",
      "are fitted by flexsurv; the selected models are recorded ",
      "in survival/aic_selected.csv. A background-mortality ",
      "hazard floor is applied consistently to both endpoints. ",
      "Diagnostics and fitted objects are saved in the survival ",
      "subfolder. The same extracted step curves are sampled on ",
      "a fine computational grid. Sparse-interval censor ",
      "allocation is calibrated against event totals, including ",
      "the documented single-patient VI tail. The lowest summed ",
      "marginal AIC among noncrossing pairs is selected ",
      "over40years. Reconstructed records are not original trial ",
      "IPD. The median age66 is an assumption; age99 mortality ",
      "is extended as an explicit tail proxy.</p>"
    ),
    image_tag("01_survival"), paste0(
      "<h2>One-way sensitivity analysis</h2><p>Tornado bars show ",
      "the change in incremental net monetary benefit when one ",
      "input moves to its lower or upper bound. They do not show ",
      "potentially unstable negative ICERs.</p>"
    ),
    image_tag("03_tornado_VO_vs_I"), image_tag("03_tornado_VI_vs_I"),
    image_tag("03_tornado_VI_vs_VO"),
    "<h2>Probabilistic sensitivity analysis</h2>", gt::as_raw_html(t3), paste0(
      "<p>Costs use gamma distributions; probabilities and ",
      "utilities use beta distributions. ",
      if (identical(config$survival_method, "ordered_bootstrap")) {
        paste0("Survival uses ", config$bootstrap_refits,
          " constrained marginal bootstrap refits per arm. The complete ",
          "PFS/OS parameter pair is sampled together. No post-fit survival ",
          "proposal rejection is needed. See survival/ordered_fit_summary.csv ",
          "and survival/ordered_bootstrap_audit.csv. The original patient ",
         "endpoint dependence is not recovered from separate reconstructions. ")
      } else {
        paste0("Survival uses independent fitted normal coefficient draws ",
       "screened for PFS &lt;= OS. survival_draw_audit.csv records rejection. ")
      },
      "Common economic inputs are shared across arms. Intervals and CEACs ",
     "are conditional on reconstructed data, model families, and assumptions; ",
      "they are not clinical confidence intervals. Prices and external ",
      "exposure rates remain fixed in the reference PSA only. Separate ",
      "economic stress tests vary these inputs. Shares use observed-support ",
      "Dirichlet draws; zero-observation categories remain excluded. ",
      "Structural uncertainty is explored separately in scenario_results.csv.",
      "</p>"
    ),
    image_tag("04_psa_plane"), image_tag("05_ceac"), image_tag("06_evpi"),
    image_tag("07_psa_convergence"),
    "<h2>Independent-review diagnostic analyses</h2>",
    paste0("<p>Expanded economic PSAs use assumed mean-one lognormal ",
      "multipliers: price CV10%/20% and exposure-rate CV25%/50%. These ",
      "are stress tests, not empirical source standard errors. Shared ",
      "drug prices and regimen rates apply across arms.</p>"),
    gt::as_raw_html(read_csv(file.path(directory,
      "expanded_economic_psa.csv"), show_col_types = FALSE) |>
      select(analysis, strategy, probability, evpi) |> gt::gt() |>
      gt::fmt_percent(columns = probability, decimals = 1) |>
      gt::fmt_currency(columns = evpi, decimals = 0)),
    paste0("<p>Additional CSVs report the joint uptake/delay grid, raw ",
      "versus mortality-adjusted outcomes, accrual to year4 versus the ",
      "full horizon, survival landmarks, regimen exposure, terminal-censor ",
      "allocation variants, and independent-seed/smaller-bank replication. ",
      "These quantify selected assumptions; they do not provide clinical ",
      "validation or recover original patient-level linkage.</p>"),
    paste0(
      "<h2>Model specification and limits</h2><ul><li>Three ",
      "states: progression-free, progressed, dead. "
    ),
    horizon_label, "; cycle length ", round(config$cycle_years * 12, 3),
    " months.</li>", paste0(
      "<li>US healthcare price benchmarks; historical costs ",
      "inflated to observed August2026 medical-services CPI and ",
      "currentQ42026 tariffs. Several source years and drug ",
      "prices remain provisional. NICE informs transparency and ",
      "sensitivity analysis, not UK tariffs or a claim of NICE ",
      "reference-case compliance.</li>"
    ),
    paste0(
      "<li>Fixed regimen schedules, venetoclax ramp-up and ",
      "obinutuzumab split first dose are explicit input rows. ",
      "Drug proration assumes no pack/vial wastage. Infusions ",
      "use an initial hour plus integer additional-hour units ",
      "from the no-IRR schedule. Firstline exposure followsPFS ",
      "with fixed-course caps and progression-only early stopping. ",
      "Median RDI is a scenario. TLS uses baseline risk as a ",
      "rampup-risk proxy. Oral acetaminophen price remains an ",
      "unverified extractor quotation.</li>"
    ),
    paste0(
      "<li>Only the first subsequent regimen is modeled using ",
      "Table S7 shares, finite fixed-regimen courses, and ",
      "sourced second-line progression-exposure proxies for ",
      "continuous drugs. MarginalPFS/OS cannot identify ",
      "progression entry; a common-mortality proxy is used. ",
      "Exponential exposure shapes and their transferability ",
      "remain assumptions; source values and formulas are in ",
      "subsequent_exposure_sources.csv. Experimental epcoritamab ",
      "and Other-regimen costs remain proxies. Unrelated medical ",
      "costs are excluded in the reference and tested ",
      "separately.</li>"
    ),
    paste0(
      "<li>Twenty-five extracted grade3\342\200\2234 preferred ",
      "terms are charged once at initiation using source/proxy ",
      "cost-duration pairs. Overlapping laboratory terms and ",
      "persistent second cancers/Richter episode costs are ",
      "explicitly excluded. Fatal events are represented byOS; ",
      "recurrence and uncertain timing remain limitations.</li>"
    ),
    paste0(
      "<li>The off-treatment utility increment is zero. Survival ",
      "covariance is fitted to reconstructed records. External ",
      "UK preference utilities and assumed economic uncertainty ",
      "remain sensitivity assumptions.</li>"
    ),
    paste0(
      "<li>Statistical selection does not establish long-term ",
      "clinical plausibility. External validation, clinical ",
      "review of extrapolation and exposure, missing price/",
      "source records, and CHEERS reporting remain necessary ",
      "before a final publication claim.</li></ul>"
    ),
    "<h2>Methods resources</h2>", refs, "</body></html>"
  )
  writeLines(html, file.path(directory, if (config$demo_mode) {
    "SYNTHETIC_Demo_Report.html"
  } else {
    "CLL17_Exploratory_Model_Report.html"
  }), useBytes = TRUE)
}

# Plot reconstructed curves and every candidate extrapolation.


# --------------------------------------------------------------------------
# Write survival figures ----
# Plot observed coordinates, reconstructions and extrapolations.
# --------------------------------------------------------------------------
write_survival_figures <- function(
  analysis, inputs, parameters, config,
  directory
) {
  folder <- file.path(directory, "figures")
  d <- analysis$coordinates |>
    mutate(time_years = time_months / 12)
  plot <- ggplot(d, aes(time_years, survival, colour = strategy)) +
    geom_point(size = 0.5, alpha = 0.45) +
    geom_step(aes(y = reconstructed_survival), linewidth = 0.65) +
    facet_wrap(~endpoint) + scale_colour_manual(values = arm_colours) +
    scale_y_continuous(labels = scales::percent) + labs(
      title = "Reconstruction against imported KM coordinates",
      subtitle = "Points: imported data | Steps: reconstructed records",
      x = "Years", y = "Survival probability",
      caption = demo_note
    ) + publication_theme()
  save_figure(plot, "08_reconstruction", folder, 9, 5)
  curves <- imap_dfr(analysis$bank, function(fit, key) {
    bits <- strsplit(key, "_")[[1]]
    time <- seq(0, config$horizon_years, by = 0.1)
    model <- list(fit = fit, family = bits[3], columns = fit$dlist$pars)
    coefficients <- as_tibble(as.list(setNames(
      fit$res.t[, "est"],
      fit$dlist$pars
    )))
    tibble(
      time_years = time, survival = as.numeric(raw_survival(
        time,
        coefficients, model
      )), strategy = bits[1],
      endpoint = bits[2], family = bits[3]
    )
  })
  write_csv(curves |>
    mutate(data_status = config$data_status), file.path(
    directory,
    "survival/candidate_predictions.csv"
  ))
  plot <- ggplot(curves, aes(time_years, survival, colour = family)) +
    geom_line(linewidth = 0.6) + facet_grid(strategy ~ endpoint) +
    scale_y_continuous(labels = scales::percent, limits = c(
      0,
      1
    )) + labs(
      title = "Candidate survival extrapolations", subtitle = paste0(
        "Unadjusted fitted curves; selection also requires ",
        "clinical and external evidence"
      ),
      x = "Years", y = "Survival probability", caption = demo_note
    ) + publication_theme()
  save_figure(plot, "09_candidate_survival", folder, 10, 9)
}

# Journal figures and machine-readable versions of the five main tables ----
# All values below come from this run. No copied results or hardcoded ICERs are
# used to draw the deterministic point, thresholds or sensitivity differences.


# --------------------------------------------------------------------------
# Write submission outputs ----
# Export manuscript tables and the seven journal figures.
# --------------------------------------------------------------------------
write_submission_outputs <- function(
  analysis, inputs, parameters, config, deterministic, pairwise, scenarios,
  owsa, psa_results, psa, result_dir, table_dir
) {
  figure_dir <- file.path(result_dir, "figures")
  clean_theme <- theme_bw(base_size = 11) + theme(
    panel.grid.minor = element_blank(), legend.position = "bottom",
    legend.title = element_blank()
  )
  save_plot <- function(plot, name, width = 7.2, height = 4.7) {
    ggsave(file.path(figure_dir, paste0(name, ".pdf")), plot + clean_theme,
      width = width, height = height,
      device = grDevices::cairo_pdf
    )
    ggsave(file.path(figure_dir, paste0(name, ".tiff")), plot + clean_theme,
      width = width, height = height,
      dpi = 600, device = ragg::agg_tiff, compression = "lzw",
      background = "white"
    )
  }
  km <- analysis$ipd |>
    group_by(strategy, endpoint) |>
    group_modify(function(d, keys) {
      fit <- survival::survfit(survival::Surv(time_years, status) ~ 1, data = d)
      tibble(time = c(0, fit$time), survival = c(1, fit$surv))
    }) |>
    ungroup()
  points <- inputs$survival_points |>
    mutate(time = time_months / 12)
  reconstruction <- ggplot(km, aes(time, survival, colour = strategy)) +
    geom_step(linewidth = 0.6) +
    geom_point(data = points, size = 0.45, alpha = 0.3) +
    facet_wrap(~endpoint) + scale_colour_manual(values = arm_colours) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(x = "Years", y = "Survival probability")
  save_plot(reconstruction, "Figure_1_Reconstruction")

  base <- as_tibble(as.list(setNames(parameters$value, parameters$parameter)))
  time <- seq(0, config$horizon_years, by = config$cycle_years)
  trace <- map_dfr(c("VO", "VI", "I"), function(arm) {
    s <- survival_matrices(time, base, arm, config)
    tibble(time, strategy = arm, OS = as.numeric(s$os), PFS = as.numeric(s$pfs))
  }) |>
    pivot_longer(c(OS, PFS), names_to = "endpoint", values_to = "survival")
  extrapolation <- ggplot(trace, aes(time, survival, colour = strategy)) +
    geom_line(linewidth = 0.8) +
    geom_vline(xintercept = max(points$time), linetype = 2, colour = "grey50") +
    facet_wrap(~endpoint) + scale_colour_manual(values = arm_colours) +
    scale_y_continuous(labels = scales::percent, limits = c(
      0,
      1
    )) + labs(x = "Years", y = "Survival probability")
  save_plot(extrapolation, "Figure_2_Extrapolation")

  ceac <- ggplot(psa$ceac, aes(wtp / 1000, probability, colour = strategy)) +
    geom_line(linewidth = 0.8) + geom_vline(
      xintercept = config$wtp / 1000, linetype = 2,
      colour = "grey50"
    ) + scale_colour_manual(values = arm_colours) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) + labs(
      x = "Willingness to pay (USD thousands per QALY)",
      y = "Conditional probability cost effective"
    )
  save_plot(ceac, "Figure_3_Conditional_CEAC")

  candidates <- imap_dfr(analysis$bank, function(fit, key) {
    bits <- strsplit(key, "_")[[1]]
    grid <- seq(0, config$horizon_years, by = 0.1)
    model <- list(fit = fit, family = bits[3], columns = fit$dlist$pars)
    values <- as_tibble(as.list(setNames(fit$res.t[, "est"], fit$dlist$pars)))
    tibble(
      time = grid, survival = as.numeric(raw_survival(grid, values, model)),
      strategy = bits[1],
      endpoint = bits[2], family = bits[3]
    )
  })
  candidate_plot <- ggplot(candidates, aes(time, survival, colour = family)) +
    geom_line(linewidth = 0.6) + facet_grid(strategy ~ endpoint) +
    scale_y_continuous(labels = scales::percent, limits = c(
      0,
      1
    )) + labs(x = "Years", y = "Survival probability")
  save_plot(candidate_plot, "Figure_S1_Candidate_models", 7.2, 7.2)

  reference <- pairwise |>
    filter(comparison == "VI vs VO")
  one_way <- owsa |>
    filter(comparison == "VI vs VO", analysis_status == "Evaluated") |>
    mutate(change = inmb - reference$inmb)
  rank <- one_way |>
    group_by(parameter, label) |>
    summarise(impact = max(abs(change)), .groups = "drop") |>
    slice_max(impact, n = 12, with_ties = FALSE) |>
    arrange(impact)
  tornado_data <- one_way |>
    filter(parameter %in% rank$parameter) |>
    mutate(
      label = factor(label, levels = rank$label),
      yy = as.numeric(label) + if_else(bound == "low", 0.14, -0.14)
    )
  tornado <- ggplot(tornado_data, aes(y = yy, colour = bound)) +
    geom_segment(aes(
      x = 0, xend = change / 1000,
      yend = yy
    ), linewidth = 3.5) + geom_vline(xintercept = 0) + scale_y_continuous(
      breaks = seq_len(nrow(rank)),
      labels = str_wrap(rank$label, 32)
    ) + scale_colour_manual(values = c(low = "#0072B2", high = "#D55E00")) +
    labs(
      x = "Change in VI versus VO net monetary benefit (USD thousands)",
      y = NULL
    )
  save_plot(tornado, "Figure_S2_One_way", 7.5, 6)

  incremental <- pairwise_results(psa_results, config$wtp) |>
    filter(comparison == "VI vs VO")
  plane <- ggplot(incremental, aes(delta_qaly, delta_cost / 1000)) + geom_point(
      alpha = 0.15, size = 0.5,
      colour = "#0072B2"
    ) + geom_vline(xintercept = 0, colour = "grey50") + geom_hline(
      yintercept = 0,
      colour = "grey50"
    ) + geom_abline(slope = config$wtp / 1000, intercept = 0, linetype = 2) +
    annotate("point",
      x = reference$delta_qaly, y = reference$delta_cost / 1000, shape = 23,
      fill = "white", size = 3
    ) + labs(x = "VI minus VO QALYs", y = "VI minus VO cost (USD thousands)")
  save_plot(plane, "Figure_S3_Conditional_plane")

  evpi <- ggplot(psa$evpi, aes(wtp / 1000, evpi)) +
    geom_line(linewidth = 0.8, colour = "#0072B2") +
    scale_y_continuous(labels = scales::dollar) + labs(
      x = "Willingness to pay (USD thousands per QALY)",
      y = "Conditional EVPI per patient (USD)"
    )
  save_plot(evpi, "Figure_S4_Conditional_EVPI")

  table1 <- analysis$diagnostics |>
    left_join(inputs$survival_selection |>
      select(strategy, endpoint, family), by = c("strategy", "endpoint"))
  write_csv(table1, file.path(table_dir, "Manuscript_Table_1_Survival.csv"))
  write_csv(deterministic, file.path(
    table_dir,
    "Manuscript_Table_2_Costs_Outcomes.csv"
  ))
  write_csv(pairwise, file.path(
    table_dir,
    "Manuscript_Table_3_Incremental.csv"
  ))
  scenario_pairs <- scenarios |>
    filter(scenario_status == "Evaluated") |>
    group_by(scenario) |>
    group_modify(function(d, keys) pairwise_results(d, config$wtp)) |>
    ungroup() |>
    filter(comparison == "VI vs VO")
  write_csv(scenario_pairs, file.path(
    table_dir,
    "Manuscript_Table_4_Scenarios.csv"
  ))
  table5 <- psa$summary |>
    left_join(psa$ceac |>
      filter(wtp == config$wtp) |>
      select(strategy, probability, mcse), by = "strategy")
  write_csv(table5, file.path(
    table_dir,
    "Manuscript_Table_5_Conditional_PSA.csv"
  ))
}
# ==========================================================================
# 8. Run the complete workflow ----
# ==========================================================================


# --------------------------------------------------------------------------
# Run analysis ----
# Run the analysis from Excel input through checks and reporting.
# --------------------------------------------------------------------------
# --------------------------------------------------------------------------
# Independent-review diagnostics ----
# Separate economic assumptions, tail behavior and implementation checks.
# --------------------------------------------------------------------------
review_diagnostics <- function(base, draws, inputs, config, analysis,
  directory) {
  save_csv <- function(x, name) write_csv(x, file.path(directory, name))

  # Shared drug-specific lognormal multipliers apply to every arm. These CVs
  # are explicit stress-test assumptions, not estimated price standard errors.
  # Regimen-specific exposure multipliers likewise remain shared across arms.
  specs <- tribble(~analysis, ~price_cv, ~rate_cv,
    "Expanded economic PSA: moderate", 0.10, 0.25,
    "Expanded economic PSA: broad", 0.20, 0.50)
  expanded <- list()
  for (j in seq_len(nrow(specs))) {
    set.seed(config$seed + 100L + j)
    p <- draws
    multiplier <- function(cv) {
      sigma <- sqrt(log1p(cv^2))
      rlnorm(nrow(p), -sigma^2 / 2, sigma)
    }
    prices <- c("cost_ibrutinib_day", "cost_venetoclax_day",
      "cost_acalabrutinib_day", "cost_zanubrutinib_day",
      "cost_obinutuzumab_1000mg")
    for (key in prices) p[[key]] <- p[[key]] * multiplier(specs$price_cv[j])
    for (key in inputs$subsequent_exposure$regimen) {
      p[[paste0("rate_", make.names(key))]] <- multiplier(specs$rate_cv[j])
    }
    r <- evaluate_psm(p, inputs, config)
    z <- summarise_psa(r, config)
    expanded[[j]] <- z$ceac |>
      filter(wtp == config$wtp) |>
      left_join(z$summary, by = "strategy") |>
      mutate(analysis = specs$analysis[j], price_cv = specs$price_cv[j],
        rate_cv = specs$rate_cv[j],
        evpi = z$evpi$evpi[z$evpi$wtp == config$wtp])
    save_csv(p |> select(all_of(prices), starts_with("rate_")),
      paste0("expanded_economic_draws_", j, ".csv"))
    save_csv(z$ceac, paste0("expanded_economic_ceac_", j, ".csv"))
    save_csv(z$incremental, paste0("expanded_economic_incremental_", j, ".csv"))
  }
  save_csv(bind_rows(expanded), "expanded_economic_psa.csv")

  # Removing the mortality floor is a mathematical decomposition only; its
  # extreme-age survival is not proposed as a clinically plausible alternative.
  raw_cfg <- modifyList(config, list(mortality_floor = FALSE))
  floor <- bind_rows(
    evaluate_psm(base, inputs, config) |> mutate(mortality = "Adjusted"),
    evaluate_psm(base, inputs, raw_cfg) |> mutate(mortality = "Raw"))
  save_csv(floor, "mortality_floor_decomposition.csv")
  save_csv(floor |> group_by(mortality) |>
    group_modify(~ pairwise_results(.x, config$wtp)),
    "mortality_floor_incremental.csv")
  accrual <- map_dfr(c(4, config$horizon_years), function(horizon) {
    evaluate_psm(base, inputs, modifyList(config,
      list(horizon_years = horizon))) |> mutate(horizon = horizon)
  })
  save_csv(accrual, "observed_window_accrual.csv")
  landmarks <- map_dfr(c(TRUE, FALSE), function(floor_on) {
    cfg <- modifyList(config, list(mortality_floor = floor_on))
    map_dfr(c("VO", "VI", "I"), function(arm) {
      t <- c(3, 4, 5, 10, 15, 20, 40)
      s <- survival_matrices(t, base, arm, cfg)
      tibble(strategy = arm, time_years = t,
        mortality = if (floor_on) "Adjusted" else "Raw",
        pfs = as.numeric(s$pfs), os = as.numeric(s$os))
    })
  })
  save_csv(landmarks, "survival_landmarks.csv")

  # Perturb only terminal-interval censor times within their source risk-table
  # interval. Event times, event totals, sample sizes and risk counts are fixed.
  # This is an allocation sensitivity, not a second digitization or a new truth.
  variants <- rankings <- recon_checks <- list()
  for (direction in c(-1, 1)) {
    pp <- base
    for (arm in c("VO", "VI", "I")) {
      dd <- list()
      for (endpoint in c("PFS", "OS")) {
        d <- analysis$ipd |>
          filter(strategy == arm, .data$endpoint == .env$endpoint)
        risk <- inputs$numbers_at_risk |>
          filter(strategy == arm, .data$endpoint == .env$endpoint) |>
          arrange(time_months)
        bounds <- sort(unique(c(risk$time_months / 12,
          max(d$time_years) + 1e-8)))
        before <- map_int(risk$time_months / 12,
          ~ sum(d$time_years >= .x))
        ix <- which(d$status == 0 & d$time_years > 3)
        if (length(ix)) {
          pos <- findInterval(d$time_years[ix], bounds,
            all.inside = TRUE)
          target <- if (direction < 0) bounds[pos] else bounds[pos + 1]
          d$time_years[ix] <- d$time_years[ix] +
            0.25 * (target - d$time_years[ix])
        }
        after <- map_int(risk$time_months / 12,
          ~ sum(d$time_years >= .x))
        stopifnot(identical(before, after))
        points <- inputs$survival_points |>
          filter(strategy == arm, .data$endpoint == .env$endpoint)
        km <- survival::survfit(survival::Surv(time_years, status) ~ 1,
          data = d)
        estimate <- summary(km, times = points$time_months / 12,
          extend = TRUE)$surv
        recon_checks[[paste(direction, arm, endpoint)]] <- tibble(
          direction = direction, strategy = arm, endpoint = endpoint,
          risk_counts_unchanged = identical(before, after),
          coordinate_rmse = sqrt(mean((estimate - points$survival)^2)))
        dd[[endpoint]] <- d
        for (family in config$candidate_families) {
          fit <- tryCatch(suppressWarnings(flexsurv::flexsurvreg(
            survival::Surv(time_years, status) ~ 1,
            data = d, dist = family)), error = function(e) NULL)
          rankings[[paste(direction, arm, endpoint, family)]] <- tibble(
            direction = direction, strategy = arm, endpoint = endpoint,
            family = family, aic = if (is.null(fit)) NA_real_ else AIC(fit))
        }
      }
      fit <- fit_ordered_pair(dd$PFS, dd$OS, config$horizon_years)
      coefficients <- ordered_coefficients(fit, arm)
      for (key in names(coefficients)) pp[[key]] <- coefficients[[key]]
    }
    variants[[as.character(direction)]] <- evaluate_psm(pp, inputs, config) |>
      mutate(censor_variant = if (direction < 0) "Earlier" else "Later")
  }
  save_csv(bind_rows(variants), "terminal_censor_sensitivity.csv")
  save_csv(bind_rows(variants) |> group_by(censor_variant) |>
    group_modify(~ pairwise_results(.x, config$wtp)),
    "terminal_censor_incremental.csv")
  save_csv(bind_rows(rankings) |> group_by(direction, strategy, endpoint) |>
    mutate(aic_rank = min_rank(aic)), "terminal_censor_aic.csv")
  save_csv(bind_rows(recon_checks), "terminal_censor_checks.csv")

  # An independent smaller bootstrap bank diagnoses finite-bank sensitivity.
  # It is not a replacement for structural or patient-linkage uncertainty.
  cfg <- modifyList(config, list(seed = config$seed + 501L,
    bootstrap_refits = 500))
  bank_dir <- file.path(directory, "independent_bank")
  dir.create(bank_dir, showWarnings = FALSE)
  ordered <- fit_ordered_survival(analysis, config$survival_models,
    cfg, bank_dir)
  cfg$ordered_bootstrap_banks <- ordered$banks
  pd <- sample_parameters(assemble_parameters(inputs, ordered$models),
    NULL, cfg)
  z <- summarise_psa(evaluate_psm(pd, inputs, cfg), cfg)
  save_csv(z$ceac |> filter(wtp == cfg$wtp),
    "independent_bank_ceac.csv")

  # A patient alive at entry incurs TLS even if death prevents later doses.
  w <- matrix(c(1, rep(0, 11)), ncol = 1)
  early_alive <- c(1, rep(0, 11))
  shifted <- shifted_entry_mass(w, 2)
  vector_rate <- exponential_exposure_mass(cbind(w, w), c(0.1, 0.2), 1 / 12)
  scalar1 <- exponential_exposure_mass(w, 0.1, 1 / 12)
  scalar2 <- exponential_exposure_mass(w, 0.2, 1 / 12)
  # Exercise the actual cost function as well as the mass-shifting helper.
  # Identical entry survival incurs identical TLS; later death reduces doses.
  test_inputs <- inputs
  row <- inputs$subsequent_treatment |>
    filter(regimen == "Obinutuzumab/venetoclax") |> slice(1)
  row$strategy <- "VO"
  row$share <- 1
  row$ibrutinib_days <- row$venetoclax_equivalent_days <- 0
  row$acalabrutinib_days <- row$zanubrutinib_days <- 0
  row$fixed_medical_course <- row$epcoritamab_course <- 0
  row$tls_bundles <- 1
  row$obinutuzumab_1000mg_doses <- 0
  test_inputs$subsequent_treatment <- row
  test_p <- base[, !startsWith(names(base), "mix_"), drop = FALSE]
  ss <- list(os = matrix(1, 13, 1),
    pfs = matrix(c(1, rep(0, 12)), ncol = 1))
  dead <- ss
  dead$os[-c(1, 2), ] <- 0
  test_cost <- function(s, inp) subsequent_episode_cost(s,
    rep(1 / 12, 12), rep(1, 12), test_p, "VO", inp, config)
  tls_live <- test_cost(ss, test_inputs)
  tls_dead <- test_cost(dead, test_inputs)
  test_inputs$subsequent_treatment$tls_bundles <- 0
  test_inputs$subsequent_treatment$obinutuzumab_1000mg_doses <- 8
  dose_live <- test_cost(ss, test_inputs)
  dose_dead <- test_cost(dead, test_inputs)
  checks <- tibble(check = c(
    "Entry costs persist when death prevents later scheduled doses",
    "Scheduled entry mass conserves interior dose count",
    "Draw-specific exposure rates reproduce scalar recurrence",
    "Terminal censor variants preserve source risk counts"),
    passed = c(sum(w[, 1] * early_alive) == 1 &&
      sum(shifted[, 1] * early_alive) == 0 &&
      abs(tls_live - tls_dead) < 1e-8 && dose_dead < dose_live,
      abs(sum(shifted) - 1) < 1e-12,
      max(abs(vector_rate - cbind(scalar1, scalar2))) < 1e-12,
      all(bind_rows(recon_checks)$risk_counts_unchanged)))
  save_csv(checks, "peer_review_validation.csv")
  stopifnot(all(checks$passed))
}





# --------------------------------------------------------------------------
# External clinical benchmarks and conditional-tail sensitivity analysis ----
# Cross-study contrasts are plausibility checks, not adjusted comparisons.
# --------------------------------------------------------------------------
clinical_diagnostics <- function(base, inputs, config, result_dir) {
  benchmarks <- tibble::tribble(
    ~trial, ~arm, ~endpoint, ~year, ~estimate, ~lower, ~upper, ~doi,
    "CLL14", "VO", "PFS", 6, .531, .459, .603,
    "10.1182/blood.2024024631",
    "CLL14", "VO", "OS", 6, .787, NA_real_, NA_real_,
    "10.1182/blood.2024024631",
    "CLL13", "VO", "PFS", 5, .698, NA_real_, NA_real_,
    "10.1182/blood.2025032160",
    "CLL13", "VO", "OS", 5, .936, NA_real_, NA_real_,
    "10.1182/blood.2025032160",
    "GLOW", "VI", "PFS", 5.5, .517, .392, .628,
    "10.1038/s41375-026-03150-7",
    "GLOW", "VI", "OS", 5.5, .790, .695, .858,
    "10.1038/s41375-026-03150-7",
    "RESONATE-2", "I", "PFS", 9, .50, .40, .58,
    "10.1182/blood.2024028205",
    "RESONATE-2", "I", "OS", 9, .68, .59, .76,
    "10.1182/blood.2024028205"
  )
  rows <- list()
  for (anchor in c(NA_real_, 3, 4)) {
    cfg <- config
    cfg$curve_cache <- NULL
    if (!is.na(anchor)) cfg$external_tail_start <- anchor
    label <- if (is.na(anchor)) "Original extrapolation" else
      paste0("External conditional tails after year", anchor)
    b <- benchmarks
    b$scenario <- label
    b$prediction <- vapply(seq_len(nrow(b)), function(i) {
      curves <- survival_matrices(b$year[i], base, b$arm[i], cfg)
      as.numeric(curves[[tolower(b$endpoint[i])]])
    }, numeric(1))
    b$difference_pp <- 100 * (b$prediction - b$estimate)
    b$outside_reported_ci <- ifelse(is.na(b$lower), NA,
      b$prediction < b$lower | b$prediction > b$upper)
    rows[[length(rows) + 1]] <- b
  }
  write_csv(bind_rows(rows), file.path(result_dir,
    "clinical_benchmark_comparisons.csv"))
  economic <- bind_rows(lapply(c(3, 4), function(anchor) {
    cfg <- modifyList(config, list(external_tail_start = anchor))
    cfg$curve_cache <- NULL
    evaluate_psm(base, inputs, cfg) |>
      mutate(tail_start_year = anchor)
  }))
  write_csv(economic, file.path(result_dir,
    "external_tail_economic_results.csv"))
  writeLines(c(
    "External assessment completed; clinical validation NOT passed.",
    "Original ibrutinib PFS tail conflicts substantially with RESONATE-2.",
    "CLL14/GLOW: older/comorbid; CLL13: fit, no TP53 aberrations.",
    "RESONATE-2 excludes del17p. CLL17 has different case mix and follow-up.",
    "CI flags are descriptive; no cross-trial hypothesis test was performed.",
    "External-tail scenarios use calibration evidence: not validation data.",
    "Independent clinician appraisal and mature CLL17 data remain needed."
  ), file.path(result_dir, "CLINICAL_ASSESSMENT.txt"))
}

run_analysis <- function() {
  log_file <- file.path(result_dir, "run_log.txt")
  log_connection <- file(log_file, open = "wt")
  sink(log_connection, split = TRUE)
  sink(log_connection, type = "message")
  on.exit(
    {
      sink(type = "message")
      sink()
      close(log_connection)
    },
    add = TRUE
  )

  stopifnot(config$survival_method %in% c(
    "ordered_bootstrap", "independent_screened"))
  config$table_dir <- table_dir
  config$result_dir <- result_dir
  message("CLL17 complete replication started: ", format(Sys.time(),
    tz = "UTC"
  ))
  message("Workbook: ", basename(input_workbook))
  message("Reconstructing and refitting all six OS/PFS curves from Excel...")
  survival_dir <- file.path(result_dir, "survival")
  analysis <- reconstruct_and_fit(inputs, config, survival_dir)
  selected <- select_cll_pairs(analysis, config, survival_dir)
  inputs$survival_selection <- selected |>
    select(strategy, endpoint, family, rationale, data_status)
  validate_inputs(inputs, config)
  saveRDS(analysis, file.path(survival_dir, "analysis.rds"))

  config$survival_models <- select_survival_models(
    analysis,
    inputs$survival_selection
  )
  if (identical(config$survival_method, "ordered_bootstrap")) {
    ordered <- fit_ordered_survival(analysis, config$survival_models,
      config, survival_dir)
    config$survival_models <- ordered$models
    config$ordered_bootstrap_banks <- ordered$banks
  }
  parameters <- assemble_parameters(inputs, config$survival_models)
  base <- as_tibble(as.list(setNames(parameters$value, parameters$parameter)))
  message("Running the deterministic partitioned survival model...")
  deterministic <- evaluate_psm(base, inputs,
    modifyList(config, list(collect_exposure = TRUE)))
  frontier <- incremental_frontier(
    deterministic$cost, deterministic$qaly,
    deterministic$strategy
  )
  pairwise <- pairwise_results(deterministic, config$wtp)
  print(deterministic |>
    select(strategy, cost, qaly, life_years))

  message("Running structural scenarios and one-way sensitivity analysis...")
  scenarios <- run_cll_scenarios(base, inputs, config, analysis)
  owsa <- run_owsa(parameters, base, inputs, config)
  message("Sampling ", config$psa_draws, " conditional probabilistic draws...")
  psa_inputs <- sample_parameters(parameters, NULL, config)
  write_csv(attr(psa_inputs, "coherence_audit"), file.path(
    result_dir,
    "survival_draw_audit.csv"
  ))
  message("Evaluating all probabilistic draws...")
  psa_results <- evaluate_psm(psa_inputs, inputs, config)
  psa <- summarise_psa(psa_results, config)
  darth <- run_darth(deterministic, psa_inputs, psa_results, config)
  checks <- validate_model(
    inputs, parameters, base, deterministic,
    psa_results, psa, darth, config
  )
  checks <- bind_rows(checks, validate_subsequent_exposure(inputs) |>
    mutate(data_status = config$data_status))
  write_csv(checks, file.path(result_dir, "validation_checks.csv"))
  if (!all(checks$passed)) {
    stop("Numerical validation failed; inspect validation_checks.csv")
  }

  message("Running independent-review uncertainty and diagnostic analyses...")
  review_diagnostics(base, psa_inputs, inputs, config, analysis, result_dir)
  clinical_diagnostics(base, inputs, config, result_dir)
  message("Writing tables, figures and the report...")
  write_outputs(
    inputs, parameters, analysis$candidates, deterministic, frontier,
    pairwise, scenarios,
    owsa, psa_inputs, psa_results, psa, darth, checks, config, result_dir
  )
  write_survival_figures(analysis, inputs, parameters, config, result_dir)
  write_submission_outputs(
    analysis, inputs, parameters, config, deterministic, pairwise, scenarios,
    owsa, psa_results, psa, result_dir, table_dir
  )
  capture.output(sessionInfo(), file = file.path(result_dir, "sessionInfo.txt"))
  saveRDS(list(
    config = config, inputs = inputs, parameters = parameters, base = base,
    analysis = analysis,
    deterministic = deterministic, pairwise = pairwise, frontier = frontier,
    scenarios = scenarios,
    psa = psa, checks = checks
  ), file.path(result_dir, "CLL17_model_results.rds"))
  # Trace exactly which script and workbook generated this run.
  tools::md5sum(c(
    file.path(project_dir, "CLL17_analysis.R"),
    input_workbook
  )) |>
    capture.output(file = file.path(result_dir, "input_md5.txt"))
  writeLines(
    c("SUCCESS", paste("Run ID:", run_id), paste0(
      "All numerical checks passed; clinical/external validation ",
      "remains separate."
    )),
    file.path(result_dir, "RUN_STATUS.txt")
  )
  writeLines(run_id, file.path(project_dir, "results", "LATEST_RUN.txt"))
  message("Complete. Run ID: ", run_id)
  invisible(list(deterministic = deterministic, checks = checks))
}

run_analysis()
