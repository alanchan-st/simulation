# Core settings for the TND vaccine-effectiveness simulation

suppressPackageStartupMessages({
  library(data.table)
  library(MatchIt)
  library(survival)
})

odds <- function(p) p / (1 - p)
ve_from_or <- function(or) 1 - or
or_from_ve <- function(ve) 1 - ve
expit <- function(x) 1 / (1 + exp(-x))

get_default_tnd_config <- function() {
  list(
    n = 50000L,
    reps = 1000L,
    calibration_n = 50000L,
    seed = 20250302L,
    outdir = "results",

    ve_grid = c(0.00, 0.60, 0.70, 0.80, 0.90),
    vaccination_coverage_grid = c(0.10, 0.30, 0.50, 0.70, 0.90),
    infection_risk_grid = c(0.10, 0.30, 0.50, 0.70, 0.90),
    non_target_risk = 0.10,

    symptom_target_probs = c(
      none = 0.01,
      target_only = 0.40,
      other_only = 0.05,
      both = 0.43
    ),

    q_o_targets = c(
      no_hsb_no_symptom = 0.05,
      no_hsb_symptom = 0.50,
      hsb_no_symptom = 0.30,
      hsb_symptom = 0.80
    ),

    caliper_sd = 0.20,
    exact_match_max_unique = 12L
  )
}

get_covariate_sets <- function() {
  list(
    confounders = c("X1", "X2", "X4", "X5"),
    exposure = c("X1", "X2", "X4", "X5", "X7", "X8"),
    outcome = c("X1", "X2", "X3", "X4", "X5", "X6"),
    all_covariates = c("X1", "X2", "X3", "X4", "X5", "X6", "X7", "X8")
  )
}

get_covariate_scenarios <- function() {
  data.table(
    scenario_id = 1:4,
    covariate_type = c("binary", "binary", "continuous", "continuous"),
    exposure_pattern = c("posStrong_negMod", "negStrong_posMod", "posStrong_negMod", "negStrong_posMod"),
    outcome_pattern = c("posStrong_negMod", "negStrong_posMod", "posStrong_negMod", "negStrong_posMod")
  )
}

build_main_task_grid <- function(config = get_default_tnd_config()) {
  grid <- CJ(
    scenario_id = get_covariate_scenarios()$scenario_id,
    ve_target = config$ve_grid,
    vaccination_coverage = config$vaccination_coverage_grid,
    infection_risk_unvaccinated = config$infection_risk_grid
  )[get_covariate_scenarios(), on = "scenario_id"]

  grid[, `:=`(
    sensitivity = 1.0,
    specificity = 1.0,
    or_v_to_s = 1.0,
    or_v_to_o = 1.0,
    shared_i0_strength = 0.0,
    u_strength = 0.0,
    control_definition = "all_test_negative",
    n = config$n
  )]

  setcolorder(grid, c(
    "scenario_id", "covariate_type", "exposure_pattern", "outcome_pattern",
    "ve_target", "vaccination_coverage", "infection_risk_unvaccinated",
    "sensitivity", "specificity", "or_v_to_s", "or_v_to_o",
    "shared_i0_strength", "u_strength", "control_definition", "n"
  ))

  grid[]
}

build_sensitivity_base_grid <- function(config = get_default_tnd_config()) {
  base <- build_main_task_grid(config)[
    scenario_id %in% c(1L, 3L) &
      ve_target %in% c(0.60, 0.80) &
      vaccination_coverage %in% c(0.10, 0.50, 0.90) &
      infection_risk_unvaccinated %in% c(0.30, 0.90)
  ]

  base[]
}

build_strategy_blueprint <- function() {
  cov_sets <- get_covariate_sets()

  blueprint <- rbindlist(list(
    data.table(method_group = "MLR", method_label = "MLR", matching = "none", post_model = "glm", cov_set = names(cov_sets)),
    data.table(method_group = "Exact", method_label = "Exact+clogit", matching = "exact", post_model = "clogit", cov_set = names(cov_sets)),
    data.table(method_group = "PS", method_label = "PS+glm", matching = "ps", post_model = "glm", cov_set = names(cov_sets)),
    data.table(method_group = "PS", method_label = "PS+clogit", matching = "ps", post_model = "clogit", cov_set = names(cov_sets)),
    data.table(method_group = "DRS_unexp", method_label = "DRS(unexp)+glm", matching = "drs_unexp", post_model = "glm", cov_set = names(cov_sets)),
    data.table(method_group = "DRS_unexp", method_label = "DRS(unexp)+clogit", matching = "drs_unexp", post_model = "clogit", cov_set = names(cov_sets)),
    data.table(method_group = "DRS_full", method_label = "DRS(full)+glm", matching = "drs_full", post_model = "glm", cov_set = names(cov_sets)),
    data.table(method_group = "DRS_full", method_label = "DRS(full)+clogit", matching = "drs_full", post_model = "clogit", cov_set = names(cov_sets))
  ), use.names = TRUE)

  blueprint[, strategy_id := .I]
  blueprint[, covariates := lapply(cov_set, function(z) cov_sets[[z]])]
  setcolorder(blueprint, c(
    "strategy_id", "method_group", "method_label", "matching", "post_model", "cov_set", "covariates"
  ))

  blueprint[]
}
