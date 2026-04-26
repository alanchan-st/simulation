# Data-generating mechanism for the TND vaccine-effectiveness simulation

get_scenario_coefficients <- function(scenario_id, config = get_default_tnd_config()) {
  stopifnot(scenario_id %in% 1:4)

  positive_pattern <- scenario_id %in% c(1L, 3L)
  strong <- if (positive_pattern) log(5.0) else log(0.2)
  moderate <- if (positive_pattern) log(0.5) else log(2.0)

  list(
    scenario_id = scenario_id,
    covariate_type = if (scenario_id %in% c(1L, 2L)) "binary" else "continuous",
    beta_v_x = c(X1 = strong, X2 = moderate, X4 = strong, X5 = moderate, X7 = strong, X8 = moderate),
    beta_i1_x = c(X1 = strong, X2 = strong, X3 = strong, X4 = moderate, X5 = moderate, X6 = moderate),
    beta_i0_x = c(X9 = log(1.2), X3 = 0, X6 = 0),
    beta_s_hsb = log(0.5),
    q_o = qlogis(config$q_o_targets)
  )
}

generate_covariates <- function(n, scenario_id, include_u = FALSE) {
  coeffs <- get_scenario_coefficients(scenario_id)
  dt <- data.table(ID = seq_len(n))

  if (identical(coeffs$covariate_type, "binary")) {
    for (nm in paste0("X", 1:9)) dt[, (nm) := rbinom(.N, size = 1, prob = 0.5)]
  } else {
    for (nm in paste0("X", 1:9)) dt[, (nm) := rnorm(.N)]
  }

  dt[, HSB := rbinom(.N, size = 1, prob = 0.5)]
  dt[, U := if (include_u) rbinom(.N, size = 1, prob = 0.5) else 0L]
  dt[]
}

root_intercept <- function(target, eta_without_intercept) {
  f <- function(alpha) mean(expit(alpha + eta_without_intercept)) - target
  uniroot(f, lower = -15, upper = 15)$root
}

calibrate_beta_v <- function(target_ve, alpha_i1, eta_i1_without_v) {
  if (target_ve == 0) return(0)

  target_or <- or_from_ve(target_ve)
  f <- function(beta_v) {
    p1 <- expit(alpha_i1 + eta_i1_without_v + beta_v)
    p0 <- expit(alpha_i1 + eta_i1_without_v)
    odds(mean(p1)) / odds(mean(p0)) - target_or
  }

  uniroot(f, lower = -10, upper = 10)$root
}

calibrate_task <- function(task, config = get_default_tnd_config()) {
  coeffs <- get_scenario_coefficients(task$scenario_id, config)
  cal_dt <- generate_covariates(
    n = config$calibration_n,
    scenario_id = task$scenario_id,
    include_u = task$u_strength > 0
  )

  eta_v <- as.numeric(as.matrix(cal_dt[, names(coeffs$beta_v_x), with = FALSE]) %*% coeffs$beta_v_x) +
    task$u_strength * cal_dt$U
  alpha_v <- root_intercept(task$vaccination_coverage, eta_v)

  eta_i1 <- as.numeric(as.matrix(cal_dt[, names(coeffs$beta_i1_x), with = FALSE]) %*% coeffs$beta_i1_x) +
    task$u_strength * cal_dt$U
  alpha_i1 <- root_intercept(task$infection_risk_unvaccinated, eta_i1)
  beta_v <- calibrate_beta_v(task$ve_target, alpha_i1, eta_i1)

  coeffs$beta_i0_x[c("X3", "X6")] <- task$shared_i0_strength
  eta_i0 <- as.numeric(as.matrix(cal_dt[, names(coeffs$beta_i0_x), with = FALSE]) %*% coeffs$beta_i0_x)
  alpha_i0 <- root_intercept(config$non_target_risk, eta_i0)

  cal_dt[, p_v := expit(alpha_v + eta_v)]
  cal_dt[, V := rbinom(.N, size = 1, prob = p_v)]
  cal_dt[, p_i1_true := expit(alpha_i1 + eta_i1 + beta_v * V)]
  cal_dt[, I1_true := rbinom(.N, size = 1, prob = p_i1_true)]
  cal_dt[, p_i0_true := expit(alpha_i0 + eta_i0)]
  cal_dt[, I0_true := rbinom(.N, size = 1, prob = p_i0_true)]

  q_s <- calibrate_symptom_intercepts(cal_dt, coeffs, task, config)

  list(
    alpha_v = alpha_v,
    alpha_i1 = alpha_i1,
    beta_v = beta_v,
    alpha_i0 = alpha_i0,
    coeffs = coeffs,
    q_s = q_s,
    u_strength = task$u_strength
  )
}

calibrate_symptom_intercepts <- function(cal_dt, coeffs, task, config) {
  target_probs <- config$symptom_target_probs
  eta_common <- coeffs$beta_s_hsb * cal_dt$HSB + log(task$or_v_to_s) * cal_dt$V

  strata <- list(
    none = cal_dt$I1_true == 0 & cal_dt$I0_true == 0,
    target_only = cal_dt$I1_true == 1 & cal_dt$I0_true == 0,
    other_only = cal_dt$I1_true == 0 & cal_dt$I0_true == 1,
    both = cal_dt$I1_true == 1 & cal_dt$I0_true == 1
  )

  q_s <- vapply(names(strata), function(nm) {
    root_intercept(target_probs[[nm]], eta_common[strata[[nm]]])
  }, numeric(1))

  q_s[names(target_probs)]
}

compute_true_effects <- function(dt, calib) {
  x_cols <- names(calib$coeffs$beta_i1_x)
  eta0 <- calib$alpha_i1 + as.numeric(as.matrix(dt[, x_cols, with = FALSE]) %*% calib$coeffs$beta_i1_x)
  eta0 <- eta0 + calib$u_strength * dt$U

  p0 <- expit(eta0)
  p1 <- expit(eta0 + calib$beta_v)
  marginal_or <- odds(mean(p1)) / odds(mean(p0))

  list(
    true_conditional_log_or = calib$beta_v,
    true_conditional_ve = ve_from_or(exp(calib$beta_v)),
    true_marginal_log_or = log(marginal_or),
    true_marginal_ve = ve_from_or(marginal_or)
  )
}

apply_diagnostic_misclassification <- function(i1_true, sensitivity = 1, specificity = 1) {
  observed <- integer(length(i1_true))
  observed[i1_true == 1] <- rbinom(sum(i1_true == 1), size = 1, prob = sensitivity)
  observed[i1_true == 0] <- rbinom(sum(i1_true == 0), size = 1, prob = 1 - specificity)
  observed
}

simulate_one_tnd_dataset <- function(task, calib, config = get_default_tnd_config()) {
  dt <- generate_covariates(
    n = task$n,
    scenario_id = task$scenario_id,
    include_u = task$u_strength > 0
  )

  x_v <- names(calib$coeffs$beta_v_x)
  lp_v <- calib$alpha_v +
    as.numeric(as.matrix(dt[, x_v, with = FALSE]) %*% calib$coeffs$beta_v_x) +
    task$u_strength * dt$U
  dt[, p_v := expit(lp_v)]
  dt[, V := rbinom(.N, size = 1, prob = p_v)]

  x_i1 <- names(calib$coeffs$beta_i1_x)
  lp_i1 <- calib$alpha_i1 +
    as.numeric(as.matrix(dt[, x_i1, with = FALSE]) %*% calib$coeffs$beta_i1_x) +
    calib$beta_v * V +
    task$u_strength * U
  dt[, p_i1_true := expit(lp_i1)]
  dt[, I1_true := rbinom(.N, size = 1, prob = p_i1_true)]

  x_i0 <- names(calib$coeffs$beta_i0_x)
  lp_i0 <- calib$alpha_i0 +
    as.numeric(as.matrix(dt[, x_i0, with = FALSE]) %*% calib$coeffs$beta_i0_x)
  dt[, p_i0_true := expit(lp_i0)]
  dt[, I0_true := rbinom(.N, size = 1, prob = p_i0_true)]

  dt[, symptom_stratum := fifelse(
    I1_true == 0 & I0_true == 0, "none",
    fifelse(I1_true == 1 & I0_true == 0, "target_only",
            fifelse(I1_true == 0 & I0_true == 1, "other_only", "both"))
  )]
  dt[, lp_s := calib$q_s[symptom_stratum] + calib$coeffs$beta_s_hsb * HSB + log(task$or_v_to_s) * V]
  dt[, S := rbinom(.N, size = 1, prob = expit(lp_s))]

  q_o <- calib$coeffs$q_o
  dt[, visit_stratum := fifelse(
    S == 0 & HSB == 0, "no_hsb_no_symptom",
    fifelse(S == 1 & HSB == 0, "no_hsb_symptom",
            fifelse(S == 0 & HSB == 1, "hsb_no_symptom", "hsb_symptom"))
  )]
  dt[, lp_o := q_o[visit_stratum] + log(task$or_v_to_o) * V]
  dt[, O := rbinom(.N, size = 1, prob = expit(lp_o))]

  dt[, test_positive := apply_diagnostic_misclassification(
    I1_true,
    sensitivity = task$sensitivity,
    specificity = task$specificity
  )]

  analytic <- copy(dt[S == 1 & O == 1])
  analytic[, case := test_positive]

  if (identical(task$control_definition, "other_virus_positive_only")) {
    analytic <- analytic[case == 1 | (case == 0 & I0_true == 1)]
  }

  list(
    analytic = analytic,
    calib = calib,
    sample_info = data.table(
      n_total = nrow(dt),
      n_analytic = nrow(analytic),
      observed_coverage = mean(dt$V),
      observed_baseline_risk = dt[V == 0, mean(I1_true)],
      observed_case_rate = if (nrow(analytic) == 0) NA_real_ else mean(analytic$case)
    )
  )
}
