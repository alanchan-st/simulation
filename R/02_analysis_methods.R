# Analysis methods and Monte Carlo performance summaries

safe_glm <- function(formula, data, weights = NULL) {
  if (is.null(weights)) {
    glm(formula, data = as.data.frame(data), family = binomial(),
        control = glm.control(maxit = 50, epsilon = 1e-8))
  } else {
    glm(formula, data = as.data.frame(data), family = binomial(), weights = weights,
        control = glm.control(maxit = 50, epsilon = 1e-8))
  }
}

safe_clogit <- function(formula, data) {
  survival::clogit(
    formula,
    data = as.data.frame(data),
    method = "exact",
    control = survival::coxph.control(iter.max = 50, eps = 1e-9)
  )
}

extract_glm_coefficient <- function(model, term = "V") {
  cf <- summary(model)$coefficients
  list(
    estimate = unname(cf[term, "Estimate"]),
    se = unname(cf[term, "Std. Error"]),
    p_value = unname(cf[term, "Pr(>|z|)"])
  )
}

extract_clogit_coefficient <- function(model, term = "V") {
  cf <- summary(model)$coefficients
  p_col <- grep("Pr", colnames(cf), value = TRUE)[1]
  list(
    estimate = unname(cf[term, "coef"]),
    se = unname(cf[term, "se(coef)"]),
    p_value = unname(cf[term, p_col])
  )
}

compute_standardized_marginal_or <- function(model, data) {
  d1 <- copy(data); d1[, V := 1]
  d0 <- copy(data); d0[, V := 0]

  p1 <- mean(predict(model, newdata = as.data.frame(d1), type = "response"))
  p0 <- mean(predict(model, newdata = as.data.frame(d0), type = "response"))
  odds(p1) / odds(p0)
}

make_formula <- function(outcome, exposure = NULL, covariates = character()) {
  rhs <- c(exposure, covariates)
  as.formula(sprintf("%s ~ %s", outcome, paste(rhs, collapse = " + ")))
}

fit_mlr <- function(dat, covariates, calib) {
  if (nrow(dat) < 30 || length(unique(dat$V)) < 2 || length(unique(dat$case)) < 2) {
    stop("Insufficient analytic variation for logistic regression")
  }

  frm <- make_formula("case", exposure = "V", covariates = covariates)
  fit <- safe_glm(frm, dat)
  cf <- extract_glm_coefficient(fit, "V")

  marginal_or <- compute_standardized_marginal_or(fit, dat)
  true <- compute_true_effects(dat, calib)

  rbindlist(list(
    data.table(
      estimand = "conditional_overall",
      estimate_log_or = cf$estimate,
      se = cf$se,
      p_value = cf$p_value,
      ci_low = cf$estimate - 1.96 * cf$se,
      ci_high = cf$estimate + 1.96 * cf$se,
      truth_log_or = true$true_conditional_log_or,
      truth_ve = true$true_conditional_ve,
      estimate_ve = ve_from_or(exp(cf$estimate)),
      n_used = nrow(dat),
      matched_retention = 1
    ),
    data.table(
      estimand = "marginal_overall",
      estimate_log_or = log(marginal_or),
      se = NA_real_,
      p_value = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      truth_log_or = true$true_marginal_log_or,
      truth_ve = true$true_marginal_ve,
      estimate_ve = ve_from_or(marginal_or),
      n_used = nrow(dat),
      matched_retention = 1
    )
  ), fill = TRUE)
}

is_exact_match_feasible <- function(dat, covariates, max_unique = 12L) {
  all(vapply(dat[, ..covariates], function(x) length(unique(x)) <= max_unique, logical(1)))
}

fit_matching_strategy <- function(dat, covariates, matching, post_model, calib, caliper_sd = 0.20) {
  if (nrow(dat) < 30 || length(unique(dat$V)) < 2 || length(unique(dat$case)) < 2) {
    stop("Insufficient analytic variation for matching")
  }

  work <- copy(dat)

  if (identical(matching, "exact")) {
    match_formula <- make_formula("V", covariates = covariates)
    matched_fit <- MatchIt::matchit(match_formula, data = as.data.frame(work), method = "exact")
  }

  if (identical(matching, "ps")) {
    match_formula <- make_formula("V", covariates = covariates)
    matched_fit <- MatchIt::matchit(
      match_formula,
      data = as.data.frame(work),
      method = "nearest",
      distance = "glm",
      ratio = 1L,
      replace = FALSE,
      caliper = caliper_sd,
      std.caliper = TRUE
    )
  }

  if (identical(matching, "drs_unexp")) {
    drs_formula <- make_formula("case", covariates = covariates)
    drs_fit <- safe_glm(drs_formula, work[V == 0])
    work[, drs := predict(drs_fit, newdata = as.data.frame(work), type = "response")]
    matched_fit <- MatchIt::matchit(
      V ~ 1,
      data = as.data.frame(work),
      method = "nearest",
      distance = work$drs,
      ratio = 1L,
      replace = FALSE,
      caliper = caliper_sd,
      std.caliper = TRUE
    )
  }

  if (identical(matching, "drs_full")) {
    drs_formula <- make_formula("case", exposure = "V", covariates = covariates)
    drs_fit <- safe_glm(drs_formula, work)
    work_unvaccinated <- copy(work); work_unvaccinated[, V := 0]
    work[, drs := predict(drs_fit, newdata = as.data.frame(work_unvaccinated), type = "response")]
    matched_fit <- MatchIt::matchit(
      V ~ 1,
      data = as.data.frame(work),
      method = "nearest",
      distance = work$drs,
      ratio = 1L,
      replace = FALSE,
      caliper = caliper_sd,
      std.caliper = TRUE
    )
  }

  matched <- data.table(MatchIt::match_data(matched_fit, data = as.data.frame(work)))
  matched[, subclass := as.factor(subclass)]

  if (nrow(matched) < 20 || length(unique(matched$V)) < 2 || length(unique(matched$case)) < 2) {
    stop("Too few observations after matching")
  }

  true <- compute_true_effects(matched, calib)
  retention <- nrow(matched) / nrow(work)

  if (identical(post_model, "glm")) {
    fit <- safe_glm(case ~ V, matched)
    cf <- extract_glm_coefficient(fit, "V")
    estimand <- "marginal_matched"
    truth_log_or <- true$true_marginal_log_or
    truth_ve <- true$true_marginal_ve
  } else {
    fit <- safe_clogit(case ~ V + strata(subclass), matched)
    cf <- extract_clogit_coefficient(fit, "V")
    estimand <- "conditional_matched"
    truth_log_or <- true$true_conditional_log_or
    truth_ve <- true$true_conditional_ve
  }

  data.table(
    estimand = estimand,
    estimate_log_or = cf$estimate,
    se = cf$se,
    p_value = cf$p_value,
    ci_low = cf$estimate - 1.96 * cf$se,
    ci_high = cf$estimate + 1.96 * cf$se,
    truth_log_or = truth_log_or,
    truth_ve = truth_ve,
    estimate_ve = ve_from_or(exp(cf$estimate)),
    n_used = nrow(matched),
    matched_retention = retention
  )
}

expected_estimands <- function(strategy_row) {
  if (identical(strategy_row$matching, "none")) {
    c("conditional_overall", "marginal_overall")
  } else if (identical(strategy_row$post_model, "glm")) {
    "marginal_matched"
  } else {
    "conditional_matched"
  }
}

failed_result <- function(estimands, message) {
  data.table(
    estimand = estimands,
    estimate_log_or = NA_real_,
    se = NA_real_,
    p_value = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_,
    truth_log_or = NA_real_,
    truth_ve = NA_real_,
    estimate_ve = NA_real_,
    n_used = NA_integer_,
    matched_retention = NA_real_,
    status = paste("failed:", message)
  )
}

run_all_strategies <- function(sim_obj, blueprint, config = get_default_tnd_config()) {
  dat <- sim_obj$analytic
  calib <- sim_obj$calib
  out <- vector("list", nrow(blueprint))

  for (i in seq_len(nrow(blueprint))) {
    b <- blueprint[i]
    covariates <- b$covariates[[1]]

    if (identical(b$matching, "exact") &&
        !is_exact_match_feasible(dat, covariates, config$exact_match_max_unique)) {
      next
    }

    ans <- tryCatch({
      if (identical(b$matching, "none")) {
        fit_mlr(dat, covariates, calib)
      } else {
        fit_matching_strategy(
          dat = dat,
          covariates = covariates,
          matching = b$matching,
          post_model = b$post_model,
          calib = calib,
          caliper_sd = config$caliper_sd
        )
      }
    }, error = function(e) {
      failed_result(expected_estimands(b), conditionMessage(e))
    })

    if (!"status" %in% names(ans)) ans[, status := "success"]
    ans[, c("strategy_id", "method_group", "method_label", "matching", "post_model", "cov_set") :=
          .(b$strategy_id, b$method_group, b$method_label, b$matching, b$post_model, b$cov_set)]
    out[[i]] <- ans
  }

  rbindlist(out, fill = TRUE)
}

mean_or_na <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

summarise_simulation_metrics <- function(result_dt) {
  group_cols <- c(
    "scenario_id", "covariate_type", "exposure_pattern", "outcome_pattern",
    "ve_target", "vaccination_coverage", "infection_risk_unvaccinated",
    "method_group", "method_label", "cov_set", "matching", "post_model", "estimand"
  )

  attempted <- result_dt[, .(
    n_attempted = .N,
    n_success = sum(status == "success" & is.finite(estimate_log_or) & is.finite(truth_log_or)),
    failure_rate = mean(status != "success")
  ), by = group_cols]

  ok <- copy(result_dt[status == "success" & is.finite(estimate_log_or) & is.finite(truth_log_or)])

  ok[, estimate_ve_pp := 100 * estimate_ve]
  ok[, truth_ve_pp := 100 * truth_ve]
  ok[, error_log_or := estimate_log_or - truth_log_or]
  ok[, error_ve_pp := estimate_ve_pp - truth_ve_pp]
  ok[, abs_error_ve_pp := abs(error_ve_pp)]

  metrics <- ok[, {
    cover <- ci_low <= truth_log_or & ci_high >= truth_log_or
    list(
      n_rep = .N,
      mean_estimate_log_or = mean(estimate_log_or),
      mean_truth_log_or = mean(truth_log_or),
      abs_bias_log_or = abs(mean(error_log_or)),
      rmse_log_or = sqrt(mean(error_log_or^2)),
      mean_estimate_ve_pp = mean(estimate_ve_pp),
      mean_truth_ve_pp = mean(truth_ve_pp),
      bias_ve_pp = mean(error_ve_pp),
      abs_bias_ve_pp = abs(mean(error_ve_pp)),
      rmse_ve_pp = sqrt(mean(error_ve_pp^2)),
      median_abs_error_ve_pp = median(abs_error_ve_pp),
      p90_abs_error_ve_pp = as.numeric(quantile(abs_error_ve_pp, 0.90)),
      emp_se = sd(estimate_log_or),
      avg_model_se = mean_or_na(se),
      coverage = mean_or_na(cover),
      power = mean_or_na(p_value < 0.05),
      avg_retention = mean(matched_retention)
    )
  }, by = group_cols]

  merge(attempted, metrics, by = group_cols, all.x = TRUE, all.y = TRUE)[
    order(scenario_id, ve_target, vaccination_coverage, infection_risk_unvaccinated,
          method_label, cov_set, estimand)
  ]
}
