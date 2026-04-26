# Main Monte Carlo simulation runner

source_core_scripts <- function(root = ".") {
  source(file.path(root, "R", "00_settings.R"))
  source(file.path(root, "R", "01_data_generation.R"))
  source(file.path(root, "R", "02_analysis_methods.R"))
}

run_one_simulation_task <- function(task_id, task_grid, config, blueprint) {
  task <- task_grid[task_id]
  set.seed(config$seed + task_id)
  calib <- calibrate_task(task, config)

  rep_results <- vector("list", config$reps)

  for (rep_id in seq_len(config$reps)) {
    set.seed(config$seed + task_id * 100000L + rep_id)

    sim <- simulate_one_tnd_dataset(task, calib, config)
    res <- run_all_strategies(sim, blueprint, config)

    res[, `:=`(
      rep_id = rep_id,
      scenario_id = task$scenario_id,
      covariate_type = task$covariate_type,
      exposure_pattern = task$exposure_pattern,
      outcome_pattern = task$outcome_pattern,
      ve_target = task$ve_target,
      vaccination_coverage = task$vaccination_coverage,
      infection_risk_unvaccinated = task$infection_risk_unvaccinated,
      sensitivity = task$sensitivity,
      specificity = task$specificity,
      or_v_to_s = task$or_v_to_s,
      or_v_to_o = task$or_v_to_o,
      shared_i0_strength = task$shared_i0_strength,
      u_strength = task$u_strength,
      control_definition = task$control_definition,
      n_total = sim$sample_info$n_total,
      n_analytic = sim$sample_info$n_analytic,
      observed_coverage = sim$sample_info$observed_coverage,
      observed_baseline_risk = sim$sample_info$observed_baseline_risk,
      observed_case_rate = sim$sample_info$observed_case_rate
    )]

    rep_results[[rep_id]] <- res
  }

  raw <- rbindlist(rep_results, fill = TRUE)
  list(raw = raw, summary = summarise_simulation_metrics(raw))
}

run_main_simulation <- function(config = get_default_tnd_config(),
                                blueprint = build_strategy_blueprint(),
                                task_grid = build_main_task_grid(config),
                                save_prefix = "main") {
  dir.create(config$outdir, showWarnings = FALSE, recursive = TRUE)

  summaries <- vector("list", nrow(task_grid))

  for (task_id in seq_len(nrow(task_grid))) {
    message(sprintf("Running task %d/%d", task_id, nrow(task_grid)))
    task_result <- run_one_simulation_task(task_id, task_grid, config, blueprint)
    summaries[[task_id]] <- task_result$summary
  }

  summary_all <- rbindlist(summaries, fill = TRUE)

  saveRDS(summary_all, file.path(config$outdir, sprintf("%s_summary_results.rds", save_prefix)))
  fwrite(summary_all, file.path(config$outdir, sprintf("%s_summary_results.csv", save_prefix)))

  invisible(summary_all)
}
