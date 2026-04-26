# Sensitivity-analysis runner

apply_task_overrides <- function(task_grid, overrides) {
  grid <- copy(task_grid)
  for (nm in names(overrides)) grid[, (nm) := overrides[[nm]]]
  grid[]
}

apply_config_overrides <- function(config, overrides) {
  for (nm in names(overrides)) config[[nm]] <- overrides[[nm]]
  config
}

get_sensitivity_specifications <- function() {
  list(
    list(
      sensitivity_name = "Baseline",
      sensitivity_level = "Baseline",
      task_overrides = list(),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Diagnostic misclassification",
      sensitivity_level = "Mild misclassification",
      task_overrides = list(sensitivity = 0.95, specificity = 0.99),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Diagnostic misclassification",
      sensitivity_level = "Moderate misclassification",
      task_overrides = list(sensitivity = 0.90, specificity = 0.97),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Vaccine affects inclusion",
      sensitivity_level = "Affects symptoms only",
      task_overrides = list(or_v_to_s = 0.85, or_v_to_o = 1.00),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Vaccine affects inclusion",
      sensitivity_level = "Affects visits only",
      task_overrides = list(or_v_to_s = 1.00, or_v_to_o = 0.90),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Vaccine affects inclusion",
      sensitivity_level = "Affects symptoms and visits",
      task_overrides = list(or_v_to_s = 0.85, or_v_to_o = 0.90),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Shared risk structure",
      sensitivity_level = "Moderate shared risk",
      task_overrides = list(shared_i0_strength = 0.40),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Shared risk structure",
      sensitivity_level = "Stronger shared risk",
      task_overrides = list(shared_i0_strength = 0.80),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Unmeasured confounding",
      sensitivity_level = "Moderate unmeasured confounding",
      task_overrides = list(u_strength = 0.40),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Unmeasured confounding",
      sensitivity_level = "Stronger unmeasured confounding",
      task_overrides = list(u_strength = 0.80),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Restrictive controls",
      sensitivity_level = "Other-virus-positive controls only",
      task_overrides = list(control_definition = "other_virus_positive_only"),
      config_overrides = list()
    ),
    list(
      sensitivity_name = "Caliper width",
      sensitivity_level = "Caliper 0.10 SD",
      task_overrides = list(),
      config_overrides = list(caliper_sd = 0.10)
    ),
    list(
      sensitivity_name = "Caliper width",
      sensitivity_level = "Caliper 0.30 SD",
      task_overrides = list(),
      config_overrides = list(caliper_sd = 0.30)
    )
  )
}

run_sensitivity_simulation <- function(config = get_default_tnd_config(),
                                       blueprint = build_strategy_blueprint(),
                                       base_grid = build_sensitivity_base_grid(config),
                                       save_prefix = "sensitivity") {
  dir.create(config$outdir, showWarnings = FALSE, recursive = TRUE)

  specs <- get_sensitivity_specifications()
  all_summaries <- vector("list", length(specs))

  for (s in seq_along(specs)) {
    spec <- specs[[s]]
    message(sprintf("Running sensitivity set %d/%d: %s - %s",
                    s, length(specs), spec$sensitivity_name, spec$sensitivity_level))

    config_s <- apply_config_overrides(config, spec$config_overrides)
    grid_s <- apply_task_overrides(base_grid, spec$task_overrides)

    summaries_s <- vector("list", nrow(grid_s))
    for (task_id in seq_len(nrow(grid_s))) {
      task_result <- run_one_simulation_task(task_id, grid_s, config_s, blueprint)
      summaries_s[[task_id]] <- task_result$summary
    }

    summary_s <- rbindlist(summaries_s, fill = TRUE)
    summary_s[, `:=`(
      sensitivity_name = spec$sensitivity_name,
      sensitivity_level = spec$sensitivity_level,
      caliper_sd = config_s$caliper_sd
    )]

    all_summaries[[s]] <- summary_s
  }

  sensitivity_all <- rbindlist(all_summaries, fill = TRUE)

  saveRDS(sensitivity_all, file.path(config$outdir, sprintf("%s_summary_results.rds", save_prefix)))
  fwrite(sensitivity_all, file.path(config$outdir, sprintf("%s_summary_results.csv", save_prefix)))

  invisible(sensitivity_all)
}
