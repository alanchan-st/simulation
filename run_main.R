source("R/03_run_main_simulation.R")
source_core_scripts(".")

config <- get_default_tnd_config()
blueprint <- build_strategy_blueprint()

main_summary <- run_main_simulation(
  config = config,
  blueprint = blueprint,
  task_grid = build_main_task_grid(config),
  save_prefix = "tnd_main"
)
