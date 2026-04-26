source("R/03_run_main_simulation.R")
source_core_scripts(".")
source("R/04_run_sensitivity_simulation.R")

config <- get_default_tnd_config()
config$reps <- 500L

blueprint <- build_strategy_blueprint()

sensitivity_summary <- run_sensitivity_simulation(
  config = config,
  blueprint = blueprint,
  base_grid = build_sensitivity_base_grid(config),
  save_prefix = "tnd_sensitivity"
)
