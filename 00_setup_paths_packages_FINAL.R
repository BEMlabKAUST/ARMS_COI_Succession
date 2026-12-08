
library(tidyverse)
library(phyloseq)
library(vegan)
library(conflicted)

conflicts_prefer(
  dplyr::select,
  dplyr::lag,
  dplyr::filter,
  dplyr::rename
)


## paths ####

project_root <- getwd()

plots_dir <- file.path(project_root, "plots")
supp_dir <- file.path(project_root, "SuppTables")
backup_dir <- file.path(project_root, "Backup")
output_dir <- file.path(project_root, "output")
env_dir <- file.path(backup_dir, "env")


## output folders ####

walk(c(plots_dir, file.path(plots_dir, "FracDiversity"), supp_dir, output_dir, env_dir), dir.create, recursive = TRUE, showWarnings = FALSE)


## save environment ####

save_env <- function(prefix = "SCRIPT_ENVIRONMENT(ECOLOGY_SUCCESSION_PAPER)") {
  stamp <- format(Sys.Date(), "%d-%m-%y")
  out <- file.path(env_dir, paste0(prefix, "_", stamp, ".RData"))
  save.image(file = out)
  invisible(out)
}
