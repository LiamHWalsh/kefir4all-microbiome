# ==============================================================================
# taxonomic_diversity_bayesian_v1.R -- Bayesian test of whether taxonomic
# (MetaCache species) Shannon diversity differs between household-fermented
# and laboratory-controlled milk liquid (ML) samples (Figure 5 Panel B).
#
# 04_environmental_microbes_v2.R tests the same comparison with
# ggbetweenstats. This script rebuilds the per-sample Shannon values from the
# same inputs and fits a Bayesian model, reporting the posterior difference and
# P(direction). ML only: the water kefir comparison dataset is not merged in,
# so there is no laboratory-controlled WL group.
#
# Requires brms and a Stan backend (cmdstanr + CmdStan), provided by the
# kefir4all:4.4.2-brms image (docker/Dockerfile.brms), not the slim image.
# ==============================================================================

find_root <- function() {
  args <- commandArgs(FALSE)
  script <- sub("^--file=", "", args[grepl("^--file=", args)])
  starts <- c(Sys.getenv("KEFIR4ALL_ROOT"),
              if (requireNamespace("here", quietly = TRUE))
                suppressMessages(tryCatch(here::here(), error = function(e) NA_character_)) else NA_character_,
              if (length(script)) dirname(script[1]) else NA_character_, getwd())
  for (start in starts[nzchar(starts) & !is.na(starts)]) {
    for (p in c(start, file.path(start, "kefir4all_review_history"))) {
      if (file.exists(file.path(p, "data", "kefir4all_sample_metadata_v2.csv")))
        return(normalizePath(p, winslash = "/"))
    }
  }
  stop("Cannot locate data root. Set KEFIR4ALL_ROOT to the review-history root.")
}

if (!requireNamespace("brms", quietly = TRUE))
  stop("Install brms (and a Stan backend, e.g. cmdstanr) to run this script -- ",
       "see docker/Dockerfile.brms, which builds kefir4all:4.4.2-brms with both.")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(vegan)
})

ROOT <- find_root()
TAXONOMY_SEED <- 20261107L

#' Per-sample taxonomic Shannon diversity for ML samples with a known kefir
#' type, as in Figure 5 Panel B. Reports the row count at each step.
load_taxonomic_diversity <- function(root) {
  mc_raw <- read_csv(file.path(root, "data", "04_metacache_total_species_profile_v2.csv"), show_col_types = FALSE)
  mc_raw$sample_id <- sub("^.*/", "", mc_raw$sample_id)
  mc_raw <- mc_raw[mc_raw$sample_id != "TG_EC_S72", ]

  kefir4all_metadata <- read_csv(file.path(root, "data", "kefir4all_sample_metadata_v2.csv"), show_col_types = FALSE) |>
    mutate(merge_column = gsub("_host_removed_R..fastq.gz", "", merge_column)) |>
    filter(!duplicated(merge_column))

  num_block <- suppressWarnings(mc_raw[, -1])
  num_block[] <- lapply(num_block, function(x) suppressWarnings(as.numeric(x)))
  num_block[is.na(num_block)] <- 0

  global_mk_metadata <- read_csv(file.path(root, "data", "global_milk_kefir_metadata_v1.csv"), show_col_types = FALSE)
  total_metadata <- bind_rows(
    dplyr::select(kefir4all_metadata, data_source, merge_column, `kefir type`),
    dplyr::select(global_mk_metadata, data_source, merge_column, `kefir type`))
  stopifnot("total_metadata has duplicate merge_column values -- Kefir4All and global datasets overlap" =
              !anyDuplicated(total_metadata$merge_column))

  alpha_mat <- as.matrix(num_block)
  rownames(alpha_mat) <- mc_raw$sample_id
  keep <- rowSums(alpha_mat) > 0
  alpha_mat <- alpha_mat[keep, , drop = FALSE]
  message("Taxonomic samples before metadata merge: ", nrow(alpha_mat))

  shannon <- diversity(alpha_mat)
  alpha_df <- data.frame(site = names(shannon), shannon = as.numeric(shannon))
  alpha_df <- left_join(alpha_df, total_metadata, by = c("site" = "merge_column"), relationship = "many-to-one")

  # Samples without metadata are set to kefir type ML and data source
  # Walsh et al 2023, as in Figure 5 Panel B.
  alpha_df$`kefir type`[is.na(alpha_df$`kefir type`)] <- "ML"
  alpha_df$data_source[is.na(alpha_df$`kefir type`)] <- "Walsh et al 2023"
  alpha_df <- alpha_df[!(alpha_df$site %in%
    total_metadata$merge_column[total_metadata$`kefir type` %in% c("Extraction control", "Medium control")]), ]
  alpha_df$data_source[is.na(alpha_df$data_source)] <- "Walsh et al 2023"
  message("Taxonomic samples with a known kefir type: ", nrow(alpha_df))

  alpha_df$conditions <- "Household conditions"
  alpha_df$conditions[alpha_df$data_source %in% c("Walsh et al 2023", "Mortensen et al 2023")] <- "Laboratory controlled"

  # Keep ML samples only (all WL samples are household conditions).
  alpha_df <- alpha_df[alpha_df$`kefir type` == "ML", ]
  message("Taxonomic samples restricted to ML (matching Figure 5 Panel B's scope -- no WL ",
          "laboratory-controlled group exists in that panel's own data): ", nrow(alpha_df))

  alpha_df
}

#' Bayesian between-groups model for one kefir type (independent samples):
#' shannon ~ conditions with brms default priors. Returns the posterior mean,
#' 95% interval, P(increase) and P(decrease) for household minus laboratory.
fit_bayesian_diversity <- function(d) {
  d$conditions <- factor(d$conditions, levels = c("Laboratory controlled", "Household conditions"))
  fit <- brms::brm(shannon ~ conditions, data = d,
                    chains = 4, iter = 4000, seed = TAXONOMY_SEED, refresh = 0, silent = 2)
  draws <- brms::as_draws_df(fit)
  delta <- draws[["b_conditionsHouseholdconditions"]]
  list(estimate = mean(delta), ci_low = unname(stats::quantile(delta, 0.025)),
       ci_high = unname(stats::quantile(delta, 0.975)),
       p_increase = mean(delta > 0), p_decrease = mean(delta < 0))
}

run_taxonomic_diversity <- function() {
  root <- ROOT
  parent <- file.path(root, "output", "04_taxonomic_profiling", "taxonomic_diversity_bayesian_v1")
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  out <- tempfile(paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = parent)
  dir.create(out)
  message("Output: ", out)
  set.seed(TAXONOMY_SEED)

  d <- load_taxonomic_diversity(root)
  write.csv(d, file.path(out, "taxonomic_diversity_data.csv"), row.names = FALSE)

  bayes <- fit_bayesian_diversity(d)
  results <- data.frame(type = "ML", n = nrow(d), estimate = bayes$estimate,
                         ci_low = bayes$ci_low, ci_high = bayes$ci_high,
                         p_increase = bayes$p_increase, p_decrease = bayes$p_decrease)
  write.csv(results, file.path(out, "taxonomic_diversity_bayesian_tests.csv"), row.names = FALSE)

  print(results, row.names = FALSE)
  invisible(list(output = out, data = d, results = results))
}

if (isTRUE(getOption("taxonomic_diversity_bayesian_v1.run", TRUE))) run_taxonomic_diversity()
