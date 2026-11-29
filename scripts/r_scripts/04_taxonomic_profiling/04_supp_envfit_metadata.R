# EnvFit of individual fermentation parameters against Kefir4All community composition
# (Supplementary Result S4). For each kefir type and each parameter in turn, samples with
# a recorded value are ordinated by unconstrained Bray-Curtis principal coordinates
# (vegan::capscale) and the parameter is fitted with vegan::envfit (999 permutations).
#
# Inputs (data/): 04_metacache_total_species_profile_v2.csv, kefir4all_sample_metadata_v2.csv,
#   file_names_survey_responses_{mk,wk}.xlsx, 04_metacache_dominating_species.csv
# Private input (data/private/): Citizen Scientist metadata_v8.csv (fermenter category)
# Pet ownership and other home fermentation come from a separate online survey that is not
# in this repository, so they are not included.
# Outputs (output_reviewed/04_taxonomic_profiling/):
#   Supplementary_Table_envfit_metadata.csv       EnvFit results per kefir type and parameter
#   Supplementary_Table_envfit_fermenter_counts.csv  sequenced samples and participants per
#                                                    fermentation-frequency group
#   envfit_metadata_sessionInfo.txt               R and package versions

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(tibble)
  library(vegan)
})

if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
DATA_DIR <- here::here("data")
OUT_DIR <- here::here("output_reviewed", "04_taxonomic_profiling")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
PARTICIPANT_METADATA <- file.path(DATA_DIR, "private", "Citizen Scientist metadata_v8.csv")
if (!file.exists(PARTICIPANT_METADATA)) {
  stop("Private participant metadata not found: ", PARTICIPANT_METADATA)
}

N_PERMUTATIONS <- 999
SEED <- 42
NUMERIC_VARS <- c("pH", "Room_temperature", "previous_weightofgrains", "grains_weight",
                  "Liquid_volume", "total_fermentation_response_frequency")
VARIABLES <- c(
  "kefir type" = "Sample type (grain or liquid)",
  "Stage" = "Sampling visit",
  "grain_community_type" = "Grain community type",
  "category_confirmed" = "Substrate",
  "fermenter_category" = "Fermentation frequency (regular, occasional, rare)",
  "total_fermentation_response_frequency" = "Number of fermentation survey responses",
  "observations" = "Appearance of the ferment",
  "water_type" = "Water type",
  "pH" = "pH",
  "Room_temperature" = "Room temperature",
  "previous_weightofgrains" = "Grain weight (previous fermentation)",
  "grains_weight" = "Grain weight",
  "Liquid_volume" = "Liquid volume"
)

strip_id <- function(x) sub("_host_removed_R.\\.fastq\\.gz$", "", basename(x))

# ---- Species profiles (one row per sample) ----------------------------------------
species <- read_csv(file.path(DATA_DIR, "04_metacache_total_species_profile_v2.csv"),
                    show_col_types = FALSE) |>
  mutate(sample_id = strip_id(sample_id)) |>
  distinct(sample_id, .keep_all = TRUE)
species[is.na(species)] <- 0  # missing species abundances in the MetaCache profile are absences

# ---- Sample metadata -----------------------------------------------------------------
samples <- read_csv(file.path(DATA_DIR, "kefir4all_sample_metadata_v2.csv"), show_col_types = FALSE) |>
  mutate(merge_column = strip_id(merge_column)) |>
  distinct(merge_column, .keep_all = TRUE) |>
  filter(`kefir type` %in% c("MG", "ML", "WG", "WL")) |>
  select(merge_column, Sample, Stage, `kefir type`)

surveys <- bind_rows(
  read_excel(file.path(DATA_DIR, "file_names_survey_responses_mk.xlsx")),
  read_excel(file.path(DATA_DIR, "file_names_survey_responses_wk.xlsx"))
) |>
  mutate(merge_column = strip_id(merge_column),
         across(any_of(c("category_confirmed", "observations", "water_type")), as.character),
         across(any_of(NUMERIC_VARS), ~ suppressWarnings(as.numeric(.x)))) |>
  select(merge_column, any_of(c("category_confirmed", "observations", "water_type", NUMERIC_VARS))) |>
  distinct(merge_column, .keep_all = TRUE)

participants <- read_csv(PARTICIPANT_METADATA, show_col_types = FALSE) |>
  # Participant IDs are unpadded here (ID54); the sample metadata uses ID054.
  transmute(Sample = sprintf("ID%03d", as.integer(sub("^ID", "", ID))),
            fermenter_category = category) |>
  distinct(Sample, .keep_all = TRUE)

# Grain community type: dominant species of the participant's grain at the same visit.
dominant <- read_csv(file.path(DATA_DIR, "04_metacache_dominating_species.csv"),
                     show_col_types = FALSE) |>
  mutate(sample_id = strip_id(sample_id)) |>
  select(sample_id, species) |>
  inner_join(samples, by = c("sample_id" = "merge_column"), relationship = "many-to-one") |>
  filter(`kefir type` %in% c("MG", "WG")) |>
  transmute(Sample, Stage, grain_community_type = species) |>
  distinct(Sample, Stage, .keep_all = TRUE)

metadata <- samples |>
  left_join(surveys, by = "merge_column", relationship = "one-to-one") |>
  left_join(participants, by = "Sample", relationship = "many-to-one") |>
  left_join(dominant, by = c("Sample", "Stage"), relationship = "many-to-one")
message("Samples with metadata: ", nrow(metadata))

# Substrate should be constant within a participant; report any participant with more than one.
switchers <- metadata |>
  filter(!is.na(category_confirmed)) |>
  group_by(Sample) |>
  summarise(n_substrates = n_distinct(category_confirmed), .groups = "drop") |>
  filter(n_substrates > 1)
message("Participants recorded with more than one substrate: ", nrow(switchers))

# Samples and participants per fermentation-frequency group, restricted to sequenced samples.
# These group sizes determine how much the frequency tests can resolve. Samples without a
# participant category are counted as "Not recorded".
fermenter_counts <- metadata |>
  filter(merge_column %in% species$sample_id) |>
  mutate(kefir_type = if_else(`kefir type` %in% c("MG", "ML"), "Milk kefir", "Water kefir"),
         fermenter_category = coalesce(fermenter_category, "Not recorded")) |>
  group_by(kefir_type, fermenter_category) |>
  summarise(n_samples = n(), n_participants = n_distinct(Sample), .groups = "drop") |>
  arrange(kefir_type, fermenter_category)
write_csv(fermenter_counts, file.path(OUT_DIR, "Supplementary_Table_envfit_fermenter_counts.csv"))
print(fermenter_counts, n = Inf)

# ---- EnvFit per kefir type and parameter --------------------------------------------
results <- list()
for (kefir in c("Milk kefir", "Water kefir")) {
  codes <- if (kefir == "Milk kefir") c("MG", "ML") else c("WG", "WL")
  for (variable in names(VARIABLES)) {
    if (kefir == "Milk kefir" && variable == "water_type") next
    covariate <- metadata |>
      filter(`kefir type` %in% codes) |>
      select(merge_column, value = all_of(variable)) |>
      filter(!is.na(value), value != "NA") |>
      filter(merge_column %in% species$sample_id)
    if (length(unique(covariate$value)) < 2) next
    profile <- species |>
      filter(sample_id %in% covariate$merge_column) |>
      column_to_rownames("sample_id")
    profile <- profile[covariate$merge_column, , drop = FALSE]
    if (!variable %in% NUMERIC_VARS) covariate$value <- factor(covariate$value)

    ord <- capscale(profile ~ 1, distance = "bray")
    set.seed(SEED)
    fit <- envfit(ord ~ value, data = covariate, permutations = N_PERMUTATIONS)
    is_factor <- !is.null(fit$factors)
    results[[length(results) + 1]] <- tibble(
      kefir_type = kefir,
      parameter = VARIABLES[[variable]],
      n_samples = nrow(covariate),
      r_squared = if (is_factor) unname(fit$factors$r) else unname(fit$vectors$r),
      p_value = if (is_factor) unname(fit$factors$pvals) else unname(fit$vectors$pvals)
    )
  }
}

envfit_table <- bind_rows(results) |>
  mutate(r_squared = round(r_squared, 3)) |>
  arrange(kefir_type, p_value)

# ---- Participant-level test for participant-level parameters ---------------------------
# Substrate, fermentation frequency and survey count are fixed per participant, so samples
# from one household are not independent. Each participant's samples are averaged and the
# parameter is fitted across participants, with the participant as the unit of permutation.
PARTICIPANT_VARS <- c("category_confirmed", "fermenter_category", "total_fermentation_response_frequency")
participant_results <- list()
for (kefir in c("Milk kefir", "Water kefir")) {
  codes <- if (kefir == "Milk kefir") c("MG", "ML") else c("WG", "WL")
  for (variable in PARTICIPANT_VARS) {
    per_sample <- metadata |>
      filter(`kefir type` %in% codes, merge_column %in% species$sample_id, !is.na(Sample)) |>
      select(merge_column, Sample, value = all_of(variable)) |>
      filter(!is.na(value), value != "NA")
    covariate <- per_sample |>
      group_by(Sample) |>
      summarise(value = if (is.numeric(value)) mean(value) else first(value), .groups = "drop")
    if (length(unique(covariate$value)) < 2) next
    profile <- species |>
      filter(sample_id %in% per_sample$merge_column) |>
      left_join(select(per_sample, merge_column, Sample), by = c("sample_id" = "merge_column"),
                relationship = "one-to-one") |>
      select(-sample_id) |>
      group_by(Sample) |>
      summarise(across(everything(), mean), .groups = "drop") |>
      column_to_rownames("Sample")
    profile <- profile[covariate$Sample, , drop = FALSE]
    if (!variable %in% NUMERIC_VARS) covariate$value <- factor(covariate$value)
    ord <- capscale(profile ~ 1, distance = "bray")
    set.seed(SEED)
    fit <- envfit(ord ~ value, data = covariate, permutations = N_PERMUTATIONS)
    is_factor <- !is.null(fit$factors)
    participant_results[[length(participant_results) + 1]] <- tibble(
      kefir_type = kefir,
      parameter = VARIABLES[[variable]],
      n_participants = nrow(covariate),
      participant_r_squared = round(if (is_factor) unname(fit$factors$r) else unname(fit$vectors$r), 3),
      participant_p_value = if (is_factor) unname(fit$factors$pvals) else unname(fit$vectors$pvals)
    )
  }
}
participant_table <- bind_rows(participant_results)
envfit_table <- envfit_table |>
  left_join(participant_table, by = c("kefir_type", "parameter"), relationship = "one-to-one")
write_csv(envfit_table, file.path(OUT_DIR, "Supplementary_Table_envfit_metadata.csv"))
print(envfit_table, n = Inf)

# R and package versions used for these results (vegan version is reported in the Methods).
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "envfit_metadata_sessionInfo.txt"))
