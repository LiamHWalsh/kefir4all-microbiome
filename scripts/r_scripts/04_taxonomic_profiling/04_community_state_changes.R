# How often Kefir4All household samples were dominated by a species other than the one that
# dominated the T0 starter grain, by kefir type and compartment (grain or liquid). Community
# states are defined by each sample's most abundant species, as in 04_community_types.R
# (data/04_metacache_dominating_species.csv). Reported in the Abstract and Discussion.
#
# Inputs (data/): 04_metacache_dominating_species.csv, kefir4all_sample_metadata_v2.csv
# Outputs (output_reviewed/04_taxonomic_profiling/):
#   community_state_changes_samples.csv       household samples per dominant species
#   community_state_changes_participants.csv  participants whose samples were dominated by a
#                                             species other than the starter-grain species

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
DATA_DIR <- here::here("data")
OUT_DIR <- here::here("output_reviewed", "04_taxonomic_profiling")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

KEFIR <- c("MG" = "Milk kefir", "ML" = "Milk kefir", "WG" = "Water kefir", "WL" = "Water kefir")
COMPARTMENT <- c("MG" = "Grain", "ML" = "Liquid", "WG" = "Grain", "WL" = "Liquid")

strip_id <- function(x) sub("_host_removed_R.\\.fastq\\.gz$", "", basename(x))

samples <- read_csv(file.path(DATA_DIR, "kefir4all_sample_metadata_v2.csv"),
                    show_col_types = FALSE) |>
  filter(data_source == "This study", `kefir type` %in% names(KEFIR)) |>
  mutate(sample_id = strip_id(merge_column)) |>
  distinct(sample_id, .keep_all = TRUE) |>
  select(sample_id, Sample, Stage, `kefir type`)

# The table repeats rows for some samples; keep one row per sample. Samples where several
# species tie for the highest relative abundance have no single dominant species (for
# example, a profile with very few classified reads) and are excluded from the counts.
dominant <- read_csv(file.path(DATA_DIR, "04_metacache_dominating_species.csv"),
                     show_col_types = FALSE) |>
  filter(data_source == "This study") |>
  mutate(sample_id = strip_id(sample_id)) |>
  distinct(sample_id, species, relative_abundance)
ties <- count(dominant, sample_id, name = "n_species") |> filter(n_species > 1)
message("Samples excluded with no single dominant species: ",
        if (nrow(ties) == 0) "none" else
          paste0(ties$sample_id, " (", ties$n_species, " tied species)", collapse = ", "))

dominant <- dominant |>
  filter(!sample_id %in% ties$sample_id) |>
  inner_join(samples, by = "sample_id", relationship = "one-to-one") |>
  mutate(kefir = KEFIR[`kefir type`], compartment = COMPARTMENT[`kefir type`])
message("Kefir4All samples with a dominant species: ", nrow(dominant))

# Starter species: the species dominating the T0 grain samples of each kefir type.
starter <- dominant |>
  filter(Stage == "T0", compartment == "Grain") |>
  distinct(kefir, starter_species = species)
if (any(duplicated(starter$kefir))) {
  stop("T0 grains of one kefir type are dominated by more than one species: ",
       paste(starter$kefir, starter$starter_species, collapse = "; "))
}
print(starter)

household <- dominant |>
  filter(grepl("^ID[0-9]+$", Sample)) |>
  inner_join(starter, by = "kefir", relationship = "many-to-one") |>
  mutate(starter_dominated = species == starter_species)

sample_counts <- household |>
  count(kefir, compartment, species, starter_dominated, name = "n_samples") |>
  group_by(kefir, compartment) |>
  mutate(total_samples = sum(n_samples)) |>
  ungroup() |>
  arrange(kefir, compartment, desc(n_samples))

participant_counts <- household |>
  group_by(kefir, compartment, Sample) |>
  summarise(any_other_species = any(!starter_dominated), .groups = "drop") |>
  group_by(kefir, compartment) |>
  summarise(n_participants = n(),
            n_with_other_dominant_species = sum(any_other_species), .groups = "drop")

write_csv(sample_counts, file.path(OUT_DIR, "community_state_changes_samples.csv"))
write_csv(participant_counts, file.path(OUT_DIR, "community_state_changes_participants.csv"))
print(sample_counts |> group_by(kefir, compartment) |> slice_head(n = 5), n = Inf)
print(participant_counts)
