# Counts of Kefir4All metagenomes with a MetaCache species profile, as reported in the
# Abstract and Results. Samples are split into household samples (participant IDs, wk01-wk21),
# T0 laboratory samples (the common-source starter grains and liquids) and controls
# (laboratory medium controls and the extraction control), and counted by kefir type and
# compartment. Household participants contributing sequenced samples are also counted.
#
# Inputs (data/): kefir4all_sample_metadata_v2.csv, 04_metacache_total_species_profile_v2.csv
# Output: output_reviewed/04_taxonomic_profiling/kefir4all_sample_counts.csv

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
DATA_DIR <- here::here("data")
OUT_DIR <- here::here("output_reviewed", "04_taxonomic_profiling")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

KEFIR_TYPES <- c("MG" = "Milk kefir grain", "ML" = "Milk kefir liquid",
                 "WG" = "Water kefir grain", "WL" = "Water kefir liquid")

strip_id <- function(x) sub("_host_removed_R.\\.fastq\\.gz$", "", basename(x))

profiled <- read_csv(file.path(DATA_DIR, "04_metacache_total_species_profile_v2.csv"),
                     show_col_types = FALSE, col_select = "sample_id") |>
  mutate(sample_id = strip_id(sample_id)) |>
  distinct(sample_id)

samples <- read_csv(file.path(DATA_DIR, "kefir4all_sample_metadata_v2.csv"),
                    show_col_types = FALSE) |>
  filter(data_source == "This study") |>
  mutate(sample_id = strip_id(merge_column)) |>
  distinct(sample_id, .keep_all = TRUE) |>
  filter(sample_id %in% profiled$sample_id)
message("Kefir4All samples with a species profile: ", nrow(samples))

# Household samples carry participant IDs (ID001...). The water kefir medium control is
# recorded with kefir type WL but Sample "Medium control", so it is classed as a control,
# matching its exclusion from Figure 2.
classified <- samples |>
  mutate(group = case_when(
    grepl("^ID[0-9]+$", Sample) ~ "Household (wk01-wk21)",
    Sample %in% c("Medium control", "EC") |
      `kefir type` %in% c("Medium control", "Extraction control") ~ "Control",
    Stage == "T0" ~ "T0 laboratory",
    .default = NA_character_
  ))
unclassified <- filter(classified, is.na(group))
if (nrow(unclassified) > 0) {
  stop("Samples not assigned to a group: ", paste(unclassified$sample_id, collapse = ", "))
}

counts <- classified |>
  mutate(sample_type = coalesce(KEFIR_TYPES[`kefir type`], `kefir type`)) |>
  count(group, sample_type, name = "n_samples")
participants <- classified |>
  filter(group == "Household (wk01-wk21)") |>
  mutate(kefir = if_else(`kefir type` %in% c("MG", "ML"), "Milk kefir", "Water kefir")) |>
  group_by(group = "Household participants", sample_type = kefir) |>
  summarise(n_samples = n_distinct(Sample), .groups = "drop")

totals <- counts |>
  group_by(group) |>
  summarise(sample_type = "All", n_samples = sum(n_samples), .groups = "drop")

sample_counts <- bind_rows(counts, totals, participants) |>
  arrange(group, sample_type)
write_csv(sample_counts, file.path(OUT_DIR, "kefir4all_sample_counts.csv"))
print(sample_counts, n = Inf)
