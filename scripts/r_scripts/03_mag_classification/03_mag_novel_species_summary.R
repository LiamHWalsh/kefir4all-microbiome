# Set the working directory to the project root before here() loads, because here()
# fixes its root at load time and RStudio Server resets the cwd to $HOME.
# Does nothing where neither directory exists.
for (.proj in c("/home/rstudio/kefir4all", "/workspaces/kefir4all_review_history")) {



  if (dir.exists(file.path(.proj, "scripts")) && getwd() != .proj) { setwd(.proj); break }
}

# 03_mag_novel_species_summary.R ------------------------------------------
# Pipeline step 3 -- MAG classification
# Results section: 3.1 (unclassified fraction paragraph)
#
# Summarises Kefir4All MAGs classified to genus but not species (putatively
# novel species), mainly at T0.
#
#   Water kefir T0 liquid:
#     - number of participants with novel-species MAGs
#     - genera, completeness and contamination ranges
#     - novel-species MAGs of the same genera at each stage
#
#   Milk kefir T0:
#     - novel-species MAGs by genus and sample type, with closest-placement ANI
#     - species of the T0 grain MAGs
#
# Input:
#   data/mag_metadata_v3.csv.gz   GTDB taxonomy + CheckM quality per MAG
#
# Outputs (written to output/03_mag_classification/; copied by hand to
# resubmission/v2/supplmentary/):
#   Supplementary_Table_S2_water_kefir_novel_species.tsv  — Supp Table S2 (water kefir)
#   Supplementary_Table_S2_milk_kefir_novel_species.tsv   — Supp Table S2 (milk kefir)
#   Supplementary_Table_S2_novel_species_persistence.tsv  — Supp Table S2 (persistence)

if (!requireNamespace("here",   quietly = TRUE)) install.packages("here")
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
library(here)
library(readr)
library(dplyr)

DATA_DIR <- here::here("data")
OUT_DIR  <- here::here("output", "03_mag_classification")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Load MAG metadata
# -------------------------------------------------------------------------
mag <- read_csv(file.path(DATA_DIR, "mag_metadata_v3.csv.gz"),
                show_col_types = FALSE)

# Keep the first row for each user_genome
mag <- mag[!duplicated(mag$user_genome), ]

# Filter to Kefir4All samples only
mag_cs <- mag %>% filter(data_source == "This study")

# -------------------------------------------------------------------------
# Quality filter: Completeness >= 50, Contamination <= 5
# -------------------------------------------------------------------------
mag_cs <- mag_cs %>%
  filter(as.numeric(Completeness) >= 50, as.numeric(Contamination) <= 5)

# -------------------------------------------------------------------------
# Identify novel-species MAGs
# Novel species: GTDB-Tk note is "N/A" or closest_placement_ani < 95
# -------------------------------------------------------------------------
mag_cs <- mag_cs %>%
  mutate(
    species      = gsub(".*;s__", "", classification),
    genus        = gsub(".*;g__|;s__.*", "", classification),
    is_novel_sp  = (note == "N/A" | as.numeric(closest_placement_ani) < 95),
    kefir_matrix = case_when(
      `kefir type` %in% c("WL", "WG") ~ "Water kefir",
      `kefir type` %in% c("ML", "MG") ~ "Milk kefir",
      TRUE ~ NA_character_
    ),
    sample_type  = case_when(
      `kefir type` %in% c("WL", "ML") ~ "liquid",
      `kefir type` %in% c("WG", "MG") ~ "grain",
      TRUE ~ NA_character_
    )
  )

# -------------------------------------------------------------------------
# WATER KEFIR T0 LIQUID — novel species summary
# -------------------------------------------------------------------------
wk_t0_liquid_novel <- mag_cs %>%
  filter(
    kefir_matrix == "Water kefir",
    sample_type  == "liquid",
    Stage        == "T0",
    is_novel_sp  == TRUE
  )

# Number of unique participants with novel-species MAGs
n_participants_wk <- wk_t0_liquid_novel %>%
  distinct(Sample) %>%
  nrow()
message("Water kefir T0 liquid — participants with novel-species MAGs: ",
        n_participants_wk)

# Genus-level breakdown: count MAGs, completeness and contamination ranges
wk_genus_summary <- wk_t0_liquid_novel %>%
  group_by(genus) %>%
  summarise(
    n_MAGs             = n(),
    mean_completeness  = round(mean(as.numeric(Completeness), na.rm = TRUE), 1),
    min_completeness   = round(min(as.numeric(Completeness),  na.rm = TRUE), 1),
    max_completeness   = round(max(as.numeric(Completeness),  na.rm = TRUE), 1),
    mean_contamination = round(mean(as.numeric(Contamination), na.rm = TRUE), 1),
    max_contamination  = round(max(as.numeric(Contamination),  na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  arrange(desc(n_MAGs))

message("\nWater kefir T0 liquid — novel species by genus:")
print(wk_genus_summary)

# Overall completeness and contamination ranges across all novel WK MAGs
message("\nOverall completeness range (water kefir novel MAGs): ",
        min(as.numeric(wk_t0_liquid_novel$Completeness), na.rm = TRUE), " - ",
        max(as.numeric(wk_t0_liquid_novel$Completeness), na.rm = TRUE))
message("Overall contamination range: ",
        min(as.numeric(wk_t0_liquid_novel$Contamination), na.rm = TRUE), " - ",
        max(as.numeric(wk_t0_liquid_novel$Contamination), na.rm = TRUE))

# Supplementary Table S2 — water kefir novel species (genus-level summary)
s2_wk <- wk_genus_summary %>%
  mutate(kefir_type = "Water kefir", stage = "T0",
         sample_type = "liquid", n_participants = n_participants_wk)
write_tsv(s2_wk, file.path(OUT_DIR, "Supplementary_Table_S2_water_kefir_novel_species.tsv"))

# -------------------------------------------------------------------------
# WATER KEFIR PERSISTENCE — novel-species MAGs of the T0 genera, by stage
# -------------------------------------------------------------------------
novel_genera_wk <- unique(wk_t0_liquid_novel$genus)

wk_persistence <- mag_cs %>%
  filter(
    kefir_matrix == "Water kefir",
    genus        %in% novel_genera_wk,
    is_novel_sp  == TRUE
  ) %>%
  group_by(genus, Stage) %>%
  summarise(n_MAGs = n(), .groups = "drop") %>%
  arrange(genus, Stage)

message("\nWater kefir novel genera persistence across timepoints:")
print(as.data.frame(wk_persistence))

# Supplementary Table S2 — novel species persistence across timepoints
write_tsv(wk_persistence, file.path(OUT_DIR, "Supplementary_Table_S2_novel_species_persistence.tsv"))

# -------------------------------------------------------------------------
# WATER KEFIR T0 GRAIN — all MAGs
# -------------------------------------------------------------------------
wk_t0_grain <- mag_cs %>%
  filter(kefir_matrix == "Water kefir", sample_type == "grain", Stage == "T0")

message("\nWater kefir T0 grain MAGs:")
print(wk_t0_grain %>% select(user_genome, genus, species, Completeness, Contamination))

# -------------------------------------------------------------------------
# MILK KEFIR T0 — novel species summary
# -------------------------------------------------------------------------
mk_t0_novel <- mag_cs %>%
  filter(
    kefir_matrix == "Milk kefir",
    Stage        == "T0",
    is_novel_sp  == TRUE
  )

message("\nMilk kefir T0 novel-species MAGs (all sample types):")
message("  Total: ", nrow(mk_t0_novel))

mk_novel_summary <- mk_t0_novel %>%
  group_by(genus, sample_type) %>%
  summarise(
    n_MAGs              = n(),
    mean_closest_ani    = round(mean(as.numeric(closest_placement_ani), na.rm = TRUE), 1),
    min_closest_ani     = round(min(as.numeric(closest_placement_ani),  na.rm = TRUE), 1),
    max_closest_ani     = round(max(as.numeric(closest_placement_ani),  na.rm = TRUE), 1),
    n_participants      = n_distinct(Sample),
    mean_completeness   = round(mean(as.numeric(Completeness), na.rm = TRUE), 1),
    .groups = "drop"
  )

message("\nMilk kefir T0 novel MAGs by genus and sample type:")
print(as.data.frame(mk_novel_summary))

# Supplementary Table S2 — milk kefir novel species
s2_mk <- mk_novel_summary %>% mutate(kefir_type = "Milk kefir", stage = "T0")
write_tsv(s2_mk, file.path(OUT_DIR, "Supplementary_Table_S2_milk_kefir_novel_species.tsv"))

# -------------------------------------------------------------------------
# MILK KEFIR T0 GRAIN — species of all MAGs
# -------------------------------------------------------------------------
mk_t0_grain <- mag_cs %>%
  filter(kefir_matrix == "Milk kefir", sample_type == "grain", Stage == "T0")

message("\nMilk kefir T0 grain MAG species (should be only classified):")
print(sort(unique(mk_t0_grain$species)))

# -------------------------------------------------------------------------
# Summary of the values reported in the manuscript
# -------------------------------------------------------------------------
message("\n========================================")
message("MANUSCRIPT NUMBERS VERIFICATION")
message("========================================")
message("Water kefir T0 liquid novel-species MAGs:")
message("  Participants: ", n_participants_wk)
message("  Genera: ", paste(sort(unique(wk_t0_liquid_novel$genus)), collapse = ", "))
message("  Completeness: ",
        round(min(as.numeric(wk_t0_liquid_novel$Completeness), na.rm = TRUE), 1),
        " - ",
        round(max(as.numeric(wk_t0_liquid_novel$Completeness), na.rm = TRUE), 1), "%")
message("  Max contamination: ",
        round(max(as.numeric(wk_t0_liquid_novel$Contamination), na.rm = TRUE), 1), "%")
message("")
message("Milk kefir T0 novel-species MAGs:")
message("  Total: ", nrow(mk_t0_novel))
message("  Genera: ", paste(sort(unique(mk_t0_novel$genus)), collapse = ", "))
message("  ANI to closest reference: ",
        round(min(as.numeric(mk_t0_novel$closest_placement_ani), na.rm = TRUE), 1),
        " - ",
        round(max(as.numeric(mk_t0_novel$closest_placement_ani), na.rm = TRUE), 1), "%")
message("  Milk kefir T0 grain species (classified only): ",
        paste(sort(unique(mk_t0_grain$species[mk_t0_grain$species != ""])), collapse = ", "))
message("========================================")