# Set the working directory to the project root before here() loads, because here()
# fixes its root at load time and RStudio Server resets the cwd to $HOME.
# Does nothing where neither directory exists.
for (.proj in c("/home/rstudio/kefir4all", "/workspaces/kefir4all_review_history")) {



  if (dir.exists(file.path(.proj, "scripts")) && getwd() != .proj) { setwd(.proj); break }
}

# Extended Data Figure 3 ------------------------------------------------------
# For each prevalent species, the percentage of pairwise MAG comparisons that
# reach >= 99% ANI ("highly related strains") versus < 99% ANI ("less related
# strains"). Only Kefir4All MAGs ("This study") are compared, and only within
# the same kefir type.
#
# Inputs (data/):
#   ndb.csv.gz                              dRep pairwise ANI
#   mag_metadata_v3.csv.gz                  MAG species, data source, kefir type
#   milk_taxonomic_profile_prevalence.csv   prevalent milk kefir species
#   water_taxonomic_profile_prevalence.csv  prevalent water kefir species
#
# Outputs:
#   figures/Extended_Data_Figure_3/Extended_Data_Figure_3.{pdf,png,tiff,json}
#   output_reviewed/04_taxonomic_profiling/Extended_Data_Figure_3_data.tsv

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
library(here)
source(here::here("scripts", "plotting", "plotting_report.R"))
DATA_DIR <- here::here("data")
OUT_DIR <- here::here("output_reviewed", "04_taxonomic_profiling")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
FIGURES_DIR <- here::here("figures", "Extended_Data_Figure_3")
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

RELATED_ANI <- 0.99
TEXT_PT <- 12

# GTDB names that differ from the names used in the manuscript.
GTDB_TO_REPORTED <- c(
  "Lactococcus lactis_E" = "Lactococcus cremoris",
  "Gluconobacter oxydans_B" = "Gluconobacter oxydans"
)
# Species names in the prevalence tables, mapped to the names used above.
PREVALENCE_TO_REPORTED <- c(
  "Lactococcus_lactis subcluster 1" = "Lactococcus lactis",
  "Lactococcus_lactis subcluster 2" = "Lactococcus cremoris",
  "Lactobacillus_ghanensis" = "Liquorilactobacillus ghanensis",
  "Lactobacillus_satsumensis" = "Liquorilactobacillus satsumensis",
  "Lactobacillus_perolens" = "Schleiferilactobacillus perolens",
  "Zymomonas_mobilis_subcluster 1" = "Zymomonas mobilis",
  "Pseudomonas_fragi_subspecies 1" = "Pseudomonas fragi"
)

# ---- MAG metadata ------------------------------------------------------------
mag_metadata <- read_csv(file.path(DATA_DIR, "mag_metadata_v3.csv.gz"),
                         show_col_types = FALSE, guess_max = 50000) |>
  distinct(user_genome, .keep_all = TRUE)
stopifnot(all(c("user_genome", "base_name", "classification", "data_source",
                "category") %in% names(mag_metadata)))

# HOW: a bin is identified by its sample and bin number, so the original,
# permissive and strict refinements of one bin share a bin_id.
mag_metadata <- mag_metadata |>
  mutate(
    bin_number = sub(".*_bins_", "", user_genome),
    bin_number = gsub(".orig|.permissive|.strict", "", bin_number),
    bin_number = sub(".*_", "", bin_number),
    bin_id = paste0(base_name, "_", bin_number),
    classification_full = classification,
    species = sub(".*;s__", "", classification)
  ) |>
  select(user_genome, bin_id, species, classification_full, data_source, category)

# ---- Pairwise ANI ------------------------------------------------------------
ndb <- read_csv(file.path(DATA_DIR, "ndb.csv.gz"), show_col_types = FALSE) |>
  transmute(querry = sub("\\.fa$", "", querry),
            reference = sub("\\.fa$", "", reference),
            ani)
message("dRep comparisons: ", nrow(ndb))

pairs <- ndb |>
  filter(querry != reference) |>
  left_join(rename_with(mag_metadata, ~ paste0(.x, ".x")),
            by = c(querry = "user_genome.x"), relationship = "many-to-one") |>
  left_join(rename_with(mag_metadata, ~ paste0(.x, ".y")),
            by = c(reference = "user_genome.y"), relationship = "many-to-one")
message("Non-self comparisons: ", nrow(pairs))

related <- pairs |> filter(ani >= RELATED_ANI)

# WHY: an unnamed MAG whose bin has a named refinement elsewhere has an
# uncertain species assignment, so its related pairs are dropped.
unnamed_bins <- related |>
  filter(species.x == "") |>
  distinct(querry, bin_id.x)
bin_naming <- mag_metadata |>
  group_by(bin_id) |>
  summarise(all_unnamed = all(species == ""), .groups = "drop")
uncertain_mags <- unnamed_bins |>
  left_join(bin_naming, by = c(bin_id.x = "bin_id"), relationship = "many-to-one") |>
  filter(!all_unnamed) |>
  pull(querry)
related <- related |>
  filter(!querry %in% uncertain_mags, !reference %in% uncertain_mags)
message("MAGs with uncertain species removed: ", length(uncertain_mags))

# WHY: an unnamed (putative novel) MAG that is >= 99% ANI to a named species
# is assigned that species, so its related pairs count towards it.
related <- related |>
  mutate(
    species.x = if_else(species.x == "",
                        paste("putative novel", gsub(".*;g__|;s__", "", classification_full.x), "species"),
                        species.x),
    species.y = if_else(species.y == "",
                        paste("putative novel", gsub(".*;g__|;s__", "", classification_full.y), "species"),
                        species.y)
  )
reassigned <- related |>
  filter(species.x != species.y, startsWith(species.x, "putative novel")) |>
  distinct(querry, .keep_all = TRUE) |>
  select(mag = querry, new_species = species.y)
related <- related |>
  left_join(reassigned, by = c(querry = "mag"), relationship = "many-to-one") |>
  mutate(species.x = coalesce(new_species, species.x)) |>
  select(-new_species) |>
  left_join(reassigned, by = c(reference = "mag"), relationship = "many-to-one") |>
  mutate(species.y = coalesce(new_species, species.y)) |>
  select(-new_species)
message("Putative novel MAGs reassigned to a named species: ", nrow(reassigned))

# ---- Percentages per species ---------------------------------------------------
# HOW: the numerator counts related pairs whose query MAG is the species; the
# denominator counts all pairs in which either MAG is the species. Both are
# restricted to Kefir4All MAGs of the same kefir type.
this_study_same_type <- function(d) {
  d |> filter(data_source.x == "This study", data_source.y == "This study",
              !is.na(category.x), category.x == category.y)
}
related_counts <- related |>
  this_study_same_type() |>
  count(species = species.x, category = category.x, name = "n_related")
all_counts <- pairs |>
  this_study_same_type() |>
  pivot_longer(c(species.x, species.y), values_to = "species") |>
  distinct(querry, reference, species, category = category.x) |>
  count(species, category, name = "n_comparisons")

relatedness <- related_counts |>
  inner_join(all_counts, by = c("species", "category"), relationship = "one-to-one") |>
  mutate(species = recode(species, !!!GTDB_TO_REPORTED),
         pct_related = 100 * n_related / n_comparisons)
stopifnot("a species has more related pairs than comparisons" =
            all(relatedness$pct_related <= 100))

# ---- Prevalent species only -----------------------------------------------------
prevalence <- bind_rows(
  read_csv(file.path(DATA_DIR, "milk_taxonomic_profile_prevalence.csv"), show_col_types = FALSE),
  read_csv(file.path(DATA_DIR, "water_taxonomic_profile_prevalence.csv"), show_col_types = FALSE)
)
# HOW: the species name is the fifth, unnamed column of the prevalence tables.
prevalent <- prevalence |>
  rename(prevalence_species = 5) |>
  transmute(species = recode(prevalence_species, !!!PREVALENCE_TO_REPORTED),
            species = gsub("_", " ", species),
            category = if_else(kefir_type == "milk", "Milk.kefir", "Water.kefir")) |>
  distinct()

relatedness <- relatedness |>
  semi_join(prevalent, by = c("species", "category")) |>
  mutate(kefir_type = if_else(category == "Milk.kefir", "Milk kefir", "Water kefir")) |>
  arrange(kefir_type, desc(pct_related))
stopifnot(nrow(relatedness) > 0)
print(count(relatedness, kefir_type))
write_tsv(relatedness, file.path(OUT_DIR, "Extended_Data_Figure_3_data.tsv"))

# ---- Figure ----------------------------------------------------------------------
HIGHLY <- "Highly related (≥ 99% ANI)"
LESS <- "Less related (< 99% ANI)"
bars <- relatedness |>
  mutate(species_order = paste(kefir_type, species)) |>
  transmute(kefir_type, species, species_order, rank = pct_related,
            !!HIGHLY := pct_related, !!LESS := 100 - pct_related) |>
  pivot_longer(c(all_of(HIGHLY), all_of(LESS)),
               names_to = "relatedness", values_to = "percent") |>
  mutate(relatedness = factor(relatedness, levels = c(LESS, HIGHLY)),
         species_order = reorder(species_order, rank))

extended_data_figure_3 <- ggplot(bars, aes(x = percent, y = species_order, fill = relatedness)) +
  geom_col(width = 0.8) +
  geom_text(aes(label = ifelse(percent > 0, sprintf("%.1f", percent), "")),
            position = position_stack(vjust = 0.5), size = 0.8 * TEXT_PT / .pt) +
  facet_wrap(~ kefir_type, scales = "free_y") +
  scale_y_discrete(labels = function(x) sub("^(Milk|Water) kefir ", "", x)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.01))) +
  scale_fill_manual(values = c(WONG_PALETTE[2], WONG_PALETTE[1]),
                    breaks = c(HIGHLY, LESS)) +
  labs(x = "Pairwise MAG comparisons (%)", y = NULL, fill = NULL) +
  theme_bw(base_size = TEXT_PT) +
  theme(text = element_text(size = TEXT_PT),
        axis.text.y = element_text(face = "italic", size = TEXT_PT),
        strip.text = element_text(size = TEXT_PT, face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        panel.grid = element_blank(),
        legend.position = "top",
        plot.margin = margin(5.5, 12, 5.5, 5.5))

save_figure(extended_data_figure_3, file.path(FIGURES_DIR, "Extended_Data_Figure_3"),
            width_mm = 300, height_mm = 170,
            source = file.path(DATA_DIR, "ndb.csv.gz"), seed = NULL,
            extra = list(related_ani_threshold = RELATED_ANI),
            overwrite = TRUE, tiff = TRUE)
message("Wrote Extended Data Figure 3 to ", FIGURES_DIR)
