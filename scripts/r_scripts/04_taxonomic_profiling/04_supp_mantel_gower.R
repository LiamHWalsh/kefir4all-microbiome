# Mantel test (Spearman, 9999 permutations) between a Gower distance matrix of
# fermentation conditions (temperature, pH, grain weight, etc.) and Bray-Curtis
# dissimilarity of species composition.
#
# Produces both panels of Supplementary Figure 4: a Mantel hexbin plot and a
# species-by-fermentation-covariate Spearman correlation heatmap.

for (.proj in c("/home/rstudio/kefir4all", "/workspaces/kefir4all_review_history")) {
  if (dir.exists(file.path(.proj, "scripts")) && getwd() != .proj) { setwd(.proj); break }
}

if (!requireNamespace("here",   quietly = TRUE)) install.packages("here")
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
library(here)
source(here::here("scripts", "r_scripts", "figure_style.R"))
source(here::here("scripts", "plotting", "plotting_report.R"))
kefir_use_style()
DATA_DIR    <- here::here("data")
PRIVATE_DIR <- here::here("data", "private")
OUT_DIR     <- here::here("output_reviewed", "04_taxonomic_profiling")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
FIGURES_DIR <- here::here("figures", "Supplementary_Figure_4")
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)
PRIMARY_SOURCE <- file.path(DATA_DIR, "04_metacache_total_full_profile.csv")

SURVEY_MK <- file.path(PRIVATE_DIR, "fermentation_survey_mk_edited_dated.txt")
SURVEY_WK <- file.path(PRIVATE_DIR, "fermentation_survey_wk_edited_dated.txt")
if (!file.exists(SURVEY_MK) || !file.exists(SURVEY_WK)) {
  stop("This script requires the private fermentation survey files.\n",
       "Missing: ", SURVEY_MK, "\n", "Missing: ", SURVEY_WK, "\n",
       "See data/private/README.md for details.")
}

library(readr); library(readxl); library(dplyr); library(tidyr); library(tibble)
library(vegan); library(ggplot2); library(patchwork)
pacman::p_load(StatMatch)
if (!requireNamespace("hexbin", quietly = TRUE)) install.packages("hexbin")

normalize_sample_id <- function(value) {
  value <- basename(gsub("\\\\", "/", trimws(as.character(value))))
  value <- sub("_host_removed_R[0-9]\\.fastq\\.gz$", "", value)
  gsub("-", "_", value, fixed = TRUE)
}

## ---- Per-metagenome metadata, keyed by merge_column (the sample ID shared across data files) ----
kefir4all_metadata <- read_csv(file.path(DATA_DIR, "kefir4all_sample_metadata_v2.csv"), show_col_types = FALSE)
kefir4all_metadata <- kefir4all_metadata |>
  mutate(merge_column = gsub("_host_removed_R..fastq.gz", "", merge_column)) |>
  filter(!duplicated(merge_column), `kefir type` != "Medium control")

myfiles <- list(
  mk = read_excel(file.path(DATA_DIR, "file_names_survey_responses_mk.xlsx")),
  wk = read_excel(file.path(DATA_DIR, "file_names_survey_responses_wk.xlsx"))
)
# water_type is only in the water kefir survey file, so it is NA for milk kefir rows.
survey_responses <- bind_rows(
  dplyr::select(myfiles[["mk"]], merge_column, observations, category_confirmed,
                total_fermentation_response_frequency),
  dplyr::select(myfiles[["wk"]], merge_column, observations, category_confirmed,
                total_fermentation_response_frequency, water_type)
)
# Each metagenome (merge_column) has at most one survey-response row.
kefir4all_metadata <- kefir4all_metadata |>
  left_join(survey_responses, by = "merge_column", relationship = "many-to-one")

## ---- Add fermentation-condition fields from the private survey files, joined by participant + stage ----
stage_to_week <- c(T0 = "T0", T1 = "wk01", T2 = "wk05", T3 = "wk09", T4 = "wk13", T5 = "wk17", T6 = "wk21")
kefir4all_metadata$survey_stage <- stage_to_week[kefir4all_metadata$Stage]

survey_mk <- read_delim(SURVEY_MK, delim = "\t", escape_double = FALSE, trim_ws = TRUE, show_col_types = FALSE)
survey_wk <- read_delim(SURVEY_WK, delim = "\t", escape_double = FALSE, trim_ws = TRUE, show_col_types = FALSE)
survey_mk$previous_weightofgrains <- as.numeric(gsub("[^0-9.-]", "", iconv(survey_mk$previous_weightofgrains, to = "UTF-8", sub = "")))
survey_wk$previous_weightofgrains <- as.numeric(gsub("[^0-9.-]", "", iconv(survey_wk$previous_weightofgrains, to = "UTF-8", sub = "")))
survey_mk$stage[is.na(survey_mk$stage)] <- "wk21"
survey_wk$stage[is.na(survey_wk$stage)] <- "wk21"
survey_fields <- c("Participant_ID", "stage", "observations", "Room_temperature", "pH",
                   "grain_wash", "previous_weightofgrains", "grains_weight", "Liquid_volume")
survey_all <- bind_rows(
  dplyr::select(survey_mk, dplyr::all_of(survey_fields)) |> dplyr::rename(survey_observations = observations),
  dplyr::select(survey_wk, dplyr::all_of(survey_fields)) |> dplyr::rename(survey_observations = observations)
) |>
  # Keep the first logged entry per participant and stage.
  filter(!duplicated(paste(Participant_ID, stage)))

# survey_all has one row per Participant_ID and stage.
kefir4all_metadata <- kefir4all_metadata |>
  left_join(survey_all,
            by = c("Sample" = "Participant_ID", "survey_stage" = "stage"),
            relationship = "many-to-one")

## ---- Build the metadata matrix for Gower distance (one row per metagenome, by merge_column) ----
# Gower distance over nine variables: kefir type, Stage, category_confirmed,
# Room_temperature, pH, grain_wash, previous_weightofgrains, grains_weight and
# Liquid_volume. Pet ownership and other fermented foods eaten were collected in a
# separate online survey and are not in this repository.
meta_vars <- c("kefir type", "Stage", "category_confirmed", "Room_temperature", "pH",
               "grain_wash", "previous_weightofgrains", "grains_weight", "Liquid_volume")
gower_input <- kefir4all_metadata |>
  dplyr::select(merge_column, dplyr::all_of(meta_vars)) |>
  dplyr::filter(!duplicated(merge_column)) |>
  tibble::column_to_rownames("merge_column")
cat("Gower distance computed over", ncol(gower_input), "metadata variables:",
    paste(colnames(gower_input), collapse = ", "), "\n")

gower_distance_matrix <- StatMatch::gower.dist(as.data.frame(unclass(gower_input), stringsAsFactors = TRUE))
rownames(gower_distance_matrix) <- rownames(gower_input)
colnames(gower_distance_matrix) <- rownames(gower_input)

## ---- Compositional (Bray-Curtis) distance over the same samples ----
# Species-level abundances from the "species::" columns of the full multi-rank
# profile, whose sample IDs match merge_column.
metacache <- read_csv(file.path(DATA_DIR, "04_metacache_total_full_profile.csv"), show_col_types = FALSE)
species_columns <- grep("^species::", names(metacache), value = TRUE)
stopifnot("no 'species::' columns found in the full profile -- check column naming" =
            length(species_columns) > 0)
metacache <- metacache |>
  dplyr::select(sample_id, dplyr::all_of(species_columns)) |>
  dplyr::rename_with(~ sub("^species::", "", .x), dplyr::all_of(species_columns))
# NA in the profile means no reads assigned, so it is set to 0.
metacache[is.na(metacache)] <- 0
metacache <- metacache |> remove_rownames() |> column_to_rownames("sample_id")

shared <- intersect(rownames(metacache), rownames(gower_distance_matrix))
message("Compositional samples: ", nrow(metacache),
        "; metadata samples: ", nrow(gower_distance_matrix),
        "; samples with both: ", length(shared))
stopifnot("no samples have both compositional and metadata data -- check sample ID formats" =
            length(shared) > 0)
dist_abund <- vegan::vegdist(metacache[shared, , drop = FALSE], method = "bray", na.rm = TRUE)
gower_distance_matrix <- gower_distance_matrix[shared, shared]
stopifnot("sample order mismatch between the two distance matrices before the Mantel test" =
            identical(rownames(as.matrix(dist_abund)), rownames(gower_distance_matrix)))

mantel_result <- vegan::mantel(as.matrix(dist_abund), as.matrix(gower_distance_matrix),
                               method = "spearman", permutations = 9999, na.rm = TRUE)
message("Mantel test: r = ", round(mantel_result$statistic, 3),
        ", p = ", mantel_result$signif, ", n = ", length(shared))

plot_data <- data.frame(
  dist_abund = as.vector(as.dist(dist_abund)),
  gower_distance = as.vector(as.dist(gower_distance_matrix))
)

panel_a <- ggplot(plot_data, aes(x = dist_abund, y = gower_distance)) +
  geom_hex() +
  scale_fill_viridis_c(
    name = "Density",
    breaks = c(5000, 10000, 15000),
    limits = c(0, 15000),
    oob = scales::squish,
    guide = guide_colorbar(
      direction = "horizontal",
      barwidth = unit(5, "cm")
    )
  ) +
  geom_smooth(colour = "black", se = FALSE, linewidth = 0.8) +
  labs(x = "Bray-Curtis distance", y = "Gower distance") +
  theme_bw(base_size = 10) +
  theme(text = element_text(size = 10), axis.text = element_text(size = 10),
        legend.position = "top", panel.grid.minor = element_blank())

## ---- Species-by-covariate Spearman correlations (panel B) ----
survey_values <- bind_rows(
  dplyr::select(myfiles[["mk"]], merge_column, Room_temperature, pH,
                previous_weightofgrains, Liquid_volume),
  dplyr::select(myfiles[["wk"]], merge_column, Room_temperature, pH,
                previous_weightofgrains, Liquid_volume)
)
survey_values$key <- normalize_sample_id(survey_values$merge_column)
if (anyDuplicated(survey_values$key)) {
  stop("Survey response crosswalk contains duplicate sample IDs.")
}

correlation_metadata <- read_csv(
  file.path(DATA_DIR, "kefir4all_sample_metadata_v2.csv"),
  show_col_types = FALSE
)
correlation_metadata <- correlation_metadata |>
  mutate(key = normalize_sample_id(merge_column)) |>
  filter(!duplicated(key), `kefir type` %in% c("ML", "WL")) |>
  # relationship = "many-to-one": survey_values is checked unique by key above.
  left_join(
    survey_values |> dplyr::select(key, Room_temperature, pH, previous_weightofgrains, Liquid_volume),
    by = "key", relationship = "many-to-one"
  )

as_numeric_value <- function(value) {
  suppressWarnings(as.numeric(gsub("[^0-9.-]", "", as.character(value))))
}
correlation_metadata$Timeframe <- as.numeric(
  sub("^T", "", correlation_metadata$Stage)
)
correlation_metadata$`Room temperature` <- as_numeric_value(
  correlation_metadata$Room_temperature
)
correlation_metadata$pH <- as_numeric_value(correlation_metadata$pH)
correlation_metadata$`Liquid volume` <- as_numeric_value(
  correlation_metadata$Liquid_volume
)
correlation_metadata$`Grain weight` <- as_numeric_value(
  correlation_metadata$previous_weightofgrains
)

species_profile <- read_csv(
  file.path(DATA_DIR, "04_metacache_total_species_profile_v2.csv"),
  show_col_types = FALSE
)
if (!"sample_id" %in% names(species_profile)) {
  stop("Species profile is missing the sample_id column.")
}
species_profile$key <- normalize_sample_id(species_profile$sample_id)
if (anyDuplicated(species_profile$key)) {
  stop("Species profile contains duplicate normalized sample IDs.")
}

milk_prevalent <- read_csv(
  file.path(DATA_DIR, "milk_metacache_prevalence.csv"),
  show_col_types = FALSE
)$specie
water_prevalent <- read_csv(
  file.path(DATA_DIR, "water_metacache_prevalence.csv"),
  show_col_types = FALSE
)$specie
covariates <- c("Timeframe", "Room temperature", "pH",
                "Liquid volume", "Grain weight")
species_columns <- setdiff(names(species_profile), c("sample_id", "key"))
correlation_rows <- list()
row_index <- 0L

for (type in c("ML", "WL")) {
  kefir_label <- if (type == "ML") "Milk kefir" else "Water kefir"
  type_metadata <- correlation_metadata[
    correlation_metadata[["kefir type"]] == type, ]
  missing_profile_ids <- setdiff(type_metadata$key, species_profile$key)
  if (length(missing_profile_ids)) {
    message("Excluding ", length(missing_profile_ids),
            " ", kefir_label, " sample(s) without species profiles.")
    type_metadata <- type_metadata[type_metadata$key %in% species_profile$key, ]
  }

  for (covariate in covariates) {
    usable_metadata <- type_metadata[
      is.finite(type_metadata[[covariate]]), ]
    profile_index <- match(usable_metadata$key, species_profile$key)
    if (anyNA(profile_index)) {
      stop("Species profiles are missing for ", sum(is.na(profile_index)),
           " ", kefir_label, " sample(s) used for ", covariate, ".")
    }
    profiles <- species_profile[profile_index, , drop = FALSE]
    max_abundance <- vapply(
      profiles[, species_columns, drop = FALSE],
      max, numeric(1), na.rm = TRUE
    )
    selected_species <- names(max_abundance)[max_abundance > 0.1]

    for (species in selected_species) {
      abundance <- as.numeric(profiles[[species]])
      covariate_values <- as.numeric(usable_metadata[[covariate]])
      complete <- is.finite(abundance) & is.finite(covariate_values)
      abundance <- abundance[complete]
      covariate_values <- covariate_values[complete]
      if (length(abundance) <= 4 ||
          length(unique(abundance)) < 2 ||
          length(unique(covariate_values)) < 2) {
        next
      }

      test <- suppressWarnings(cor.test(
        abundance, covariate_values, method = "spearman", exact = FALSE
      ))
      row_index <- row_index + 1L
      correlation_rows[[row_index]] <- data.frame(
        kefir_type = kefir_label,
        metadata = covariate,
        species = species,
        p_value = test$p.value,
        r = unname(test$estimate)
      )
    }
  }
}

correlation_data <- bind_rows(correlation_rows)
if (!nrow(correlation_data)) {
  stop("No species-by-covariate correlations could be computed.")
}
correlation_data$fdr <- p.adjust(correlation_data$p_value, method = "fdr")
correlation_data$stars <- cut(
  correlation_data$fdr,
  breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  labels = c("***", "**", "*", "")
)
correlation_data <- correlation_data[
  (correlation_data$kefir_type == "Milk kefir" &
     correlation_data$species %in% milk_prevalent) |
    (correlation_data$kefir_type == "Water kefir" &
       correlation_data$species %in% water_prevalent), ]
if (!nrow(correlation_data)) {
  stop("No prevalent species correlations are available for Supplementary Figure 4.")
}
correlation_data$metadata <- factor(
  correlation_data$metadata,
  levels = rev(covariates)
)
correlation_data$kefir_type <- factor(
  correlation_data$kefir_type,
  levels = c("Milk kefir", "Water kefir")
)

TEXT_PT <- 10
panel_b <- ggplot(
  correlation_data,
  aes(x = species, y = metadata, fill = r)
) +
  geom_tile() +
  geom_text(aes(label = stars), color = "black", size = TEXT_PT / .pt) +
  scale_fill_gradient2(
    low = "#2C7BB6", mid = "white", high = "#D7191C",
    name = "Spearman's rank correlation"
  ) +
  guides(fill = guide_colorbar(barwidth = unit(5, "cm"))) +
  facet_wrap(~ kefir_type, scales = "free_x", nrow = 1) +
  labs(x = NULL, y = "Covariate") +
  theme_bw(base_size = TEXT_PT) +
  theme(
    text = element_text(size = TEXT_PT),
    legend.position = "top",
    strip.background = element_rect(color = "black", fill = "white"),
    strip.text = element_text(size = TEXT_PT, face = "bold"),
    axis.text = element_text(size = TEXT_PT),
    axis.text.x = element_text(face = "italic", angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

figure <- panel_a / panel_b +
  plot_layout(heights = c(0.8, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = TEXT_PT, face = "bold"))

save_figure(figure, file.path(FIGURES_DIR, "Supplementary_Figure_4"),
            width_mm = 260, height_mm = 240,
            source = PRIMARY_SOURCE, seed = NULL, overwrite = TRUE, tiff = TRUE)
write_csv(plot_data, file.path(OUT_DIR, "Supplementary_Figure_4_mantel_gower_data.csv"))

message("Wrote two-panel Supplementary Figure 4 to ", FIGURES_DIR)
message("Panel B contains ", nrow(correlation_data), " species-by-covariate cells.")
