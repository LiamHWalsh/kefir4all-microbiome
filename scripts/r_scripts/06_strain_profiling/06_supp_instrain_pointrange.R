# Supplementary Figure 5: mean and range of inStrain r2_mean, SNS count and SNV
# count per prevalent species and secondary cluster, in milk and water kefir.

if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
library(here)
source(here::here("scripts", "r_scripts", "figure_style.R"))
source(here::here("scripts", "plotting", "plotting_report.R"))
kefir_use_style()
DATA_DIR <- here::here("data")
OUT_DIR <- here::here("output_reviewed", "06_strain_profiling")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
FIGURES_DIR <- here::here("figures", "Supplementary_Figure_5")
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

METRIC_COLUMNS <- c("r2_mean", "SNS_count", "SNV_count")
N_SECONDARY_CLUSTERS <- 18L

instrain <- read_csv(file.path(DATA_DIR, "instrain_genome_species_primary_data_v4.csv"), show_col_types = FALSE)
stopifnot(
  "instrain data is missing expected columns" =
    all(c("classification", "category.y", "cluster", "sample_id", METRIC_COLUMNS) %in% names(instrain))
)

# ---- Prevalent-species lists ----
milk_prevalence <- read_csv(file.path(DATA_DIR, "milk_taxonomic_profile_prevalence.csv"), show_col_types = FALSE)
water_prevalence <- read_csv(file.path(DATA_DIR, "water_taxonomic_profile_prevalence.csv"), show_col_types = FALSE)

# readr names the unlabelled species-name column "...5" in both prevalence files.
stopifnot("expected prevalence column '...5' not found -- readr's name repair may have changed" =
            "...5" %in% names(milk_prevalence) && "...5" %in% names(water_prevalence))
total_prevalence <- bind_rows(milk_prevalence, water_prevalence) |>
  rename(species_clean = `...5`) |>
  mutate(species_clean = gsub("_", " ", species_clean))

milk_species <- total_prevalence$species_clean[total_prevalence$kefir_type == "milk"]
water_species <- total_prevalence$species_clean[total_prevalence$kefir_type == "water"]

# ---- For each metric x species x kefir type x secondary cluster: min/max/mean/n ----
metric_data <- instrain |>
  pivot_longer(cols = all_of(METRIC_COLUMNS), names_to = "unit", values_to = "value") |>
  filter(!is.na(value), category.y %in% c("Milk.kefir", "Water.kefir")) |>
  group_by(unit, species = classification, kefir_type = category.y, cluster) |>
  summarise(min = min(value), max = max(value), mean = mean(value),
            n = n_distinct(sample_id), .groups = "drop")

# ---- Restrict to prevalent species in each kefir type ----
plot_data <- bind_rows(
  metric_data |> filter(kefir_type == "Milk.kefir", species %in% milk_species),
  metric_data |> filter(kefir_type == "Water.kefir", species %in% water_species)
) |>
  mutate(cluster = factor(gsub(".*_", "", cluster), levels = as.character(seq_len(N_SECONDARY_CLUSTERS))),
         unit = gsub("_", " ", unit),
         kefir_type = gsub("\\.", " ", kefir_type))
stopifnot("no rows left after restricting to prevalent species -- check prevalence files and ID formats" =
            nrow(plot_data) > 0)
if (anyNA(plot_data$cluster)) {
  stop("cluster labels outside 1:", N_SECONDARY_CLUSTERS,
       " found after parsing -- update N_SECONDARY_CLUSTERS or check the cluster column format")
}

TEXT_PT <- 10
p <- ggplot(plot_data, aes(x = species, y = mean, ymin = min, ymax = max, colour = cluster)) +
  geom_pointrange(size = 0.25, linewidth = 0.4) +
  facet_wrap(~ kefir_type + unit, scales = "free", ncol = 3,
             labeller = function(labels) label_value(labels, multi_line = FALSE)) +
  labs(x = "Species", y = "inStrain metric (mean and range)", colour = "Secondary cluster") +
  guides(colour = guide_legend(nrow = 2)) +
  theme_bw(base_size = TEXT_PT) +
  theme(text = element_text(size = TEXT_PT),
        strip.text = element_text(size = TEXT_PT, face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        axis.text = element_text(size = TEXT_PT),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.margin = margin(5.5, 5.5, 5.5, 5.5))

save_figure(p, file.path(FIGURES_DIR, "Supplementary_Figure_5"),
            width_mm = 300, height_mm = 230,
            source = file.path(DATA_DIR, "instrain_genome_species_primary_data_v4.csv"),
            seed = NULL, overwrite = TRUE, tiff = TRUE)

write_csv(plot_data, file.path(OUT_DIR, "Supplementary_Figure_5_instrain_metrics_data.csv"))

message("Wrote Supplementary Figure 5 to ", FIGURES_DIR)
