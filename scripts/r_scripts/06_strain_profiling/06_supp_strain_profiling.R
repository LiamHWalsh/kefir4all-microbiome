# Set the working directory to the project root before here() loads: here() fixes its
# root when the package loads, and RStudio Server starts sessions in $HOME.
# Has no effect when neither path exists.
for (.proj in c("/home/rstudio/kefir4all", "/workspaces/kefir4all_review_history")) {



  if (dir.exists(file.path(.proj, "scripts")) && getwd() != .proj) { setwd(.proj); break }
}

# 06_supp_strain_profiling.R -- Supplementary Figure S6E -----------------
# dRep secondary-cluster assignments of Kefir4All MAGs, by species and
# timepoint: one alluvial panel per prevalent species, with stacks at each stage
# (T0, wk01..wk21) coloured by dRep secondary cluster.
#
# Same layout as Figure 8 (06_instrain_temporal_alluvial.R), which uses inStrain
# within-species clusters instead of dRep secondary clusters.
#
# Inputs (data/):
#   Cdb.csv                         (dRep cluster assignments)
#   mag_metadata_v3.csv.gz          (MAG -> species, sample, kefir type)
#
# Outputs:
#   figures/06_strain_profiling/Figure_S6E_strain_profiling.tiff
#   figures/06_strain_profiling/Figure_S6E_strain_profiling.pdf
#   output/06_strain_profiling/Figure_S6E_strain_profiling_data.tsv

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(ggplot2)
  library(ggalluvial)
})

if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
library(here)
source(here::here("scripts", "r_scripts", "figure_style.R"))
kefir_use_style(base_size = 8)
repo_root <- here::here()
data_dir  <- file.path(repo_root, "data")
OUT_DIR   <- file.path(repo_root, "output", "06_strain_profiling")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
FIGURES_DIR <- file.path(repo_root, "figures", "06_strain_profiling")
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

cdb <- read_csv(file.path(data_dir, "Cdb.csv"), show_col_types = FALSE)
md  <- read_csv(file.path(data_dir, "mag_metadata_v3.csv.gz"),
                show_col_types = FALSE, guess_max = 50000)

strip_fa <- function(x) sub("\\.fa$", "", as.character(x))
cdb <- cdb %>% mutate(g = strip_fa(genome))
md  <- md  %>% mutate(g = strip_fa(user_genome))

joined <- cdb %>%
  inner_join(md %>%
               select(g, classification, Sample, data_source, `kefir type`),
             by = "g") %>%
  mutate(Stage = str_match(genome, "_T(\\d+)_")[, 2]) %>%
  filter(!is.na(Stage), !is.na(classification)) %>%
  mutate(Stage = paste0("T", Stage)) %>%
  filter(data_source == "This study")

species_short <- function(s) {
  m <- regmatches(s, regexpr("s__[^;]+$", s))
  ifelse(length(m), trimws(sub("^s__", "", m)), s)
}
joined <- joined %>%
  mutate(species = vapply(classification, species_short, character(1)),
         category.y = case_when(
           `kefir type` %in% c("ML", "MG") ~ "Milk.kefir",
           `kefir type` %in% c("WL", "WG") ~ "Water.kefir",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(category.y))

stage_levels <- c("T0", "T1", "T2", "T3", "T4", "T5", "T6")
stage_labels <- c("T0", "wk01", "wk05", "wk09", "wk13", "wk17", "wk21")
joined <- joined %>%
  filter(Stage %in% stage_levels) %>%
  mutate(Stage = factor(Stage, levels = stage_levels, labels = stage_labels))

# Restrict to prevalent species (>= 10 MAGs in the kefir type)
prev <- joined %>% count(category.y, species) %>% filter(n >= 10) %>% select(category.y, species)
joined_p <- joined %>% inner_join(prev, by = c("category.y", "species"))

joined_p <- joined_p %>% mutate(clusters = gsub(".*_", "", as.character(secondary_cluster)))

plot_df <- as.data.frame(xtabs(~ Stage + clusters + species + category.y, data = joined_p)) %>%
  filter(Freq != 0) %>%
  mutate(category.y = gsub("\\.", " ", as.character(category.y)),
         clusters   = factor(clusters, levels = sort(unique(clusters), method = "radix")))

p <- ggplot(plot_df,
            aes(x = Stage, stratum = clusters, alluvium = clusters,
                y = Freq, fill = clusters)) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback", colour = "darkgray") +
  geom_stratum() +
  facet_wrap(~ category.y + species, scales = "free_y") +
  labs(title = "",
       x = "Timeframe",
       y = "Number of MAGs assigned",
       fill = "Cluster") +
  kefir_theme(base_size = 8) +
  theme(
    legend.position = "top",
    axis.ticks = element_blank(),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(size = 8, hjust = 0.5),
    axis.title = element_text(size = 10),
    panel.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10),
    strip.background = element_blank(),
    strip.text = element_text(size = 10, face = "bold")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

n_panels <- nrow(unique(plot_df[, c("category.y", "species")]))
fig_w <- 16
fig_h <- 10.5

ggsave(file.path(FIGURES_DIR, "Figure_S6E_strain_profiling.tiff"), p,
       width = fig_w, height = fig_h, dpi = 300, bg = "white", compression = "lzw")
ggsave(file.path(FIGURES_DIR, "Figure_S6E_strain_profiling.pdf"), p,
       width = fig_w, height = fig_h, bg = "white")

write_tsv(plot_df, file.path(OUT_DIR, "Figure_S6E_strain_profiling_data.tsv"))
message("Wrote Figure_S6E_strain_profiling.{tiff,pdf} + Figure_S6E_strain_profiling_data.tsv to ", OUT_DIR)