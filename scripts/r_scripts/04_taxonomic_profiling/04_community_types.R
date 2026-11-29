# Set the working directory to the project root before here() loads: here() fixes its
# root when the package loads, and RStudio Server starts sessions in $HOME.
# Has no effect when neither path exists.
for (.proj in c("/home/rstudio/kefir4all", "/workspaces/kefir4all_review_history")) {



  if (dir.exists(file.path(.proj, "scripts")) && getwd() != .proj) { setwd(.proj); break }
}


# ==============================================================================
# PATH CONFIGURATION (here package)
# For files listed in data/private/README.md, provide your own copies.
# ==============================================================================
if (!requireNamespace("here",   quietly = TRUE)) install.packages("here")
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
library(here)
source(here::here("scripts", "r_scripts", "figure_style.R"))
source(here::here("scripts", "plotting", "plotting_report.R"))
kefir_use_style()
library(tibble)  # needed for column_to_rownames() used below
DATA_DIR    <- here::here("data")                         # public data files
PRIVATE_DIR <- here::here("data", "private")              # private/sensitive files
OUT_DIR <- here::here("output_reviewed", "04_taxonomic_profiling")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
FIGURES_DIR <- here::here("figures", "Figure_4")
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)

# Private metadata — not distributed with repo (participant identifiers)
CS_METADATA_PRIVATE <- file.path(PRIVATE_DIR, "Citizen Scientist metadata_v8.csv")
if (!file.exists(CS_METADATA_PRIVATE)) {
  stop(
    "This script requires the private citizen-scientist metadata file which is not\n",
    "distributed with the public repository (contains participant identifiers).\n",
    "Missing: ", CS_METADATA_PRIVATE, "\n",
    "See data/private/README.md for details."
  )
}
# ==============================================================================

########################################################################################################################
#Libraries used
########################################################################################################################

library(readr)
library(scales)
library(tidyr)
library(vegan)
library(ggplot2)
library(grid)


########################################################################################################################
#Import metacache data
########################################################################################################################
metacache <- read_csv(file.path(DATA_DIR, "04_metacache_total_species_profile.csv"))
metacache_strain <-  read_csv(file.path(DATA_DIR, "04_metacache_total_strain_profile.csv"))

metacache$sample_id <- gsub("-","_",metacache$sample_id)
metacache <- metacache[-c(which(metacache$sample_id=="TG_EC_S72")),]

########################################################################################################################
#Import metadata
########################################################################################################################

global_mk_metadata <- read_csv(file.path(DATA_DIR, "global_milk_kefir_metadata_v1.csv"))
global_wk_metadata <- read_csv(file.path(DATA_DIR, "global_water_kefir_metadata_v1.csv"))
Citizen_Scientist_metadata_v8 <- read_csv(CS_METADATA_PRIVATE)

Citizen_Scientist_metadata_v8$ID[which(nchar(Citizen_Scientist_metadata_v8$ID)==3)] <- gsub("ID","ID00",Citizen_Scientist_metadata_v8$ID[which(nchar(Citizen_Scientist_metadata_v8$ID)==3)] )
Citizen_Scientist_metadata_v8$ID[which(nchar(Citizen_Scientist_metadata_v8$ID)==4)] <- gsub("ID","ID0",Citizen_Scientist_metadata_v8$ID[which(nchar(Citizen_Scientist_metadata_v8$ID)==4)] )



kefir4all_metadata <- read_csv(file.path(DATA_DIR, "kefir4all_sample_metadata_v2.csv"))
kefir4all_metadata$merge_column <-  gsub("_host_removed_R..fastq.gz","",kefir4all_metadata$merge_column)
kefir4all_metadata <- kefir4all_metadata[-c(which(duplicated(kefir4all_metadata$merge_column))),]
########################################################################################################################
# Merge metadata into one
########################################################################################################################
total_metadata <- rbind(dplyr::select(kefir4all_metadata, data_source, merge_column, `kefir type`),
                        dplyr::select(global_mk_metadata, data_source, merge_column, `kefir type`),
                        dplyr::select(global_wk_metadata, data_source, merge_column, `kefir type`))
total_metadata <- 
total_metadata[-c(which(total_metadata$`kefir type`=="Medium control")),]


########################################################################################################################
# Keep MetaCache profiles for samples in the combined metadata
########################################################################################################################

metacache <- metacache[which( metacache$sample_id %in% total_metadata$merge_column),]

########################################################################################################################
# Set missing abundances to 0
########################################################################################################################


metacache [is.na(metacache )] <- 0

maxab_species <- apply(dplyr::select(metacache, -sample_id),2, max, na.rm=TRUE)


########################################################################################################################
# PCoA (Bray-Curtis) on all samples
########################################################################################################################

data.bray <- vegdist(metacache |> remove_rownames() |> column_to_rownames("sample_id"), na.rm = TRUE) #Bray-Curtis distance

metacache$sample_id[which(metacache$`Leclercia adecarboxylata`==max(metacache$`Leclercia adecarboxylata`))]

data.b.pcoa=cmdscale(data.bray,k=2,eig=TRUE,add = TRUE) #ordination



pcoa = data.frame(PC1 = data.b.pcoa$points[,1], PC2 = data.b.pcoa$points[,2])
percent_explained <- 100* data.b.pcoa$eig/sum(data.b.pcoa$eig)


p = ggplot(pcoa, aes(x=PC1, y=PC2)) + geom_point(size=3) + theme_bw()

#############################################################################################################################
# Add dataset metadata to the PCoA
#############################################################################################################################
pcoa_nrow_before_merge <- nrow(pcoa)
pcoa <- merge(pcoa,total_metadata,by.x=0,by.y="merge_column",all.x=TRUE)
# Stop if the merge added rows (duplicate merge_column in total_metadata).
stopifnot("pcoa row count changed after merging total_metadata -- check total_metadata for duplicate merge_column values" =
            nrow(pcoa) == pcoa_nrow_before_merge)

#############################################################################################################################
# Plot by dataset
#############################################################################################################################

pcoa$`kefir type`[which(is.na(pcoa$`kefir type`))] <- "ML"

pcoa$data_source[which(is.na(pcoa$data_source))] <- "Walsh et al 2023"

pcoa$data_source_specific <- pcoa$data_source
pcoa$data_source_specific[which(pcoa$data_source=="This study" &
                                  pcoa$`kefir type` %in% c("WL","WG"))] <- "Kefir4All - Water kefir"


pcoa$data_source_specific[which(pcoa$data_source=="This study" &
                                  pcoa$`kefir type` %in% c("ML","MG"))] <- "Kefir4All - Milk kefir"

pcoa$data_source_specific[which(pcoa$data_source=="Mortensen et al 2023")] <- "Breselge et al - Water kefir"

pcoa$data_source_specific[which(pcoa$data_source=="Walsh et al 2023")] <- "Walsh et al - Milk kefir"

centroid <- data.frame(data_source_specific=as.character(levels(as.factor(pcoa$data_source_specific))),
                       PC1=as.numeric(0),
                       PC2=as.numeric(0))

for (i in centroid$data_source){
  centroid$PC1[which(centroid$data_source==i)] <- mean(pcoa$PC1[which(pcoa$data_source_specific ==i)])
  centroid$PC2[which(centroid$data_source==i)] <- mean(pcoa$PC2[which(pcoa$data_source_specific==i)])
  
}




p_total <- 
  
  ggplot(pcoa, aes(PC1, y=PC2,colour=data_source_specific))+
  geom_point(size=5, alpha=.25) +
  geom_point(data=centroid,size=10,shape=21,  alpha = 0.5, color="black",aes(fill=data_source_specific),  show.legend=FALSE)+ #aes(, colour=data_source)),size=10)+
  #geom_convexhull(alpha=.1)+
  stat_ellipse(geom = "polygon",
               aes(fill=data_source_specific),
               alpha = 0.25,
               type = "norm",
               show.legend=FALSE)+
  #geom_text(colour="blue", check_overlap = TRUE, size=2.5, 
  #hjust = "center", vjust = "bottom", nudge_x = 0, nudge_y = 0.025)+
  # directlabels::geom_dl(data=labels, aes(label = species), method = "smart.grid")+
  # Filter data first
  #geom_segment(data=species.long3, 
  #aes(x=0, y=0, xend=axis1*4, yend=axis2*4), 
  #colour="red", size=0.7, arrow=arrow()) +
  
  ########
labs(x=paste("PCoA1 - ", round(percent_explained[1]), "%", sep=""), y=paste("PCoA2 - ", round(percent_explained[2]), "%", sep=""), title="") +
  coord_equal() +
  theme_bw()+
  theme(legend.position = c(.76,.2),#legend.position = "",#,#axis.text.x = element_blank(),  # remove x-axis text
        #axis.text.y = element_blank(), # remove y-axis text
        #legend.direction = "horizontal",
        #legend.box = "horizontal",
        axis.ticks = element_blank(),  # remove axis ticks
        axis.text = element_blank(),
        axis.title.x = element_text(size=20), # x-axis title size
        axis.title.y = element_text(size=20), # y-axis title size
        panel.background = element_blank(), 
        panel.grid.major = element_blank(),  # no major grid lines
        panel.grid.minor = element_blank(),  # no minor grid lines
        plot.background = element_blank(),
        legend.text=element_text(size = 20),
        legend.key.size = unit(2, 'cm'), #change legend key size
        legend.key.height = unit(2, 'cm'), #change legend key height
        legend.key.width = unit(2, 'cm'), #change legend key width
        legend.title = element_text(size=20), #change legend title font size
        #legend.key = element_rect(fill = "white", color = NA),
        panel.border = element_blank())+
  #legend.box.background = element_rect(colour = "red"))+
  #scale_colour_discrete()+
  scale_shape_discrete(name="Data source")+
  guides(colour = guide_legend(override.aes = list(size=10),title="Data source"))


library(cowplot)
library(dplyr)
library(ggplot2)


# Density curves on the x and y axes
xdens <- 
  axis_canvas(p_total, axis = "x") + 
  geom_density(data = pcoa, aes(x = PC1, fill = data_source_specific, colour = data_source_specific), alpha = 0.3)
ydens <-
  axis_canvas(p_total, axis = "y", coord_flip = TRUE) + 
  geom_density(data = pcoa, aes(x = PC2, fill = data_source_specific, colour = data_source_specific), alpha = 0.3) +
  coord_flip()

p_total_v2 <-
  p_total |>
  insert_xaxis_grob(xdens, grid::unit(1, "in"), position = "top") |>
  insert_yaxis_grob(ydens, grid::unit(1, "in"), position = "right") |>
  ggdraw()





########################################################################################################################
# PCoA split by kefir type: Bray-Curtis and PCoA recomputed on the milk kefir and
# water kefir samples separately.

# Fixed colour for each dataset, shared by all panels (Okabe-Ito hues).
dataset_palette <- c(
  "Kefir4All - Milk kefir"       = "#D55E00",  # vermillion
  "Walsh et al - Milk kefir"     = "#56B4E9",  # sky blue
  "Kefir4All - Water kefir"      = "#009E73",  # bluish green
  "Breselge et al - Water kefir" = "#CC79A7"   # reddish purple
)

# PC1/PC2 aspect ratio of each panel, taken from the built plot's scale ranges
# (points and ellipses). Used as the column widths of the coord_equal() panels.
panel_aspects <- list()

split_pcoa_panel <- function(sample_ids, label) {
  mat <- metacache |> remove_rownames() |> column_to_rownames("sample_id")
  mat <- mat[rownames(mat) %in% sample_ids, , drop = FALSE]
  cat("\n=== ", label, " PCoA: ", nrow(mat), " samples ===\n", sep = "")

  dist <- vegdist(mat, na.rm = TRUE)
  ord <- cmdscale(dist, k = 2, eig = TRUE, add = TRUE)
  pct <- 100 * ord$eig / sum(ord$eig)
  cat(label, "percent variance explained: PC1 =", round(pct[1], 1), "%  PC2 =", round(pct[2], 1), "%\n")

  df <- data.frame(Row.names = rownames(mat), PC1 = ord$points[, 1], PC2 = ord$points[, 2])
  df_nrow_before_merge <- nrow(df)
  df <- merge(df, pcoa[, c("Row.names", "data_source_specific")], by = "Row.names")
  # Stop if the merge added rows.
  stopifnot("split_pcoa_panel: row count unexpectedly changed by merging pcoa -- check pcoa$Row.names for duplicates" =
              nrow(df) <= df_nrow_before_merge)
  # Fixed level order so legends match the colour palette.
  df$data_source_specific <- factor(df$data_source_specific, levels = names(dataset_palette))
  df$panel_label <- label
  cat(label, "group sizes:\n")
  print(table(df$data_source_specific))

  centroid <- aggregate(cbind(PC1, PC2) ~ data_source_specific, data = df, FUN = mean)

  p <- ggplot(df, aes(PC1, PC2, colour = data_source_specific)) +
    geom_point(size = 5, alpha = .25) +
    geom_point(data = centroid, size = 10, shape = 21, alpha = 0.5, color = "black",
               aes(fill = data_source_specific), show.legend = FALSE) +
    stat_ellipse(geom = "polygon", aes(fill = data_source_specific), alpha = 0.25,
                 type = "norm", show.legend = FALSE) +
    scale_colour_manual(values = dataset_palette) +
    scale_fill_manual(values = dataset_palette) +
    # Single-value facet used as a boxed panel title.
    facet_wrap(~ panel_label) +
    labs(x = paste0("PCoA1 - ", round(pct[1]), "%"), y = paste0("PCoA2 - ", round(pct[2]), "%")) +
    coord_equal() + theme_bw() +
    theme(legend.position = "bottom",
          strip.text = element_text(size = 22, face = "bold", colour = "black"),
          strip.background = element_rect(fill = "white", colour = "black"),
          plot.margin = margin(t = 20, r = 5, b = 5, l = 5),
          axis.ticks = element_blank(), axis.text = element_blank(),
          axis.title.x = element_text(size = 20), axis.title.y = element_text(size = 20),
          panel.background = element_blank(), panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(), plot.background = element_blank(),
          # Gap between each legend key and its label
          legend.text = element_text(size = 14, margin = margin(l = 4)),
          legend.title = element_text(size = 16),
          legend.key.height = unit(1.1, "cm"),
          legend.spacing.x = unit(0.3, "cm"),
          panel.border = element_blank()) +
    # One legend column; alpha = 1 so legend keys show the full palette colour
    # rather than the point alpha.
    guides(colour = guide_legend(override.aes = list(size = 10, alpha = 1), title = "Data source", ncol = 1))

  # Scale ranges from the built plot include the ellipse extent.
  built <- ggplot2::ggplot_build(p)
  x_range <- built$layout$panel_scales_x[[1]]$range$range
  y_range <- built$layout$panel_scales_y[[1]]$range$range
  panel_aspects[[label]] <<- diff(x_range) / diff(y_range)
  cat(label, "rendered PC1/PC2 aspect ratio (points + ellipse extent):", round(panel_aspects[[label]], 2), "\n")

  p
}

milk_ids  <- pcoa$Row.names[pcoa$data_source_specific %in% c("Kefir4All - Milk kefir", "Walsh et al - Milk kefir")]
water_ids <- pcoa$Row.names[pcoa$data_source_specific %in% c("Kefir4All - Water kefir", "Breselge et al - Water kefir")]
cat("\n=== Split-PCoA sample counts ===\n")
cat("Milk kefir ids:", length(milk_ids), "  Water kefir ids:", length(water_ids), "\n")

p_milk  <- split_pcoa_panel(milk_ids,  "Milk kefir")
p_water <- split_pcoa_panel(water_ids, "Water kefir")

data.bray_metadata <- data.frame(Row.names = rownames(as.matrix(data.bray)))
data.bray_metadata_nrow_before_merge <- nrow(data.bray_metadata)
data.bray_metadata <- merge(data.bray_metadata, pcoa, by = "Row.names", all.x = TRUE, sort = FALSE)
# Stop if the merge added rows.
stopifnot("data.bray_metadata row count changed after merging pcoa -- check pcoa$Row.names for duplicates" =
            nrow(data.bray_metadata) == data.bray_metadata_nrow_before_merge)

t <- 
  adonis2(data.bray~data.bray_metadata[,"data_source_specific"])


if (!requireNamespace("pairwiseAdonis", quietly=TRUE)) devtools::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis", upgrade="never")
library(pairwiseAdonis)
# 999 permutations (default)
res<-pairwiseAdonis::pairwise.adonis(data.bray,data.bray_metadata$data_source_specific)


res<-pairwiseAdonis::pairwise.adonis(data.bray, data.bray_metadata[,"data_source_specific"])





# Beta-dispersion of each group
dispersion <- betadisper(data.bray, group =data.bray_metadata$data_source_specific)


permutest(dispersion)

# ANOVA on distances to group centroids
pathotype.disp.anova <- anova(dispersion) 



# Pairwise Tukey HSD between groups
pathotype.disp.TukeyHSD <- TukeyHSD(dispersion)


pathotype.anosim <- anosim(data.bray, group =data.bray_metadata$data_source_specific)

units <- data.frame(units=as.character(c("Mortensen et al - Water kefir", "This study - Milk kefir",       "This study - Water kefir",     "Walsh et al - Milk kefir" )))

units <- as.data.frame(units)
subset_data1 <- as.matrix(data.bray)
aov_tab <- c()

for (i in c("Mortensen et al - Water kefir", "This study - Milk kefir",       "This study - Water kefir",     "Walsh et al - Milk kefir" )){
  
  
  for (j in units$units){
    
    
    if(i==j){
      next
    }else{
      subset_data1 <- as.matrix(data.bray)
      subset_data1 <- subset_data1[which(rownames(subset_data1) %in% data.bray_metadata$Row.names[which(data.bray_metadata$data_source_specific %in% c(i, j))]),
                                   
                                   which(colnames(subset_data1) %in% data.bray_metadata$Row.names[which(data.bray_metadata$data_source_specific %in% c(i,j))])
                                   
      ]
      
      
      subset_metadata <-
        data.bray_metadata[which(data.bray_metadata$data_source_specific%in% c(i, j)),]
      
      t <- tryCatch(
        anosim(subset_data1, group = subset_metadata$data_source_specific),
        error = function(e) { message("anosim skipped (", i, " vs ", j, "): ", e$message); NULL }
      )
      if (!is.null(t))
      aov_tab <- rbind(aov_tab,data.frame(id=as.character(paste(i, "vs",j,sep=" ")),
                                          p_value=as.numeric(t$signif),
                                          R2=as.numeric(t$statistic)))
      
      
    }
    
    
  }
  
  units <- units[-c(which(units$units==j))]
}




###########################################################################################################################################################


# Dominant species of each sample (Kefir4All and published datasets)

###########################################################################################################################################################



dominanting_species=data.frame(sample_id=as.character(),
                               species=as.character(),
                               relative_abundance=as.numeric())
                              
metacache_long <-
  metacache |> pivot_longer(!sample_id, names_to = "species", values_to = "relative_abundance")

for (sample_name in metacache$sample_id){
  dominanting_species <-
    metacache_long |>
    filter(sample_id== sample_name) |>
    filter(relative_abundance==max(relative_abundance)) |>
    rbind(dominanting_species)
}

# Add metadata to the dominant species table
dominanting_species_nrow_before_merge <- nrow(dominanting_species)
dominanting_species <-
  merge(dominanting_species,total_metadata,by.x="sample_id",by.y="merge_column",all.x=TRUE)
# Stop if the merge added rows (duplicate merge_column in total_metadata).
stopifnot("dominanting_species row count changed after merging total_metadata -- check total_metadata for duplicate merge_column values" =
            nrow(dominanting_species) == dominanting_species_nrow_before_merge)
dominanting_species$group <- "milk"

dominanting_species$group[which(dominanting_species$`kefir type` %in% c("WL","WG"))] <- "water"

dominanting_species |>
  dplyr::select(species,`kefir type`,data_source) |>
  table()



species_of_interest <- 
c(

  levels(as.factor(
dominanting_species$species[ c(which(dominanting_species$group=="water" &
                                      dominanting_species$species %in% names(which(table(dplyr::select(  dominanting_species[which(dominanting_species$group=="water"),], species)) >=  length(levels(as.factor( dominanting_species$sample_id[which(dominanting_species$group=="water")])))*.1))))]

)),

levels(as.factor(
dominanting_species$species[ c(which(dominanting_species$group=="milk" &
                                        dominanting_species$species %in% names(which(table(dplyr::select(  dominanting_species[which(dominanting_species$group=="milk"),], species))>=  length(levels(as.factor( dominanting_species$sample_id[which(dominanting_species$group=="milk")])))*.1))))]



)))





dominanting_species_v2<- dominanting_species[which(dominanting_species$species %in% species_of_interest),]

########################################################################################################################
# Community types (dominant species) in milk and water kefir, with sample counts per
# dataset, from the dominant-species table above.
########################################################################################################################

dominanting_species_v2$kefir_group <- ifelse(dominanting_species_v2$group == "milk", "Milk kefir", "Water kefir")
dominanting_species_v2$dataset_label <- dplyr::case_when(
  dominanting_species_v2$group == "milk"  & dominanting_species_v2$data_source == "This study" ~ "Kefir4All - Milk kefir",
  dominanting_species_v2$group == "milk"  & dominanting_species_v2$data_source != "This study" ~ "Walsh et al - Milk kefir",
  dominanting_species_v2$group == "water" & dominanting_species_v2$data_source == "This study" ~ "Kefir4All - Water kefir",
  dominanting_species_v2$group == "water" & dominanting_species_v2$data_source != "This study" ~ "Breselge et al - Water kefir"
)

# Keep species that are the dominant species in >= 10% of samples within each group
# (milk or water). species_of_interest above is one list shared by both groups.
group_totals <- dominanting_species |>
  dplyr::distinct(sample_id, group) |>
  dplyr::count(group, name = "n_group_total")

species_prevalence <- dominanting_species_v2 |>
  dplyr::count(group, species, name = "n_species") |>
  dplyr::left_join(group_totals, by = "group") |>
  dplyr::mutate(prevalence = n_species / n_group_total)

cat("\n=== Species prevalence within group (dominant-species basis) -- kept if >= 10% ===\n")
print(species_prevalence |> dplyr::arrange(group, dplyr::desc(prevalence)))

keep_species <- species_prevalence |> dplyr::filter(prevalence >= 0.1)
dominanting_species_v3 <- dominanting_species_v2 |>
  dplyr::semi_join(keep_species, by = c("group", "species"))

cat("\n=== Community types observed (dominant species), sample counts by dataset ===\n")
print(table(dominanting_species_v3$species, dominanting_species_v3$dataset_label))

community_type_counts <- dominanting_species_v3 |>
  dplyr::count(kefir_group, dataset_label, species, name = "n_samples")

species_order <- community_type_counts |>
  dplyr::group_by(species) |>
  dplyr::summarise(total = sum(n_samples), .groups = "drop") |>
  dplyr::arrange(dplyr::desc(total)) |>
  dplyr::pull(species)
community_type_counts$species <- factor(community_type_counts$species, levels = species_order)
community_type_counts$dataset_label <- factor(community_type_counts$dataset_label, levels = names(dataset_palette))

# Bar fill legend is hidden; an invisible geom_point layer supplies a legend with
# circular keys.
p_community_types <-
  ggplot(community_type_counts, aes(x = species, y = n_samples)) +
  geom_col(aes(fill = dataset_label), colour = "black", linewidth = 0.3, show.legend = FALSE) +
  geom_point(aes(x = species, y = 0, colour = dataset_label), size = 0, alpha = 0) +
  facet_wrap(~ kefir_group, scales = "free", nrow = 1) +
  scale_fill_manual(values = dataset_palette) +
  scale_colour_manual(values = dataset_palette) +
  labs(x = NULL, y = "Number of samples", colour = "Data source") +
  # Species labels wrapped onto short horizontal lines
  scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 14)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 12, face = "italic", colour = "black"),
        axis.text.y = element_text(size = 14),
        axis.title.y = element_text(size = 20),
        axis.ticks.x = element_blank(),
        strip.text = element_text(size = 22, face = "bold", colour = "black"),
        strip.background = element_rect(fill = "white", colour = "black"),
        panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        # Extra top margin for the panel label
        plot.margin = margin(t = 30, r = 5, b = 5, l = 5),
        plot.background = element_blank(),
        legend.position = "bottom",
        # Gap between each legend key and its label
        legend.text = element_text(size = 14, margin = margin(l = 4)),
        legend.title = element_text(size = 16),
        legend.spacing.x = unit(0.3, "cm"),
        legend.key.size = unit(1.1, "cm"),
        panel.border = element_blank(),
        panel.spacing = unit(1.5, "lines")) +
  # Legend keys enlarged and made opaque (the dummy points are size 0, alpha 0);
  # all four entries on one row.
  guides(colour = guide_legend(nrow = 1,
                                override.aes = list(size = 10, alpha = 1)))

# One shared "Data source" legend, taken from p_community_types (all four datasets present).
legend_combined <- cowplot::get_legend(p_community_types + theme(legend.position = "bottom"))

# Layout: panels A and B on the top row, panel C below. TOP_ROW_HEIGHT holds the
# coord_equal() panel height implied by FIG_WIDTH and panel_aspects plus the strip
# title, axis title and margins.
FIG_WIDTH         <- 15.5
TOP_ROW_HEIGHT    <- 8.6
LEGEND_HEIGHT     <- 0.65

########################################################################################################################
# Kefir4All community types over time (ggalluvial): change in each kefir line's
# dominant species across its timepoints. Kefir4All samples only; the published
# datasets have one timepoint per sample.
########################################################################################################################

library(ggalluvial)

stage_levels <- c("T0", "wk01", "wk05", "wk09", "wk13", "wk17", "wk21")
recode_stage <- function(x) {
  dplyr::recode(x, T1 = "wk01", T2 = "wk05", T3 = "wk09", T4 = "wk13", T5 = "wk17", T6 = "wk21", T0 = "T0")
}

alluvial_data <- dominanting_species_v3 |>
  dplyr::filter(data_source == "This study") |>
  dplyr::inner_join(
    kefir4all_metadata |> dplyr::select(merge_column, Sample, Stage),
    by = c("sample_id" = "merge_column")
  ) |>
  dplyr::filter(!is.na(Stage), Stage %in% c("T0", "T1", "T2", "T3", "T4", "T5", "T6")) |>
  dplyr::mutate(Stage = factor(recode_stage(Stage), levels = stage_levels),
                kefir_group = ifelse(group == "milk", "Milk kefir", "Water kefir"),
                # Grain and liquid of the same participant and stage are tracked as
                # separate lines, so each (alluvium, Stage) pair has one row.
                compartment = ifelse(`kefir type` %in% c("MG", "WG"), "Grain", "Liquid"),
                participant_line = paste(Sample, compartment, sep = "_"))

cat("\n=== Kefir4All alluvial: sample counts per Stage x kefir type ===\n")
print(table(alluvial_data$Stage, alluvial_data$kefir_group))

participant_counts <- alluvial_data |> dplyr::distinct(participant_line, kefir_group, compartment) |>
  dplyr::count(kefir_group, compartment)
cat("\nDistinct participant lines per kefir type x compartment:\n")
print(participant_counts)

# Participant lines with more than one timepoint
line_stage_counts <- alluvial_data |> dplyr::distinct(participant_line, Stage, kefir_group) |>
  dplyr::count(participant_line, kefir_group, name = "n_timepoints")
cat("\nParticipant lines with >1 timepoint (the ones an alluvial ribbon actually tracks):\n")
print(line_stage_counts |> dplyr::filter(n_timepoints > 1) |> dplyr::count(kefir_group))

# If any (participant_line, Stage) pair has more than one row, report it and keep
# the first.
dupes <- alluvial_data |> dplyr::count(participant_line, Stage) |> dplyr::filter(n > 1)
if (nrow(dupes) > 0) {
  cat("\nWARNING:", nrow(dupes), "(participant_line, Stage) pairs still have >1 row -- deduplicating (keeping first):\n")
  print(dupes)
  alluvial_data <- alluvial_data |> dplyr::group_by(participant_line, Stage) |> dplyr::slice(1) |> dplyr::ungroup()
}

species_palette <- setNames(
  scales::hue_pal()(length(unique(alluvial_data$species))),
  sort(unique(alluvial_data$species))
)

p_alluvial <-
  ggplot(alluvial_data, aes(x = Stage, stratum = species, alluvium = participant_line, fill = species)) +
  ggalluvial::geom_flow(stat = "alluvium", alpha = 0.7, colour = "darkgray") +
  ggalluvial::geom_stratum(width = 0.5) +
  # Grain and liquid in separate panel rows
  facet_grid(compartment ~ kefir_group, scales = "free_x") +
  scale_fill_manual(values = species_palette, name = "Community type (dominant species)") +
  labs(x = NULL, y = "Number of samples") +
  theme_bw(base_size = 11) +
  # Legend at the top, two rows, labels on one line each.
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 12),
        axis.text.y = element_text(size = 14),
        axis.title.y = element_text(size = 20),
        strip.text = element_text(size = 22, face = "bold", colour = "black"),
        strip.background = element_rect(fill = "white", colour = "black"),
        panel.border = element_blank(),
        legend.position = "top",
        legend.text = element_text(size = 14, face = "italic"),
        legend.title = element_text(size = 16),
        legend.spacing.x = unit(1.5, "cm"),
        legend.key.spacing.x = unit(1.5, "cm")) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE, title.position = "top"))

########################################################################################################################
# Full Figure 4: split PCoAs (A, B) with the shared data-source legend, and the
# Kefir4All community-type alluvial plot (C). The bar chart p_community_types is
# not included; only its legend is used.
########################################################################################################################

AB_grid <- cowplot::plot_grid(p_milk + theme(legend.position = "none"),
                               p_water + theme(legend.position = "none"),
                               nrow = 1, labels = c("A.", "B."), label_size = 20,
                               rel_widths = c(panel_aspects[["Milk kefir"]], panel_aspects[["Water kefir"]]),
                               align = "hv", axis = "tb")

AB_with_legend <- cowplot::plot_grid(AB_grid, legend_combined, ncol = 1,
                                      rel_heights = c(TOP_ROW_HEIGHT, LEGEND_HEIGHT))

c_grid <- cowplot::plot_grid(p_alluvial, labels = "C.", label_size = 20)

AB_HEIGHT <- TOP_ROW_HEIGHT + LEGEND_HEIGHT
C_HEIGHT  <- 11

p_figure4_full <- cowplot::plot_grid(AB_with_legend, c_grid, ncol = 1,
                                      rel_heights = c(AB_HEIGHT, C_HEIGHT))

ggsave(file.path(FIGURES_DIR, "Figure_4_full.tiff"), p_figure4_full,
       width = FIG_WIDTH, height = AB_HEIGHT + C_HEIGHT, dpi = 300, compression = "lzw", bg = "white")
ggsave(file.path(FIGURES_DIR, "Figure_4_full_preview.png"), p_figure4_full,
       width = FIG_WIDTH, height = AB_HEIGHT + C_HEIGHT, dpi = 150, bg = "white")
# save_figure() writes the provenance copy; no random seed is used in this script.
save_figure(p_figure4_full, file.path(FIGURES_DIR, "Figure_4_full"),
            width_mm = FIG_WIDTH * 25.4, height_mm = (AB_HEIGHT + C_HEIGHT) * 25.4,
            source = file.path(DATA_DIR, "04_metacache_total_species_profile.csv"), seed = NULL)
cat("\nWrote:", file.path(FIGURES_DIR, "Figure_4_full.tiff"), "\n")
