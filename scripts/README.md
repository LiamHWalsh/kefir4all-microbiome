# scripts/

## Folder structure

```
scripts/
├── unix_scripts/                 Command-line pipeline run on the sequencing data
├── plotting/                     Shared plotting helper (figure theme, saving, provenance)
└── r_scripts/
    ├── figure_style.R            Shared figure style
    ├── 00_metadata/              Builds the technical sample metadata table
    ├── 03_mag_classification/    MAG taxonomy, novel species, dRep clustering
    ├── 04_taxonomic_profiling/   MetaCache community analysis and models
    ├── 05_functional_profiling/  SUPER-FOCUS and resistome
    ├── 06_strain_profiling/      inStrain, StrainPhlAn4 and dRep strain analyses
    ├── 07_metabolomics/          Volatile (VOC) analysis
    ├── supplementary_notes/      Supplementary Notes 6 and 7
    └── ena_submission/           ENA submission helper
```

## Scripts and the results they produce

Status: ✅ output checked against the manuscript figure; ⚠️ known open issue,
described in the row.

### Figures

| Script (`r_scripts/`) | Result | Status |
|---|---|---|
| `04_taxonomic_profiling/04_taxonomic_profiling.R` | Figure 2 | ✅ |
| `04_taxonomic_profiling/community_changes_v3.R` | Figure 3 | ✅ |
| `04_taxonomic_profiling/04_community_types.R` | Figure 4 | ✅ |
| `04_taxonomic_profiling/04_environmental_microbes_v2.R` | Figure 5 | ✅ |
| `06_strain_profiling/06_figure6_method_comparison.R` | Figure 6 | ✅ Layout matches the manuscript; panel A counts all datasets (Kefir4All and published) together |
| `06_strain_profiling/06_strain_profiling.R` | Figure 7 | ✅ |
| `06_strain_profiling/06_instrain_temporal_alluvial.R` | Figure 8 | ✅ |
| `04_taxonomic_profiling/04_community_stability_v2.R` | Extended Data Figure 1 | ✅ |
| `06_strain_profiling/06_supp_strainphlan_ani.R` | Extended Data Figure 2 | ✅ Inputs include `data/06_mutation/` and `data/mag_metadata_processed_v1.csv.gz` |
| `04_taxonomic_profiling/04_supp_taxonomic_profiling.R` | Extended Data Figure 3 | ✅ |
| `04_taxonomic_profiling/04_supp_superfocus_t0_boxplot.R` | Supplementary Figure 1 | ✅ |
| `05_functional_profiling/05_resistome.R` | Supplementary Figure 2 | ✅ |
| `07_metabolomics/07_metabolomics.R` | Supplementary Figure 3 | ✅ Layout matches the manuscript; every significant volatile is labelled, and envfit permutations are seeded so the labelled set is the same on every run. Needs `data/private/`. The script stops later at a `clusterboot` step, after the figure is saved |
| `04_taxonomic_profiling/04_supp_mantel_gower.R` | Supplementary Figure 4 | ✅ |
| `06_strain_profiling/06_supp_instrain_pointrange.R` | Supplementary Figure 5 | ✅ |
| — | Supplementary Figure S6A | ⚠️ Input data is in `data/06_polymorphic/`; no script yet |
| `03_mag_classification/03_drep_cluster_breakdown.R` | Supplementary Figure S6B | ⚠️ No manuscript image to compare against |
| `06_strain_profiling/06_supp_strain_profiling.R` | Supplementary Figure S6E | ⚠️ No manuscript image to compare against |

### Tables, statistics and notes

| Script (`r_scripts/`) | Result |
|---|---|
| `03_mag_classification/03_mag_taxonomy.R` | Supplementary Table S1 |
| `03_mag_classification/03_mag_novel_species_summary.R` | Supplementary Table S2 |
| `04_taxonomic_profiling/community_turnover_mixed_v1.R` | Figure 3 statistics: taxonomic turnover between consecutive visits |
| `04_taxonomic_profiling/functional_volatile_turnover_bayesian_v1.R` | Functional and volatile turnover models |
| `04_taxonomic_profiling/taxonomic_diversity_bayesian_v1.R` | Taxonomic diversity models |
| `05_functional_profiling/resistome_diversity_bayesian_v1.R` | Resistome diversity models |
| `05_functional_profiling/superfocus_diversity_bayesian_v1.R` | SUPER-FOCUS diversity models |
| `04_taxonomic_profiling/04_community_stability_v3.R` | Interval functions used by the two turnover models |
| `supplementary_notes/Supplementary_Note_6_analysis.R` | Supplementary Note 6 |
| `supplementary_notes/Supplementary_Note_7_analysis.R` | Supplementary Note 7 |

### Input builders

| Script (`r_scripts/`) | Builds |
|---|---|
| `00_metadata/00_build_sample_metadata_technical.R` | `data/sample_metadata_technical.csv` |
| `04_taxonomic_profiling/build_metacache_full_profile.R` | `data/04_metacache_total_full_profile.csv`, from the raw MetaCache reports |

## unix_scripts/

The upstream metagenomics workflow: read trimming and host decontamination,
assembly, binning and MAG classification (CheckM, BUSCO, GTDB-Tk, dRep),
taxonomic and functional profiling (MetaCache, MetaPhlAn, SUPER-FOCUS,
antimicrobial resistance), and strain profiling (inStrain, StrainPhlAn 4).
These record the commands that were run on the cluster rather than turn-key
scripts; see the manuscript Methods for full parameters. SLURM notification
addresses are set to `your.email@example.org`.
