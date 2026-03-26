### This repository is for the project: "For colonization success, should hosts and microbes travel alone, together, or swap partners along the way?".

Usui, T., Yu, J., Frederickson, M.F. (2026)

All scripts and data are in [code](https://github.com/takujiusui/Common_CoIntroduction/tree/main/code) and [data](https://github.com/takujiusui/Common_CoIntroduction/tree/main/data) folders, respectively.

List of .R scripts in **code**:
1. `1_host_growth.R` --- analysis of host performance by treatment group
2. `2_initial_community.R` --- analysis of initial microbiome differences
3. `3_colonizing_community.R` --- analysis of microbiome change upon co-introduction
4. `4_host_pcoa_analysis.R` --- analysis of host performance by microbiome composition
5. `5_taxa_level_analysis.R` --- analysis of host performance via phylofactorization

List of data files in **data**:
1. `1_host_growth_subset.csv` --- host growth data subset to pops with full time-series only
2. `2_host_growth_all.csv` --- host growth data including censused populations
3. `3_taxonomy.csv` --- raw taxonomic data for phylofactor
4. `4_phyloseq_rare.rds` --- filtered and rarefied microbiome sequence data
5. `5_host_pcoa.csv` --- host growth data matched with PCOA axes of microbiome composition
6. `6_pairwise_growth_diffs.csv` --- pairwise differences in host growth matched to weighted unifrac distances

