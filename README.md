### This repository is for the project: "For colonization success, should hosts and microbes travel alone, together, or swap partners along the way?".

Usui, T., Yu, J., Frederickson, M.F. (2026)


**Online correction (December 2026):** We detected an error in the Greengenes2 reference backbone (McDonald et al. 2024 Nature Biotechnology, 42: 715-718), which is mis-classifying a chloroplast sequence as a bacterium in the family Marinilabiliaceae (JC017 sp004296775) in version 2022.10, or as a cyanobacterium in the family Coleofasciculaceae (Caldora sp010672925) in version 2024.09. We have now removed this sequence from all analyses. The published paper has been updated to reflect this error.

The original version of the code and data has been preserved under the [v1.0 tag](https://github.com/takujiusui/Common_Cointroduction/tree/v1.0).

All scripts and data are in code and data folders, respectively.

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

