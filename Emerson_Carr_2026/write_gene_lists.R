#!/usr/bin/env R
library(tidyverse)

# Step 1: Loading rMATS files for dysregulated genes in each condition
SCA_WT_8wk_SE <- read.delim(
  "/network/rit/lab/shorrock_lab/BNelthrope/Projects/SCA3_ASOTreated/Cerebellum/rmats/8wks/Vehicle_WT_Alt_Splicing/SE.MATS.JCEC.txt"
)
SCA_WT_16wk_SE <- read.delim(
  "/network/rit/lab/shorrock_lab/BNelthrope/Projects/SCA3_ASOTreated/Cerebellum/rmats/16wks/Vehicle_WT_Alt_Splicing/SE.MATS.JCEC.txt"
)
SCA_WT_65wk_SE <- read.delim(
  "/network/rit/lab/shorrock_lab/BNelthrope/Projects/SCA3_ASOTreated/Cerebellum/rmats/65wks/Vehicle_WT_Alt_Splicing/SE.MATS.JCEC.txt"
)
mouse_KI_SE <- read.delim(
  "/network/rit/lab/shorrock_lab/JEmerson/bafnew/Alternative_Splicing_Analysis_WT_KI/SE.MATS.JCEC.txt"
)
human_SE <- read.delim(
  "/network/rit/lab/shorrock_lab/JEmerson/human/Alternative_Splicing_Analysis_human/SE.MATS.JCEC.txt"
)

# Step 2: Filtering for standards of significance as defined in the paper
SCA_WT_8wk_SE_filtered <- SCA_WT_8wk_SE %>%
  filter(
    FDR < 0.05,
    abs(IncLevelDifference) > 0.1
  )
SCA_WT_16wk_SE_filtered <- SCA_WT_16wk_SE %>%
  filter(
    FDR < 0.05,
    abs(IncLevelDifference) > 0.1
  )
SCA_WT_65wk_SE_filtered <- SCA_WT_65wk_SE %>%
  filter(
    FDR < 0.05,
    abs(IncLevelDifference) > 0.1
  )
mouse_KI_SE_filtered <- mouse_KI_SE %>%
  filter(FDR < 0.05, abs(IncLevelDifference) > 0.1)
human_SE_filtered <- human_SE %>%
  filter(FDR < 0.05, abs(IncLevelDifference) > 0.1)

# Step 3: Selecting just the gene symbol
wk8_genes <- SCA_WT_8wk_SE_filtered %>% select(geneSymbol)
wk16_genes <- SCA_WT_16wk_SE_filtered %>% select(geneSymbol)
wk65_genes <- SCA_WT_65wk_SE_filtered %>% select(geneSymbol)
mouse_KI_genes <- mouse_KI_SE_filtered %>% select(geneSymbol)
human_genes <- human_SE_filtered %>% select(geneSymbol)

# Step 4: Writing files
write_csv(wk8_genes, "8wk_genes.csv")
write_csv(wk16_genes, "16wk_genes.csv")
write_csv(wk65_genes, "65wk_genes.csv")
write_csv(mouse_KI_genes, "mouse_KI_genes.csv")
write_csv(human_genes, "human_genes.csv")

# Step 5: Rescue analysis
# This makes use of my spliceRescue package which will be published very soon
# For now I'm manually loading the files from disk,
# but once I publish the package
# I will just call it with library(spliceRescue)
source("/network/rit/lab/shorrock_lab/BCarr/spliceRescue/R/build_rescue_df.R")
source(
  "/network/rit/lab/shorrock_lab/BCarr/spliceRescue/R/build_treatment_dataframe.R"
)
source("/network/rit/lab/shorrock_lab/BCarr/spliceRescue/R/helpers.R")

# Step 6: Loading all ASO data
SCA_ASO_16wk_cerebellum <- "/network/rit/lab/shorrock_lab/BNelthrope/Projects/SCA3_ASOTreated/Cerebellum/ASO_Analysis/rmats/output/Q84_ASO_Alt_Splicing"
SCA_WT_16wk_cerebellum <- "/network/rit/lab/shorrock_lab/BNelthrope/Projects/SCA3_ASOTreated/Cerebellum/rmats/16wks/Vehicle_WT_Alt_Splicing"
ASO_WT_16wk_cerebellum <- "/network/rit/lab/shorrock_lab/BNelthrope/Projects/SCA3_ASOTreated/Cerebellum/ASO_Analysis/rmats/output/ASO_WT_Alt_Splicing"

# Step 7: Building the ASO dataframe
cerebellum_SE <- build_treatment_dataframe(
  treatment_wildtype = ASO_WT_16wk_cerebellum,
  treatment_disease = SCA_ASO_16wk_cerebellum,
  disease_wildtype = SCA_WT_16wk_cerebellum,
  group1_labels = c("Q84_ASO", "WT_Veh"),
  group2_labels = c("Q84_ASO", "Q84_Veh"),
  group3_labels = c("Q84_Veh", "WT_Veh"),
  splicing_class = "SE"
)

# Step 8: Selecting all rescued genes
rescued_genes <- cerebellum_SE %>%
  build_rescue_df(
    wildtype_label = "WT_Veh",
    disease_label = "Q84_Veh",
    treatment_label = "Q84_ASO",
    disease_FDR = 0.05,
    disease_dPSI = 0.1
  ) %>%
  filter(!Category %in% c("NR", "Opp", "NDFT")) %>%
  select(geneSymbol)

# Step 9: Writing csv
write_csv(rescued_genes, "ASO_rescued_genes.csv")
