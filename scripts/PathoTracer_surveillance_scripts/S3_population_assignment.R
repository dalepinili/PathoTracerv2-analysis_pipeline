####This script contains a step in genotyping and population assignment using the output from KASP genotyping
##Specifically, this converts genotype into binary calls (0 = reference, 1 = alternative) for population assignment. Lineage and population markers
##rely on the alternative calls for the assignment of the samples into respective lineage or population.
##reference isolate results are included here, but are not included in the Xoo and Xoc population surveillance of the PathoTracer
##Input datasets are available in https://doi.org/10.5281/zenodo.25586063

#set directory
setwd("PathoTracer_analysis_pipeline/")

#load libraries
library(tidyverse)
library(dplyr)
library(tidyr)
library(readr)
library(stringi)
library(openxlsx)

#import expected genotype data for the 40 SNP markers
all_markers <- read.csv("Data/PathoTracer_markers.csv",header=T) %>% arrange(SNPID)
marker_list <- all_markers %>% pull(SNPID)

#import reference isolates passport and adjusted genotype data
ref_passport <- read.csv("reference_strains_passport.csv",header=T)
ref_list <- read.csv("reference_strains_passport.csv",header=T) %>%
  pull(SubjectID)
ref_iso <- unique(ref_passport$Isolate.name)
geno_binary <- read.csv("Results/Markervalidation_isolate_genotype.csv",header=T) #output from Mark validation script

#import field-collected samples passport and adjusted genotype data
orig_data <- read.csv("Results/consolidated_Intertek_adjoutput.csv",header=T) %>%
  filter(!SubjectID %in% ref_list) %>%
  filter(SNPID %in% marker_list) %>%
  filter(SubjectID != "NTC")
sample_passport <- read.csv("sample_passport.csv",header=T) %>%
  filter(SubjectID != "NTC") %>%
  arrange(Country,Province)

#clean the field-collected samples genotype to remove unwanted calls
missing_codes <- c("?", "??", "N:N", "NN", "--", "-", "Uncallable", 
                   "no call", "NoCall", "0:0", "")
piv_call <- orig_data %>%
  mutate(Recall = if_else(Recall %in% missing_codes, NA_character_, Recall))


#check heterozygous calls
heterozygous_d <- piv_call %>%
  filter(Recall == Mixed_call1) %>%
  filter(total > 2.5)

#convert calls to binary, ignore heterozygous calls
piv_binary <- piv_call %>%
  #left_join(all_markers, by = "SNPID") %>%
  mutate(
    binary_call = case_when(
      is.na(Call) ~ NA_integer_,
      Call == Alternative_call ~ 1L,
      Call == Mixed_call1 ~ 1L,
      TRUE ~ 0L
    )
  ) %>%
  select(SubjectID, SNPID, binary_call) %>%
  pivot_wider(
    names_from = SNPID,
    values_from = binary_call
  )

piv_binary$dup <- duplicated(piv_binary$SubjectID)
sum(piv_binary$dup == "TRUE")

full_call <- geno_binary %>% dplyr::rename("SubjectID"="Isolate.name") %>% dplyr::select(-c(Lineage,Axoo_pop)) %>%
  bind_rows(piv_binary %>% dplyr::select(-dup))

#establish the reference columns for population assignment (*_Calls, *_MN)
#*_MN counts how many marker have alternative call per lineage/population
#*_Calls reflects the called population based on *_MN
popcall <- full_call %>%
  rowwise() %>%
  # Lineage calls
  mutate(
    Lin1_Call = case_when(snpOS00653 == 1 ~ "Lin_1", TRUE ~ NA_character_),
    Lin2_MN = if (all(is.na(c(snpOS00656,snpOS00659,snpOS00658)))) {
      NA_real_
    } else {
      sum(c(snpOS00656,snpOS00658,snpOS00659), na.rm = TRUE)},
    Lin2_Call = case_when(Lin2_MN >= 1 ~ "Lin_2", TRUE ~ NA_character_),
    Lin3_Call = case_when(snpOS00652 == 1 ~ "Lin_3", TRUE ~ NA_character_),
    Xoc_Call = case_when(snpOS00699 == 1 ~ "Xoc", TRUE ~ NA_character_)) %>%
  # AXoo calls
  mutate(
    AXoo1_MN = if (all(is.na(c(snpOS00669,snpOS00346,snpOS00683)))) {
      NA_real_
    } else {
      sum(c(snpOS00669,snpOS00346,snpOS00683), na.rm = TRUE)},
    AXoo1_Call = case_when(AXoo1_MN >= 1 ~ "AXoo1", TRUE ~ NA_character_),
    AXoo2_Call = case_when(snpOS00670 == 1 ~ "AXoo2", TRUE ~ NA_character_),
    AXoo3_Call = case_when(snpOS00673 == 1 ~ "AXoo3", TRUE ~ NA_character_),
    AXoo4_MN = if (all(is.na(c(snpOS00674,snpOS00676)))) {
      NA_real_
    } else {
      sum(c(snpOS00674,snpOS00676), na.rm = TRUE)},
    AXoo4_Call = case_when(AXoo4_MN >= 1 ~ "AXoo4", TRUE ~ NA_character_),
    AXoo5_Call = case_when(snpOS00679 == 1 ~ "AXoo5", TRUE ~ NA_character_),
    AXoo6_MN = if (all(is.na(c(snpOS00680,snpOS00681)))) {
      NA_real_
    } else {
      sum(c(snpOS00680,snpOS00681), na.rm = TRUE)},
    AXoo6_Call = case_when(AXoo6_MN >= 1 ~ "AXoo6", TRUE ~ NA_character_),
    AXoo7_MN = if (all(is.na(c(snpOS00343,snpOS00344)))) {
      NA_real_
    } else {
      sum(c(snpOS00343,snpOS00344), na.rm = TRUE)},
    AXoo7_Call = case_when(AXoo7_MN >= 1 ~ "AXoo7", TRUE ~ NA_character_),
    AXoo8_MN = if (all(is.na(c(snpOS00342,snpOS00684,snpOS00686,snpOS00688)))) {
      NA_real_
    } else {
      sum(c(snpOS00342,snpOS00684,snpOS00686,snpOS00688), na.rm = TRUE)},
    AXoo8_Call = case_when(AXoo8_MN >= 1 ~ "AXoo8", TRUE ~ NA_character_),
    AXoo9_MN = if (all(is.na(c(snpOS00341,snpOS00690,snpOS00692,snpOS00694)))) {
      NA_real_
    } else {
      sum(c(snpOS00341,snpOS00690,snpOS00692,snpOS00694), na.rm = TRUE)},
    AXoo9_Call = case_when(AXoo9_MN >= 1 ~ "AXoo9", TRUE ~ NA_character_),
    AXoo10_MN = if (all(is.na(c(snpOS00664,snpOS00695,snpOS00696,snpOS00698)))) {
      NA_real_
    } else {
      sum(c(snpOS00664,snpOS00695,snpOS00696,snpOS00698), na.rm = TRUE)},
    AXoo10_Call = case_when(AXoo10_MN >= 1 ~ "AXoo10", TRUE ~ NA_character_),
    AXoo11_MN = if (all(is.na(c(snpOS00661,snpOS00662)))) {
      NA_real_
    } else {
      sum(c(snpOS00661,snpOS00662), na.rm = TRUE)},
    AXoo11_Call = case_when(AXoo11_MN >= 1 ~ "AXoo11", TRUE ~ NA_character_),
    AXoo12_MN = if (all(is.na(c(snpOS00667,snpOS00666,snpOS00701,snpOS00703,snpOS00704,
                                snpOS00707,snpOS00709,snpOS00339)))) {
      NA_real_
    } else {
      sum(c(snpOS00667,snpOS00666,snpOS00701,snpOS00703,snpOS00704,snpOS00707,snpOS00709,snpOS00339), na.rm = TRUE)},
    AXoo12_Call = case_when(AXoo12_MN >= 1 ~ "AXoo12", TRUE ~ NA_character_)) %>%
  ungroup()

#this sets the final population call per sample
popcall_summary <- popcall %>%
  rowwise() %>%
  mutate(
    valid_AXoo = list(
      c(
        if (!is.na(Lin1_Call) && !is.na(AXoo1_Call)) "AXoo1" else character(0),
        if (!is.na(Lin1_Call) && !is.na(AXoo2_Call)) "AXoo2" else character(0),
        if (!is.na(Lin1_Call) && !is.na(AXoo3_Call)) "AXoo3" else character(0),
        
        if (!is.na(Lin2_Call) && !is.na(AXoo4_Call)) "AXoo4" else character(0),
        if (!is.na(Lin2_Call) && !is.na(AXoo5_Call)) "AXoo5" else character(0),
        if (!is.na(Lin2_Call) && !is.na(AXoo6_Call)) "AXoo6" else character(0),
        if (!is.na(Lin2_Call) && !is.na(AXoo7_Call)) "AXoo7" else character(0),
        if (!is.na(Lin2_Call) && !is.na(AXoo8_Call)) "AXoo8" else character(0),
        if (!is.na(Lin2_Call) && !is.na(AXoo9_Call)) "AXoo9" else character(0),
        
        if (!is.na(Lin3_Call) && !is.na(AXoo10_Call)) "AXoo10" else character(0),
        if (!is.na(Lin3_Call) && !is.na(AXoo11_Call)) "AXoo11" else character(0),
        if (!is.na(Lin3_Call) && !is.na(AXoo12_Call)) "AXoo12" else character(0)
      )
    )
  ) %>%
  mutate(
    n_AXoo = length(valid_AXoo),
    Population_Call = case_when(
      !is.na(Xoc_Call) ~ "Xoc",
      n_AXoo == 1 ~ valid_AXoo[1],
      n_AXoo > 1 ~ "Ambiguous",
      TRUE ~ "Unassigned"
    )
  ) %>%
  dplyr::select(-valid_AXoo) %>%
  ungroup() %>%
  arrange(SubjectID)

meta_d <- ref_passport %>% dplyr::select(Isolate.name,Province,Country,Year) %>%
  distinct() %>%
  dplyr::rename("SubjectID"="Isolate.name") %>%
  bind_rows(sample_passport %>% dplyr::select(SubjectID,Province,Country,Year))

working_data <- popcall_summary %>%
  left_join(meta_d, by = "SubjectID") %>%
  filter(!is.na(Country))

write.csv(working_data,"Results/Xoo_monitoring_data_main.csv", row.names = FALSE)





