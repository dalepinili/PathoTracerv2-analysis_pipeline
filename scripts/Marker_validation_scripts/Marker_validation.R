####This script contains a supplementary step in genotyping and population assignment using the output from KASP genotyping
##Specifically, this evaluates the performance of the 40 SNP markers used in this study
##Input datasets are available in https://doi.org/10.5281/zenodo.25586063


#set directory
setwd("PathoTracer_analysis_pipeline/")

#load libraries
library(readxl)
library(dplyr)
library(reshape)
library(reshape2)
library(tidyr)
library(tidyverse)
library(irr)
library(dplyr)

#import the metadata or passport data of the reference isolates that were genotyped
passport <- read.csv("reference_strains_passport.csv",header=T)

#import the expected genotype data of the 40 SNP markers
all_markers <- read.csv("Data/PathoTracer_markers.csv",header=T)
marker_list <- all_markers %>% pull(SNPID)

#import the genotype data from the merged Intertek output
genotype <- read.csv("Results/consolidated_Intertek_adjoutput.csv",header=T) %>%
  right_join(passport %>% dplyr::select(SubjectID,Isolate.name),by="SubjectID") %>%
  right_join(all_markers %>% dplyr::select(SNPID),by="SNPID") %>%
  arrange(SNPID)
unique(genotype$Isolate.name) #should correspond to the number of entries in passport object

#clean the genotype to remove unwanted calls
missing_codes <- c("?", "??", "N:N", "NN", "--", "-", "Uncallable", 
                   "no call", "NoCall", "0:0", "")
geno_long_clean <- genotype %>%
  mutate(Recall = if_else(Recall %in% missing_codes, NA_character_, Recall)) %>%
  arrange(Isolate.name,SNPID)
unique(geno_long_clean$SNPID)

###for isolates with multiple entries, get the consensus
get_consensus_majority <- function(x, min_prop = 0.5) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  tab <- table(x)
  top_count <- max(tab)
  top_val <- names(tab)[which.max(tab)]
  # require the winner to clear a minimum proportion threshold
  if (top_count / length(x) < min_prop) return(NA_character_)
  # check for ties at the top
  if (sum(tab == top_count) > 1) return(NA_character_)  # tie = no clear consensus
  return(top_val)
}

geno_consensus <- geno_long_clean %>%
  group_by(Isolate.name, SNPID) %>%
  summarise(genotype_consensus = get_consensus_majority(Recall),
            n_reps = n(),
            n_conflicts = length(unique(na.omit(Recall))) > 1,
            .groups = "drop") %>%
  arrange(Isolate.name)
unique(geno_consensus$SNPID)

##convert genotypes to binary calls, convert to wide format
geno_binary <- geno_consensus %>%
  left_join(all_markers, by = "SNPID") %>%
  mutate(
    binary_call = case_when(
      is.na(genotype_consensus) ~ NA_integer_,
      genotype_consensus == Alternative_call ~ 1L,
      #genotype_consensus == Mixed_call1 ~ NA_integer_,
      #genotype_consensus == Mixed_call2 ~ NA_integer_,
      genotype_consensus == Mixed_call1 ~ 1L,
      genotype_consensus == Mixed_call2 ~ 1L,
      TRUE ~ 0L
    )
  ) %>%
  dplyr::select(Isolate.name, SNPID, binary_call) %>%
  pivot_wider(names_from = SNPID, values_from = binary_call) %>%
  left_join(passport %>% 
              dplyr::select(Isolate.name,Lineage_Ian,Axoo_pop_Ian) %>% 
              distinct(Isolate.name, Lineage_Ian, Axoo_pop_Ian, .keep_all = TRUE),
            by="Isolate.name") %>%
  dplyr::rename("Lineage"="Lineage_Ian","Axoo_pop"="Axoo_pop_Ian") %>%
  arrange(Isolate.name)
unique(geno_binary$Isolate.name) #should correspond with the number of unique isolates from reference passport

#count how many Xoo and Xoc isolates
sum(geno_binary$Axoo_pop == "Xoc", na.rm = TRUE)

#set the function for validation metrics
calc_metrics <- function(pred, truth){
  # Keep only non-missing SNP calls
  valid <- !is.na(pred)
  pred <- pred[valid]
  truth <- truth[valid]
  TP <- sum(pred == 1 & truth == 1)
  TN <- sum(pred == 0 & truth == 0)
  FP <- sum(pred == 1 & truth == 0)
  FN <- sum(pred == 0 & truth == 1)
  actual_positive <- TP + FN
  actual_negative <- TN + FP
  total <- TP + TN + FP + FN
  accuracy <- (TP + TN) / total
  sensitivity <- ifelse((TP + FN) == 0,NA,TP / (TP + FN))
  specificity <- ifelse((TN + FP) == 0,NA,TN / (TN + FP))
  precision <- ifelse((TP + FP) == 0,NA,TP / (TP + FP))
  bal_acc <- (sensitivity + specificity) / 2
  f1 <- ifelse(is.na(precision) |is.na(sensitivity) |
                 (precision + sensitivity) == 0,NA,2 * precision * sensitivity /(precision + sensitivity))
  mcc_denominator <- sqrt((TP + FP) *(TP + FN) *(TN + FP) *(TN + FN))
  mcc <- ifelse(mcc_denominator == 0,NA,((TP * TN) - (FP * FN)) /mcc_denominator)
  tibble(N = total,Missing = sum(!valid),
         TP = TP,
         TN = TN,
         FP = FP,
         FN = FN,
         Actual_Positive = actual_positive,
         Actual_Negative = actual_negative,
         Accuracy = accuracy,
         Balanced_Accuracy = bal_acc,
         Sensitivity = sensitivity,
         Specificity = specificity,
         Precision = precision,
         F1 = f1,
         MCC = mcc)}

#validation function
validate_markers <- function(data,
                             marker_map,
                             grouping_column,
                             level_name){
  map_dfr(seq_len(nrow(marker_map)), function(i){
    snp <- marker_map$SNP[i]
    target <- marker_map$Target[i]
    pred <- data[[snp]]
    truth <- ifelse(data[[grouping_column]] == target,1, 0)
    metrics <- calc_metrics(pred, truth)
    metrics %>%
      mutate(
        SNP = snp,
        Target = target,
        Level = level_name) %>%
      relocate(Level, SNP, Target)
  })
}

###import the expected correspondence of marker to each Xoo lineage and population
axoo_pop <- read.csv("Data/AXoopop_marker_list.csv",header=T)
lineage <- read.csv("Data/Lineage_marker_list.csv",header=T)

# lineage markers
lineage_results <- validate_markers(
  data = geno_binary,
  marker_map = lineage,
  grouping_column = "Lineage",
  level_name = "Lineage")

# AXoo markers
AXoo_results <- validate_markers(
  data = geno_binary,
  marker_map = axoo_pop,
  grouping_column = "Axoo_pop",
  level_name = "Axoo_pop")

# combine
final_results <- bind_rows(lineage_results,AXoo_results)
write.csv(final_results,"Results/Marker_validation_results.csv", row.names = FALSE)


