####This script contains a step in genotyping and population assignment using the output from KASP genotyping
##Specifically, this adjust the genotype data using the fluorescence information for FAM and HEX, as established
##in the study.


#set directory
setwd("PathoTracer_analysis_pipeline/")

#load libraries
library(readxl)
library(dplyr)
library(reshape)
library(reshape2)
library(tidyr)

#import the consolidate genotyping data
genotype <- read.csv("Results/consolidated_Intertek_rawoutput.csv",header=T)

#import the expected genotypes of the 40 SNP markers
all_markers <- read.csv("Data/PathoTracer_markers.csv",header=T) %>%
  arrange(SNPID)

#establishing the baseline fluorescence (to determine if sample should be called or not)
NTC_data <- genotype %>% filter(SubjectID == "NTC")
hist(NTC_data$X,breaks=50)
X_median <- median(NTC_data$X)
hist(NTC_data$Y,breaks=50)
Y_median <- median(NTC_data$Y)

#thresholds for the genotype
#this is based on the fluorescence plot of reference isolates with sequence and kasp genotype
hi_cut <- 0.60    # ratio >= this -> FAM homozygote
lo_cut <- 0.375   # ratio <= this -> HEX homozygote

#adjusting the KASP genotype
calls <- genotype %>%
  left_join(all_markers %>% dplyr::select(-Mixed_call2), by = "SNPID") %>%
  mutate(
    total = X + Y,
    ratio = X / total) %>%
  rowwise() %>%
  mutate(
    Recall = case_when(
      X <= X_median & Y <= Y_median ~ "Uncallable",
      ratio >= hi_cut ~ Reference_call,
      ratio <= lo_cut ~ Alternative_call,
      TRUE            ~ Mixed_call1
    )
  ) %>%
  ungroup()

write.csv(calls, "Results/consolidated_Intertek_adjoutput.csv", row.names = FALSE)
