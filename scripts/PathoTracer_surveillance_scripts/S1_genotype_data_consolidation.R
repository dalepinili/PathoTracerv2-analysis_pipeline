####This script contains a step in genotyping and population assignment using the output from KASP genotyping
##Specifically, this merges all genotyping output from Intertek
##Input datasets are available in https://doi.org/10.5281/zenodo.25586063


#set directory
setwd("PathoTracer_analysis_pipeline/")

#load libraries
library(readxl)
library(dplyr)
library(reshape)
library(reshape2)
library(tidyr)

#import files to merge
files <- list.files(
  path = "Intertek_output",
  full.names = TRUE
)

cols_to_keep <- c("DaughterPlate","MasterPlate","MasterWell","Call","X","Y","SNPID","SubjectID","DaughterWell")

extract_genotype_table <- function(filepath) {
  lines <- readLines(filepath, warn = FALSE)
  start_idx <- grep("Data", lines)[1]
  header_idx <- start_idx + 1
  blank_after <- which(lines[(header_idx + 1):length(lines)] == "")
  if (length(blank_after) > 0) {
    end_idx <- header_idx + blank_after[1] - 1
  } else {
    end_idx <- length(lines)
  }
  table_text <- lines[header_idx:end_idx]
  df <- read_csv(
    paste(table_text, collapse = "\n"),
    show_col_types = FALSE,
    col_types = cols(.default = col_character()))
  missing_cols <- setdiff(cols_to_keep, names(df))
  if (length(missing_cols) > 0) {
    warning(paste("Missing columns in", basename(filepath), ":", paste(missing_cols, collapse = ", ")))
  }
  df <- df %>% select(any_of(cols_to_keep))
  df$Source_File <- basename(filepath)
  df
}

all_data <- lapply(files, extract_genotype_table) %>%
  bind_rows()

colSums(is.na(all_data))
missing <- all_data %>% filter(is.na(SubjectID) | SubjectID == "") %>% select(Source_File, everything())
unique(missing$Call)
#confirmed that the missing value indicate those samples as NTC

final_rawdata <- all_data %>%
  mutate(SubjectID = ifelse(is.na(SubjectID) | SubjectID == "", "NTC", SubjectID))

write_csv(final_rawdata, "Results/consolidated_Intertek_rawoutput.csv")



