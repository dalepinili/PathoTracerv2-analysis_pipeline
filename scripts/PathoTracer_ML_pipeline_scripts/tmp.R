####This script contains a step in the PathoTracer machine learning pipeline
##Specifically, this step extracts the bioclimatic data from WorldClim database for the isolates used in model training and validation
##This also include the extraction of bioclimatic data for the field-collected samples included in the PathoTracer surveillance

#set directory
setwd("PathoTracer_analysis_pipeline/")

#load libraries
library(geodata)
library(terra)
library(dplyr)
library(sf)   
library(readr)
library(exactextractr)
library(stringi)
library(readxl)


########Extraction of bioclimate data for the isolates used in model training and validation



########Extraction of bioclimate data for the field-collected samples
# --------------------------
# 1. Load GADM Provinces
# --------------------------
gadm <- st_read("gadm_410-levels.gpkg", layer = "ADM_1")

# List of your target provinces
ref_passport <- read.csv("Data/reference_strains_passport.csv",header=T) %>%
  pull(Isolate.name)

path <- read.csv("Data/Xoo_monitoring_data_main.csv",fileEncoding = "UTF-8",header=T) %>%
  filter(!SubjectID %in% ref_passport) %>%
  filter(Population_Call != "Ambiguous") %>%
  filter(Population_Call != "Unassigned") %>%
  filter(Population_Call != "Xoc") %>%
  filter(!is.na(Province) & Province != "") %>%
  mutate(
    location_code = paste(Country, Province, sep = "_"),
    location_code = stri_trans_general(
      location_code,
      "Latin-ASCII"
    ),
    location_code = toupper(location_code),
    location_code = gsub("[^A-Z0-9]+", "_", location_code),
    location_code = gsub("^_|_$", "", location_code)
  )

target_provinces <- unique(path$location_code)  # customize this list
target_provinces
country_list <- c("Bangladesh","Burundi","Cambodia","India","Indonesia","Kenya","Madagascar","Myanmar","Pakistan","Philippines","Tanzania","Uganda","Vietnam")

provinces <- gadm %>%
  filter(COUNTRY %in% country_list) %>%
  mutate(
    location_code = paste(COUNTRY, NAME_1, sep = "_"),
    location_code = stri_trans_general(
      location_code,
      "Latin-ASCII"
    ),
    location_code = toupper(location_code),
    location_code = gsub("[^A-Z0-9]+", "_", location_code),
    location_code = gsub("^_|_$", "", location_code)
  ) %>%
  filter(location_code %in% target_provinces)

#check if provinces are duplicated
provinces %>% filter(duplicated(NAME_1) | duplicated(NAME_1, fromLast = TRUE))

# Convert to SpatVector for terra
provinces_v <- vect(provinces)

# --------------------------
# 2. Load WorldClim TMP Data, calculate annual mean temperature
# --------------------------
bioclim_data <- worldclim_global(var = "bioc", res = 10)   # res = 10 minutes
vals <- terra::extract(bioclim_data,provinces_v,fun = mean,na.rm = TRUE,bind = TRUE)
bioc_df <- as.data.frame(vals)
bioc_df <- bioc_df %>%
  group_by(location_code) %>%
  summarize(across(wc2.1_10m_bio_1:wc2.1_10m_bio_19, \(x) mean(x,na.rm=T))) %>%
  ungroup()

#merging climate data with Xoo metadata
path_data <- path %>%
  left_join(bioc_df,by="location_code") %>%
  arrange(Country,Province) %>%
  filter(!is.na(wc2.1_10m_bio_1))
sum(is.na(path_data$wc2.1_10m_bio_5))
path_data %>% filter(is.na(wc2.1_10m_bio_1))

write.csv(path_data,"SupplementaryData/OCT05_PathoTracer_data_bioclim.csv",row.names = F)