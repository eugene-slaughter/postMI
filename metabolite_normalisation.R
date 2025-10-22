### Purpose: Normalise metabolite data using EigenMS

library(tidyverse)
library(here)
library(ProteoMM)
library(readxl)

# Load datasets

amide <- read_excel(here("amide.xlsx"), na = c("N/A")) |> 
          column_to_rownames("metab")

hilic <- read_excel(here("hilic.xlsx"), na = c("N/A")) |> 
          column_to_rownames("metab")

# Reorder samples to align with run order and prepare sample information

amide_info <- read_excel(here("runorder_amide.xlsx")) |> 
                mutate(tissue = if_else(str_detect(sample_name, "LV"), "LV",
                                if_else(str_detect(sample_name, "RV"), "RV",
                                if_else(str_detect(sample_name, "RA"), "RA",
                                if_else(str_detect(sample_name, "AO"), "AO",
                                if_else(str_detect(sample_name, "QC"), "QC", "NA"))))))

amide_info <- amide_info |> 
                filter(tissue != "QC") |> 
                mutate(biological_sample = TRUE)

amide <- amide[, amide_info |> pull(sample_name)]


hilic <- read_excel(here("hilic.xlsx"), na = c("N/A")) |> 
          column_to_rownames("metab")

hilic_info <- read_excel(here("runorder_hilic.xlsx")) |> 
                mutate(tissue = if_else(str_detect(sample_name, "LV"), "LV",
                                if_else(str_detect(sample_name, "RV"), "RV",
                                if_else(str_detect(sample_name, "RA"), "RA",
                                if_else(str_detect(sample_name, "AO"), "AO",
                                if_else(str_detect(sample_name, "QC"), "QC", "NA"))))))

hilic_info <- hilic_info |> 
                filter(tissue != "QC") |> 
                mutate(biological_sample = TRUE)

hilic <- hilic[, hilic_info |> pull(sample_name)]

# Retain subset of relevant samples

amide <- amide[, str_detect(colnames(amide), "ROB|3.145LV|6.048LV|6.056LV|7.004LV|7.080LV")]

colnames(amide) <- str_replace(colnames(amide), "AMIDE_(CASS)?", "")

hilic <- hilic[, str_detect(colnames(hilic), "ROB|3.145LV|6.048LV|6.056LV|7.004LV|7.080LV")]

colnames(hilic) <- str_replace(colnames(hilic), "HILIC_(CASS)?", "")

# Add additional sample information and log2 transform data

sample_info <- data.frame("sample_name" = colnames(amide),
                          "source" = c(rep("MI", 12), rep("Control", 5))) |> 
  mutate(tissue = if_else(str_detect(sample_name, "LV"), "LV",
                          if_else(str_detect(sample_name, "RV"), "RV", "RA")),
         tissue_source = str_c(tissue, source, sep = "_"))

amide_log <- convert_log2(amide)

hilic_log <- convert_log2(hilic)

# Apply EigenMS normalisation

amide_norm <- eig_norm1(amide_log, 
                        treatment = factor(sample_info$tissue_source),
                        prot.info = data.frame(rownames(amide_log), rownames(amide_log)))

amide_norm$h.c <- ceiling(dim(amide)[2] * 0.2)

amide_norm <- eig_norm2(amide_norm)

amide_norm <- amide_norm$normalized[, -c(1, 2)]

colnames(amide_norm) <- str_replace(colnames(amide_norm), "^X", "")

hilic_norm <- eig_norm1(hilic_log, 
                        treatment = factor(sample_info$tissue_source),
                        prot.info = data.frame(rownames(hilic_log), rownames(hilic_log)))

hilic_norm$h.c <- ceiling(dim(hilic)[2] * 0.2)

hilic_norm <- eig_norm2(hilic_norm)

hilic_norm <- hilic_norm$normalized[, -c(1, 2)]

colnames(hilic_norm) <- str_replace(colnames(hilic_norm), "^X", "")

# Write normalised data to RDS files

write_rds(amide_norm, here("amide_eig_norm.RDS"))

write_rds(hilic_norm, here("hilic_eig_norm.RDS"))