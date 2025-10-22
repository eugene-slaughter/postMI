### Purpose: Perform metabolite analysis

library(tidyverse)
library(here)
library(limma)
library(DT)

# Load data

amide <- read_rds(here("amide_eig_norm.RDS"))

hilic <- read_rds(here("hilic_eig_norm.RDS"))

# Create sample information; concatenate amide and hilic into a single dataframe

sample_info <- data.frame("sample_name" = colnames(amide),
                          "source" = c(rep("MI", 12), rep("Control", 5))) |> 
                mutate(tissue = if_else(str_detect(sample_name, "LV"), "LV",
                                        if_else(str_detect(sample_name, "RV"), "RV", "RA")))

metabs <- amide |> bind_rows(hilic)

# Define plotting helper function

adj_to_p <- function(comparison){
  
  df <- topTable(fit, coef = comparison, number = nrow(fit))
  
  if ((df |> filter(adj.P.Val < 0.05) |> nrow()) == 0){
    r <- 1
  } else {
    r <- df |> mutate(rn = row_number()) |> filter(adj.P.Val <= 0.05) |> pull(rn) |> max() + 1
  }
  
  n <- nrow(df) + 1
  
  lp10 <- -log10(r / n * 0.05)
  
  lp10
}

# MI LV vs. Control LV Analysis

source <- factor(sample_info |> filter(tissue == "LV") |> pull(source))

design <- model.matrix(~ source)

colnames(design) <- c("Intercept", "MI")

fit <- lmFit(metabs[, str_detect(colnames(metabs), "LV")], design)

fit <- eBayes(fit)

topTable(fit, coef = "rob", number = nrow(fit)) |>  
  mutate(FC = 2^logFC,                     
         P.Value = if_else(P.Value < 0.001, "< 0.001", as.character(round(P.Value, 3))),
         adj.P.Val = if_else(adj.P.Val < 0.001, "< 0.001", 
                             as.character(round(adj.P.Val, 3))),                    
         across(is.numeric, ~round(.x, 2))) |>  
  select(logFC, FC, everything())

p1 <- topTable(fit, coef = "MI", number = nrow(fit)) |> 
        rownames_to_column("ID") |> 
        mutate(log10p = -log10(P.Value),
              up_down = if_else(P.Value < 0.05 & logFC < 0, "Down",
                        if_else(P.Value < 0.05 & logFC >= 0, "Up", "Non-sig."))) |> 
        ggplot() +
        geom_point(aes(x = logFC, y = log10p, colour = up_down, label = ID), size = 1, alpha = 2/3) +
        scale_color_manual(name = "Direction of Difference",
                          values = c("Down" = "blue", "Up" = "red", "Non-sig." = "grey")) +
        geom_hline(aes(yintercept = adj_to_p("MI")), lty = "dashed", linewidth = 0.25) +
        theme_bw() +
        theme(legend.position = "bottom") +
        labs(
          title = "Volcano Plot of MI LV vs. Control LV",
          y = "-log10(p)",
          x = "log fold change")

p1

# MI LV vs. MI RV Analysis

tissue <- factor(sample_info |> filter(source == "MI", tissue %in% c("LV", "RV")) |> pull(tissue),
                 c("RV", "LV"))

design <- model.matrix(~ tissue)

colnames(design) <- c("Intercept", "LV")

fit <- lmFit(metabs[, str_detect(colnames(metabs), "ROB_(LV|RV)")], design)

fit <- eBayes(fit)

topTable(fit, coef = "LV", number = nrow(fit)) |>  
  mutate(FC = 2^logFC,                     
         P.Value = if_else(P.Value < 0.001, "< 0.001", as.character(round(P.Value, 3))),
         adj.P.Val = if_else(adj.P.Val < 0.001, "< 0.001", 
                             as.character(round(adj.P.Val, 3))),                    
         across(is.numeric, ~round(.x, 2))) |>  
  select(logFC, FC, everything())

p2 <- topTable(fit, coef = "LV", number = nrow(fit)) |> 
        rownames_to_column("ID") |> 
        mutate(log10p = -log10(P.Value),
              up_down = if_else(P.Value < 0.05 & logFC < 0, "Down",
                        if_else(P.Value < 0.05 & logFC >= 0, "Up", "Non-sig."))) |> 
        ggplot() +
        geom_point(aes(x = logFC, y = log10p, colour = up_down, label = ID), size = 1, alpha = 2/3) +
        scale_color_manual(name = "Direction of Difference",
                          values = c("Down" = "blue", "Up" = "red", "Non-sig." = "grey")) +
        geom_hline(aes(yintercept = adj_to_p("LV")), lty = "dashed", linewidth = 0.25) +
        theme_bw() +
        theme(legend.position = "bottom") +
        labs(
          title = "Volcano Plot of MI LV vs. MI RV",
          y = "-log10(p)",
          x = "log fold change")

p2

# MI LV vs. MI RA Analysis

tissue <- factor(sample_info |> filter(source == "MI", tissue %in% c("LV", "RA")) |> pull(tissue),
                 c("RA", "LV"))

design <- model.matrix(~ tissue)

colnames(design) <- c("Intercept", "LV")

fit <- lmFit(metabs[, str_detect(colnames(metabs), "ROB_(LV|RA)")], design)

fit <- eBayes(fit)

topTable(fit, coef = "LV", number = nrow(fit)) |>  
  mutate(FC = 2^logFC,                     
         P.Value = if_else(P.Value < 0.001, "< 0.001", as.character(round(P.Value, 3))),
         adj.P.Val = if_else(adj.P.Val < 0.001, "< 0.001", 
                             as.character(round(adj.P.Val, 3))),                    
         across(is.numeric, ~round(.x, 2))) |>  
  select(logFC, FC, everything()))

p3 <- topTable(fit, coef = "LV", number = nrow(fit)) |> 
        rownames_to_column("ID") |> 
        mutate(log10p = -log10(P.Value),
              up_down = if_else(P.Value < 0.05 & logFC < 0, "Down",
                        if_else(P.Value < 0.05 & logFC >= 0, "Up", "Non-sig."))) |> 
        ggplot() +
        geom_point(aes(x = logFC, y = log10p, colour = up_down, label = ID), size = 1, alpha = 2/3) +
        scale_color_manual(name = "Direction of Difference",
                           values = c("Down" = "blue", "Up" = "red", "Non-sig." = "grey")) +
        geom_hline(aes(yintercept = adj_to_p("LV")), lty = "dashed", linewidth = 0.25) +
        theme_bw() +
        theme(legend.position = "bottom") +
        labs(
          title = "Volcano Plot of MI LV vs. MI RA",
          y = "-log10(p)",
          x = "log fold change")

p3