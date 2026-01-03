# ==============================================================================
# Project: The Paradox of Ecological Complexity
# Script: 03_Statistical_Models.R
# Description: Runs OLS and SEM models, generates Tables 1 & 2.
# Input: '03_processing_Data/02_sar_results_final.rds'
# Output: '04_Output/Table_*.csv', '03_processing_Data/03_analysis_data_final.rds'
# ==============================================================================

library(sf)
library(tidyverse)
library(spdep)
library(spatialreg)
library(car)
library(flextable)

# 1. File Paths ----------------------------------------------------------------
path_input  <- "03_processing_Data/02_sar_results_final.rds"
dir_output  <- "04_Output"
path_gam_data <- "03_processing_Data/03_analysis_data_final.rds"

if(!dir.exists(dir_output)) dir.create(dir_output)

# 2. Data Loading & Cleaning ---------------------------------------------------
if(!file.exists(path_input)) stop("Please run Script 02 first.")
data_sf <- readRDS(path_input)

# Filter & Select Variables
full_df <- data_sf %>%
  filter(!is.na(z) & is.finite(z)) %>%
  st_drop_geometry() %>%
  select(z, Elevation = Elevation_win_mean, Slope = Slope_win_mean, 
         VRM = VRM_win_mean, Temp = Temp_Mean_win_mean, 
         Precip = Precip_Annual_win_mean, NDVI = NDVI_Mean_win_mean) %>%
  na.omit()

# Save for Script 04 (GAM)
saveRDS(full_df, path_gam_data)

# 3. Modeling (OLS & SEM) ------------------------------------------------------
message(">>> Running OLS & SEM...")

# Standardize (Remove Slope for Multicollinearity)
model_df <- full_df %>% select(-Slope)
model_scaled <- model_df %>% mutate(across(everything(), scale)) %>% as.data.frame()
formula <- z ~ Elevation + VRM + Temp + Precip + NDVI

# OLS
fit_ols <- lm(formula, data = model_scaled)

# SEM
valid_geom <- data_sf %>% filter(!is.na(z) & is.finite(z))
nb <- poly2nb(valid_geom, queen = TRUE)
listw <- nb2listw(nb, style = "W", zero.policy = TRUE)
fit_sem <- errorsarlm(formula, data = model_scaled, listw = listw, zero.policy = TRUE)

# 4. Generate Tables -----------------------------------------------------------
message(">>> Generating Tables...")

# Table S1 (Correlation)
cor_mat <- cor(full_df)
write.csv(cor_mat, file.path(dir_output, "Table_S1_Correlation.csv"))

# Table 2 (Model Comparison)
extract_res <- function(mod, type) {
  cf <- if(type=="OLS") summary(mod)$coefficients else summary(mod)$Coef
  stars <- ifelse(cf[,4]<0.001,"***", ifelse(cf[,4]<0.01,"**", ifelse(cf[,4]<0.05,"*","")))
  data.frame(Variable=rownames(cf), Result=sprintf("%.3f ± %.3f%s", cf[,1], cf[,2], stars))
}

res_ols <- extract_res(fit_ols, "OLS") %>% rename(OLS_Result = Result)
res_sem <- extract_res(fit_sem, "SEM") %>% rename(SEM_Result = Result)
stats <- data.frame(Variable = c("AIC", "Lambda"), 
                    OLS_Result = c(sprintf("%.1f", AIC(fit_ols)), "-"),
                    SEM_Result = c(sprintf("%.1f", AIC(fit_sem)), sprintf("%.3f", fit_sem$lambda)))

table_2 <- full_join(res_ols, res_sem, by="Variable") %>% bind_rows(stats)
write.csv(table_2, file.path(dir_output, "Table_2_Model_Comparison.csv"))

# Flextable output
ft <- flextable(table_2) %>% autofit() %>% theme_booktabs()
save_as_image(ft, path = file.path(dir_output, "Table_2_Image.png")) # Optional if webshot available

message("Script 03 Completed. Tables saved to 04_Output.")