# ==============================================================================
# Project: The Paradox of Ecological Complexity
# Script: 04_Visualization_GAM.R
# Description: Runs GAM models and generates Figures 4 & 5.
# Input: '03_processing_Data/03_analysis_data_final.rds', '04_Output/Table_2...'
# Output: '04_Output/Figure_4.tiff', '04_Output/Figure_5.tiff'
# ==============================================================================

library(tidyverse)
library(ggplot2)
library(mgcv)
library(gratia)
library(patchwork)

# 1. File Paths ----------------------------------------------------------------
path_data   <- "03_processing_Data/03_analysis_data_final.rds"
path_table2 <- "04_Output/Table_2_Model_Comparison.csv"
dir_output  <- "04_Output"

if(!file.exists(path_data)) stop("Please run Script 03 first.")
gam_data <- readRDS(path_data)

# 2. Figure 4: SEM Coefficients ------------------------------------------------
if(file.exists(path_table2)) {
  message(">>> Generating Figure 4...")
  tbl2 <- read.csv(path_table2)
  plot_data <- tbl2 %>% filter(!Variable %in% c("(Intercept)", "AIC", "Lambda")) %>%
    mutate(Estimate = as.numeric(str_extract(SEM_Result, "^-?\\d+\\.\\d+")),
           SE = as.numeric(str_replace(str_extract(SEM_Result, "±\\s*\\d+\\.\\d+"), "±\\s*", "")))
  
  fig_4 <- ggplot(plot_data, aes(x = reorder(Variable, Estimate), y = Estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_errorbar(aes(ymin = Estimate - 1.96*SE, ymax = Estimate + 1.96*SE), width = 0.2) +
    geom_point(aes(color = Estimate < 0), size = 5) + theme_bw() + coord_flip()
  
  ggsave(file.path(dir_output, "Figure_4_Coefficients.tiff"), fig_4, width=8, height=6, dpi=300)
}

# 3. Figure 5: GAM & Thresholds ------------------------------------------------
message(">>> Generating Figure 5 (GAM)...")
fit_gam <- gam(z ~ s(Temp, k=20) + s(NDVI, k=20) + s(Elevation, k=20) + s(VRM, k=20), data = gam_data, method = "REML")

# Helper to find threshold
get_th <- function(model, term, var, type) {
  d <- derivatives(model, term = term, n = 200) %>% rename(derivative = .derivative)
  target <- if(type=="decline") d %>% filter(derivative == min(derivative)) else d %>% arrange(abs(derivative)) %>% slice(1)
  list(x = target[[var]], col = ifelse(type=="decline", "red", "blue"))
}

th_temp <- get_th(fit_gam, "s(Temp)", "Temp", "decline")
th_ndvi <- get_th(fit_gam, "s(NDVI)", "NDVI", "peak")
th_elev <- get_th(fit_gam, "s(Elevation)", "Elevation", "decline")
th_vrm  <- get_th(fit_gam, "s(VRM)", "VRM", "decline")

draw_p <- function(m, t, th, title, xl) {
  p <- draw(m, select=t, residuals=F, rug=F) + geom_vline(xintercept=th$x, linetype="dashed", color=th$col) +
    annotate("text", x=th$x, y=-Inf, label=sprintf("%.1f", th$x), vjust=-1, color=th$col) +
    labs(title=title, x=xl) + theme_bw()
}

p1 <- draw_p(fit_gam, "s(Temp)", th_temp, "Temperature", "Temp (°C)")
p2 <- draw_p(fit_gam, "s(NDVI)", th_ndvi, "NDVI", "NDVI")
p3 <- draw_p(fit_gam, "s(Elevation)", th_elev, "Elevation", "Elevation (m)")
p4 <- draw_p(fit_gam, "s(VRM)", th_vrm, "Complexity", "VRM")

ggsave(file.path(dir_output, "Figure_5_GAM.tiff"), (p1 + p2) / (p3 + p4), width=10, height=8, dpi=300)
message("All Scripts Completed Successfully.")