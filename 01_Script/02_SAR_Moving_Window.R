# ==============================================================================
# Project: The Paradox of Ecological Complexity
# Script: 02_SAR_Moving_Window.R
# Description: Runs moving window analysis to calculate SAR z-values.
# Input: '03_processing_Data/01_grid_env_species.rds'
# Output: '03_processing_Data/02_sar_results_final.rds'
# ==============================================================================

library(sf)
library(tidyverse)
library(vegan)
library(Matrix)
library(dbscan)
library(future)
library(furrr)
library(progressr)

# 1. File Paths ----------------------------------------------------------------
path_input  <- "03_processing_Data/01_grid_env_species.rds"
path_output <- "03_processing_Data/02_sar_results_final.rds"

# 2. Load Data -----------------------------------------------------------------
if(!file.exists(path_input)) stop("Please run Script 01 first or check file path.")
grid_sf <- readRDS(path_input)

# Check CRS
if(st_is_longlat(grid_sf)) stop("Data must be projected (e.g., EPSG:5179).")

# 3. Preparation (Sparse Matrix & Indexing) ------------------------------------
message(">>> Preparing Matrix & Spatial Index...")
grid_sf <- grid_sf %>% mutate(row_idx = 1:n())
n_grid <- nrow(grid_sf)

# Sparse Community Matrix
cells_long <- grid_sf %>% st_drop_geometry() %>% select(row_idx, species_list) %>% 
  unnest(species_list) %>% filter(!is.na(species_list)) %>% distinct(row_idx, species_list)
comm_sparse <- sparseMatrix(i = cells_long$row_idx, j = as.integer(factor(cells_long$species_list)), x = 1, dims = c(n_grid, length(unique(cells_long$species_list))))
richness_vec <- Matrix::rowSums(comm_sparse)

# Environmental Matrix
target_vars <- c("VRM", "Slope", "Elevation", "Temp_Mean", "Precip_Annual", "NDVI_Mean", "HFI")
valid_vars  <- intersect(target_vars, names(grid_sf))
env_mat <- grid_sf %>% st_drop_geometry() %>% select(all_of(valid_vars)) %>% as.matrix()

# kd-tree (10km Radius)
coords <- st_coordinates(st_centroid(st_geometry(grid_sf)))
nn <- dbscan::frNN(coords, eps = 10000, sort = FALSE)
neighbors <- nn$id

# 4. Core SAR Function ---------------------------------------------------------
calc_window_stats <- function(i) {
  nb_indices <- neighbors[[i]]; if(!i %in% nb_indices) nb_indices <- c(i, nb_indices)
  
  # Env Stats
  env_subset <- env_mat[nb_indices, , drop=FALSE]
  env_res <- c(colMeans(env_subset, na.rm=T), apply(env_subset, 2, sd, na.rm=T))
  names(env_res) <- c(paste0(valid_vars, "_win_mean"), paste0(valid_vars, "_win_sd"))
  
  # SAR
  nb_bio <- nb_indices[richness_vec[nb_indices] > 0]
  if(length(nb_bio) < 5) return(c(z=NA, c=NA, r2=NA, n_cells=length(nb_bio), env_res))
  
  comm_win <- comm_sparse[nb_bio, , drop=FALSE]
  comm_win <- comm_win[, Matrix::colSums(comm_win) > 0, drop=FALSE]
  if(ncol(comm_win) < 5) return(c(z=NA, c=NA, r2=NA, n_cells=length(nb_bio), env_res))
  
  sac <- tryCatch(specaccum(comm_win, method="exact"), error=function(e) NULL)
  if(is.null(sac)) return(c(z=NA, c=NA, r2=NA, n_cells=length(nb_bio), env_res))
  
  df <- data.frame(logA = log(sac$sites), logS = log(sac$richness)) %>% filter(is.finite(logS))
  if(nrow(df) < 3) return(c(z=NA, c=NA, r2=NA, n_cells=length(nb_bio), env_res))
  
  fit <- lm(logS ~ logA, data = df)
  return(c(z=coef(fit)[2], c=exp(coef(fit)[1]), r2=summary(fit)$r.squared, n_cells=length(nb_bio), env_res))
}

# 5. Run Analysis --------------------------------------------------------------
message(">>> Running SAR Analysis (Parallel)...")
handlers(global = TRUE); handlers("rstudio")
plan(multisession, workers = max(1, parallel::detectCores()-1))

with_progress({
  p <- progressor(steps = n_grid)
  results_list <- future_map(seq_len(n_grid), function(idx) {
    p(); res <- calc_window_stats(idx); c(grid_id = grid_sf$grid_id[idx], res)
  }, .options = furrr_options(seed=TRUE))
})
plan(sequential)

results_df <- bind_rows(results_list)
final_sf <- grid_sf %>% select(grid_id) %>% left_join(results_df, by = "grid_id")

saveRDS(final_sf, path_output)
message("Script 02 Completed: ", path_output)