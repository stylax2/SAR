# ==============================================================================
# Project: The Paradox of Ecological Complexity
# Script: 01_Data_Prep.R
# Description: Loads raw vector/raster data, creates 1km grid, performs spatial thinning.
# Output: '03_processing_Data/01_grid_env_species.rds'
# ==============================================================================

library(sf)
library(terra)
library(tidyverse)
library(exactextractr)

# 1. File Paths ----------------------------------------------------------------
# Input (Raw Data)
path_boundary   <- "02_rawdata/Korea_boundary.gpkg"
path_points     <- "02_rawdata/integrated_plant_db_20y.gpkg"
path_gee_topo   <- "02_rawdata/Korea_Topo_1km.tif"
path_gee_clim   <- "02_rawdata/Korea_Clim_1km.tif"
path_gee_ndvi   <- "02_rawdata/Korea_NDVI_1km.tif"
path_local_hfi  <- "02_rawdata/HFI_Korea_Local.tif"

# Output (Processed Data)
path_output     <- "03_processing_Data/01_grid_env_species.rds"

# Create dir if not exists
if(!dir.exists("03_processing_Data")) dir.create("03_processing_Data")

# 2. Load & Filter Vector Data -------------------------------------------------
message(">>> [Step 1] Loading Vector Data...")

korea_poly <- st_read(path_boundary, quiet = TRUE) %>% st_transform(5179)
points_raw <- st_read(path_points, quiet = TRUE) %>% st_transform(5179)

# Filter: 2006-2024 & Spatial Buffer
points_filtered <- points_raw %>% filter(year %in% 2006:2024) %>% select(species_name = sciname, year)
korea_buffer <- st_buffer(korea_poly, dist = 1000) %>% st_union()
points_valid <- st_filter(points_filtered, korea_buffer)

message(sprintf(" - Retained %d records.", nrow(points_valid)))

# 3. Create Master Grid (1km) --------------------------------------------------
message(">>> [Step 2] Generating Master Grid...")

grid_base <- st_make_grid(korea_poly, cellsize = 1000, square = TRUE) %>% st_as_sf() %>% mutate(grid_id = 1:n())
valid_cells_idx <- st_intersects(st_centroid(grid_base), korea_poly, sparse = FALSE)
master_grid <- grid_base[valid_cells_idx, ]

# 4. Spatial Thinning ----------------------------------------------------------
message(">>> [Step 3] Spatial Thinning...")

points_in_grid <- st_join(points_valid, master_grid, join = st_within)
grid_biodiv <- points_in_grid %>% 
  filter(!is.na(grid_id)) %>% st_drop_geometry() %>% 
  distinct(grid_id, species_name) %>% 
  group_by(grid_id) %>% 
  summarise(richness = n(), species_list = list(species_name))

# 5. Process Environmental Rasters ---------------------------------------------
message(">>> [Step 4] Processing Rasters...")

r_topo <- rast(path_gee_topo)
r_clim <- rast(path_gee_clim)
r_ndvi <- rast(path_gee_ndvi)
gee_stack <- c(r_topo, r_clim, r_ndvi)

if(file.exists(path_local_hfi)) {
  r_hfi <- rast(path_local_hfi)
  if(!compareGeom(gee_stack, r_hfi, stopOnError = FALSE)) {
    r_hfi <- project(r_hfi, gee_stack, method = "bilinear")
  }
  full_env_stack <- c(gee_stack, r_hfi)
} else {
  full_env_stack <- gee_stack
}

full_env_masked <- mask(full_env_stack, korea_poly)

# 6. Extract & Save ------------------------------------------------------------
message(">>> [Step 5] Extracting & Saving...")

env_values <- exact_extract(full_env_masked, master_grid, 'mean', progress = FALSE)
names(env_values) <- gsub("mean\\.", "", names(env_values))
master_grid_env <- bind_cols(master_grid, env_values)

final_dataset <- master_grid_env %>% 
  left_join(grid_biodiv, by = "grid_id") %>% 
  mutate(richness = replace_na(richness, 0))

saveRDS(final_dataset, path_output)
message("Script 01 Completed: ", path_output)