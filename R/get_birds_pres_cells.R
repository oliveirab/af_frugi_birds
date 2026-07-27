################################################################
#### Author: Brunno F. Oliveira
#### Last updated: 01/06/2026
################################################################

# This code loads the geodatabase from Birdlife and creates a dataframe with species x cell. In other words, the dataframe contains all cells species occupy.

# set library if using the computer cluster at the university of bucharest
# my_lib <- "/home/just/R/x86_64-pc-linux-gnu-library/4.2"
# # Create the directory if it doesn't exist
# if (!dir.exists(my_lib)) dir.create(my_lib, recursive = TRUE)
# # Prepend to .libPaths
# .libPaths(c(my_lib, .libPaths()))

library(terra)
library(letsR)
library(here)
library(sf)
library(dplyr)
library(tidyterra)
library(pbapply)
library(data.table)
library(qs2)

# set working directory
# at the BUC
# setwd("/home/just/atlantic forest birds")
# Brunno's laptop

# Open birds geodatabase from Birdslife
dist_folder <- here(getwd(),"Data")
gdb_path <- here(dist_folder, "BOTW_2019/BOTW.gdb")

gdb <- terra::vect(gdb_path)

# Make empty global raster at 0.5 degree
resol <- 0.5
crs = "+proj=longlat +datum=WGS84"
limits <- terra::ext(gdb)
xmn <- limits[1]
xmx <- limits[2]
ymn <- limits[3]
ymx <- limits[4]

ras <- terra::rast(xmin = xmn, xmax = xmx, ymin = ymn, ymax = ymx, 
                   crs = crs, resolution = resol)
ras[] <- NA
writeRaster(ras, here(dist_folder,"empty_raster.tif"))
# ras <- rast(here(dist_folder,"empty_raster.tif"))

# get species list
all_birds <- unique(gdb$SCINAME)
length(all_birds) # 11125

# get cells from each species
all_birds_cells <- pblapply(1:length(all_birds), function(i){
  sps_i <- gdb %>%
    filter(SCINAME == all_birds[i])
  sps_i_cells <- cells(ras, sps_i, touches = TRUE)[,2]
  data.frame(sps = all_birds[i], cell = sps_i_cells)
})

length(all_birds_cells) # 11125

all_birds_cells_data <- rbindlist(all_birds_cells)
qs_save(all_birds_cells_data, "Data/all_birds_cells.qs2")
# all_birds_cells_data <- qread("Data/all_birds_cells.qs2")

# Make richness map of all birds of the world
all_birds_richness <- all_birds_cells_data %>%
  group_by(cell) %>%
  summarize(Richness = length(unique(sps)))

# Make map
all_birds_richness_map <- ras
all_birds_richness_map[all_birds_richness$cell] <- all_birds_richness$Richness
plot(all_birds_richness_map, main = "All birds")

AF <- vect(here("Data/ma_limite_integrador_muylaert_et_al_2018_wgs84.shp"))

all_birds_richness_map <- crop(all_birds_richness_map, AF, mask = TRUE)
plot(all_birds_richness_map, main = "All birds")
