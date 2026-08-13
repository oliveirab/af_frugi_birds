################################################################
#### Author: Brunno F. Oliveira
#### Last updated: 01/06/2026
################################################################

# This code loads the filter the dataframe of species by cell and filters friguvirous species from tha atlantic forest.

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

dist_folder <- here("Data")

# Load empty raster
ras <- rast(here(dist_folder,"empty_raster.tif"))

# Open birds geodatabase from Birdslife
dist_folder <- here(getwd(),"Data")

# Load dataframe with all bird species of the World
all_birds_cells_data <- qs_read("Data/all_birds_cells.qs2")

# Make richness map of all birds of the world
all_birds_richness <- all_birds_cells_data %>%
  group_by(cell) %>%
  summarize(Richness = length(unique(sps)))
length(unique(all_birds_cells_data$sps)) # 11125 passaros na Birdlife

# Make map
all_birds_richness_map <- ras
all_birds_richness_map[all_birds_richness$cell] <- all_birds_richness$Richness
# all_birds_richness_map <- crop(all_birds_richness_map, atlantic_forest)
plot(all_birds_richness_map, main = "All birds")

# Get Atlantic Forest shape file 
AF <- vect(here("Data/ma_limite_integrador_muylaert_et_al_2018_wgs84.shp"))

# Get atlantic forest cells
AF_cells <- cells(ras, AF, touches = TRUE)[,2]

# Filter birds cells within the atlantic forest
AF_birds_cells <- all_birds_cells_data %>%
  filter(cell %in% AF_cells)

# sps list of all birds in the Atlantic Forest
AF_birds <- data.frame(sps = unique(AF_birds_cells$sps))
nrow(AF_birds) # 1136 passaros na Atlantic Forest

# Make richness map of all birds in the AF
AF_birds_richness <- AF_birds_cells %>%
  group_by(cell) %>%
  summarize(Richness = length(unique(sps)))

# Make map
AF_birds_richness_map <- ras
AF_birds_richness_map[AF_birds_richness$cell] <- AF_birds_richness$Richness
AF_birds_richness_map <- crop(AF_birds_richness_map, AF)
plot(AF_birds_richness_map, main = "Atlantic forest birds")
plot(AF, add=TRUE)

# Filter frugivores:
# 1) Load data of birds diet preference from AVONICHE
avoniche <- read.csv(here(dist_folder,"AVONICHE/Avoniche1_Birdlife2020.csv"))
nrow(avoniche) # 11009
names(avoniche)

# 2) Filter
# select birds with > 40% of diet fruits 
frugivorous <- avoniche %>%
  mutate(Species = Species1,
         Family = Family1,
         Order = Order1) %>%
  filter(Fr >= 40) %>%
  # select only diet traits
  select(Species, Family, Order, Fr) 
nrow(frugivorous) # 1920

# add diet information to the atlantic forest birds
AF_birds_frugi <- merge(AF_birds, frugivorous,
                        by.x = "sps",
                        by.y = "Species")
nrow(AF_birds_frugi) # 193

# Save list of frugivorous birds species from the AF
qs_save(AF_birds_frugi,
      here(dist_folder,"AF_birds_species_data.qs2"))
# write.csv(AF_birds_frugi,
#           here(dist_folder,"AF_birds_species_data.csv"),
#           row.names = FALSE)
# AF_birds_frugi <- qs_read(here(dist_folder,"AF_birds_species_data.qs2"))

# Make richness map of all frugvorous birds in the AF
AF_birds_frugi_richness <- AF_birds_cells %>%
  filter(sps %in% AF_birds_frugi$sps) %>%
  group_by(cell) %>%
  summarize(Richness = length(unique(sps)))

# Make map
AF_birds_frugi_richness_map <- ras
AF_birds_frugi_richness_map[AF_birds_frugi_richness$cell] <- AF_birds_frugi_richness$Richness
AF_birds_frugi_richness_map <- crop(AF_birds_frugi_richness_map, AF)
plot(AF_birds_frugi_richness_map, main = "Atlantic forest frugivorous birds")
plot(AF, add=TRUE)

# Composite map
par(mfrow=c(1,2))
plot(AF_birds_richness_map, main = "Atlantic forest birds")
plot(AF, add=TRUE)
plot(AF_birds_frugi_richness_map, main = "Atlantic forest\nfrugivorous birds")
plot(AF, add=TRUE)

par(mfrow=c(1,1))
plot(AF_birds_richness_map, AF_birds_frugi_richness_map,
     xlab = "All birds", ylab = "Frugivorous birds")

dados <- c(all=AF_birds_frugi_richness_map,frug=AF_birds_richness_map)
dados <- as.data.frame(rast(dados))

mod <- lm(frug~all, dados)
summary(mod)

#############
