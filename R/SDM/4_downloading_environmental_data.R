

# Download de variáveis ambientais

# função para instalar pacotes se ainda nao estao instalados
install_pack <- function(x){
  new.packages <- x[!(x %in% installed.packages()[,"Package"])]
  if(length(new.packages)) install.packages(new.packages)
}

# pacotes base + extras para coleta completa
pacotes <- c(
  "tidyverse", 
  "terra",
  "here",
  "geodata"
)

# instale
install_pack(pacotes)

# carregue
for(i in pacotes){
  eval(bquote(library(.(i))))
}

# Carregue o shape file da america do sul
if(file.exists(here("Data/south_america.shp"))){
  SA <- vect(here("Data/south_america.shp"))
} else {
  SA <- rnaturalearth::ne_countries(scale = "small")
  SA <- SA %>%
    tidyterra::filter(continent=="South America")
  writeVector(vect(SA), filename = here("Data/south_america.shp"))
}

# crie pasta para salvar as variaveis ambientais
dir_dados_brutos <- here("Data/Worldclim_bruto/")
dir.create(dir_dados_brutos,recursive = TRUE,showWarnings = FALSE)


dir_dados_env_SA <- here("Data/Worldclim/Present_SA")
dir.create(dir_dados_env_SA,recursive = TRUE,showWarnings = FALSE)


dir_dados_env_fut_SA <- here("Data/Worldclim/Future_SA")
dir.create(dir_dados_env_fut_SA,recursive = TRUE,showWarnings = FALSE)

# Todos os arquivos com os shape files para o present e futuro foram baixados do site da base de dados Worldclim numa resolução de 2.5 arc minutos (~5km no equador)

# Carregar variaveis para o present
bios <- paste0("wc2.1_2.5m_bio_",1:19,".tif")
if(all(file.exists(here(dir_dados_brutos,bios)))){
  env <- rast(here(dir_dados_brutos,bios))
} else {
  env <- unzip(zipfile = here(dir_dados_brutos,"wc2.1_2.5m_bio.zip"),exdir = dir_dados_brutos)
}

# rename
names(env) <- paste0("bio",1:19)

# crop para a south america
window(env) <- ext(SA)
env <- terra::mask(env, SA)

model_rast <- env[[1]]

# save
for(i in 1:nlyr(env)){
  env_i <- env[[i]]
  writeRaster(env_i, here(dir_dados_env_SA,paste0(names(env_i),".tif")), overwrite = TRUE)
}

# Carregar variaveis para o futuro
# We selected three CMIP6 models that showed adequate historical performance over the Atlantic Forest region while representing the range of projected future climate conditions (Firpo et al. 2022).
# Citation: https://www.frontiersin.org/journals/climate/articles/10.3389/fclim.2022.948499/full
models <- c("HadGEM3-GC31-LL","CMCC-ESM2","MRI-ESM2-0")
# Download for an intermediate climate scenario (SSP2-4.5) representing business as usual

for(i in 1:length(models)){
  fut <- rast(here(dir_dados_brutos,paste0("wc2.1_2.5m_bioc_",models[i],"_ssp245_2081-2100.tif")))
  
  # rename
  names(fut) <- paste0("bio",1:19)
  
  # crop para a south america
  window(fut) <- ext(SA)
  fut <- terra::mask(fut, SA)
  
  # pair with present data
  fut <- project(fut,model_rast)
  
  # save
  for(j in 1:nlyr(fut)){
    fut_j <- fut[[j]]
    writeRaster(fut_j, here(dir_dados_env_fut_SA,paste(names(fut_j),models[i],"ssp245_2081-2100.tif",sep="_")), overwrite = TRUE)
  }
}

# Gere uma média dos modelos
fut_vars <- list.files(here(dir_dados_env_fut_SA))
bios <- paste0("bio",1:19,"_")

for(i in 1:length(bios)){
  bio_i <- grep(bios[i],fut_vars)
  bio_i <- fut_vars[bio_i]
  bio_i <- rast(here(dir_dados_env_fut_SA,bio_i))
  bio_i <- mean(bio_i)
  names(bio_i) <- gsub("_","",bios[i])
  writeRaster(bio_i, here(dir_dados_env_fut_SA,paste(names(bio_i),"mean_ssp245_2081-2100.tif",sep="_")), overwrite = TRUE)
}

# Download elevation data
if(file.exists(here(dir_dados_brutos,"wc2.1_2.5m_elev.tif"))){
  elev <- rast(here(dir_dados_brutos,"wc2.1_2.5m_elev.tif"))
} else {
  elev <- unzip(zipfile = here(dir_dados_brutos,"wc2.1_2.5m_elev.zip"),exdir = dir_dados_brutos)
}

# crop para a south america
window(elev) <- ext(SA)
elev <- terra::mask(elev, SA)

# pair with present data
elev <- project(elev,model_rast)
names(elev) <- "elev"

# save
writeRaster(elev, here(dir_dados_env_SA,"elevation.tif"), overwrite = TRUE)
writeRaster(elev, here(dir_dados_env_fut_SA,"elevation.tif"), overwrite = TRUE)
