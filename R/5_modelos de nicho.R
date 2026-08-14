# Rodar modelos de nicho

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
  "qs2",
  "biomod2",
  "parallel",
  "tidyterra"
)

# instale
install_pack(pacotes)

# carregue
for(i in pacotes){
  eval(bquote(library(.(i))))
}

N_cpus <- detectCores() - 2

# Abrir o shp da Mata Atlantica
MA <- vect(here("Data/ma_limite_integrador_muylaert_et_al_2018_wgs84.shp"))

# crie diretorio para salvar os resultados dos sdms
dir_sdms <- here("Data", "SDM")
dir.create(dir_sdms, recursive = TRUE, showWarnings = FALSE)

# carregue as ecoregiões da WWF
wwf_shp_file <- here("Data", "WWF_ecoregions", "official", "wwf_terr_ecos.shp")
if(file.exists(wwf_shp_file)){
  wwf <- vect(here("Data", "WWF_ecoregions", "official", "wwf_terr_ecos.shp"))
} else {
  download.file("https://files.worldwildlife.org/wwfcmsprod/files/Publication/file/6kcchn7e3u_official_teow.zip", 
                destfile = here("Data", "wwf_ecoregions.zip"))
  unzip(here("Data", "wwf_ecoregions.zip"), exdir = here("Data", "WWF_ecoregions"))
  file.remove(here("Data", "wwf_ecoregions.zip"))  
  wwf <- vect(here("Data", "WWF_ecoregions", "official", "wwf_terr_ecos.shp"))
}

# Lista de espécies
dir_dados_clean <- here("Data/Ocorrencias_clean/")
sps <- list.files(dir_dados_clean)

# Rode um modelo por espécie usando um loop
for(i in 1:length(sps)){
  
  sps_i <- sps[i]
  resp_name = gsub(".csv","",sps_i)
  
  output_dir <- here(dir_sdms,gsub("_",".",resp_name))
  dir.create(output_dir, showWarnings = FALSE)
  
  cat("Rodado para espécie", i, "de", length(sps), ":", resp_name,"\n")
  
  # ------------------------------------
  # Abra os dados de ocorrencia
  sps_i <- read.csv(here("Data/Ocorrencias_clean/",sps_i))
  
  # trasforme em arquivo vetor (necessário para algumas análises abaixo)
  sps_i_vect <- vect(sps_i, geom = c("longitude","latitude"))
  
  # ------------------------------------
  # gere a região de calibração do modelo (background ou calibration area)
  # Isto será todas as ecoregiões que a espécie ocorre
  back <- terra::extract(wwf,sps_i_vect)
  back <- unique(back$ECO_NAME)
  back <- na.omit(back)
  
  back <- wwf[wwf$ECO_NAME %in% back, ]
  # plot(back);plot(sps_i_vect,add=TRUE)
  
  # ------------------------------------
  # Carregue as variáveis bioclimáticas do presente
  pres_vars <- list.files(here("Data/Worldclim/Present_SA"), full.names = TRUE)
  pres_vars <- rast(pres_vars)
  
  # Carregue as variáveis bioclimáticas do futuro
  fut_vars <- list.files(here("Data/Worldclim/Future_SA"), full.names = TRUE, pattern = "_mean_")
  fut_vars <- rast(fut_vars)
  # add elevation
  fut_vars$elev <- pres_vars$elev
  
  # ------------------------------------
  # crop para a area de calibragem do modelo (isto é, as ecoregiões onde a espécie ocorre)
  pres_vars <- mask(pres_vars, back)
  fut_vars <- mask(fut_vars, back)
  
  # ------------------------------------
  # Faça um PCA para reduzir a complexidade dos dados
  env_data <- as.data.frame(pres_vars) %>% na.omit()
  env_PCA <- prcomp(env_data, retx = TRUE, scale. = TRUE, center = TRUE)
  cumvar <- cumsum(env_PCA$sdev^2) / sum(env_PCA$sdev^2)
  # selecione os eixos que explicam >= que 90% da variancia total dos dados
  num_pc <- which(cumvar >= 0.9)[1]
  env_PCA <- prcomp(env_data, retx = TRUE, scale. = TRUE, center = TRUE, rank. = num_pc)
  
  # Projete esse PCA na área de calibração
  # projete o PCA na área de estudo
  pres_vars_pca <- predict(pres_vars, env_PCA)
  fut_vars_pca <- predict(fut_vars, env_PCA)
  
  # ------------------------------------
  # Gere dados de pseudo-ausencia dentro da área de calibração
  # Se a espécie tem menos de 1000 observações, vamos gerar 1000 pseudo-ausencias. Se ela tem mais de 1000, o numero de pseudo-ausencias será igual ao número de ocorrencias.
  n_pres <- nrow(sps_i)
  n_pa <- max(1000, n_pres)
  
  # 1) get cells at the BA
  BA <- ifel(!is.na(pres_vars[[1]]), 1, 0)
  cells_BA <- terra::cells(BA, 1)[[1]]
  # 2) remove cells with occurrences
  cells_occ <- terra::cellFromXY(object = BA, xy = crds(sps_i_vect))
  cells_BA <- setdiff(cells_BA, cells_occ)
  # 3) sample random cells for pseudo-absences
  n_pa <- min(n_pa, length(cells_BA))
  set.seed(666)
  PA <- xyFromCell(BA, sample(cells_BA, n_pa)) %>% data.frame()
  
  # Generate pres/abs data
  PresAbs <- rbind(data.frame(pa = 1, crds(sps_i_vect)),
                   data.frame(pa = 0, PA))
  PresAbs_env <- terra::extract(pres_vars_pca,PresAbs[,-1])
  PresAbs <- cbind(PresAbs,PresAbs_env[,-1, drop = FALSE]) %>% na.omit()
  
  # ------------------------------------
  # Corte as variáveis ambientais para a área de estudo (Mata Atlantica)
  pres_vars_MA_pca <- mask(pres_vars_pca,MA)
  fut_vars_MA_pca <- mask(fut_vars_pca,MA)
  
  # ------------------------------------
  # Gere os modelos de nicho
  resp <- as.numeric(PresAbs$pa)
  resp[resp==0] <- NA
  
  # Format Data
  data_sp <- BIOMOD_FormatingData(
    resp.name = resp_name, 
    resp.var = resp, 
    expl.var = data.frame(PresAbs[, -1:-3, drop = FALSE]), 
    resp.xy = data.frame(PresAbs[, 2:3]),
    dir.name = output_dir,
    na.rm = TRUE,
    PA.strategy = "none")
  
  # Model single models
  model_sp <- BIOMOD_Modeling(
    bm.format = data_sp, 
    modeling.id = 'AllModels',
    models = "MAXNET",
    CV.strategy = "kfold",
    CV.k = 3,
    CV.do.full.models = FALSE,
    prevalence = 0.5,
    metric.eval = "TSS",
    scale.models = TRUE,
    nb.cpu = N_cpus)
  
  # Model ensemble models
  ens_model_sp <- BIOMOD_EnsembleModeling(
    bm.mod = model_sp, 
    models.chosen = 'all',
    em.by = 'all',
    em.algo = "EMwmean",
    metric.select = "TSS",
    metric.eval = "TSS")
  
  # ------------------------------------
  # Avalie o modelo
  avaliacao <- get_evaluations(ens_model_sp)
  write.csv(avaliacao, 
            here::here(output_dir,paste0(resp_name,"_mod_eval.csv")),
            row.names = FALSE)
  
  # ------------------------------------
  # Projete para o presente
  projname <- "pres"
  
  pres_proj_m <- BIOMOD_EnsembleForecasting(
    bm.em = ens_model_sp, 
    new.env = pres_vars_MA_pca,
    proj.name = projname,
    nb.cpu = N_cpus,
    keep.in.memory = FALSE)
  # salve o raster
  sp_i_pres <- rast(here(output_dir,gsub("_",".",resp_name),"proj_pres",paste0("proj_pres_",gsub("_",".",resp_name),"_ensemble.tif")))
  # plot(sp_i_pres)

  writeRaster(sp_i_pres,
              here(output_dir,gsub("_",".",resp_name),"proj_pres",paste0("proj_pres_mean_",resp_name,".tif")),
              overwrite = TRUE)
  # ------------------------------------
  # Projete para o futuro
  
  projname <- "fut"
  
  fut_proj_m <- BIOMOD_EnsembleForecasting(
    bm.em = ens_model_sp, 
    new.env = fut_vars_MA_pca,
    proj.name = projname,
    nb.cpu = N_cpus,
    keep.in.memory = FALSE)
  # salve o raster
  sp_i_fut <- rast(here(output_dir,gsub("_",".",resp_name),"proj_fut",paste0("proj_fut_",gsub("_",".",resp_name),"_ensemble.tif")))
  # plot(sp_i_fut)
  
  writeRaster(sp_i_fut,
              here(output_dir,gsub("_",".",resp_name),"proj_fut",paste0("proj_fut_mean_",resp_name,".tif")),
              overwrite = TRUE)
  
}

# FIM #

