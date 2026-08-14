# Fazer matriz de presença e ausencia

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
  "tidyterra",
  "pbapply"
)

# instale
install_pack(pacotes)

# carregue
for(i in pacotes){
  eval(bquote(library(.(i))))
}

dir.create(here("Data/Output"),showWarnings = FALSE)

# ------------------------------------
# Lista de espécies com SDMs
sps <- list.dirs(here("Data/SDM/"),full.names = FALSE,recursive = FALSE)
length(sps) # 171 species

# transformar os resultados dos SDMs em presenca e ausencia
# os resultados dos SDMs sao valores continuos de 0-1000. trasforme em presenca-ausencia usando o limiar que maximiza sensibilidade (presencas corretamente identificadas como presencas) e especificidade (ausencias corretamente indentificadas como ausencias).

# ------------------------------------
# Faça para o presente
presabs_presente <- pblapply(sps, function(x){
  sps_i <- rast(here("Data/SDM",x,x,"proj_pres",paste0("proj_pres_mean_",gsub("[.]","_",x),".tif")))
  # plot(sps_i)
  # limiar para presenca/ausencia
  limiar <- read.csv(here("Data/SDM",x,paste0(gsub("[.]","_",x),"_mod_eval.csv")))
  limiar <- limiar$cutoff
  sps_i_presabs <- ifel(sps_i>limiar,1,0)
  # plot(sps_i_presabs)
  return(sps_i_presabs)
})

presabs_presente <- rast(presabs_presente)
names(presabs_presente) <- sps

presabs_matrix <- as.data.frame(presabs_presente, na.rm = FALSE, cell = TRUE)
# Keep cells where at least one species has data
presabs_matrix <- presabs_matrix[rowSums(!is.na(presabs_matrix[,-1])) > 0,]

# Salve
write.csv(presabs_matrix, 
          here("Data/Output/presabs_matrix_presente.csv"),
          row.names = FALSE)

# Calculate richness
rich <- rowSums(presabs_matrix[,-1],na.rm = TRUE)
rich_pres <- presabs_presente[[1]]
rich_pres[] <- NA
rich_pres[presabs_matrix$cell] <- rich
plot(rich_pres)

# ------------------------------------
# Faça para o futuro
presabs_futuro <- pblapply(sps, function(x){
  sps_i <- rast(here("Data/SDM",x,x,"proj_fut",paste0("proj_fut_mean_",gsub("[.]","_",x),".tif")))
  # limiar para presenca/ausencia
  limiar <- read.csv(here("Data/SDM",x,paste0(gsub("[.]","_",x),"_mod_eval.csv")))
  limiar <- limiar$cutoff
  sps_i_presabs <- ifel(sps_i>limiar,1,0)
  return(sps_i_presabs)
})

presabs_futuro <- rast(presabs_futuro)
names(presabs_futuro) <- sps

presabs_matrix <- as.data.frame(presabs_futuro, na.rm = FALSE, cell = TRUE)
# Keep cells where at least one species has data
presabs_matrix <- presabs_matrix[rowSums(!is.na(presabs_matrix[,-1])) > 0,]

# Salve
write.csv(presabs_matrix, 
          here("Data/Output/presabs_matrix_futuro.csv"),
          row.names = FALSE)

# Calculate richness
rich <- rowSums(presabs_matrix[,-1],na.rm = TRUE)
rich_fut <- presabs_futuro[[1]]
rich_fut[] <- NA
rich_fut[presabs_matrix$cell] <- rich
plot(rich_fut)

# Diferença do presente para o futuro
plot(rich_pres-rich_fut)



