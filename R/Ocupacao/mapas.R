# Mapas de ocupação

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
  "pbapply",
  "readxl",
  "sf"
)

# instale
install_pack(pacotes)

# carregue
for(i in pacotes){
  eval(bquote(library(.(i))))
}

# ----------------------------------
# Abrir o grid da Mata atlantica
grid_MA <- vect(here("Data/Mark/grid_55km_wgs84.shp"))


# ----------------------------------
# Abrir arquivo de ocupacao para todas as especies
sp_nomes <- list.files(here("Data/Mark/ocupacao"))
sp_nomes <- gsub(".xlsx","",sp_nomes)
sp_nomes <- sub("^[0-9]+-", "", sp_nomes)

sp_ocupacao <- list.files(here("Data/Mark/ocupacao"), full.names = TRUE)

sp_ocupacao <- lapply(sp_ocupacao, function(x){
  read_excel(x)
})

# Gerar um mapa para cada espécie
# Agrega tudo em um arquivo
sp_grid <- lapply(sp_ocupacao, function(x){
  tmp <- merge(grid_MA,x,
               by.x = "Cell",
               by.y = "code",
               all.x = TRUE)
  return(tmp$psi)
})
sp_grid <- lapply(1:length(sp_nomes), function(x){
  tmp <- data.frame(sp_grid[[x]])
  names(tmp) <- sp_nomes[x]
  return(tmp)
})
sp_grid <- do.call(cbind,sp_grid)

# Calcula a ocupação média por grid
sp_grid <- cbind(grid_MA,sp_grid)
sp_grid$media_psi <- rowMeans(as.data.frame(sp_grid[,sp_nomes]), na.rm = TRUE)
  
ggplot() +
  geom_spatvector(data = sp_grid, aes(fill = media_psi)) +
  scale_fill_viridis_c(na.value = "transparent",
                       name = "Media PSI")+
  theme_bw() 

# Calcula o desvio padrão da ocupação por grid
sp_grid$SD_psi <- apply(as.data.frame(sp_grid[,sp_nomes]), 1, sd, na.rm = TRUE)

ggplot() +
  geom_spatvector(data = sp_grid, aes(fill = SD_psi)) +
  scale_fill_viridis_c(na.value = "transparent",
                       name = "SD PSI")+
  theme_bw() 

# Mapea todas as espécies, uma a uma
sp_grid_sf <- st_as_sf(sp_grid)

sp_grid_long <- sp_grid_sf |>
  pivot_longer(
    cols = c(
      Tinamus_solitarius,
      Aburria_jacutinga,
      Ortalis_araucuan,
      Ortalis_squamata
    ),
    names_to = "species",
    values_to = "psi"
  )

ggplot(sp_grid_long) +
  geom_spatvector(data = sp_grid)+
  geom_sf(aes(fill = psi), colour = NA) +
  facet_wrap(~ species) +
  scale_fill_viridis_c(
    na.value = "transparent",
    name = "PSI"
  ) +
  theme_bw()
