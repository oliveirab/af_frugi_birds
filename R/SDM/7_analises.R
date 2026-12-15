# Analises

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
  "data.table",
  "ggrepel",
  "ks",
  "hypervolume",
  "doParallel")

# instale
install_pack(pacotes)

# carregue
for(i in pacotes){
  eval(bquote(library(.(i))))
}

# ------------------------------------
dir.create(here("Data/Output"),showWarnings = FALSE)
dir.create(here("Data/Figures"),showWarnings = FALSE)

# Abrir o shp da Mata Atlantica
MA <- vect(here("Data/ma_limite_integrador_muylaert_et_al_2018_wgs84.shp"))

# ------------------------------------
# Carregar matrizes de presenca e ausencia para o present e o futuro
pres <- read.csv(here("Data/Output/presabs_matrix_presente.csv"))
fut <- read.csv(here("Data/Output/presabs_matrix_futuro.csv"))

# Remover aquelas espécies que tem baixa probabilidade de ocorrem na Mata Atlantica
N_pres <- colSums(pres[,-1],na.rm = TRUE)
remove <- names(pres[,-1])[which(N_pres==0)]
remove
# Eu chequei e encontrei que estas espécies ocorrem majoritariamente na Amazonia ou Andes. Elas foram selecionadas nas nossas análises pq uma pequena fração do seu range (Birdlife) sobrepõe com a Mata Atlantica. Como consequencia, como a maioria das ocorrencias GBIF estão fora da Mata Atlantica, quando os modelos calibrados majoritariamente fora da Mata Atlantica sao projetados nela, pouca ou nenhuma celula é favorável dentro do dominio da Mata Atlantica.

pres <- pres[,!names(pres) %in% remove]
fut <- fut[,!names(fut) %in% remove]

sps <- names(pres[,-1])
sps_clean <- gsub("\\.", "_", sps)
sps_clean <- paste0(toupper(substr(sps_clean, 1, 1)),
                    substr(sps_clean, 2, nchar(sps_clean)))

# ------------------------------------
# Abrir os dados funcionais da AVONET
avonet <- read_xlsx(here("Data/AVONET/TraitData/AVONET1_BirdLife.xlsx"), sheet = 2)

# selecionar as espécies em comum
# Todas as especies com SDM estao na AVONET?
all(sps_clean %in% gsub(" ","_",avonet$Species1)) # Nao
# Quais faltam?
sps_clean[!sps_clean %in% gsub(" ","_",avonet$Species1)]
# "Ramphocelus_bresilia" "Thraupidae" 
# Rename "Ramphocelus bresilius" to "Ramphocelus bresilia"
avonet$Species1[which(avonet$Species1=="Ramphocelus bresilius")] <- "Ramphocelus bresilia"
# Remove "Thraupidae"
remove <- c(remove,"thraupidae")
pres <- pres[,!names(pres) %in% remove]
fut <- fut[,!names(fut) %in% remove]

sps <- names(pres[,-1])
sps_clean <- gsub("\\.", "_", sps)
sps_clean <- paste0(toupper(substr(sps_clean, 1, 1)),
                    substr(sps_clean, 2, nchar(sps_clean)))

# Agora sim!
all(sps_clean %in% gsub(" ","_",avonet$Species1))
sps_clean[!sps_clean %in% gsub(" ","_",avonet$Species1)]

sps <- sps[!sps %in% remove]

# ------------------------------------
# Analisar a performance dos modelos Maxent
eval_models <- pblapply(sps, function(x){
  tmp <- read.csv(here("Data/SDM",x,paste0(gsub("[.]","_",x),"_mod_eval.csv")))
  return(tmp %>% dplyr::select(calibration,cutoff))
})

eval_models <- rbindlist(eval_models)
eval_models <- data.frame(sps = sps_clean, eval_models)

write.csv(eval_models,
          here("Data/Output/TSS.csv"), row.names = FALSE)

summary(eval_models$calibration)
# Interpretação dos valores de TSS
# TSS = 0.30  → relatively weak
# TSS = 0.50  → moderate
# TSS = 0.70  → good
# TSS = 0.85  → very good
# TSS = 0.95  → excellent
# TSS = 1.00  → perfect

# A maioria dos models (mediana == 50% dos dados) tem TSS>0.6. Então podemos dizer que maioria dos modelos pode ser classificado como de moderado a bom.
# Figura
p1 <- ggplot(eval_models, aes(x = calibration))+
  geom_histogram()+
  theme_classic()+
  labs(x="TSS")
# x11(width = 5, height = 5)
p1
ggsave(plot = p1, filename = here("Data/Figures/TSS_histogram.pdf"), width = 5, height = 5)

# A distribuição dos valores de TSS é bimodal, indicando que os modelos para algumas espécies foram muito melhores do que para outras. Por que?

# ------------------------------------
# Calcular alteração na área de distribuição das espécies
# A área de distribuição foi estimada a partir dos mapas de presença, somando a área de todas as células ocupadas

# Lista de espécies com SDMs
range_pres <- pbsapply(sps, function(x){
  sps_i <- rast(here("Data/SDM",x,x,"proj_pres",paste0("proj_pres_mean_",gsub("[.]","_",x),".tif")))
  # limiar para presenca/ausencia
  limiar <- read.csv(here("Data/SDM",x,paste0(gsub("[.]","_",x),"_mod_eval.csv")))
  limiar <- mean(limiar$cutoff)
  # celulas com presenca
  cells_pres <- which(values(sps_i) > limiar)
  # area celulas
  cells_area <- cellSize(sps_i, unit = "km")
  return(sum(cells_area[cells_pres][,1]))
})

range_fut <- pbsapply(sps, function(x){
  sps_i <- rast(here("Data/SDM",x,x,"proj_fut",paste0("proj_fut_mean_",gsub("[.]","_",x),".tif")))
  # limiar para presenca/ausencia
  limiar <- read.csv(here("Data/SDM",x,paste0(gsub("[.]","_",x),"_mod_eval.csv")))
  limiar <- mean(limiar$cutoff)
  # celulas com presenca
  cells_pres <- which(values(sps_i) > limiar)
  # area celulas
  cells_area <- cellSize(sps_i, unit = "km")
  return(sum(cells_area[cells_pres][,1]))
})

range_sizes <- data.frame(sps = sps_clean,
                          range_pres,
                          range_fut,
                          reducao = (range_fut - range_pres)/range_pres)

lim <- range(c(range_sizes$range_pres, range_sizes$range_fut), na.rm = TRUE)

p <- ggplot(range_sizes, aes(x = range_pres, y = range_fut))+
  geom_point(alpha=.5)+
  theme_classic()+
  labs(x= "Área de distribuição no presente (km2)", y = "Área de distribuição no futuro (km2)")+
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  coord_equal(xlim = lim, ylim = lim) +
  theme(aspect.ratio = 1) 
p

# Quantas espécies apresentaram uma redução da sua área de distribuiçao?
# Maior parte das especies (87%: 138 de 160) apresentarao uma reduçao na sua área de distribuição no futuro, enquanto que apenas 14% irão apresentar expansão de suas áreas de distribuição.
length(which(range_sizes$reducao < 0)) # 138 de 160. ou seja 138/160 = 87%
length(which(range_sizes$reducao > 0)) # 22 de 160. ou seja 22/160 = 14%
# Destas contrações, 77% tiveram uma reducao de mais de um quarto (0.25%) de sua area original, enquanto que 40% tiveram sua área original reduzida a mais da metade (50%).
sum(range_sizes$reducao < -0.25) # 123 >> 123/160 = 77% 
sum(range_sizes$reducao < -0.5) # 63 >> 63/160 = 40%

# A maior parte 
ggsave(plot = p, filename = here("Data/Figures/range_size.pdf"), width = 5, height = 3)

p <- ggplot(range_sizes <- range_sizes %>%
              mutate(reducao = pmax(-1, pmin(1, reducao))), 
            aes(x = range_pres, y = reducao*100))+
  geom_point(alpha=.5)+
  theme_classic()+
  labs(x= "Área de distribuição no presente (km2)", y = "Proporção da área original (%)")+
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_y_continuous(
    limits = c(-100, 100),
    breaks = c(-100, -75, -50, -25, 0, 25, 50, 75, 100),
    labels = c("<-100", "-75", "-50", "-25", "0", "25", "50", "75", ">100")) +
  theme(aspect.ratio = 1) 
p

write.csv(range_sizes,
          here("Data/Output/range_size_vs_reducao.csv"), row.names = FALSE)

# ------------------------------------
# Diversidade funcional
# Estimate a PCA

# Selecione as espécies
avonet_sub <- avonet[which(avonet$Species1 %in% gsub("_"," ",sps_clean)),]

# Selecione os traits
traits_data <- avonet_sub %>%
  select(Beak.Depth,Beak.Width,Beak.Length_Nares,Beak.Length_Culmen,Mass) %>%
  log()

traits_PCA <- prcomp(traits_data, retx = TRUE, scale. = TRUE, center = TRUE)
cumvar <- cumsum(traits_PCA$sdev^2) / sum(traits_PCA$sdev^2)
num_pc <- which(cumvar >= 0.9)[1]
num_pc # 2 eixos explicam >90% da variaçao
barplot(cumvar,xlab="Eixos PCA",ylab="Variancia total")
traits_PCA <- prcomp(traits_data, retx = TRUE, scale. = TRUE, center = TRUE, rank. = num_pc)
traits_PCA
# PC1        PC2
# Beak.Depth         -0.4544939  0.4237436
# Beak.Width         -0.4492350  0.4424384
# Beak.Length_Nares  -0.4406229 -0.5596196
# Beak.Length_Culmen -0.4516859 -0.5194126
# Mass               -0.4398347  0.2042697

# PCA scores
scores <- as.data.frame(traits_PCA$x) 

# Add taxonomy
scores <- data.frame(scores, 
                     species = avonet_sub$Species1,
                     Family = avonet_sub$Family1,
                     Order = avonet_sub$Order1)

# Add range change
scores <- merge(scores,
                range_sizes %>%
                  mutate(species = gsub("_"," ", sps),
                         range_loss = 1 - (range_fut / range_pres),
                         extinct = range_loss > 0.90,
                         status = if_else(extinct, "Lost", "Retained")) %>%
                  select(species, range_loss, extinct, status),
                by = "species")

# Adicione o N de especies por familia ou ordem
scores <- scores %>%
  group_by(Order) %>%
  mutate(Order_label = paste0(Order, " (", n(), ")")) %>%
  ungroup() %>%
  group_by(Family) %>%
  mutate(Family_label = paste0(Family, " (", n(), ")")) %>%
  ungroup()

var_explained <- traits_PCA$sdev^2 / sum(traits_PCA$sdev^2) * 100

xlab <- paste0("PC1 (", round(var_explained[1], 1), "%)")
ylab <- paste0("PC2 (", round(var_explained[2], 1), "%)")

loadings <- as.data.frame(traits_PCA$rotation) %>%
  tibble::rownames_to_column("variable")

arrow_scale <- min(diff(range(scores$PC1)) / diff(range(loadings$PC1)),
                   diff(range(scores$PC2)) / diff(range(loadings$PC2)))

loadings <- loadings %>%
  mutate(PC1_arrow = PC1 * arrow_scale,
         PC2_arrow = PC2 * arrow_scale)

p <- ggplot(scores, aes(x = PC1, y = PC2, color = Family_label)) +
  geom_point(size = 3, alpha = 0.5) +
  geom_segment(data = loadings,
               aes(x = 0, y = 0,
                   xend = PC1_arrow,
                   yend = PC2_arrow),
               inherit.aes = FALSE,
               arrow = arrow(length = unit(0.2, "cm")),
               color = "black") +
  geom_text_repel(data = loadings,
                  aes(x = PC1_arrow,
                      y = PC2_arrow,
                      label = variable),
                  inherit.aes = FALSE,
                  color = "black") +
  theme_classic() +
  guides(color = guide_legend(ncol = 2)) +
  labs(x = xlab,
       y = ylab,
       color = "Family") +
  theme(aspect.ratio = 1) 
p

ggsave(plot = p,filename = here("Data/Figures/PCA.pdf"), width = 6, height = 4)

# ------------------------------------
# Compute os espaços funcionais no presente e no futuro, e estime a perda de espaco funcional

# Presente = todas as especies que informacao para sua distribuicao no presente
scores_present <- scores 

# Futuro = especies que nao perderam >90% da sua area de ocorrencia
scores_future <- scores_present %>%
  filter(status == "Retained")

# Extincao / Perda funcional
scores_lost <- scores_present %>%
  filter(status == "Lost")

# N de especies no presente
nrow(scores_present) # 160

# N de especies no futuro
nrow(scores_future) # 152

# N de especies extintas
nrow(scores_lost) # 8

# Proporcao de especies perdidas (%)
round((nrow(scores_lost) / nrow(scores_present)) * 100, 2) # 5%

# Definir o grid em comum
# Use the PCA space occupied by the present species
xlim <- range(scores_present$PC1,
              na.rm = TRUE)

ylim <- range(scores_present$PC2,
              na.rm = TRUE)

# Add a small margin
x_margin <- diff(xlim) * 0.05
y_margin <- diff(ylim) * 0.05

xlim <- xlim + c(-x_margin, x_margin)
ylim <- ylim + c(-y_margin, y_margin)

# Kernel density estimation
# IMPORTANT:
# Use the SAME bandwidth for present and future.
# This ensures that differences between the two surfaces
# are caused by species loss rather than different smoothing.

xy_present <- as.matrix(scores_present[, c("PC1", "PC2")])

xy_future <- as.matrix(scores_future[, c("PC1", "PC2")])

# Bandwidth estimated from the present distribution
H <- Hpi(xy_present)

# Present KDE
kde_present <- kde(
  x = xy_present,
  H = H,
  gridsize = c(150, 150),
  xmin = c(xlim[1], ylim[1]),
  xmax = c(xlim[2], ylim[2]))

# Future KDE
kde_future <- kde(
  x = xy_future,
  H = H,
  gridsize = c(150, 150),
  xmin = c(xlim[1], ylim[1]),
  xmax = c(xlim[2], ylim[2]))


# Convert KDEs to data frames

grid_present <- expand.grid(
  PC1 = kde_present$eval.points[[1]],
  PC2 = kde_present$eval.points[[2]])

grid_present$density <- as.vector(kde_present$estimate)

grid_future <- expand.grid(
  PC1 = kde_future$eval.points[[1]],
  PC2 = kde_future$eval.points[[2]])

grid_future$density <- as.vector(kde_future$estimate)

# Normalize densities
# This makes present and future comparable as relative occupancy surfaces.

grid_present <- grid_present %>%
  mutate(density_scaled = density / max(density, na.rm = TRUE))

grid_future <- grid_future %>%
  mutate(density_scaled = density / max(density, na.rm = TRUE))

# Calculate balance
grid_balance <- grid_present %>%
  select(PC1,
         PC2,
         present = density_scaled) %>%
  left_join(grid_future %>%
              select(
                PC1,
                PC2,
                future = density_scaled),
            by = c("PC1", "PC2")) %>%
  mutate(balance = future - present)

# Determine the 99% present trait-space boundary
# ks::contourLevels returns density thresholds
# corresponding to probability content.
levels_present <- contourLevels(
  kde_present,
  prob = 0.99)

# Mask regions outside the 99% present trait spectrum
# grid_balance <- grid_balance %>%
#   mutate(balance_99 =
#            if_else(
#              present >= levels_present,
#              balance,
#              NA_real_))

# Plot PRESENT trait density
levels_present <- contourLevels(
  kde_present,
  prob = c(0.50, 0.95, 0.99))

p_present <- ggplot(grid_present,
                    aes(x = PC1,
                        y = PC2)) +
  geom_raster(aes(fill = density_scaled)) +
  # 50% contour — thickest
  geom_contour(aes(z = density_scaled),
               breaks = levels_present[1],
               color = "black",
               linewidth = 0.8) +
  # 95% contour
  geom_contour(aes(z = density_scaled),
               breaks = levels_present[2],
               color = "black",
               linewidth = 0.5) +
  # 99% contour — thinnest
  geom_contour(aes(z = density_scaled),
               breaks = levels_present[3],
               color = "black",
               linewidth = 0.3) +
  scale_fill_gradient(
    low = "white",
    high = "darkgreen",
    na.value = "transparent",
    name = "Relative\ntrait density") +
  geom_point(data = scores_present, 
             aes(x = PC1, y = PC2), 
             size = 1, alpha = 0.5) +
  theme_classic() +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             linewidth = 0.3) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             linewidth = 0.3) +
  labs(x = xlab,
       y = ylab,
       title = "Present") +
  theme(aspect.ratio = 1)

p_present

ggsave(plot = p_present, filename = here("Data/Figures/trait_density_presente.pdf"), width = 6, height = 4)

# Plot FUTURE trait density
levels_future <- contourLevels(
  kde_future,
  prob = c(0.50, 0.95, 0.99))

p_future <- ggplot(grid_future,
                   aes(x = PC1,
                       y = PC2)) +
  geom_raster(aes(fill = density_scaled)) +
  # 50% contour — thickest
  geom_contour(aes(z = density_scaled),
               breaks = levels_future[1],
               color = "black",
               linewidth = 0.8) +
  # 95% contour
  geom_contour(aes(z = density_scaled),
               breaks = levels_future[2],
               color = "black",
               linewidth = 0.5) +
  # 99% contour — thinnest
  geom_contour(aes(z = density_scaled),
               breaks = levels_future[3],
               color = "black",
               linewidth = 0.3) +
  scale_fill_gradient(
    low = "white",
    high = "darkgreen",
    na.value = "transparent",
    name = "Relative\ntrait density") +
  geom_point(data = scores_future, 
             aes(x = PC1, y = PC2), 
             size = 1, alpha = 0.5) +
  theme_classic() +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             linewidth = 0.3) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             linewidth = 0.3) +
  labs(x = xlab,
       y = ylab,
       title = "Future") +
  theme(aspect.ratio = 1)

p_future

ggsave(plot = p_future,filename = here("Data/Figures/trait_density_futuro.pdf"), width = 6, height = 4)

# Plot BALANCE
p_balance <- ggplot(grid_balance,
                    aes(x = PC1,
                        y = PC2)) +
  geom_raster(aes(fill = balance)) +
  # 50% contour — thickest
  geom_contour(data = grid_present,
               aes(z = density_scaled),
               breaks = levels_present[1],
               color = "black",
               linewidth = 0.8) +
  # 95% contour
  geom_contour(data = grid_present,
               aes(z = density_scaled),
               breaks = levels_present[2],
               color = "black",
               linewidth = 0.5) +
  # 99% contour — thinnest
  geom_contour(data = grid_present,
               aes(z = density_scaled),
               breaks = levels_present[3],
               color = "black",
               linewidth = 0.3) +
  scale_fill_gradient2(
    low = "purple",
    mid = "white",
    high = "darkgreen",
    midpoint = 0,
    na.value = "transparent",
    name = "Density change\nFuture − Present") +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             linewidth = 0.3) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             linewidth = 0.3) +
  theme_classic() +
  geom_point(data = scores, 
             aes(x = PC1, y = PC2, colour = status), 
             size = 1, alpha = 0.5) +
  labs(x = xlab,
       y = ylab,
       title = "Functional trait-density balance") +
  theme(aspect.ratio = 1)

p_balance

p_balance + 
  geom_segment(data = loadings,
               aes(x = 0, y = 0,
                   xend = PC1_arrow,
                   yend = PC2_arrow),
               inherit.aes = FALSE,
               arrow = arrow(length = unit(0.2, "cm")),
               color = "black") +
  geom_text_repel(data = loadings,
                  aes(x = PC1_arrow,
                      y = PC2_arrow,
                      label = variable),
                  inherit.aes = FALSE,
                  color = "black") 

ggsave(plot = p_balance, filename = here("Data/Figures/trait_density_balance.pdf"), width = 6, height = 4)

# ------------------------------------
# Analises espaciais
# ------------------------------------

# Calcule a riqueza por celula
pres_rich <- rowSums(pres[,-1],na.rm = TRUE)
fut_rich <- rowSums(fut[,-1],na.rm = TRUE)

# Figura
model_rast <- rast(here("Data/SDM",sps[1],sps[1],"proj_fut",paste0("proj_fut_mean_",gsub("[.]","_",sps[1]),".tif")))
pres_rich_map <- fut_rich_map <- model_rast
pres_rich_map[] <- NA
pres_rich_map[pres$cell] <- pres_rich
fut_rich_map[] <- NA
fut_rich_map[fut$cell] <- fut_rich

rich_maps <- c(pres_rich_map,fut_rich_map)
rich_maps <- crop(rich_maps,MA)
names(rich_maps) <- c("Presente", "SSP2-4.5")

p <- ggplot() +
  geom_spatraster(data = rich_maps) +
  scale_fill_viridis_c(na.value = "transparent",
                       name = "Riqueza")+
  geom_spatvector(data = MA,  
                  color = "black", 
                  fill = "transparent") +
  theme_bw() +
  facet_wrap(.~lyr)
p

ggsave(plot = p, filename = here("Data/Figures/riqueza_pres_fut.pdf"), 
       width = 10, height = 5)

# ------------------------------------
# Calcular mudança na riqueza
# Calculamos a mudança como:
# 1) Diferença total na riqueza entre presente e futuro (futuro-presente). 
# 2) Diferença relativa na riqueza entre presente e futuro ((futuro-presente)/presente). 
# Em ambos os casos, valores positivos indicam aumento da riqueza no futuro, enquanto valores negativos indicam perda de riqueza no futuro.
mudanca_t_map <- fut_rich_map - pres_rich_map
mudanca_p_map <- mudanca_t_map/pres_rich_map
mudanca_map <- c(mudanca_t_map,mudanca_p_map)
mudanca_map <- crop(mudanca_map,MA)
names(mudanca_map) <- c("Diferença total","Diferença relativa")

p <- ggplot() +
  geom_spatraster(data = mudanca_map$`Diferença total`) +
  scale_fill_gradient2(
    low = "purple",      # perda
    mid = "#fdfaf9ff",    # 0
    high = "darkgreen",    # ganho
    midpoint = 0,
    na.value = "transparent",
    name = "Mudança na riqueza\nFuturo - Present")+
  geom_spatvector(data = MA,  
                  color = "black", 
                  fill = "transparent") +
  theme_bw()
p

ggsave(plot = p, filename = here("Data/Figures/diferenca_pres_fut.pdf"), 
       width = 10, height = 5)

p <- ggplot() +
  geom_spatraster(data = mudanca_map$`Diferença relativa`) +
  scale_fill_gradient2(
    low = "purple",      # perda
    mid = "#fdfaf9ff",    # 0
    high = "darkgreen",    # ganho
    midpoint = 0,
    na.value = "transparent",
    name = "Mudança relativa na riqueza\n(Futuro - Present)/Present")+
  geom_spatvector(data = MA,  
                  color = "black", 
                  fill = "transparent") +
  theme_bw()
p

ggsave(plot = p, filename = here("Data/Figures/diferenca_relativa_pres_fut.pdf"), 
       width = 10, height = 5)

# ------------------------------------
# Calcule a diversidade funcional
# Vamos estimar FD usando hypervolumes (Bonder et al. 2016)[https://doi.org/10.1086/685444].
# Veja discussao sobre usar hypervolumes para calcular perda de diversidade funcional em Oliveira et al. (2020)[https://onlinelibrary.wiley.com/doi/full/10.1111/geb.13031].

source(here("R/FD_functions.R"))

# Estimar o hipervolume total ocupado pelos passaros frugivoros da Mata Atlantica
traits_present <- scores_present[, c("PC1", "PC2")]
traits_future  <- scores_future[, c("PC1", "PC2")]

# Estimar um badwidth comum
bandwidth_cross <- estimate_bandwidth(traits_present, method = "cross-validation")

# FD total presente
hyperT <- hypervolume_gaussian(name = "current",
                               data = traits_present, 
                               samples.per.point = 100,
                               kde.bandwidth = bandwidth_cross,
                               verbose = FALSE)

FD_c <- get_volume(hyperT)
FD_c

# FD total future
hyperF <- hypervolume_gaussian(name = "future",
                               data = traits_future, 
                               samples.per.point = 100,
                               kde.bandwidth = bandwidth_cross,
                               verbose = FALSE)

FD_f <- get_volume(hyperF)
FD_f

# FD change
FD_change <- FD_f - FD_c

FD_change_relative <- (FD_f - FD_c) / FD_c * 100

FD_summary <- data.frame(
  FD_present = FD_c,
  FD_future = FD_f,
  FD_change = FD_change,
  FD_change_percent = FD_change_relative)

FD_summary

# Estimar se essa mundaça é maior do que o esperado se as extincoes fossem aleatorias
ncores <- detectCores()
cl <- makeCluster(ncores-3)
registerDoParallel(cl)

parallel::clusterEvalQ(cl, library(hypervolume))

parallel::clusterExport(
  cl,
  c("traits_present",
    "traits_future",
    "bandwidth_cross"))

FD_f_r <- pbsapply(X = 1:100, FUN = function(i) {
  
  random_species <- sample(1:nrow(traits_present),
                           nrow(traits_future))
  
  hyperF_r <- hypervolume_gaussian(name = "future",
                                   traits_present[random_species, ],
                                   samples.per.point = 100,
                                   kde.bandwidth = bandwidth_cross,
                                   verbose = FALSE)
  
  get_volume(hyperF_r)
  
}, cl = cl)

# stop the cluster
stopCluster(cl)

# FD change
FD_change_r <- FD_f_r - FD_c

# Test if FD loss is higher or lower than random.
FD_change_P <- t.test(FD_change_r, mu = FD_change) # t.test
FD_change_P 

ggplot(data.frame(FD_change_r),
       aes(x = FD_change_r))+
  geom_histogram() +
  geom_vline(xintercept = FD_change, color = "red")+
  theme_classic() +
  labs(x = "Random FD change (Future - Present)", y = "") +
  theme(aspect.ratio = 1)
# A perda de FD nao é diferente do que o esperado ao acaso. Entao as espécies que serao extintas nao sao tao diferentes das demais que já existem no pool global de espécies.


# ------------------------------------
# Estimar o hipervolume a nivel das assembleias. Estimar o hypervolume ocupado pelos passaros frugivoros da Mata Atlantica em cada uma das celulas para verificar mudanças espaciais na FD.

# FD present
# Standardize species names in scores
scores <- scores %>%
  mutate(species_id = tolower(gsub("[_ .]", "", species)))
# Standardize species names in sps_clean
sps_clean_id <- tolower(gsub("[_ .]", "", sps_clean))
# Standardize species names in pres
pres_species <- names(pres)[-1]
pres_species_id <- tolower(gsub("[_ .]", "", pres_species))

ncores <- detectCores()
cl <- makeCluster(ncores-3)
registerDoParallel(cl)

parallel::clusterEvalQ(cl, {
  library(hypervolume)
  library(dplyr)
  library(tidyr)
})

parallel::clusterExport(
  cl,
  c("scores",
    "pres",
    "pres_species_id",
    "bandwidth_cross"))

FD_c_c <- pbsapply(1:nrow(pres), function(i) {
  
  # Species represented in this cell
  species_i <- pres_species_id[which(pres[i, -1]==1)]
  
  # Get their trait coordinates
  traits_i <- scores %>%
    filter(species_id %in% species_i) %>%
    select(PC1, PC2)
  
  # Skip cells with insufficient information
  if (nrow(traits_i) < 5) {
    return(NA_real_)
  }
  
  hyperC_i <- hypervolume_gaussian(name = "present",
                                   traits_i,
                                   samples.per.point = 100,
                                   kde.bandwidth = bandwidth_cross,
                                   verbose = FALSE)
  
  get_volume(hyperC_i)
  
}, cl = cl)
# stop the cluster
stopCluster(cl)
# takes 2h45m
# saveRDS(FD_c_c, here("Output/FD_c_c.rds"))

# FD_c_c <- readRDS(here("Output/FD_c_c.rds"))

# FD future
# Standardize species names in pres
fut_species <- names(fut)[-1]
fut_species_id <- tolower(gsub("[_ .]", "", fut_species))

ncores <- detectCores()
cl <- makeCluster(ncores-3)
registerDoParallel(cl)

parallel::clusterEvalQ(cl, {
  library(hypervolume)
  library(dplyr)
  library(tidyr)
})

parallel::clusterExport(
  cl,
  c("scores",
    "fut",
    "fut_species_id",
    "bandwidth_cross"))

FD_f_c <- pbsapply(1:nrow(fut), function(i) {
  
  # Species represented in this cell
  species_i <- fut_species_id[which(fut[i, -1]==1)]
  
  # Get their trait coordinates
  traits_i <- scores %>%
    filter(species_id %in% species_i) %>%
    select(PC1, PC2)
  
  # Skip cells with insufficient information
  if (nrow(traits_i) < 5) {
    return(NA_real_)
  }
  
  hyperC_i <- hypervolume_gaussian(name = "future",
                                   traits_i,
                                   samples.per.point = 100,
                                   kde.bandwidth = bandwidth_cross,
                                   verbose = FALSE)
  
  get_volume(hyperC_i)
  
}, cl = cl)
# stop the cluster
stopCluster(cl)
# takes 2h45m
# saveRDS(FD_f_c, here("Output/FD_f_c.rds"))

# FD_f_c <- readRDS(here("Output/FD_f_c.rds"))

# Estima o FD futuro aleatorio (se nao fossem extintas estas espécies, mas outras aleatoriamente)
ncores <- detectCores()
cl <- makeCluster(ncores-3)
registerDoParallel(cl)

parallel::clusterEvalQ(cl, {
  library(hypervolume)
  library(dplyr)
  library(tidyr)
})

parallel::clusterExport(
  cl,
  c("scores",
    "fut",
    "pres_species_id",
    "bandwidth_cross"))

FD_f_c_r <- pbsapply(1:nrow(fut), function(i) {
  
  # n species cell i
  fut_rich_i <- fut_rich[i]
  
  # Skip cells with insufficient information
  if (length(fut_rich_i) < 5) {
    return(NA_real_)
  }
  
  # select n random species 100x
  random100 <- lapply(1:100, function(x) sample(x = fut_species_id, fut_rich_i))
  
  # Get their trait coordinates
  traits_i <- lapply(random100, function(x) {
    scores %>%
      filter(species_id %in% x) %>%
      select(PC1, PC2)
  })
  
  hyper_i <- sapply(traits_i, function(x){
    hyper_i_r <- hypervolume_gaussian(name = "future",
                         x,
                         samples.per.point = 100,
                         kde.bandwidth = bandwidth_cross,
                         verbose = FALSE)
    get_volume(hyper_i_r)
  })
  
  return(hyper_i)
}, cl = cl)
# stop the cluster
stopCluster(cl)
# takes 2h45m
# saveRDS(FD_f_c_r, here("Output/FD_f_c_r.rds"))

# FD_f_c_r <- readRDS(here("Output/FD_f_c_r.rds"))


