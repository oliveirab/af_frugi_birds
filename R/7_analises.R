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
  "data.table"
)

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
# Diversidade funcional
# Estimate a PCA




