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
  "pbapply"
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
# Analisar a performance dos modelos Maxent
sps <- list.dirs(here("Data/SDM"),recursive = FALSE,full.names = FALSE)
eval_models <- pbsapply(sps, function(x){
  tmp <- read.csv(here("Data/SDM",x,paste0(gsub("[.]","_",x),"_mod_eval.csv")))
  return(mean(tmp$validation))
})
eval_models <- data.frame(sps = sps, TSS=eval_models)

summary(eval_models$TSS)
# Interpretação dos valores de TSS
# TSS = 0.30  → relatively weak
# TSS = 0.50  → moderate
# TSS = 0.70  → good
# TSS = 0.85  → very good
# TSS = 0.95  → excellent
# TSS = 1.00  → perfect

# A maioria dos models (mediana == 50% dos dados) tem TSS>0.6. Então podemos dizer que maioria dos modelos pode ser classificado como de moderado a bom.
# Figura
p1 <- ggplot(eval_models, aes(x = TSS))+
  geom_histogram()+
  theme_classic()
# x11(width = 5, height = 5)
p1
ggsave(plot = p1, filename = here("Data/Figures/TSS_histogram.pdf"), width = 5, height = 5)

# A distribuição dos valores de TSS é bimodal, indicando que os modelos para algumas espécies foram muito melhores do que para outras. Por que?

# ------------------------------------
# Carregar matrizes de presenca e ausencia para o present e o futuro
pres <- read.csv(here("Data/Output/presabs_matrix_presente.csv"))
fut <- read.csv(here("Data/Output/presabs_matrix_futuro.csv"))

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

# Calcular mudança na riqueza
# Calculamos a mudança como:
# 1) Diferença total na riqueza entre presente e futuro (futuro-presente). Valores positivos indicam aumento da riqueza no futuro, enquanto valores negativos indicam perda de riqueza no futuro.
# 2) Diferença proporcional na riqueza entre presente e futuro ((futuro-presente)/present)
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

ggsave(plot = p, filename = here("Data/Figures/difereca_pres_fut.pdf"), 
       width = 10, height = 5)

ggplot() +
  geom_spatraster(data = mudanca_map$`Diferença relativa`) +
  scale_fill_gradient2(
    low = "purple",      # perda
    mid = "#fdfaf9ff",    # 0
    high = "darkgreen",    # ganho
    midpoint = 0,
    na.value = "transparent",
    name = "Mudança relativa na riqueza")+
  geom_spatvector(data = MA,  
                  color = "black", 
                  fill = "transparent") +
  theme_bw()

# Quantas espécies no presente e quantas no futuro? (alguma espécies foi extinta?)
# total presente
pres[rowSums(pres),]


