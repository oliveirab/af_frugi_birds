## =============================================================================
## 01_data_tree_traits.R
## Occupancy responses of Atlantic Forest frugivorous birds:
## name matching, phylogeny (grafting of species missing from the Stage 1 tree),
## and trait assembly.
##
## Run from the project folder (the folder that contains data/):
##   Rscript 01_data_tree_traits.R              # clootl tree (default)
##   TREE=hackett Rscript 01_data_tree_traits.R  # BirdTree Hackett Stage 1 + grafting
## Same TREE=... for 02_analyses.R and 03_figures.R. Results go to output_<TREE>/.
##
## clootl = Cornell Lab / Open Tree of Life avian tree, Aves v1.7, Clements/eBird
## 2025 taxonomy (McTavish et al. 2025 PNAS; clootl R package, Miller et al. 2025).
## Files from github.com/McTavishLab/AvesData (Tree_versions/Aves_1.7/Clements2025):
##   summary_dated_clements.nex      -> main tree (MCC of the dated tree sample)
##   dated_rand_sample_clements.tre  -> 100 dated complete trees (uncertainty)
##   phylo_only_clements_labels.tre  -> which species have phylogenetic data
## Packages: ape, phytools, readxl
## =============================================================================

library(ape)
library(phytools)
library(readxl)
library(here)

set.seed(20261215)

# Select a tree
# Use clootl for the newest phylogeny I found (McTavish et al., 2025, PNAS)
# Citation: https://www.pnas.org/doi/10.1073/pnas.2409658122
TREE <- tolower(Sys.getenv("TREE", "clootl"))
# TREE <- tolower(Sys.getenv("TREE", "hackett"))
OUT  <- here("Data")

dir.create(here(OUT,"Tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(here(OUT,"Figures"), recursive = TRUE, showWarnings = FALSE)

## 1. Occupancy responses
# Abrir os pesos (Akaike weights) para cada variável, gerados pelo MARK
w <- read.csv2(here(OUT,"MARK/Pesos.CSV"), fileEncoding = "UTF-8-BOM", check.names = FALSE)
names(w)[1] <- "species"
w$species <- trimws(w$species)
## The 9 environmental variables are all columns except "species"
vars <- setdiff(names(w), "species")
## Make sure every weight is stored as a number (not as text)
for (v in vars) w[[v]] <- as.numeric(w[[v]])

# Abrir os betas (e CI) para cada variável, gerados pelo MARK
b <- read.csv2(here(OUT,"MARK/Betas.CSV"), fileEncoding = "UTF-8-BOM", check.names = FALSE)
b <- b[, nzchar(trimws(names(b)))]
names(b) <- c("species", "variable", "beta", "se", "lci", "uci")
b$species <- trimws(b$species)
for (v in c("beta", "se", "lci", "uci")) b[[v]] <- as.numeric(b[[v]])

## 2. Name-matching table
## tree  = BirdTree (Jetz et al. 2012; Hackett backbone) tip label
## avonet = BirdLife v5 (2020) name used in AVONET and Avoniche
## elton = BirdTree-taxonomy name used in EltonTraits 1.0 (foraging strata)
## graft = how a species absent from the Stage 1 (genetic-data-only) tree is added
nm <- data.frame(species = w$species, stringsAsFactors = FALSE)
nm$tree <- gsub(" ", "_", nm$species)
nm$avonet <- nm$species
nm$elton <- nm$species
nm$graft <- "in tree"
nm$note <- ""

## Small helper: set_nm("Species name", column = "new value", ...)
## changes the given columns for one species in the table nm.
set_nm <- function(sp, ...) {
  a <- list(...); i <- which(nm$species == sp)
  for (k in names(a)) nm[i, k] <<- a[[k]]   # "<<-" edits nm outside the function
}

## Synonyms (taxonomic name differs between sources; same taxon)
set_nm("Aburria jacutinga",   tree = "Pipile_jacutinga", avonet = "Pipile jacutinga",
       note = "Pipile merged into Aburria (SACC); BirdTree/BirdLife use Pipile")
set_nm("Ortalis squammata",   avonet = "Ortalis squamata", elton = "Ortalis guttata",
       note = "Spelling squamata in BirdLife; split from O. guttata (BirdTree treats it within guttata)")
set_nm("Ortalis araucuan",    elton = "Ortalis guttata",
       note = "Split from O. guttata; BirdTree/EltonTraits treat it within guttata")
set_nm("Lipaugus ater",       tree = "Tijuca_atra", elton = "Tijuca atra",
       note = "Tijuca atra in BirdTree; Tijuca merged into Lipaugus")
set_nm("Ramphocelus bresilia", tree = "Ramphocelus_bresilius", avonet = "Ramphocelus bresilius", elton = "Ramphocelus bresilius",
       note = "Spelling bresilius in BirdTree/BirdLife")
set_nm("Thraupis cyanoptera", avonet = "Tangara cyanoptera", note = "Tangara cyanoptera in BirdLife (Thraupis merged into Tangara)")
set_nm("Thraupis ornata",     avonet = "Tangara ornata", note = "Tangara ornata in BirdLife (Thraupis merged into Tangara)")
set_nm("Tangara brasiliensis", tree = "Tangara_mexicana", elton = "Tangara mexicana",
       note = "Split from T. mexicana; BirdTree tip T. mexicana used as proxy (only member of the complex in the data)")
set_nm("Tangara cyanomelas",  tree = "Tangara_velia", elton = "Tangara velia",
       note = "Split from T. velia; BirdTree tip T. velia used as proxy (only member of the complex in the data)")
set_nm("Stilpnia peruviana",  tree = "Tangara_peruviana", avonet = "Tangara peruviana", elton = "Tangara peruviana",
       note = "Tangara peruviana in BirdTree/BirdLife")
set_nm("Arremon semitorquatus", elton = "Arremon taciturnus",
       note = "Split from A. taciturnus; EltonTraits value of taciturnus used for foraging strata")
set_nm("Anumara forbesi",     tree = "Curaeus_forbesi", avonet = "Anumara forbesi", elton = "Curaeus forbesi",
       note = "Curaeus forbesi in BirdTree")

## 3a. Phylogeny: BirdTree Hackett Stage 1 + grafting (TREE=hackett) -
## Helper: force.ultrametric() corrects tiny rounding errors so that all tips end exactly at the present. 
quiet_ultra <- function(t) { 
  t2 <- force.ultrametric(t, method = "extend")
  t2 
}

if (TREE == "hackett") {
  tr0 <- read.nexus(here(OUT,"AVONET/PhylogeneticData/HackettStage1_0001_1000_MCCTreeTargetHeights.nex"))
  if (inherits(tr0, "multiPhylo")) tr0 <- tr0[[1]]
  tr <- tr0
  
  ## --- Three ways to add ("graft") a missing species ---
  ## bind.tip() adds a new tip. On an ultrametric tree it makes the new branch
  ## exactly long enough to reach the present.
  
  ## (i) As sister to one species: attach halfway along that species' branch
  graft_sister_tip <- function(tree, new, sister) {
    nd <- which(tree$tip.label == sister)
    el <- tree$edge.length[tree$edge[, 2] == nd]
    bind.tip(tree, new, where = nd, position = 0.5 * el)
  }
  ## (ii) As sister to a whole clade: attach halfway along the clade's stem branch
  graft_stem_clade <- function(tree, new, tips) {
    nd <- getMRCA(tree, tips)
    el <- tree$edge.length[tree$edge[, 2] == nd]
    bind.tip(tree, new, where = nd, position = 0.5 * el)
  }
  ## (iii) Somewhere in its genus: at the genus crown ("root") or at a random node ("random")
  graft_genus <- function(tree, new, where = "root") {
    ## attaches to the crown node of the genus (or a random node within it)
    add.species.to.genus(tree, new, where = where)
  }
  
  ## Placement rules (documented in output/tables/name_matching.csv)
  graft_rules <- list(
    list("Tinamus_solitarius",       "sister", "Tinamus_major",          "Only Tinamus in Stage 1 tree"),
    list("Ortalis_araucuan",         "sister", "Ortalis_guttata",        "guttata complex (split from O. guttata)"),
    list("Ortalis_squammata",        "sister", "Ortalis_guttata",        "guttata complex (split from O. guttata)"),
    list("Phyllomyias_griseocapilla","genus",  "Phyllomyias",            "Crown node of Phyllomyias"),
    list("Carpornis_cucullata",      "sister", "Carpornis_melanocephala","Congener"),
    list("Phibalura_flavirostris",   "stem",   c("Doliornis_sclateri", "Ampelion_rubrocristatus"),
         "Sister to Doliornis+Ampelion (Berv & Prum 2014)"),
    list("Cotinga_maculata",         "genus",  "Cotinga",                "Crown node of Cotinga"),
    list("Lipaugus_lanioides",       "genus",  "Lipaugus",               "Crown node of Lipaugus"),
    list("Neopelma_chrysolophum",    "genus",  "Neopelma",               "Crown node of Neopelma"),
    list("Iodopleura_pipra",         "genus",  "Iodopleura",             "Crown node of Iodopleura"),
    list("Dacnis_nigripes",          "genus",  "Dacnis",                 "Crown node of Dacnis"),
    list("Tangara_peruviana",        "sister", "Tangara_preciosa",       "Sister species (peruviana/preciosa)"),
    list("Orthogonys_chloricterus",  "stem",   c("Mitrospingus_cassinii", "Lamprospiza_melanoleuca"),
         "Mitrospingidae (Barker et al. 2013); stem of Mitrospingus+Lamprospiza"),
    list("Arremon_semitorquatus",    "genus",  "Arremon",                "Crown node of Arremon"),
    list("Curaeus_forbesi",          "stem",   c("Curaeus_curaeus", "Gnorimopsar_chopi"),
         "Southern grackle clade; sister to Curaeus+Amblyramphus lineage (Powell et al. 2014), approximate"),
    list("Euphonia_chalybea",        "genus",  "Euphonia",               "Crown node of Euphonia")
  )
  
  ## Apply all the rules to a tree, one species at a time.
  ## genus_where = "root" (crown of the genus) or "random" (random node in the genus)
  make_tree <- function(base, genus_where = "root") {
    t <- base
    for (r in graft_rules) {
      new <- r[[1]]; type <- r[[2]]; ref <- r[[3]]
      if (new %in% t$tip.label) next
      t <- switch(type,
                  sister = graft_sister_tip(t, new, ref),
                  stem   = graft_stem_clade(t, new, ref),
                  genus  = graft_genus(t, new, where = genus_where))
    }
    t
  }
  
  ## Main tree: genus-level grafts at the genus crown
  tr_full <- make_tree(tr0, "root")
  stopifnot(all(nm$tree %in% tr_full$tip.label))
  phy <- keep.tip(tr_full, nm$tree)
  phy$tip.label <- nm$species[match(phy$tip.label, nm$tree)] # rename tips to our names
  phy <- quiet_ultra(phy)   # fixes tiny numerical rounding only
  phy <- ladderize(phy) # tidy branch order (only affects plots)
  
  ## Record in the name table which species were grafted, and how
  grafted <- sapply(graft_rules, `[[`, 1)
  gi <- match(grafted, nm$tree)
  nm$graft[gi] <- paste0("grafted (", sapply(graft_rules, `[[`, 2), ")")
  nm$note[gi] <- ifelse(nm$note[gi] == "", sapply(graft_rules, `[[`, 4),
                        paste(nm$note[gi], sapply(graft_rules, `[[`, 4), sep = "; "))
  cat("Species in Stage 1 tree:", sum(nm$graft == "in tree"), "| grafted:", length(gi), "\n")
  
  ## 100 alternative trees: genus-level grafts at a RANDOM node in the genus.
  ## If the results hold across these trees, they don't depend on our grafting choices.
  alt_trees <- lapply(1:100, function(i) {
    t <- make_tree(tr0, "random")
    t <- keep.tip(t, nm$tree)
    t$tip.label <- nm$species[match(t$tip.label, nm$tree)]
    quiet_ultra(t)
  })
  class(alt_trees) <- "multiPhylo"
  
  write.tree(phy, here(OUT, "phylogeny_hackett_44spp.tre"))
  write.tree(alt_trees, here(OUT, "phylogeny_hackett_44spp_x100.tre"))
  
}

## 3b. Phylogeny: clootl (complete tree, no grafting needed) -
if (TREE == "clootl") {
  
  ## Only 5 species have a different name in the Clements/eBird 2025 taxonomy.
  ## Left = our name; right = name in the clootl tree.
  clem <- c("Aburria jacutinga" = "Pipile jacutinga",
            "Ortalis squammata" = "Ortalis squamata",
            "Neopelma chrysolophum" = "Protopelma chrysolophum",
            "Ramphocelus bresilia" = "Ramphocelus bresilius",
            "Tangara cyanomelas" = "Tangara velia")
  clem_note <- c("Aburria jacutinga" = "Pipile jacutinga in Clements 2025",
                 "Ortalis squammata" = "Spelling squamata in Clements 2025",
                 "Neopelma chrysolophum" = "Moved to Protopelma in Clements 2025",
                 "Ramphocelus bresilia" = "Spelling bresilius in Clements 2025",
                 "Tangara cyanomelas" = "Lumped in T. velia in Clements 2025; T. velia tip used as proxy")
  nm$tree <- gsub(" ", "_", ifelse(nm$species %in% names(clem), clem[nm$species], nm$species))
  nm$note <- ""
  nm$note[match(names(clem_note), nm$species)] <- clem_note
  
  ## Read the summary tree (all ~11,000 bird species) and prune it to our 44 species
  tr_c <- read.nexus(here(OUT,"clootl_Aves1.7_Clements2025_summary_dated.nex"))
  if (inherits(tr_c, "multiPhylo")) tr_c <- tr_c[[1]]
  tr_c$tip.label <- gsub(" ", "_", tr_c$tip.label)
  stopifnot(all(nm$tree %in% tr_c$tip.label))
  phy <- keep.tip(tr_c, nm$tree)
  phy$tip.label <- nm$species[match(phy$tip.label, nm$tree)] # back to our names
  phy <- ladderize(quiet_ultra(phy))
  
  ## Which species have real phylogenetic data, and which were placed by clootl
  ## from taxonomy alone? The "phylo_only" tree contains only the first group.
  po <- read.tree("data/clootl_Aves1.7_Clements2025_phylo_only.tre")
  nm$graft <- ifelse(nm$tree %in% gsub(" ", "_", po$tip.label), "in tree",
                     "placed by taxonomy (clootl taxon addition)")
  cat("clootl: species with phylogenetic data:", sum(nm$graft == "in tree"),
      "| placed by taxonomy:", sum(nm$graft != "in tree"), "\n")
  
  ## 100 alternative trees: the dated tree sample distributed with clootl.
  ## They differ in node ages and in where the taxonomy-only species sit.
  ## The file has a header line ("trees"), then one tree per line starting with "(".
  tl <- readLines("data/clootl_Aves1.7_Clements2025_dated_rand_sample_x100.tre")
  tl <- tl[grepl("^\\(", tl)]
  alt_trees <- lapply(tl, function(x) {
    t <- read.tree(text = x); t$tip.label <- gsub(" ", "_", t$tip.label)
    t <- keep.tip(t, nm$tree); t$tip.label <- nm$species[match(t$tip.label, nm$tree)]
    quiet_ultra(t)
  })
  class(alt_trees) <- "multiPhylo"
  write.tree(phy, file.path(OUT, "phylogeny_clootl_44spp.tre"))
  write.tree(alt_trees, file.path(OUT, "phylogeny_clootl_44spp_x100.tre"))
}

## 4. Traits
## Sources:
##   AVONET (Tobias et al. 2022)      -> body mass, beak width, hand-wing index
##   Avoniche (BirdLife 2020 names)   -> % fruit in the diet (column "Fr"); the
##                                        same source used to select the species
##   EltonTraits (Wilman et al. 2014) -> % of foraging in each vertical stratum
##                                        (AVONET and Avoniche have no strata)
av <- read_excel(here(OUT,"AVONET/TraitData/AVONET1_Birdlife.xlsx"), sheet = "AVONET1_BirdLife")
an <- read.csv(here(OUT,"AVONICHE/Avoniche1_Birdlife2020.csv"), fileEncoding = "UTF-8-BOM")
el <- read.csv(here(OUT,"ELTONtraits/EltonTraits_birds.csv"))
stopifnot(all(nm$avonet %in% av$Species1), all(nm$avonet %in% an$Species1),
          all(nm$elton %in% el$scientificNameStd))

## Row of each study species in AVONET and in EltonTraits
ia <- match(nm$avonet, av$Species1)
fs <- el[match(nm$elton, el$scientificNameStd), ]

## Foraging height index. EltonTraits gives the % of foraging in 5 strata.
## Each stratum gets a height score (1 = ground ... 5 = aerial), and we take the
## weighted mean. Example: 50% understory + 50% canopy -> (2*50 + 4*50)/100 = 3.
## One continuous index uses 1 degree of freedom instead of 4 for a 5-level
## factor, which matters with only 44 species.
strata <- c(ground = 1, understory = 2, midhigh = 3, canopy = 4, aerial = 5)
fs_mat <- as.matrix(fs[, paste0("ForStrat.", names(strata))])

tr_df <- data.frame(
  species     = nm$species,
  mass_g      = av$Mass[ia],                                    # body mass (g)
  beak_width  = av$Beak.Width[ia],                              # beak width (mm)
  HWI         = av$`Hand-Wing.Index`[ia],                       # hand-wing index
  frugivory   = an$Fr[match(nm$avonet, an$Species1)],           # % fruit in the diet
  for_height  = as.vector(fs_mat %*% strata) / rowSums(fs_mat), # weighted mean stratum
  canopy_pct  = fs$ForStrat.canopy + fs$ForStrat.midhigh        # % in mid-high + canopy (not used in the models)
)

## Body mass and beak width are log-transformed (both are right-skewed)
tr_df$log_mass <- log10(tr_df$mass_g)
tr_df$log_beak <- log10(tr_df$beak_width)

## Bigger birds have wider beaks (r = 0.73 here). To avoid two traits that both
## measure "size", we use RELATIVE beak width: the residual of log beak width
## on log mass. Positive = wider beak than expected for the bird's size.
tr_df$rel_beak <- resid(lm(log_beak ~ log_mass, data = tr_df))

## Check how correlated the traits are (high correlations would be a problem)
cat("\nCorrelations among candidate traits:\n")
print(round(cor(tr_df[, c("log_mass", "log_beak", "rel_beak", "HWI", "frugivory", "for_height")]), 2))

## Save tables
write.csv(nm, file.path(OUT, "Tables/name_matching.csv"), row.names = FALSE)
write.csv(tr_df, file.path(OUT, "Tables/traits_44spp.csv"), row.names = FALSE)

save(w, b, vars, nm, phy, alt_trees, tr_df, file = file.path(OUT, "prepared_data.RData"))
cat("\nSaved", file.path(OUT, "prepared_data.RData"), "\n")
