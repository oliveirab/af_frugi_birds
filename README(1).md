# Phylogenetic and trait drivers of occupancy responses (44 Atlantic Forest frugivores)

Run the scripts in order from this folder, with R 4.x:

    Rscript 01_data_tree_traits.R   # name matching, grafting, traits      (~1 min)
    Rscript 02_analyses.R           # signal, PGLS, Mantel, varpart       (~3 min)
    Rscript 03_figures.R            # figures

By default the scripts use the clootl tree (Aves v1.7, Clements 2025) and write to output_clootl/.
`TREE=hackett Rscript ...` (all three scripts) reproduces the BirdTree Hackett Stage 1 run, with grafts,
in output_hackett/.

Packages: ape, phytools, phylolm, vegan, cluster, readxl, geomorph (and RRPP, which geomorph installs).
Kmult uses geomorph::physignal(). The multivariate PGLS uses geomorph::procD.pgls() for Brownian motion
and RRPP::lm.rrpp() with a lambda-scaled covariance matrix for the main model.

## Inputs (data/)
- Pesos.CSV: cumulative Akaike weights, 44 species x 9 variables (MARK)
- Betas.CSV: betas, SE and 95% CI (forest cover n = 40; isolation n = 9; agropastoral n = 1)
- clootl_Aves1.7_Clements2025_summary_dated.nex: main tree (McTavishLab/AvesData, Tree_versions/Aves_1.7/Clements2025)
- clootl_Aves1.7_Clements2025_dated_rand_sample_x100.tre: 100 dated trees (uncertainty)
- clootl_Aves1.7_Clements2025_phylo_only.tre: identifies species that have phylogenetic data
- HackettStage1_MCC.nex: BirdTree Hackett Stage 1 MCC tree (6,670 species with genetic data)
- AVONET1_Birdlife.xlsx: body mass, beak width, hand-wing index
- Avoniche1_Birdlife2020.csv: % fruit in the diet (column Fr)
- EltonTraits_birds.csv: foraging strata (EltonTraits 1.0, Wilman et al. 2014). This is a
  subset of `elton_birds` from the traitdata R package (RS-eco/traitdata on GitHub).

## Outputs (output_clootl/, output_hackett/)
- tables/name_matching.csv: every synonym and graft, with its source
- tables/traits_44spp.csv: trait matrix
- tables/T1-T10: results (see the write-up)
- figures/Fig1-3: PNG (300 dpi) and PDF
- phylogeny_44spp.tre, phylogeny_44spp_x100.tre
