## =============================================================================
## 03_figures.R  — figures for the phylogenetic-signal and trait analyses
## Run after 02_analyses.R:  Rscript 03_figures.R
## =============================================================================
suppressPackageStartupMessages({ library(ape) })

TREE <- tolower(Sys.getenv("TREE", "clootl"))

OUT <- here("Data")

load(here(OUT, "prepared_data.RData"))
load(here(OUT, "results.RData"))

dir.create(here(OUT, "Figures"), showWarnings = FALSE, recursive = TRUE)

ink <- "#191919"; ink2 <- "#666666"; grid_col <- "#e7e7e7"
seq_ramp <- colorRampPalette(c("#f4f8fd", "#cce3fd", "#84b9f3", "#338ced", "#1757ac", "#0e3d7e"))(100)
div_ramp <- colorRampPalette(c("#1757ac", "#84b9f3", "#efefef", "#f18a8a", "#c42f30"))(101)

var_lab <- c(CobFlorestal = "Forest cover", CobAgropastoril = "Agropastoral cover",
             IsolFlorestal = "Forest isolation", IntegrFlorestal = "Forest integrity",
             Rugosidade = "Ruggedness", Elevacao = "Elevation",
             TempTrimSeco = "Temp. driest quarter", Precip = "Precipitation",
             SazonPrecip = "Precip. seasonality")
trait_lab <- c(log_mass = "Body mass (log)", rel_beak = "Relative beak width", HWI = "Hand-wing index",
               frugivory = "Frugivory (% fruit)", for_height = "Foraging height")

## ---- Figure 1: phylogeny + Akaike weights + traits ----------------------------
fig1 <- function() {
  ph <- ladderize(phy, right = FALSE)
  grafted <- nm$species[nm$graft != "in tree"]
  layout(matrix(1:4, 1), widths = c(3.2, 3.4, 1.9, 0.5))
  par(mar = c(9, 0.5, 2.5, 0), family = "sans", col = ink)
  plot(ph, show.tip.label = TRUE, cex = 0.62, label.offset = 1, edge.width = 1,
       edge.color = ink2, tip.color = ifelse(ph$tip.label %in% grafted, ink2, ink),
       font = ifelse(ph$tip.label %in% grafted, 4, 3), no.margin = FALSE, y.lim = c(0.5, Ntip(ph) + 0.5))
  mtext(if (TREE == "clootl") "clootl tree (grey = placed by taxonomy)" else "Hackett tree (grey = grafted)", side = 3, line = 0.5, cex = 0.6, adj = 0, col = ink2)
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  yy <- lp$yy[1:Ntip(ph)]; ord <- ph$tip.label[order(yy)]; ylim_tree <- par("usr")[3:4]
  Wm <- W[ord, names(var_lab)]
  Tm <- apply(as.matrix(traits[ord, names(trait_lab)]), 2, function(x) (x - min(x)) / diff(range(x)))
  par(mar = c(9, 0.5, 2.5, 0.5))
  image(1:ncol(Wm), 1:nrow(Wm), t(Wm), col = seq_ramp, zlim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
        ylim = ylim_tree)
  abline(v = seq(0.5, ncol(Wm) + 0.5, 1), h = seq(0.5, nrow(Wm) + 0.5, 1), col = "white", lwd = 1)
  axis(1, at = 1:ncol(Wm), labels = var_lab, las = 2, cex.axis = 0.7, tick = FALSE, col.axis = ink)
  mtext("Cumulative Akaike weight", side = 3, line = 0.5, cex = 0.6, adj = 0, col = ink2)
  image(1:ncol(Tm), 1:nrow(Tm), t(Tm), col = colorRampPalette(c("#f9f9f9", "#9c9c9c", "#191919"))(100),
        axes = FALSE, xlab = "", ylab = "", ylim = ylim_tree)
  abline(v = seq(0.5, ncol(Tm) + 0.5, 1), h = seq(0.5, nrow(Tm) + 0.5, 1), col = "white", lwd = 1)
  axis(1, at = 1:ncol(Tm), labels = trait_lab, las = 2, cex.axis = 0.7, tick = FALSE, col.axis = ink)
  mtext("Traits (scaled 0-1)", side = 3, line = 0.5, cex = 0.6, adj = 0, col = ink2)
  par(mar = c(9, 0.3, 2.5, 2.2))
  image(1, seq(0, 1, length.out = 100), t(matrix(seq(0, 1, length.out = 100))), col = seq_ramp,
        axes = FALSE, xlab = "", ylab = "")
  axis(4, at = c(0, 0.5, 1), las = 1, cex.axis = 0.65, tick = FALSE, line = -0.6, col.axis = ink2)
  mtext("weight", side = 3, line = 0.5, cex = 0.55, col = ink2)
}
png(here(OUT, "figures/Fig1_tree_weights_traits.png"), width = 2400, height = 2100, res = 300); fig1(); dev.off()
pdf(here(OUT, "figures/Fig1_tree_weights_traits.pdf"), width = 8, height = 7); fig1(); dev.off()

## ---- Figure 2: phylogenetic signal ---------------------------------------------
fig2 <- function() {
  layout(matrix(1:2, 1), widths = c(1.35, 1))
  s <- s1[match(names(var_lab), s1$variable), ]
  par(mar = c(4, 10, 2.5, 1), col = ink, col.axis = ink2, col.lab = ink, family = "sans")
  y <- rev(seq_len(nrow(s)))
  plot(s$K, y, xlim = c(0, 1), ylim = c(0.5, nrow(s) + 0.5), type = "n", axes = FALSE,
       xlab = "Blomberg's K", ylab = "")
  abline(v = seq(0, 1, 0.25), col = grid_col); abline(v = 1, col = "#c2c2c2", lty = 2)
  segments(0, y, s$K, y, col = "#84b9f3", lwd = 2)
  points(s$K, y, pch = 21, bg = ifelse(s$P_K < 0.05, "#1757ac", "white"), col = "#1757ac", cex = 1.4, lwd = 1.5)
  text(pmax(s$K, 0) + 0.04, y, sprintf("P = %.2f (FDR %.2f)", s$P_K, s$Padj_K), adj = 0, cex = 0.62, col = ink2)
  axis(1, at = seq(0, 1, 0.25), cex.axis = 0.75, col = "#c2c2c2")
  axis(2, at = y, labels = var_lab[s$variable], las = 1, tick = FALSE, cex.axis = 0.75, col.axis = ink)
  mtext("A  Signal per variable (logit weights)", side = 3, line = 0.8, adj = 0, cex = 0.75)
  mtext("Filled = raw P < 0.05; dashed line = Brownian expectation (K = 1)", side = 3, line = 0,
        adj = 0, cex = 0.55, col = ink2)
  par(mar = c(4, 4, 2.5, 1))
  h <- hist(Km$null, breaks = 30, plot = FALSE)
  plot(h, col = "#cce3fd", border = "white", main = "", xlab = "Kmult under permutation",
       ylab = "Permutations", xlim = range(c(h$breaks, Km$K * 1.1)), axes = FALSE)
  axis(1, cex.axis = 0.75, col = "#c2c2c2"); axis(2, las = 1, cex.axis = 0.75, col = "#c2c2c2")
  abline(v = Km$K, col = "#c42f30", lwd = 2)
  text(Km$K, max(h$counts) * 0.95, sprintf(" observed Kmult = %.2f\n P = %.2f", Km$K, Km$P),
       adj = c(0, 1), cex = 0.65, col = ink)
  mtext("B  Multivariate signal (9 responses)", side = 3, line = 0.8, adj = 0, cex = 0.75)
}
png(here(OUT, "figures/Fig2_phylogenetic_signal.png"), width = 2700, height = 1300, res = 300); fig2(); dev.off()
pdf(here(OUT, "figures/Fig2_phylogenetic_signal.pdf"), width = 9, height = 4.3); fig2(); dev.off()

## ---- Figure 3: univariate PGLS t-values (traits x responses) -------------------
fig3 <- function() {
  M <- matrix(NA, length(trait_lab), length(var_lab), dimnames = list(names(trait_lab), names(var_lab)))
  Pm <- M
  for (i in seq_len(nrow(upgls))) {
    M[upgls$term[i], upgls$variable[i]]  <- upgls$t[i]
    Pm[upgls$term[i], upgls$variable[i]] <- upgls$P[i]
  }
  lim <- 3
  par(mar = c(8, 10, 3, 5), col = ink, family = "sans")
  image(1:ncol(M), 1:nrow(M), t(M[nrow(M):1, ]), zlim = c(-lim, lim), col = div_ramp,
        axes = FALSE, xlab = "", ylab = "")
  abline(v = seq(0.5, ncol(M) + 0.5, 1), h = seq(0.5, nrow(M) + 0.5, 1), col = "white", lwd = 2)
  Mr <- M[nrow(M):1, ]; Pr <- Pm[nrow(M):1, ]
  for (i in 1:nrow(Mr)) for (j in 1:ncol(Mr))
    text(j, i, sprintf("%.1f%s", Mr[i, j], ifelse(Pr[i, j] < 0.05, "*", "")), cex = 0.62,
         col = ifelse(abs(Mr[i, j]) > 2, "white", ink))
  axis(1, at = 1:ncol(M), labels = var_lab, las = 2, tick = FALSE, cex.axis = 0.7, col.axis = ink)
  axis(2, at = 1:nrow(M), labels = rev(trait_lab), las = 1, tick = FALSE, cex.axis = 0.7, col.axis = ink)
  mtext("Univariate PGLS: t-value of each trait (* raw P < 0.05; none survive FDR)", side = 3,
        line = 1, adj = 0, cex = 0.7)
  par(new = TRUE, mar = c(0, 0, 0, 0), fig = c(0.935, 0.955, 0.35, 0.85))
  image(1, seq(-lim, lim, length.out = 101), t(matrix(seq(-lim, lim, length.out = 101))), col = div_ramp,
        axes = FALSE, xlab = "", ylab = "")
  axis(4, at = c(-3, 0, 3), las = 1, cex.axis = 0.6, tick = FALSE, line = -0.7, col.axis = ink2)
}
png(here(OUT, "figures/Fig3_univariate_pgls_tvalues.png"), width = 2400, height = 1350, res = 300); fig3(); dev.off()
pdf(here(OUT, "figures/Fig3_univariate_pgls_tvalues.pdf"), width = 8, height = 4.5); fig3(); dev.off()
cat("Figures written to", here(OUT, "Figures"), "\n")
