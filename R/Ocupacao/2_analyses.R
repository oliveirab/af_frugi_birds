## =============================================================================
## 02_analyses.R
## THE TWO HYPOTHESES
##   H1 (evolutionary): closely related species have more similar responses to
##      the environment -> we test for PHYLOGENETIC SIGNAL in the responses.
##   H2 (ecological): species with similar traits have more similar responses
##      -> we test whether TRAITS EXPLAIN the responses.
##
## WHAT IS THE "RESPONSE"?
##   For each species, the cumulative Akaike weight (sum of wi) of each of the 9
##   environmental variables, from MARK. A weight near 1 means the variable was
##   important for that species' occupancy. So each species has a "response
##   profile" of 9 numbers. As a second response we use the forest-cover betas,
##   which also have a standard error (SE).
##
## OVERVIEW OF THE TESTS
##   H1  1a. Blomberg's K and Pagel's lambda, one variable at a time
##       1b. Kmult: K for all 9 variables at once (multivariate)
##       1c. Multivariate lambda (likelihood-based)
##       1d. K and lambda for the forest-cover betas, using the SE
##       1e. The same, repeated on 100 alternative trees
##       1f. Kmult only for species with real phylogenetic data
##   H2  2a. Multivariate PGLS: all 9 responses ~ 5 traits
##       2b. Univariate PGLS: each response ~ 5 traits; betas ~ traits
##       2c. Mantel tests: response distance vs trait and phylogenetic distance
##       2d. Variance partitioning: traits vs phylogeny
##
## Run after 01_data_tree_traits.R: Rscript 02_analyses.R
## Packages: ape, phytools, phylolm, vegan, cluster
##
## Kmult (Adams 2014) and the multivariate PGLS with RRPP (Adams & Collyer 2018)
## are implemented below so the script runs without geomorph/RRPP. If geomorph is
## installed, equivalent calls are:
##  geomorph::physignal(Y, phy, iter = 999)
##  geomorph::procD.pgls(Y ~ log_mass + rel_beak + HWI + frugivory + for_height,
##            phy = phy, data = gdf, iter = 999, SS.type = "II")
## =============================================================================

library(ape)
library(phytools)
library(phylolm)
library(vegan)
library(cluster)
library(here)
library(geomorph)

set.seed(20261215)

TREE <- tolower(Sys.getenv("TREE", "clootl"))
# TREE <- tolower(Sys.getenv("TREE", "hackett"))
OUT  <- here("Data")
load(here(OUT, "prepared_data.RData"))

NPERM <- 999 # number of permutations for every permutation test

## =============================================================================
## 1. PREPARE THE RESPONSE AND TRAIT MATRICES
## =============================================================================

## ---- Responses: Akaike weights -> logit scale ----------------------------------
## Weights are between 0 and 1, and several are exactly 0 or 1 (e.g. forest
## cover = 1.0000). The logit, log(y / (1 - y)), turns a 0-1 value into a value
## on an unbounded scale, which suits the linear models. Logit(0) and logit(1)
## are infinite, so we first squeeze the values slightly away from 0 and 1
## (Smithson & Verkuilen 2006): y' = (y * (n - 1) + 0.5) / n, with n = 44.
sp <- w$species
W  <- as.matrix(w[, vars]); rownames(W) <- sp    # 44 species x 9 variables
n  <- nrow(W)
W_sq <- (W * (n - 1) + 0.5) / n                  # squeezed weights
Y    <- qlogis(W_sq)                             # logit weights (44 x 9)

## Standardise each variable (mean 0, SD 1). Forest cover varies about twice as
## much as the others; without this, it would dominate the multivariate tests.
Ys <- scale(Y)

## ---- Phylogeny: the expected covariance between species ------------------------
## C[i, j] = shared branch length between species i and j (from the root to their
## common ancestor). Under Brownian motion, closely related species share more
## history, so their values are expected to covary more. C is used by every
## phylogenetic method below.
phy <- keep.tip(phy, sp)
C   <- vcv(phy)[sp, sp]          # rows and columns in the same species order as Y

## ---- Traits -------------------------------------------------------------------
traits <- tr_df[match(sp, tr_df$species), ]      # same species order as Y
rownames(traits) <- sp
tnames <- c("log_mass", "rel_beak", "HWI", "frugivory", "for_height")
X <- scale(as.matrix(traits[, tnames]))          # standardised: coefficients are comparable

## Variance inflation factor (VIF): above ~5 would mean traits are too collinear
cat("Max VIF among traits:", round(max(diag(solve(cor(X)))), 2), "\n")


## #############################################################################
## H1. PHYLOGENETIC SIGNAL IN THE RESPONSES
## #############################################################################

## =============================================================================
## 1a. ONE VARIABLE AT A TIME: Blomberg's K and Pagel's lambda
## =============================================================================
## Blomberg's K: K = 1 is what Brownian motion predicts; K < 1 means relatives
##   are LESS similar than expected; K near 0 means no signal. P-value from
##   shuffling the values across the tips (NPERM times).
## Pagel's lambda: 0 = no phylogenetic structure, 1 = Brownian motion.
##   P-value from a likelihood-ratio test against lambda = 0.
sig_uni <- function(Ymat, tree) {
  do.call(rbind, lapply(colnames(Ymat), function(v) {       # loop over the 9 variables
    x <- setNames(Ymat[, v], rownames(Ymat))                # named vector: species -> value
    K <- phylosig(tree, x, method = "K", test = TRUE, nsim = NPERM)
    L <- phylosig(tree, x, method = "lambda", test = TRUE)
    data.frame(variable = v, K = K$K, P_K = K$P,
               lambda = L$lambda, logL = L$logL, P_lambda = L$P)
  }))
}
s1 <- sig_uni(Y, phy)

## 9 tests -> correct the P-values for multiple testing (false discovery rate)
s1$Padj_K      <- p.adjust(s1$P_K, "fdr")
s1$Padj_lambda <- p.adjust(s1$P_lambda, "fdr")
print(s1, digits = 3)

## =============================================================================
## 1b. ALL 9 VARIABLES AT ONCE: Kmult (Adams 2014)
## =============================================================================
## Kmult is Blomberg's K extended to many variables. It asks: are the whole
## response PROFILES of close relatives more similar than expected by chance?
## This is the most direct test of H1.
##
## geomorph::physignal() computes Kmult (Adams 2014) and tests it by shuffling
## the whole profiles among the species (iter permutations).
## P = share of shuffles with Kmult at least as large as the observed one.
## Z = effect size (how far the observed Kmult is above the shuffled values).
##
## Small wrapper that returns what the rest of the script needs:
##   K, P, Z, and null (the shuffled Kmult values, used in Fig. 2b)
## The response matrix must have species names as row names (Ys has them).
kmult_test <- function(Y, tree, nperm = NPERM) {
  ps <- physignal(A = as.matrix(Y), phy = tree, iter = nperm, print.progress = FALSE)
  list(K = ps$phy.signal, P = ps$pvalue, Z = ps$Z, null = ps$random.K)
}
## Kmult value only (no test), for the 100 alternative trees in section 1e.
## A few permutations are run only because physignal() requires them.
kmult <- function(Y, tree) {
  physignal(A = as.matrix(Y), phy = tree, iter = 9, print.progress = FALSE)$phy.signal
}

Km <- kmult_test(Ys, phy)                               # main test
cat(sprintf("\nKmult = %.3f, P = %.3f\n", Km$K, Km$P))
Km_noF <- kmult_test(Ys[, vars != "CobFlorestal"], phy)   # without forest cover (near 1 for most species)
Km_raw <- kmult_test(Y, phy)                              # unstandardised logits, for comparison

## =============================================================================
## 1c. MULTIVARIATE PAGEL'S LAMBDA (likelihood-based)
## =============================================================================
## Lambda rescales the tree: lambda = 1 keeps it as it is (Brownian motion),
## lambda = 0 makes all species independent (a "star" tree). We find the lambda
## that best fits all 9 responses together (maximum likelihood, trying every
## value from 0 to 1 in steps of 0.01).
## This lambda is used (i) as another test of H1 (likelihood-ratio test of
## lambda vs 0) and (ii) to choose how much phylogeny the PGLS in 2a should use.

## C rescaled by lambda: off-diagonal (shared history) multiplied by lambda,
## diagonal (each species' own total branch length) kept
lam_C <- function(C, l) { Cl <- l * C; diag(Cl) <- diag(C); Cl }

## Log-likelihood of a multivariate GLS model with covariance Cl.
## Xd = design matrix (a column of 1s for "no predictors", or 1s + traits)
mv_logL <- function(Y, Xd, Cl) {
  Y <- as.matrix(Y); N <- nrow(Y); p <- ncol(Y)
  Ci <- solve(Cl)
  B  <- solve(t(Xd) %*% Ci %*% Xd, t(Xd) %*% Ci %*% Y)     # GLS coefficients
  R  <- Y - Xd %*% B                                        # residuals
  S  <- t(R) %*% Ci %*% R / N                               # covariance among the responses
  as.numeric(-0.5 * (N * determinant(S)$modulus + p * determinant(Cl)$modulus + N * p + N * p * log(2 * pi)))
}
## Try lambda = 0, 0.01, ..., 1 and keep the best. The P-value is halved because
## lambda cannot be below 0 (a boundary test).
mv_lambda <- function(Y, Xd, C, grid = seq(0, 1, by = 0.01)) {
  ll <- sapply(grid, function(l) mv_logL(Y, Xd, lam_C(C, l)))
  list(lambda = grid[which.max(ll)], logL = max(ll), logL0 = ll[1], logL1 = ll[length(grid)],
       LR = 2 * (max(ll) - ll[1]), P = pchisq(2 * (max(ll) - ll[1]), df = 1, lower.tail = FALSE) / 2 +
         0.5 * (max(ll) - ll[1] <= 0))
}
mvl <- mv_lambda(Ys, matrix(1, n, 1), C)     # model with no predictors (only the mean)
cat(sprintf("Multivariate lambda = %.2f, LR = %.2f, P = %.3f\n", mvl$lambda, mvl$LR, mvl$P))

## =============================================================================
## 1d. FOREST-COVER BETAS, WITH THE SE AS MEASUREMENT ERROR
## =============================================================================
## The betas are only available for forest cover in most species (40 species).
## Each beta has an SE. Treating the SE as "measurement error" means imprecise
## betas count less (Ives et al. 2007). The 95% CIs add nothing beyond the SE.
bF   <- b[b$variable == "CobFlorestal" & b$species %in% sp, ]
phyF <- keep.tip(phy, bF$species)                 # tree with only these 40 species
xb   <- setNames(bF$beta, bF$species)
seb  <- setNames(bF$se,   bF$species)
CF   <- vcv(phyF)[names(xb), names(xb)]

## WHY THE CODE BELOW DOES NOT JUST CALL phylosig(..., se = seb, test = TRUE):
## * For K, phylosig's test shuffles the betas but leaves each SE on its
##   original species. In these data, large betas also have large SEs (e.g.
##   Tangara fastuosa: beta = 0.30, SE = 0.11), so that test is biased: it gave
##   P = 0.03. Shuffling (beta, SE) PAIRS together is the correct test.
## * For lambda, phylosig with SE did not converge on these data (different
##   answers on reruns, negative likelihood ratio). We estimate it ourselves:
##   the covariance of the betas is V = sigma2 * C_lambda + diag(SE^2), i.e.
##   phylogenetic variation plus each beta's own sampling error.

## Log-likelihood for a given lambda; sigma2 is optimised inside
ll_me <- function(y, C, se2, l) {
  Cl <- lam_C(C, l); X1 <- matrix(1, length(y), 1)
  f <- function(ls2) {                              # ls2 = log(sigma2)
    V <- exp(ls2) * Cl + diag(se2); Vi <- solve(V)
    bh <- solve(t(X1) %*% Vi %*% X1, t(X1) %*% Vi %*% y); r <- y - X1 %*% bh
    as.numeric(0.5 * (determinant(V)$modulus + t(r) %*% Vi %*% r + length(y) * log(2 * pi)))
  }
  -optimize(f, c(-25, 5))$objective
}
## Best lambda over the grid 0-1, and the test against lambda = 0
lambda_me <- function(y, C, se2, grid = seq(0, 1, by = 0.01)) {
  ll <- sapply(grid, function(l) ll_me(y, C, se2, l))
  LR <- 2 * (max(ll) - ll[1])
  list(lambda = grid[which.max(ll)], LR = LR,
       P = if (LR <= 0) 1 else 0.5 * pchisq(LR, 1, lower.tail = FALSE))
}

## K with SE: observed value, then the null distribution from shuffling (beta, SE) pairs
K_se_obs  <- phylosig(phyF, xb, method = "K", se = seb)$K
K_se_null <- replicate(NPERM, {
  o <- sample(length(xb))                           # one random order of species
  phylosig(phyF, setNames(xb[o], names(xb)), method = "K", se = setNames(seb[o], names(xb)))$K
})
K_se_P <- (sum(K_se_null >= K_se_obs) + 1) / (NPERM + 1)

L_se <- lambda_me(xb, CF, seb^2)                    # lambda WITH measurement error
KbF0 <- phylosig(phyF, xb, method = "K", test = TRUE, nsim = NPERM)   # K WITHOUT SE
L_0  <- lambda_me(xb, CF, rep(0, length(xb)))       # lambda WITHOUT SE (SE set to 0)

s_beta <- data.frame(
  response = "beta forest cover",
  model    = c("with SE as measurement error", "without SE"),
  n        = length(xb),
  K        = c(K_se_obs, KbF0$K), P_K = c(K_se_P, KbF0$P),
  lambda   = c(L_se$lambda, L_0$lambda), LR_lambda = c(L_se$LR, L_0$LR),
  P_lambda = c(L_se$P, L_0$P))
print(s_beta, digits = 3)

## =============================================================================
## 1e. PHYLOGENETIC UNCERTAINTY: REPEAT ON 100 ALTERNATIVE TREES
## =============================================================================
## clootl: the 100 dated trees distributed with the tree.
## hackett: 100 trees with the genus-level grafts placed at random.
## For each tree: Kmult and the lambda of each variable (fast, no permutations).
sens <- do.call(rbind, lapply(seq_along(alt_trees), function(i) {
  t  <- keep.tip(alt_trees[[i]], sp)
  data.frame(tree = i, Kmult = kmult(Ys, t),
             t(sapply(vars, function(v)
               phylosig(t, setNames(Y[, v], sp), method = "lambda")$lambda)))
}))
## Kmult P-values for 20 of those trees (permutations are slow, so 499 each)
sensP <- sapply(1:20, function(i) {
  t <- keep.tip(alt_trees[[i]], sp); kmult_test(Ys, t, 499)$P })

## =============================================================================
## 1f. KMULT ONLY FOR SPECIES WITH REAL PHYLOGENETIC DATA
## =============================================================================
## Excludes the species whose position comes only from taxonomy
## (clootl: 4 species; hackett: the 16 grafted species)
gen    <- nm$species[nm$graft == "in tree"]
Km_gen <- kmult_test(Ys[gen, ], keep.tip(phy, gen))


## #############################################################################
## H2. DO TRAITS EXPLAIN THE RESPONSES?
## #############################################################################

## =============================================================================
## 2a. MULTIVARIATE PGLS: all 9 responses ~ 5 traits (geomorph / RRPP)
## =============================================================================
## A regression of the whole response profile on the traits, controlling for
## phylogeny. What procD.pgls() and lm.rrpp() do:
##   1. Fit the model by GLS using the phylogenetic covariance matrix (this is
##      what any PGLS does: it removes the non-independence among relatives).
##   2. With SS.type = "II", each trait's sum of squares (SS) is its effect after
##      accounting for the other 4 traits (the order of the traits doesn't matter).
##   3. Significance by RRPP (randomised residual permutation): shuffle the
##      residuals of the model without the trait, refit, recompute F; repeat
##      NPERM times.
## Output per trait: SS, Rsq (share of total variation), F, Z (effect size), P.

## Data for geomorph/RRPP: a list with the response matrix and the traits
gdf <- geomorph.data.frame(Ys = Ys, log_mass = X[, "log_mass"], rel_beak = X[, "rel_beak"],
                           HWI = X[, "HWI"], frugivory = X[, "frugivory"],
                           for_height = X[, "for_height"])
f_traits <- Ys ~ log_mass + rel_beak + HWI + frugivory + for_height

## Turn a fitted model into one table: one row per trait + one row for the whole
## model. The whole-model test compares the full model with an intercept-only
## model fitted with the same covariance: anova(null_model, full_model) in RRPP.
## Its table has one row per model plus a "Total" row; we keep the full
## model's row (the one with an F value) and look up the columns by name.
rrpp_table <- function(fit, fit0) {
  tab <- anova(fit)$table                                   # per-trait results
  tab <- tab[!rownames(tab) %in% c("Residuals", "Total"), ]
  out <- data.frame(term = rownames(tab), Df = tab$Df, SS = tab$SS, Rsq = tab$Rsq,
                    F = tab$F, Z = tab$Z, P = tab[["Pr(>F)"]], row.names = NULL)
  cmp <- as.data.frame(anova(fit0, fit, print.progress = FALSE)$table)
  fcol <- which(tolower(names(cmp)) == "f")[1]
  keep <- which(!grepl("total", rownames(cmp), ignore.case = TRUE) & is.finite(as.numeric(cmp[[fcol]])))
  full <- cmp[keep[length(keep)], , drop = FALSE]           # the full model's row
  getcol <- function(...) {                                 # column by name, ignoring case
    for (nm_ in c(...)) {
      j <- which(tolower(names(full)) == tolower(nm_))
      if (length(j)) return(as.numeric(full[[j[1]]]))
    }
    NA_real_
  }
  rbind(out, data.frame(term = "Full model", Df = getcol("Df", "DF"), SS = getcol("SS"),
                        Rsq = getcol("Rsq", "R2"), F = getcol("F"), Z = getcol("Z"),
                        P = getcol("Pr(>F)", "P", "Pr")))
}

## How much phylogeny should the model use? Estimate lambda for the RESIDUALS of
## the trait model (the PGLS assumption is about residuals, not raw responses).
mvl_res <- mv_lambda(Ys, cbind(1, X), C)
cat(sprintf("Residual multivariate lambda (trait model) = %.2f\n", mvl_res$lambda))

## Three versions of the same model:

## (1) MAIN: covariance rescaled by the lambda estimated from the data (lm.rrpp)
C_lam  <- lam_C(C, mvl_res$lambda)
fit_l  <- lm.rrpp(f_traits, data = gdf, Cov = C_lam, SS.type = "II", iter = NPERM, print.progress = FALSE)
fit_l0 <- lm.rrpp(Ys ~ 1, data = gdf, Cov = C_lam, iter = NPERM, print.progress = FALSE)
mpgls_lam <- rrpp_table(fit_l, fit_l0)

## (2) Brownian motion, lambda = 1 (geomorph::procD.pgls, the usual geomorph call)
fit_b  <- procD.pgls(f_traits, phy = phy, data = gdf, SS.type = "II", iter = NPERM, print.progress = FALSE)
fit_b0 <- procD.pgls(Ys ~ 1, phy = phy, data = gdf, iter = NPERM, print.progress = FALSE)
mpgls  <- rrpp_table(fit_b, fit_b0)

## (3) No phylogeny, lambda = 0 (ordinary multivariate regression)
fit_o  <- lm.rrpp(f_traits, data = gdf, SS.type = "II", iter = NPERM, print.progress = FALSE)
fit_o0 <- lm.rrpp(Ys ~ 1, data = gdf, iter = NPERM, print.progress = FALSE)
mols   <- rrpp_table(fit_o, fit_o0)
## If lambda is 0, the MAIN model equals the ordinary regression. The Brownian
## version is then a model the data reject: report it only as a sensitivity check.
print(mpgls_lam, digits = 3); print(mpgls, digits = 3); print(mols, digits = 3)

## =============================================================================
## 2b. UNIVARIATE PGLS: one response at a time
## =============================================================================
## Which traits relate to which variable? For each of the 9 responses:
## response ~ 5 traits, with Pagel's lambda estimated (phylolm).
## 9 responses x 5 traits = 45 tests -> FDR correction across all 45.
udf <- data.frame(Y, X, check.names = FALSE)     # one data frame: responses + traits
upgls <- do.call(rbind, lapply(vars, function(v) {
  f <- as.formula(paste(v, "~", paste(tnames, collapse = " + ")))   # e.g. CobFlorestal ~ log_mass + ...
  ## suppressWarnings: phylolm warns when lambda hits 0, which is the case here
  m <- suppressWarnings(phylolm(f, data = udf, phy = phy, model = "lambda"))
  s <- summary(m)$coefficients
  data.frame(variable = v, term = rownames(s)[-1], estimate = s[-1, 1],   # [-1] drops the intercept
             se = s[-1, 2], t = s[-1, 3], P = s[-1, 4],
             lambda = m$optpar, R2 = m$r.squared, row.names = NULL)
}))
upgls$Padj_FDR <- p.adjust(upgls$P, "fdr")
print(upgls[upgls$P < 0.05, ], digits = 3)       # show only tests with raw P < 0.05

## ---- Forest-cover betas ~ traits, with the SE as measurement error --------
## Version 1: phylolm estimates an extra error variance (it cannot use known SEs)
gb <- data.frame(beta = xb, X[names(xb), ])
mb <- phylolm(as.formula(paste("beta ~", paste(tnames, collapse = " + "))),
              data = gb, phy = phyF, model = "BM", measurement_error = TRUE)
bpgls <- data.frame(term = rownames(summary(mb)$coefficients),
                    summary(mb)$coefficients, row.names = NULL)
names(bpgls) <- c("term", "estimate", "se", "t", "P")

## Version 2: GLS that uses each beta's KNOWN SE: V = sigma2 * C + diag(SE^2)
gls_me <- function(y, Xd, C, se2) {
  nll <- function(ls2) {                     # negative log-likelihood for log(sigma2)
    V <- exp(ls2) * C + diag(se2); Vi <- solve(V)
    bh <- solve(t(Xd) %*% Vi %*% Xd, t(Xd) %*% Vi %*% y)
    r <- y - Xd %*% bh
    0.5 * (determinant(V)$modulus + t(r) %*% Vi %*% r)
  }
  o <- optimize(nll, c(-20, 5))              # best sigma2
  V <- exp(o$minimum) * C + diag(se2); Vi <- solve(V)
  cv <- solve(t(Xd) %*% Vi %*% Xd); bh <- cv %*% t(Xd) %*% Vi %*% y   # coefficients and their covariance
  z <- bh / sqrt(diag(cv))
  data.frame(term = colnames(Xd), estimate = bh, se = sqrt(diag(cv)), z = z,
             P = 2 * pnorm(-abs(z)), row.names = NULL)
}
bgls_me <- gls_me(xb, cbind(Intercept = 1, X[names(xb), ]), CF, seb^2)

## =============================================================================
## 2c. MANTEL TESTS: "similar traits -> similar responses?"
## =============================================================================
## This matches the wording of the hypotheses directly. Three distance matrices
## between all pairs of species:
##   dY = how different their response profiles are (Euclidean, standardised)
##   dT = how different their traits are (Gower distance)
##   dP = how far apart they are on the tree (patristic distance, in Myr)
## Mantel r = correlation between two distance matrices (P by permutation).
## Partial Mantel = the same, controlling for a third matrix.
## Mantel tests have low power, so they complement 2a and 2b.
dY <- dist(scale(Y))
dT <- daisy(as.data.frame(X), metric = "gower")
dP <- as.dist(cophenetic(phy)[sp, sp])
mantel_tab <- do.call(rbind, list(
  with(mantel(dY, dP, permutations = NPERM), data.frame(test = "Response ~ Phylogeny", r = statistic, P = signif)),
  with(mantel(dY, dT, permutations = NPERM), data.frame(test = "Response ~ Traits", r = statistic, P = signif)),
  with(mantel(dT, dP, permutations = NPERM), data.frame(test = "Traits ~ Phylogeny", r = statistic, P = signif)),
  with(mantel.partial(dY, dT, dP, permutations = NPERM), data.frame(test = "Response ~ Traits | Phylogeny", r = statistic, P = signif)),
  with(mantel.partial(dY, dP, dT, permutations = NPERM), data.frame(test = "Response ~ Phylogeny | Traits", r = statistic, P = signif))
))
print(mantel_tab, digits = 3)

## =============================================================================
## 2d. VARIANCE PARTITIONING: traits vs phylogeny
## =============================================================================
## How much of the variation in the response profiles is explained by
## [a] traits only, [b] phylogeny only, [c] both (shared), [d] neither?
## Phylogeny enters as "phylogenetic eigenvectors" (PVR; Diniz-Filho et al.
## 1998): axes from a PCoA of the phylogenetic distances, each describing a
## split in the tree. Only eigenvectors that explain the responses are kept
## (forward selection; Blanchet et al. 2008). The method is RDA (redundancy
## analysis, a multivariate regression), and fractions are adjusted R2.

## Phylogenetic eigenvectors
pcoa_phy <- cmdscale(sqrt(dP), k = n - 2, eig = TRUE)
PV <- pcoa_phy$points[, pcoa_phy$eig[1:(n - 2)] > 1e-8, drop = FALSE]   # keep axes with positive eigenvalues
colnames(PV) <- paste0("PVR", seq_len(ncol(PV)))
Ysc <- scale(Y)

## Forward selection among the first 20 eigenvectors (stops when P > 0.05 or
## when adjusted R2 would exceed that of the model with all 20)
rda_full_phy <- rda(Ysc ~ ., data = as.data.frame(PV[, 1:20]))
sel <- ordiR2step(rda(Ysc ~ 1, data = as.data.frame(PV[, 1:20])), scope = formula(rda_full_phy),
                  R2scope = TRUE, Pin = 0.05, permutations = how(nperm = 999), trace = FALSE)
pv_sel <- attr(terms(sel), "term.labels")
cat("Selected phylogenetic eigenvectors:", if (length(pv_sel)) pv_sel else "none", "\n")
PVs <- if (length(pv_sel)) PV[, pv_sel, drop = FALSE] else PV[, 1:2]   # none selected -> use the first 2

## Partition the variation
vp <- varpart(Ysc, as.data.frame(X), as.data.frame(PVs))
print(vp)

## Permutation tests for the testable fractions
rda_T  <- anova(rda(Ysc ~ ., data = as.data.frame(X)), permutations = how(nperm = 999))          # traits [a+c]
rda_TP <- anova(rda(Ysc, as.data.frame(X), as.data.frame(PVs)), permutations = how(nperm = 999)) # traits | phylogeny [a]
rda_PT <- anova(rda(Ysc, as.data.frame(PVs), as.data.frame(X)), permutations = how(nperm = 999)) # phylogeny | traits [b]
rda_P  <- anova(rda(Ysc ~ ., data = as.data.frame(PVs)), permutations = how(nperm = 999))        # phylogeny [b+c]
vp_tab <- data.frame(
  fraction = c("[a] traits only", "[b] phylogeny only", "[c] shared", "[d] residual",
               "traits total [a+c]", "phylogeny total [b+c]"),
  adjR2 = c(vp$part$indfract$Adj.R.square, vp$part$fract$Adj.R.square[1:2]),
  P = c(rda_TP$`Pr(>F)`[1], rda_PT$`Pr(>F)`[1], NA, NA, rda_T$`Pr(>F)`[1], rda_P$`Pr(>F)`[1]))
## Caution: the P for "phylogeny total" is optimistic, because the eigenvectors
## were chosen for fitting Y well (forward selection).
print(vp_tab, digits = 3)

## RDA of responses on traits: marginal test of each trait (OLS, no phylogeny)
rdaT <- rda(Ysc ~ ., data = as.data.frame(X))
rda_terms <- anova(rdaT, by = "margin", permutations = how(nperm = 999))


## #############################################################################
## SAVE RESULTS
## #############################################################################
dir.create(file.path(OUT, "tables"), showWarnings = FALSE, recursive = TRUE)

## Round numbers to 4 significant digits for the CSV files
r3 <- function(d) { d[] <- lapply(d, function(x) if (is.numeric(x)) signif(x, 4) else x); d }

## T1: K and lambda per variable (1a)
write.csv(r3(s1), file.path(OUT, "tables/T1_phylosignal_univariate.csv"), row.names = FALSE)

## T2: multivariate signal (1b, 1c, 1f)
write.csv(r3(data.frame(
  test = c("Kmult, all 9 variables (standardised)", "Kmult, without forest cover",
           sprintf("Kmult, %d species with phylogenetic data only", length(gen)), "Kmult, unstandardised logits",
           "Multivariate lambda (LRT vs lambda = 0)"),
  n = c(n, n, length(gen), n, n), statistic = c(Km$K, Km_noF$K, Km_gen$K, Km_raw$K, mvl$lambda),
  Z_or_LR = c(Km$Z, Km_noF$Z, Km_gen$Z, Km_raw$Z, mvl$LR), P = c(Km$P, Km_noF$P, Km_gen$P, Km_raw$P, mvl$P))),
  file.path(OUT, "tables/T2_phylosignal_multivariate.csv"), row.names = FALSE)

## T3: signal in the forest-cover betas (1d)
write.csv(r3(s_beta), file.path(OUT, "tables/T3_phylosignal_forest_betas.csv"), row.names = FALSE)

## T4: multivariate PGLS, three versions (2a)
write.csv(r3(rbind(
  data.frame(model = sprintf("PGLS, ML lambda = %.2f (main)", mvl_res$lambda), mpgls_lam),
  data.frame(model = "PGLS, Brownian motion (lambda = 1)", mpgls),
  data.frame(model = "OLS (no phylogeny)", mols))),
  file.path(OUT, "tables/T4_multivariate_pgls.csv"), row.names = FALSE)

## T5: univariate PGLS, 45 tests (2b)
write.csv(r3(upgls), file.path(OUT, "tables/T5_univariate_pgls.csv"), row.names = FALSE)

## T6: forest-cover betas ~ traits (2b)
write.csv(r3(rbind(data.frame(model = "phylolm BM, measurement_error=TRUE (error variance estimated)", bpgls[, 1:5]),
                   data.frame(model = "GLS with known SE (V = s2*C + SE^2)",
                              setNames(bgls_me, c("term", "estimate", "se", "t", "P"))))),
          file.path(OUT, "tables/T6_pgls_forest_betas.csv"), row.names = FALSE)

## T7: Mantel tests (2c); T8: variance partitioning (2d); T9: RDA per trait (2d)
write.csv(r3(mantel_tab), file.path(OUT, "tables/T7_mantel.csv"), row.names = FALSE)
write.csv(r3(vp_tab), file.path(OUT, "tables/T8_variance_partitioning.csv"), row.names = FALSE)
write.csv(r3(data.frame(term = rownames(rda_terms), rda_terms, row.names = NULL)),
          file.path(OUT, "tables/T9_rda_traits_marginal.csv"), row.names = FALSE)

## T10: results across the 100 alternative trees (1e): median, min and max
sens_sum <- data.frame(statistic = names(sens)[-1],
                       median = sapply(sens[-1], median), min = sapply(sens[-1], min), max = sapply(sens[-1], max))
sens_sum <- rbind(sens_sum, data.frame(statistic = "Kmult P (20 trees)",
                                       median = median(sensP), min = min(sensP), max = max(sensP)))
write.csv(r3(sens_sum), file.path(OUT, "tables/T10_sensitivity_100_trees.csv"), row.names = FALSE)

## Everything needed for the figures (script 03)
save(Y, Ys, W, X, sp, phy, C, s1, Km, Km_noF, Km_gen, Km_raw, mvl, mvl_res, s_beta, mpgls_lam, mpgls, mols, upgls,
     bpgls, bgls_me, mantel_tab, vp, vp_tab, rdaT, sens, sensP, traits, tnames,
     xb, seb, file = file.path(OUT, "results.RData"))
cat("\nDone. Tables in", file.path(OUT, "tables"), "\n")

