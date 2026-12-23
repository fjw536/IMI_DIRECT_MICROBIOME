############################################################
## Figure 3 | Baseline gut microbial gene family richness,
## metabolic clusters and incident type 2 diabetes (IMI-DIRECT)
##
## 3a  Logistic regression for T2D at 48 months per 1 SD
##     increase in baseline gene family richness.
##     Unadjusted, sex only, and three nested models:
##     1  Age, sex and study center
##     2  Model 1 + bacterial cell count, BMI and waist-to-hip ratio
##     3  Model 2 + lifestyle score
##
## 3c  Within each sex, median-impute 37 clinical traits,
##     winsorize at the 1st and 99th percentiles, selectively
##     log-transform and standardize. Pool participants for
##     k-means clustering (k = 4). Evaluate DB and KL indices
##     for k = 2-5 and bootstrap Jaccard stability (100 samples).
##
## 3d  Compare MC_3/MC_4 with MC_1/MC_2 overall and within
##     each supplied richness group, adjusting for age, sex
##     and study center. Stratified estimates do not test interaction.
##
## Both forest plots report odds ratios, 95% Wald confidence
## intervals and two-sided P values using model-specific complete cases.
############################################################

# Run from the project folder. Change these paths if needed.
risk_file <- "Inputs/gene_richness_df.txt"
meta_file <- "Inputs/Meta_data_0m_775.rdata"
follow_file <- "Meta_data/WP2.1_775-48m_ClinVar_M.csv" # optional, tab-delimited
out <- "Outputs/Figure_3"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# Requires NbClust, ComplexHeatmap and circlize for panel c.
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
require_fields <- function(x, fields) {
  missing <- setdiff(fields, names(x))
  if (length(missing)) stop("Missing fields: ", paste(missing, collapse = ", "))
}
check_levels <- function(x, allowed) {
  bad <- setdiff(unique(as.character(x[!is.na(x)])), allowed)
  if (length(bad)) stop("Unexpected values: ", paste(bad, collapse = ", "))
  factor(x, levels = allowed)
}
read_tab <- function(path) {
  # Preserve leading zeros in the ID column.
  d <- read.delim(path, row.names = 1, check.names = FALSE, colClasses = "character")
  d[] <- lapply(d, type.convert, as.is = TRUE)
  d
}
if (!file.exists(risk_file) && file.exists("gene_richness_df.txt"))
  risk_file <- "gene_richness_df.txt"
risk <- read_tab(risk_file)
require_fields(risk, c("T2D_48m","bsl_gene_richness","Sex","bsl_age","bsl_centerID",
                       "bsl_cell_count","BMI","Waist.Hip","lifestyle_score",
                       "Gene_richness_binary","Cluster_highrisk"))
if (is.logical(risk$T2D_48m)) risk$T2D_48m <- as.integer(risk$T2D_48m)
risk$T2D_48m <- as.integer(check_levels(risk$T2D_48m, c("0","1"))) - 1L
risk$Sex <- factor(risk$Sex)
risk$bsl_centerID <- factor(risk$bsl_centerID)
stopifnot(is.numeric(risk$bsl_gene_richness),
          isTRUE(sd(risk$bsl_gene_richness, na.rm = TRUE) > 0))
# One SD is calculated once over all nonmissing richness values in the input.
risk$gene_richness_z <- as.numeric(scale(risk$bsl_gene_richness))

# Shared logistic regression and plotting functions
fit_or <- function(d, formula, term, label) {
  dat <- d[complete.cases(d[, all.vars(formula), drop = FALSE]), , drop = FALSE]
  if (length(unique(dat$T2D_48m)) != 2L) stop(label, ": need both outcome categories.")
  m <- glm(formula, data = dat, family = binomial(), na.action = na.fail)
  s <- coef(summary(m))
  if (!m$converged || !term %in% rownames(s)) stop(label, ": exposure not estimable.")
  b <- s[term, 1]
  se <- s[term, 2]
  odds <- exp(b + c(0, -1.96, 1.96) * se)
  if (any(!is.finite(odds) | odds <= 0)) stop(label, ": check separation.")
  data.frame(label, n = nobs(m), cases = sum(dat$T2D_48m), OR = odds[1],
             CI_low = odds[2], CI_high = odds[3], p.value = s[term, 4],
             formula = paste(deparse(formula), collapse = " "), row.names = NULL)
}
forest <- function(z, filename, title, color) {
  pdf(file.path(out, filename), width = 8.6, height = 1.45 + 0.47 * nrow(z))
  on.exit(dev.off(), add = TRUE)
  par(mar = c(3.6, 10, 1.9, 16), las = 1, family = "sans")
  y <- rev(seq_len(nrow(z)))
  limits <- range(c(1, z$CI_low, z$CI_high)) * c(0.92, 1.08)
  plot(z$OR, y, type = "n", log = "x", xlim = limits, ylim = c(0.5, max(y)+0.5),
       yaxt = "n", xlab = "", ylab = "", bty = "n", cex.axis = 0.86)
  axis(2, at = y, labels = z$label, tick = FALSE, cex.axis = 0.88)
  abline(v = 1, lty = 2, col = "grey55")
  segments(z$CI_low, y, z$CI_high, y, lwd = 1.5)
  points(z$OR, y, pch = 21, bg = color, cex = 1.5)
  mtext(title, side = 1, line = 2.35, cex = 0.88)
  par(xpd = NA)
  edge <- 10^par("usr")[2]
  x2 <- 10^(log10(edge) + 1.85 * diff(par("usr")[1:2]) / par("pin")[1])
  text(edge, y, sprintf("%.2f (%.2f - %.2f)", z$OR, z$CI_low, z$CI_high), adj = 0, cex = 0.88)
  text(x2, y, ifelse(z$p.value < .001, "<0.001", sprintf("%.3f", z$p.value)), adj = 0, cex = 0.88)
  text(c(edge, x2), max(y)+0.72, c("OR (95% CI)", "P"), adj = 0, font = 2, cex = 0.88)
}

# Figure 3a. Preserve the sex-only fit without renumbering Models 1-3.
f1 <- T2D_48m ~ gene_richness_z + bsl_age + Sex + bsl_centerID
f2 <- update(f1, . ~ . + bsl_cell_count + BMI + Waist.Hip)
forms <- list(Unadjusted = T2D_48m ~ gene_richness_z,
              "Sex only" = T2D_48m ~ gene_richness_z + Sex,
              "Model 1" = f1, "Model 2" = f2,
              "Model 3" = update(f2, . ~ . + lifestyle_score))
or_all_models <- do.call(rbind, lapply(names(forms), function(nm)
  fit_or(risk, forms[[nm]], "gene_richness_z", nm)))
save_table(or_all_models, "Figure_3a_OR.csv")
forest(or_all_models, "Plot_OR_baseline_microbial_generichness.pdf",
       "Odds ratio per 1 SD higher baseline gene family richness", "#2C7FB8")

# Figure 3c. Use the metadata actually used by the original clustering step.
meta <- if (file.exists(meta_file)) readRDS(meta_file) else get("meta_0m_775")
stopifnot(!is.null(rownames(meta)), !anyDuplicated(rownames(meta)),
          ncol(meta) >= 49, "Sex" %in% names(meta))
traits <- as.data.frame(meta[, c(10:30, 34:49), drop = FALSE], optional = TRUE)
stopifnot(all(vapply(traits, is.numeric, logical(1))), !anyDuplicated(names(traits)),
          all(meta$Sex %in% c("Male","Female")))
preprocess <- function(x) {
  if (all(is.na(x)) || any(is.infinite(x))) stop("Missing or infinite trait within sex.")
  x[is.na(x)] <- median(x, na.rm = TRUE)
  lim <- quantile(x, c(.01, .99), names = FALSE)
  x <- pmin(pmax(x, lim[1]), lim[2])
  if (sd(x) == 0) stop("Constant trait after winsorization.")
  if (shapiro.test(x)$p.value < .05) {
    if (min(x) <= 0) x <- x + abs(min(x)) + 1
    x <- log10(x + 1)
  }
  as.numeric(scale(x))
}
by_sex <- function(sex) {
  d <- traits[meta$Sex == sex, , drop = FALSE]
  d[] <- lapply(d, preprocess)
  as.matrix(d)
}
X <- rbind(by_sex("Male"), by_sex("Female"))
stopifnot(setequal(rownames(X), rownames(meta)), all(is.finite(X)))
indices <- lapply(c("db", "kl"), function(index) {
  set.seed(123)
  v <- NbClust::NbClust(X, distance = "euclidean", min.nc = 2, max.nc = 5,
                        method = "kmeans", index = index)$Best.nc
  data.frame(index, suggested_k = as.numeric(v[1]), index_value = as.numeric(v[2]))
})
save_table(do.call(rbind, indices), "Figure_3c_cluster_indices.csv")
# k is fixed as in the supplied analysis, irrespective of the diagnostics.
set.seed(123)
km <- kmeans(X, centers = 4, nstart = 25)
mc <- paste0("MC_", 1:4)
# Original mapping: 1 -> 2, 2 -> 4, 3 -> 1, 4 -> 3.
grp <- setNames(mc[c(2,4,1,3)[km$cluster]], rownames(X))
save_table(data.frame(cluster = mc[c(2,4,1,3)], km$centers, check.names = FALSE),
           "Figure_3c_centroids.csv")

# Compare each original cluster with its best bootstrap match.
# Count repeated sample draws with multiplicity in both memberships.
set.seed(123)
boot <- replicate(100, {
  ix <- sample.int(nrow(X), replace = TRUE)
  ref <- grp[ix]
  alt <- kmeans(X[ix, , drop = FALSE], centers = 4, nstart = 25)$cluster
  vapply(mc, function(g) {
    if (!any(ref == g)) return(NA_real_)
    max(vapply(1:4, function(j)
      sum(ref == g & alt == j) / sum(ref == g | alt == j), numeric(1)))
  }, numeric(1))
})
jac <- rowMeans(boot, na.rm = TRUE)
save_table(data.frame(cluster = mc, mean_Jaccard = jac, stable = jac > .80,
                      replicates = rowSums(is.finite(boot))), "Figure_3c_stability.csv")

# Exploratory profiles only. Traits were used to define the clusters.
profiles <- do.call(rbind, lapply(mc, function(g) {
  do.call(rbind, lapply(colnames(X), function(nm) {
    a <- X[grp == g, nm]
    b <- X[grp != g, nm]
    w <- wilcox.test(a, b, exact = FALSE)
    data.frame(cluster = g, trait = nm, mean_in = mean(a), mean_out = mean(b),
               cliffs_delta = 2 * unname(w$statistic) / (length(a)*length(b)) - 1,
               p = w$p.value)
  }))
}))
profiles$q_BH <- p.adjust(profiles$p, "BH")
save_table(profiles, "Figure_3c_exploratory_profiles.csv")
annot <- data.frame(Sex = meta$Sex, traits, Cluster_data = unname(grp[rownames(meta)]),
                    row.names = rownames(meta), check.names = FALSE)
if (file.exists(follow_file)) {
  follow <- read.delim(follow_file, check.names = FALSE, colClasses = "character")
  require_fields(follow, c("SampleID","Gly.Cat.48"))
  stopifnot(!anyDuplicated(follow$SampleID))
  annot$Gly.Cat.48m <- follow$Gly.Cat.48[match(rownames(annot), follow$SampleID)]
}
saveRDS(annot, file.path(out, "Meta_w_clustering.Rdata"))
ids <- names(grp)[order(grp)]
mat <- t(X[ids, , drop = FALSE])
split_mc <- factor(grp[colnames(mat)], levels = mc)
colors <- setNames(c("#99c48a","#769bc5","#f4b583","#d8746a"), mc)
draw_heatmap <- function() {
  pdf(file.path(out, "Metabolic_cluster_heatmap.pdf"), width = 9, height = 8)
  on.exit(dev.off(), add = TRUE)
  top <- ComplexHeatmap::HeatmapAnnotation(Cluster = split_mc, col = list(Cluster = colors),
                                          show_annotation_name = FALSE, show_legend = FALSE)
  ht <- ComplexHeatmap::Heatmap(mat, name = "Z-score",
    col = circlize::colorRamp2(c(-2,0,2), c("#08699c","white","#c30a2f")),
    cluster_columns = FALSE, cluster_column_slices = FALSE, show_column_names = FALSE,
    cluster_rows = TRUE, show_row_dend = FALSE, top_annotation = top,
    row_names_max_width = grid::unit(10,"cm"), column_split = split_mc)
  ComplexHeatmap::draw(ht)
}
draw_heatmap()

# Figure 3d. Retain supplied risk assignments and richness cutoffs.
# Compare labels when the two inputs use the same ID system.
groups <- c("Low gene richness","High gene richness")
risk$Gene_richness_binary <- check_levels(risk$Gene_richness_binary, groups)
risk$Cluster_highrisk <- check_levels(risk$Cluster_highrisk, c("MC_1_2","MC_3_4"))
linked <- grp[rownames(risk)]
derived <- ifelse(is.na(linked), NA_character_,
                  ifelse(linked %in% mc[3:4], "MC_3_4", "MC_1_2"))
agree <- derived == as.character(risk$Cluster_highrisk)
save_table(data.frame(ID = rownames(risk), supplied = risk$Cluster_highrisk,
                      derived, agree), "Figure_3cd_cluster_check.csv")
if (anyNA(agree) || any(!agree, na.rm = TRUE))
  warning("Some assignments differ or cannot be linked. Panel d uses the supplied groups. Review Figure_3cd_cluster_check.csv.")
risk$high <- as.integer(risk$Cluster_highrisk == "MC_3_4")
strata <- list("Overall cohort" = risk)
for (g in groups) strata[[g]] <- risk[which(risk$Gene_richness_binary == g), , drop = FALSE]
or_summary <- do.call(rbind, lapply(names(strata), function(g)
  fit_or(strata[[g]], T2D_48m ~ high + bsl_age + Sex + bsl_centerID, "high", g)))
save_table(or_summary, "Figure_3d_OR.csv")
forest(or_summary, "Plot_OR_strat_gene_richness_binary.pdf",
       "Odds ratio for incident T2D (MC_3 and MC_4 vs MC_1 and MC_2)", "#D73027")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
