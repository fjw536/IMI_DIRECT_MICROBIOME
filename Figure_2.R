############################################################
## Figure 2 | Gut microbial gene family richness and metabolic
## health in IMI-DIRECT participants with prediabetes (n = 775)
##
## a-d: Cross-sectional MaAsLin3 abundance models
##   Outcome ~ Gene_richness + Sex + Age + CenterID + Cell_count
##   Clinical outcomes: log transformation, no normalization
##   Microbial profiles: >10% detected, then MaAsLin3 CLR
##   Abundance results: individual BH q <= 0.10
############################################################

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(maaslin3)
set.seed(2025)

inputs <- "Inputs"
gene_dir <- "../Gene_richess_stratification_analysis"
outdir <- "Outputs/Figure_2"
run_gene_analysis <- TRUE
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
prev <- 0.10
q_cutoff <- 0.10
model_formula <- "~ Gene_richness + Sex + Age + CenterID + Cell_count"
cols <- c(Positive = "#B31B21", Negative = "#2468A2")
theme_set(theme_classic(base_size = 11))

save_plot <- function(p, name, w, h) {
  ggsave(file.path(outdir, paste0(name, ".pdf")), plot = p,
         width = w, height = h, device = "pdf", useDingbats = FALSE)
}
save_tab <- function(x, name) {
  write.table(x, file.path(outdir, paste0(name, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
}
read_input <- function(name) readRDS(file.path(inputs, paste0(name, ".rdata")))
check_ids <- function(x) {
  ids <- rownames(x)
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Expected unique, nonempty sample IDs in row names.")
}
meta_0m_775 <- as.data.frame(read_input("Meta_data_0m_775"))
check_ids(meta_0m_775)
stopifnot(ncol(meta_0m_775) >= 49L,
          all(all.vars(as.formula(model_formula)) %in% names(meta_0m_775)))
meta_0m_775$CenterID <- factor(meta_0m_775$CenterID)
meta_0m_775$Sex <- factor(meta_0m_775$Sex)
metabolic_variable <- meta_0m_775[, c(10:30, 34:49), drop = FALSE]
if (!all(vapply(metabolic_variable, is.numeric, logical(1))))
  stop("Check metadata columns 10:30 and 34:49. Clinical outcomes must be numeric.")

# Use the same covariates in both analyses. Apply CLR only to microbial data.
fit_model <- function(x, meta, label, microbial) {
  stopifnot(identical(rownames(x), rownames(meta)))
  fit <- maaslin3(
    input_data = as.data.frame(x, optional = TRUE),
    input_metadata = meta,
    output = file.path(outdir, paste0("ms3_", label)),
    formula = model_formula,
    normalization = if (microbial) "CLR" else "NONE",
    transform = if (microbial) "NONE" else "LOG",
    min_abundance = if (microbial) -Inf else 0,
    min_prevalence = if (microbial) 0 else prev,
    augment = TRUE, standardize = TRUE, correction = "BH",
    max_significance = q_cutoff,
    median_comparison_abundance = FALSE,
    median_comparison_prevalence = FALSE,
    warn_prevalence = FALSE, plot_summary_plot = FALSE,
    plot_associations = FALSE, cores = 1
  )
  tab <- fit$fit_data_abundance$results %>%
    filter(metadata == "Gene_richness") %>%
    mutate(sig = !is.na(qval_individual) & qval_individual <= q_cutoff,
           direction = if_else(coef >= 0, "Positive", "Negative"),
           log10_q = -log10(pmax(qval_individual, .Machine$double.xmin)))
  if (!nrow(tab)) stop("No Gene_richness results for ", label)
  save_tab(tab, paste0(label, "_associations"))
  list(fit = fit, results = tab)
}

# Panel a (similar for panel b)
clinical <- fit_model(metabolic_variable, meta_0m_775, "Metabolic", FALSE)
gene_richness_metabolic_variables_fit_out <- clinical$fit
gene_richness_metabolic_variable_sig <- filter(clinical$results, sig)
empty_panel <- function(label) {
  ggplot() + annotate("text", x = 0, y = 0, label = "No significant features") +
    labs(title = label) + theme_void()
}
plot_lollipop_generich <- if (nrow(gene_richness_metabolic_variable_sig)) {
  ggplot(gene_richness_metabolic_variable_sig,
         aes(coef, reorder(feature, coef), colour = log10_q)) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_segment(aes(xend = 0, yend = reorder(feature, coef)), linewidth = 0.8) +
    geom_point(shape = 21, fill = "white", size = 2) +
    scale_colour_gradient(low = "#DC9898", high = "#940E18",
                          name = expression(-log[10](q))) +
    labs(title = "Metabolic phenotypes", x = "Regression coefficient", y = NULL) +
    theme(legend.position = "bottom")
} else empty_panel("Metabolic phenotypes")
save_plot(plot_lollipop_generich, "Metabolic_variables_generichness_association", 8, 7)



############################################################################
## Figure 2c: Species-specific gene family richness and metabolic phenotypes
##
## Cross-sectional analysis of IMI-DIRECT participants with
## prediabetes at baseline (n = 775)
##
## Input:
##   meta_0m_775: baseline clinical and metabolic metadata
##   final_results_df: species-specific gene family richness
##     matrix (samples x bacterial species)
##
## Association analysis:
##   Separate multivariable regression models for each
##   bacterial species using MaAsLin3
##
## Transformation:
##   Log2 transformation of metabolic phenotypes
##   Standardization of continuous predictors
##
## Model:
##   Log-transformed metabolic phenotype ~
##     Species-specific gene family richness +
##     Sex + Age + CenterID + Cell_count
##
## Multiple testing correction:
##   Benjamini-Hochberg correction within each MaAsLin3 fit
##
## Visualization:
##   Hierarchically clustered heatmap of regression coefficients
##   Retain species and phenotypes with at least one
##   significant association
##
## Significance annotation:
##     +    q < 0.10
##     ++   q < 0.01
##     +++  q < 0.001
############################################################################

library(maaslin3)
library(ComplexHeatmap)
library(circlize)
library(grid)

if (!exists("meta_0m_775")) {
  meta_0m_775 <- readRDS("Inputs/Meta_data_0m_775.rdata")
}
if (!exists("final_results_df")) {
  final_results_df <- readRDS("Inputs/per_species_genefam_richness.rdata")
}

# FALSE tests coefficients against zero for clinical outcomes.
# TRUE reproduces the MaAsLin3 default median comparison.
compare_to_median <- FALSE
trait_cols <- c(10:30, 34:49)
covars <- c("Sex", "Age", "CenterID", "Cell_count")
out <- file.path("Outputs", "Per_species_richness",
                 if (compare_to_median) "median_null" else "zero_null")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

# 1. Match samples and check column types
check_table <- function(x, label) {
  ids <- rownames(x)
  nm <- colnames(x)
  if (is.null(ids) || !length(ids) || anyNA(ids) || anyDuplicated(ids) ||
      any(!nzchar(ids)) || (is.data.frame(x) && .row_names_info(x, 1L) < 0L))
    stop(label, " must have explicit, unique sample IDs in row names.")
  if (is.null(nm) || !length(nm) || anyNA(nm) || anyDuplicated(nm) || any(!nzchar(nm)))
    stop(label, " must have unique, nonempty column names.")
}
check_table(meta_0m_775, "Metadata")
check_table(final_results_df, "Richness")
meta <- as.data.frame(meta_0m_775, optional = TRUE)
rich <- as.data.frame(final_results_df, optional = TRUE)
stopifnot(all(covars %in% names(meta)), max(trait_cols) <= ncol(meta))
ids <- intersect(rownames(meta), rownames(rich))
if (!length(ids)) stop("No sample IDs match.")
if (length(ids) != nrow(meta) || length(ids) != nrow(rich))
  warning("Using ", length(ids), " shared samples from ", nrow(meta),
          " metadata rows and ", nrow(rich), " richness rows.")
meta <- meta[ids, , drop = FALSE]
rich <- rich[ids, , drop = FALSE]
meta$Sex <- factor(meta$Sex)
meta$CenterID <- factor(meta$CenterID)
traits <- meta[, trait_cols, drop = FALSE]
trait_names <- names(traits)
species <- names(rich)
stopifnot(identical(rownames(meta), rownames(rich)),
          !any(trait_names %in% covars))
check_numeric <- function(x) {
  ok <- vapply(x, function(z) is.numeric(z) && !any(is.infinite(z)), logical(1))
  if (!all(ok)) stop("Check numeric values in ", paste(names(x)[!ok], collapse = ", "))
}
check_numeric(traits)
check_numeric(rich)
check_numeric(meta[c("Age", "Cell_count")])
if (any(as.matrix(rich) < 0, na.rm = TRUE)) stop("Richness cannot be negative.")
if (any(as.matrix(traits) < 0, na.rm = TRUE))
  stop("Negative clinical values found. Check the selected traits before log transformation.")

# Stable IDs preserve labels containing spaces, units or punctuation.
trait_id <- sprintf("Trait%03d", seq_along(traits))
names(traits) <- trait_id
write.csv(data.frame(trait_id, phenotype = trait_names),
          file.path(out, "phenotype_key.csv"), row.names = FALSE)
message(length(ids), " matched samples, ", length(trait_id), " traits, ",
        length(species), " species.")

# 2. Fit one model per species. Never infer row identity from result order.
empty <- matrix(NA_real_, length(trait_id), length(species),
                dimnames = list(trait_names, species))
massline_effect_matrix <- massline_qval_matrix <- empty
run_log <- data.frame(folder = sprintf("species_%03d", seq_along(species)),
                      species = species, n_complete_predictors = 0L,
                      n_estimated = 0L, status = "pending")
for (i in seq_along(species)) {
  message(i, "/", length(species), "  ", species[i])
  md <- meta[, covars, drop = FALSE]
  md$SpeciesRichness <- rich[[i]]
  keep <- complete.cases(md)
  md <- droplevels(md[keep, , drop = FALSE])
  run_log$n_complete_predictors[i] <- nrow(md)
  if (length(unique(md$SpeciesRichness)) < 2L) {
    run_log$status[i] <- "Insufficient variation in richness"
    next
  }
  y <- traits[keep, , drop = FALSE]
  stopifnot(identical(rownames(y), rownames(md)))
  fit <- maaslin3(
    input_data = y,
    input_metadata = md,
    output = file.path(out, run_log$folder[i]),
    formula = "~ SpeciesRichness + Sex + Age + CenterID + Cell_count",
    normalization = "NONE", transform = "LOG",
    min_prevalence = 0.1, min_abundance = 0.0001,
    standardize = TRUE, correction = "BH",
    median_comparison_abundance = compare_to_median,
    median_comparison_prevalence = FALSE,
    max_significance = 0.10,
    plot_summary_plot = FALSE, plot_associations = FALSE,
    cores = 1
  )
  tab <- fit$fit_data_abundance$results
  stopifnot(all(c("metadata", "feature", "coef", "qval_individual") %in% names(tab)))
  tab <- tab[which(tab$metadata == "SpeciesRichness"), , drop = FALSE]
  idx <- match(as.character(tab$feature), trait_id)
  if (anyNA(idx) || anyDuplicated(idx)) stop("Unexpected trait identifiers for ", species[i])
  massline_effect_matrix[idx, i] <- tab$coef
  massline_qval_matrix[idx, i] <- tab$qval_individual
  run_log$n_estimated[i] <- sum(is.finite(tab$coef) & is.finite(tab$qval_individual))
  run_log$status[i] <- if (run_log$n_estimated[i] == length(trait_id)) "Complete" else "Check missing results"
}
write.csv(run_log, file.path(out, "species_run_log.csv"), row.names = FALSE)
ord <- order(trait_names)
massline_effect_matrix <- massline_effect_matrix[ord, , drop = FALSE]
massline_qval_matrix <- massline_qval_matrix[ord, , drop = FALSE]
write.csv(massline_effect_matrix, file.path(out, "coefficients.csv"))
write.csv(massline_qval_matrix, file.path(out, "individual_BH_q_values.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))

# 3. Select heatmap rows and columns jointly. Keep partially observed species.
draw_associations <- function(beta, q) {
  stopifnot(identical(dimnames(beta), dimnames(q)))
  valid <- is.finite(beta) & is.finite(q)
  hit <- valid & q < 0.10
  if (!any(hit)) {
    message("No plottable associations at q < 0.10. Check species_run_log.csv.")
    return(invisible(NULL))
  }
  rows <- rowSums(hit) > 0
  cols <- colSums(hit) > 0
  beta[!valid] <- NA_real_
  b <- beta[rows, cols, drop = FALSE]
  q <- q[rows, cols, drop = FALSE]
  stars <- matrix("", nrow(b), ncol(b), dimnames = dimnames(b))
  for (k in 1:3) {
    stars[is.finite(b) & is.finite(q) & q < c(0.1, 0.01, 0.001)[k]] <- strrep("+", k)
  }
  # Cluster only when every pair has a computable distance.
  can_cluster <- function(x) nrow(x) > 1L && all(is.finite(dist(x)))
  palette <- colorRamp2(c(-0.3, 0, 0.2), c("#46489b", "white", "#f6a428"))
  pdf(file.path(out, "per_species_richness_metabolic_heatmap.pdf"),
      width = max(12, 6 + ncol(b) * 0.23), height = max(8, 5 + nrow(b) * 0.24))
  on.exit(dev.off(), add = TRUE)
  ht <- Heatmap(
    b, name = "Regression coefficient", col = palette, na_col = "grey85",
    rect_gp = gpar(col = "white", lwd = 0.5), border = "grey",
    cluster_rows = can_cluster(b), cluster_columns = can_cluster(t(b)),
    column_labels = gsub("_", " ", colnames(b), fixed = TRUE),
    row_names_gp = gpar(fontsize = 10),
    column_names_gp = gpar(fontsize = 10, fontface = "italic"),
    row_names_max_width = unit(11, "cm"), column_names_max_height = unit(10, "cm"),
    heatmap_legend_param = list(direction = "horizontal", legend_width = unit(5, "cm"),
                                title_position = "topcenter"),
    column_title = "+ q < 0.10      ++ q < 0.01      +++ q < 0.001      Grey: unavailable",
    column_title_gp = gpar(fontsize = 10),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (nzchar(stars[i, j])) grid.text(stars[i, j], x, y, gp = gpar(fontsize = 9))
    }
  )
  draw(ht, heatmap_legend_side = "bottom")
}
draw_associations(massline_effect_matrix, massline_qval_matrix)
