############################################################
## Figure 6 | Dietary intervention, microbial gene family
## richness, bacterial species and circulating cytokines
##
## 6a. Within each diet (MED and PPT), compare original gene
##    family richness before and after the intervention.
##    Plot complete pairs and perform two-sided paired t-tests.
##
## 6b. Rank bacterial species by mean absolute SHAP value for
##     progression from prediabetes to T2D. Show a bubble for
##     each within-diet change with supplied q < 0.10.
##     Bubble size represents -log10(q), color identifies diet.
##     Blank cells indicate q >= 0.10 or missing results.
##
## 6c. Calculate within-participant changes (Post minus Pre).
##    Standardize richness changes separately within each diet.
##    Fit one linear regression per cytokine and diet:
##      change in cytokine ~ standardized change in richness
##    Slopes are in cytokine units per SD of richness change.
##    Apply Benjamini-Hochberg correction within each diet.
##    Display slopes and nominal P values at FDR < 0.25 with
##    fitted lines and 95% confidence bands for the mean.
##
## Panel b reads Bacterial_species.txt (see species_file below).
## Panel c uses the exploratory threshold independently of panel b.
## Inputs: existing plot_dat and/or shoer_generich_mtx objects,
## plus Inputs/cytokines.txt for raw analysis or the saved
## Inputs/delta_dat_intervention.txt for precomputed changes.
## Run from the directory containing Inputs/. See settings below.
############################################################

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

species_file <- file.path("Outputs", "paired_plots_intervention_validation",
                          "statics_for_plots", "Bacterial_species.txt")

# Choose "saved" to use the original saved changes or "raw" to recompute.
# With "auto", the saved file takes precedence when present.
delta_source <- "auto"
delta_file <- "Inputs/delta_dat_intervention.txt"
cytokine_file <- "Inputs/cytokines.txt"
# Optional explicit list of analyte names, without the delta_ prefix.
cytokine_names <- NULL
fdr_cutoff <- 0.25
diets <- c("MED diet", "PPT diet")
visits <- c("Pre", "Post")
keys <- c("id", "Diet", "timepoint")
delta_source <- match.arg(delta_source, c("auto","saved","raw"))
if (delta_source == "auto") delta_source <- if (file.exists(delta_file)) "saved" else "raw"
out <- file.path("Outputs", "Figure_6", delta_source)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
message("Cytokine analysis uses ", delta_source, " changes. Output folder: ", out)

read_input <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path)
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
}
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
require_cols <- function(x, fields) {
  if (anyDuplicated(names(x))) stop("Duplicate column names in input.")
  absent <- setdiff(fields, names(x))
  if (length(absent)) stop("Missing columns: ", paste(absent, collapse = ", "))
}
number <- function(x, label) {
  v <- suppressWarnings(as.numeric(as.character(x)))
  if (any(!is.na(x) & !is.finite(v))) stop("Invalid numeric values in ", label)
  v
}
validate <- function(x, long = TRUE) {
  k <- if (long) keys else c("id", "Diet")
  require_cols(x, k)
  for (nm in k) x[[nm]] <- trimws(as.character(x[[nm]]))
  if (anyNA(x[k]) || any(!nzchar(x$id)) || !all(x$Diet %in% diets))
    stop("Check participant IDs and MED/PPT diet labels.")
  if (long && !all(x$timepoint %in% visits)) stop("Expected timepoint Pre or Post.")
  if (anyDuplicated(x[k])) stop("Duplicate participant records within a diet and visit.")
  x
}
# Read the raw richness table only when needed. Preserve the original objects.
get_richness <- function() {
  if (exists("shoer_generich_mtx", inherits = TRUE)) {
    d <- as.data.frame(shoer_generich_mtx, optional = TRUE)
    require_cols(d, c("Sample_ID", "Diet", "timepoint", "Original_GeneFamilyRichness"))
    if (!all(grepl("^Gut_[0-9]+_", d$Sample_ID))) stop("Unexpected Gut_<ID>_ sample name.")
    d$id <- as.integer(sub("^Gut_([0-9]+)_.*", "\\1", d$Sample_ID))
    return(validate(transmute(d, id, Diet, timepoint, Richness = Original_GeneFamilyRichness)))
  }
  get_plot_richness()
}
get_plot_richness <- function() {
  if (!exists("plot_dat", inherits = TRUE)) stop("Load plot_dat or shoer_generich_mtx.")
  require_cols(plot_dat, c("individual","Diet","timepoint","Richness_type","Richness"))
  plot_dat %>%
    filter(Richness_type == "Original gene-family richness") %>%
    transmute(id = individual, Diet, timepoint, Richness) %>% validate()
}

# Figure 6b. Input rows are species, with precomputed importance and q values.
# No new significance tests or SHAP estimates are calculated here.
make_panel_b <- function(path, cutoff = 0.10) {
  raw <- read_input(path)
  if (!nrow(raw)) stop("Bacterial_species.txt has no data rows.")
  if (!identical(rownames(raw), as.character(seq_len(nrow(raw))))) {
    species_id <- rownames(raw)
  } else {
    if (names(raw)[1] %in% c("MeanAbsSHAP", "MED_q", "PPT_q"))
      stop("Expected bacterial species identifiers in the first column.")
    species_id <- as.character(raw[[1]])
  }
  require_cols(raw, c("MeanAbsSHAP", "MED_q", "PPT_q"))
  species_id <- trimws(species_id)
  if (anyNA(species_id) || any(!nzchar(species_id)) || anyDuplicated(species_id))
    stop("Species identifiers must be present and unique.")
  dat <- data.frame(species_id = species_id,
                    species = gsub("_", " ", species_id, fixed = TRUE),
                    MeanAbsSHAP = number(raw$MeanAbsSHAP, "MeanAbsSHAP"),
                    MED_q = number(raw$MED_q, "MED_q"),
                    PPT_q = number(raw$PPT_q, "PPT_q"),
                    stringsAsFactors = FALSE)
  if (any(!is.finite(dat$MeanAbsSHAP)) || any(dat$MeanAbsSHAP < 0))
    stop("MeanAbsSHAP must contain finite, nonnegative values.")
  dat <- arrange(dat, desc(MeanAbsSHAP))
  dat$rank <- seq_len(nrow(dat))
  ids <- rev(dat$species_id)
  dots <- dat %>%
    pivot_longer(c(MED_q, PPT_q), names_to = "Diet", values_to = "q_value") %>%
    mutate(Diet = factor(Diet, levels = c("MED_q","PPT_q"), labels = diets))
  q <- dots$q_value
  if (any(q < 0 | q > 1, na.rm = TRUE)) stop("Expected q values in [0,1] or NA.")
  dots$show_dot <- !is.na(q) & q < cutoff
  dots$neglog10 <- -log10(q)
  # A reported zero has no finite log value. Use the largest plotted size
  # for display only and flag these rows in the source data.
  dots$reported_zero <- !is.na(q) & q == 0
  dots$display_size <- dots$neglog10
  if (any(dots$reported_zero)) {
    warning("Zero q values use the largest bubble size. Verify unrounded input values.")
    dots$display_size[dots$reported_zero] <- max(c(1, dots$neglog10[is.finite(dots$neglog10)]))
  }
  save_table(dat, "Figure_6b_species_ranked.csv")
  save_table(dots, "Figure_6b_diet_q_values.csv")
  # Keep the same explicit y scale even when neither diet has a dot.
  base <- theme_bw(base_size = 11) +
    theme(axis.text = element_text(color = "black"), panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey90", linewidth = .3),
          panel.border = element_rect(color = "grey30", fill = NA, linewidth = .45))
  bars <- ggplot(dat, aes(x = MeanAbsSHAP, y = species_id)) +
    geom_col(fill = "#16609A", width = .91, orientation = "y") +
    scale_y_discrete(limits = ids, labels = setNames(dat$species, dat$species_id),
                     expand = expansion(add = .55)) +
    scale_x_continuous(expand = expansion(mult = c(0, .05)), n.breaks = 4) +
    labs(x = "Mean absolute SHAP value", y = "Bacterial species") + base +
    theme(axis.text.y = element_text(face = "italic", size = 8),
          axis.title.x = element_text(size = 10))
  bubbles <- ggplot(dots, aes(x = Diet, y = species_id)) +
    geom_blank() +
    geom_point(data = filter(dots, show_dot), aes(size = display_size, color = Diet),
               alpha = .82) +
    scale_y_discrete(limits = ids, drop = FALSE, expand = expansion(add = .55)) +
    scale_x_discrete(limits = diets, drop = FALSE) +
    scale_color_manual(values = c("MED diet" = "#E3BC6A", "PPT diet" = "#00BFC4"),
                       guide = "none") +
    scale_size_continuous(name = expression(-log[10](q)), range = c(1.6, 5.4),
                          breaks = scales::breaks_pretty(n = 4)) +
    labs(x = "Diet", y = NULL) + base +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          legend.position = "right", legend.title = element_text(size = 10),
          axis.title.x = element_text(size = 10))
  list(plot = patchwork::wrap_plots(bars, bubbles, nrow = 1, widths = c(1, .95)),
       height = max(6.5, .155 * nrow(dat) + .85))
}

panel_b <- make_panel_b(species_file)
p_bac_validation <- panel_b$plot
ggsave(file.path(out, "IGR_T2D_bacterial_species_validation.pdf"),
       plot = p_bac_validation, width = 8, height = panel_b$height)

# Figure 6a. Paired richness analysis. Prefer the original plot_dat input.
rich_source <- if (exists("plot_dat")) "plot_dat" else if (exists("shoer_generich_mtx")) {
  "shoer_generich_mtx"
} else "saved pairs"
if (delta_source == "saved") {
  saved <- read_input(delta_file)
  require_cols(saved, c("Participant ID", "Diet"))
  saved$id <- saved[["Participant ID"]]
  saved <- validate(saved, FALSE)
}
if (rich_source == "saved pairs") {
  if (delta_source != "saved") stop("Load plot_dat or shoer_generich_mtx for raw analysis.")
  require_cols(saved, c("Original_GeneFamilyRichness_Pre","Original_GeneFamilyRichness_Post"))
  rich <- saved %>%
    transmute(id, Diet, Pre = Original_GeneFamilyRichness_Pre,
              Post = Original_GeneFamilyRichness_Post) %>%
    pivot_longer(c(Pre, Post), names_to = "timepoint", values_to = "Richness")
} else {
  rich <- if (rich_source == "plot_dat") get_plot_richness() else get_richness()
}
rich$Richness <- number(rich$Richness, "Richness")
if (!all(visits %in% rich$timepoint)) stop("Both visits are required.")
pairs_all <- pivot_wider(rich, id_cols = c(id, Diet), names_from = timepoint, values_from = Richness)
pairs <- drop_na(pairs_all, Pre, Post)
save_table(anti_join(pairs_all, pairs, by = c("id","Diet")), "incomplete_richness_pairs.csv")
stat_dat <- bind_rows(lapply(diets, function(arm) {
  d <- pairs[pairs$Diet == arm, , drop = FALSE]
  if (nrow(d) < 2L) stop("Insufficient pairs for ", arm)
  tt <- t.test(d$Post, d$Pre, paired = TRUE, alternative = "two.sided")
  data.frame(Diet = arm, n_pairs = nrow(d), mean_pre = mean(d$Pre),
             mean_post = mean(d$Post), mean_change = mean(d$Post - d$Pre),
             CI_low = tt$conf.int[1], CI_high = tt$conf.int[2],
             t = unname(tt$statistic), df = unname(tt$parameter), p_value = tt$p.value,
             y_position = max(d$Pre, d$Post) * 1.10)
}))
save_table(stat_dat, "paired_t_tests.csv")
save_table(pairs, "paired_richness.csv")
stat_dat$p_label <- ifelse(stat_dat$p_value < .001, "italic(P) < 0.001",
                           sprintf("italic(P) == %.3f", stat_dat$p_value))
plot_original <- pairs %>%
  pivot_longer(c(Pre, Post), names_to = "timepoint", values_to = "Richness") %>%
  mutate(timepoint = factor(timepoint, levels = visits), Diet = factor(Diet, levels = diets))
point_colors <- c("MED diet.Pre" = "#C56B65", "MED diet.Post" = "#C7A34B",
                  "PPT diet.Pre" = "#C56B65", "PPT diet.Post" = "#16A6AC")
# Use identical horizontal offsets for each participant's points and line.
set.seed(123)
offsets <- pairs %>% transmute(id, Diet, offset = runif(n(), -.06, .06))
plot_original <- left_join(plot_original, offsets, by = c("id","Diet")) %>%
  mutate(position = as.numeric(timepoint) + offset)
plot_arm <- function(arm) {
  d <- filter(plot_original, Diet == arm)
  ggplot(d, aes(position, Richness)) +
    geom_line(aes(group = id), color = "grey75", alpha = .7, linewidth = .3) +
    geom_boxplot(aes(x = as.numeric(timepoint), group = timepoint), width = .45,
                 fill = "#D9D9D9", outlier.shape = NA, linewidth = .55) +
    geom_point(aes(color = interaction(Diet, timepoint)), size = 1.7, alpha = .85) +
    geom_text(data = filter(stat_dat, Diet == arm),
              aes(x = 1.5, y = y_position, label = p_label),
              inherit.aes = FALSE, parse = TRUE, size = 3.9) +
    scale_color_manual(values = point_colors) +
    facet_wrap(~Diet) +
    scale_x_continuous(breaks = 1:2, labels = visits, limits = c(.45, 2.55)) +
    scale_y_continuous(labels = scales::label_scientific(digits = 2),
                       expand = expansion(mult = c(.03, .11))) +
    labs(x = NULL, y = "Gene family richness") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none", axis.text = element_text(color = "black"),
          panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey88"))
}
p <- patchwork::wrap_plots(lapply(diets, plot_arm), ncol = 1)
ggsave(file.path(out, "p_pre_post_genefam_diet_intervention.pdf"),
       plot = p, width = 3.35, height = panel_b$height)

# Figure 6c. Derive changes from one source. Raw cytokine measurements must be numeric.
excluded <- c("Sample_ID", "Participant ID", "individual", "id", "Diet", "timepoint",
              "Original_GeneFamilyRichness", "DS_GeneFamilyRichness_5M",
              "IGC_GeneRichness_5M", "Original_IGC_GeneRichness")
if (delta_source == "raw") {
  cy <- read_input(cytokine_file)
  require_cols(cy, c("Participant ID","Diet","timepoint"))
  cy$id <- cy[["Participant ID"]]
  cy <- validate(cy)
  if (is.null(cytokine_names)) cytokine_names <- setdiff(names(cy), excluded)
  require_cols(cy, cytokine_names)
  cy <- cy[, c(keys, cytokine_names), drop = FALSE]
  for (nm in cytokine_names) cy[[nm]] <- number(cy[[nm]], nm)
  raw <- get_richness()
  raw$Richness <- number(raw$Richness, "Richness")
  save_table(anti_join(raw, cy, by = keys), "richness_without_cytokine_visit.csv")
  save_table(anti_join(cy[keys], raw, by = keys), "cytokine_without_richness_visit.csv")
  joined <- inner_join(raw, cy, by = keys)
  if (!all(visits %in% joined$timepoint)) stop("Check ID and visit matching across inputs.")
  wide <- pivot_wider(joined, id_cols = c(id, Diet), names_from = timepoint,
                      values_from = all_of(c("Richness", cytokine_names)))
  delta_dat <- transmute(wide, id, Diet, delta_gene_richness = Richness_Post - Richness_Pre)
  for (nm in cytokine_names) {
    delta_dat[[paste0("delta_", nm)]] <- wide[[paste0(nm, "_Post")]] - wide[[paste0(nm, "_Pre")]]
  }
} else {
  delta_dat <- saved
  if (is.null(cytokine_names)) {
    if (file.exists(cytokine_file)) {
      cytokine_names <- setdiff(names(read_input(cytokine_file)), excluded)
    } else {
      candidates <- grep("^delta_", names(saved), value = TRUE)
      cytokine_names <- sub("^delta_", "", setdiff(candidates, c("delta_gene_richness","delta_gene_richness_z")))
      message("Using saved delta_ columns as analytes. Check cytokine_names.csv.")
    }
  }
}
if (!length(cytokine_names) || anyDuplicated(cytokine_names)) stop("Check the cytokine list.")
save_table(data.frame(Cytokine = cytokine_names), "cytokine_names.csv")
delta_cols <- paste0("delta_", cytokine_names)
require_cols(delta_dat, delta_cols)
for (nm in delta_cols) delta_dat[[nm]] <- number(delta_dat[[nm]], nm)
if ("delta_gene_richness" %in% names(delta_dat)) {
  delta_dat$delta_gene_richness <- number(delta_dat$delta_gene_richness, "delta_gene_richness")
  check <- full_join(pairs %>% transmute(id, Diet, paired_change = Post - Pre),
                     select(delta_dat, id, Diet, delta_gene_richness), by = c("id","Diet")) %>%
    mutate(difference = delta_gene_richness - paired_change)
  save_table(check, "richness_change_check.csv")
  if (any(abs(check$difference) > 1e-8, na.rm = TRUE))
    warning("Richness changes differ between inputs. Review richness_change_check.csv.")
  delta_dat <- delta_dat %>% group_by(Diet) %>%
    mutate(delta_gene_richness_z = as.numeric(scale(delta_gene_richness))) %>% ungroup()
} else {
  require_cols(delta_dat, "delta_gene_richness_z")
  delta_dat$delta_gene_richness_z <- number(delta_dat$delta_gene_richness_z, "delta_gene_richness_z")
  warning("Using supplied z-scores. Raw richness changes were unavailable for verification.")
}
save_table(select(delta_dat, id, Diet, delta_gene_richness_z, all_of(delta_cols)), "model_inputs.csv")

# 3. One regression per diet and cytokine. Retain failed tests for review.
long <- delta_dat %>%
  select(id, Diet, delta_gene_richness_z, all_of(delta_cols)) %>%
  pivot_longer(all_of(delta_cols), names_to = "Cytokine", names_prefix = "delta_",
               values_to = "Delta_cytokine") %>%
  filter(is.finite(delta_gene_richness_z), is.finite(Delta_cytokine))
fit_one <- function(arm, analyte) {
  d <- long[long$Diet == arm & long$Cytokine == analyte, , drop = FALSE]
  result <- data.frame(Diet = arm, Cytokine = analyte, n = nrow(d),
                       estimate = NA_real_, std.error = NA_real_, statistic = NA_real_,
                       p.value = NA_real_, CI_low = NA_real_, CI_high = NA_real_,
                       status = "OK")
  if (nrow(d) < 3L || length(unique(d$delta_gene_richness_z)) < 2L ||
      length(unique(d$Delta_cytokine)) < 2L) {
    result$status <- "Insufficient observations or variation"
    return(result)
  }
  fit <- lm(Delta_cytokine ~ delta_gene_richness_z, data = d)
  co <- coef(summary(fit))
  if (!"delta_gene_richness_z" %in% rownames(co)) {
    result$status <- "Slope not estimable"
    return(result)
  }
  ci <- confint(fit, "delta_gene_richness_z", level = .95)
  result[4:9] <- as.list(unname(c(co["delta_gene_richness_z", ], ci[1, 1], ci[1, 2])))
  result
}
results_delta <- bind_rows(lapply(diets, function(arm) {
  bind_rows(lapply(cytokine_names, function(nm) fit_one(arm, nm)))
})) %>%
  group_by(Diet) %>%
  mutate(FDR = p.adjust(p.value, method = "BH")) %>%
  ungroup()
results_delta_sig <- filter(results_delta, is.finite(FDR), FDR < fdr_cutoff)
save_table(results_delta, "cytokine_regressions_all.csv")
save_table(results_delta_sig, "cytokine_regressions_selected.csv")
if (any(results_delta$status != "OK")) warning("Check model status in cytokine_regressions_all.csv.")

# 4. Preserve the requested order and append any additional eligible panels.
panel_order <- c("MED diet: AXIN1", "MED diet: CASP-8", "MED diet: SIRT2",
                 "MED diet: ST1A1", "MED diet: STAMBP", "MED diet: TNFSF14",
                 "PPT diet: OPG", "PPT diet: TGF-alpha")
if (nrow(results_delta_sig)) {
  labels <- results_delta_sig %>%
    mutate(Panel = paste(Diet, Cytokine, sep = ": "),
           strip = paste0(Panel, "\nbeta = ", sprintf("%.2f", estimate), ", ",
                          ifelse(p.value < .0001, "P < 0.0001",
                                 paste0("P = ", sub("0$", "", sprintf("%.4f", p.value))))))
  ordered <- c(intersect(panel_order, labels$Panel), setdiff(labels$Panel, panel_order))
  plot_delta <- inner_join(long, labels, by = c("Diet", "Cytokine")) %>%
    mutate(Panel = factor(Panel, levels = ordered))
  save_table(plot_delta, "cytokine_plot_data.csv")
  p_delta_cytokine <- ggplot(plot_delta, aes(delta_gene_richness_z, Delta_cytokine)) +
    geom_point(size = 2, alpha = .65, color = "#A32425") +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, level = .95,
                linewidth = .95, color = "#2C5AA0", fill = "#2C5AA0", alpha = .18) +
    facet_wrap(~Panel, ncol = min(4L, length(ordered)), scales = "free_y",
               labeller = as_labeller(setNames(labels$strip, labels$Panel))) +
    labs(x = expression(Delta * " gene family richness (within-diet z-score)"),
         y = expression(Delta * " cytokine")) +
    theme_bw(base_size = 12) +
    theme(strip.background = element_rect(fill = "grey92", color = "grey40"),
          strip.text = element_text(size = 10, lineheight = 1.08),
          axis.text = element_text(color = "black"), panel.grid.minor = element_blank(),
          panel.spacing = grid::unit(1, "lines"))
  ggsave(file.path(out, "p_delta_richness_delta_cytokine.pdf"), plot = p_delta_cytokine,
         width = 3.25 * min(4, length(ordered)) + .6, height = 3.1 * ceiling(length(ordered)/4) + .5)
} else {
  message("No eligible cytokine panels. Review the full regression table and model status.")
  save_table(long[0, ], "cytokine_plot_data.csv")
  p_delta_cytokine <- ggplot() + theme_void() +
    annotate("text", x = 0, y = 0, label = paste("No estimable associations passing q <", fdr_cutoff))
  ggsave(file.path(out, "p_delta_richness_delta_cytokine.pdf"), plot = p_delta_cytokine, width = 7, height = 3)
}
# Combined publication layout. Wrap each panel once so the two diets
# and the two aligned species plots share their respective panel letters.
tagged <- function(x, letter) {
  patchwork::wrap_elements(full = x) + labs(tag = letter) +
    theme(plot.tag = element_text(size = 17, face = "bold", hjust = 0),
          plot.tag.position = "topleft", plot.margin = margin(3, 3, 3, 3))
}
height_c <- max(1L, ceiling(nrow(results_delta_sig) / 4)) * 2.48 + .70
figure_6 <- patchwork::wrap_plots(
  A = tagged(p, "a"), B = tagged(p_bac_validation, "b"),
  C = tagged(p_delta_cytokine, "c"), design = "AB\nCC",
  widths = c(3.35, 8), heights = c(panel_b$height, height_c)
)
ggsave(file.path(out, "Figure_6_abc.pdf"), plot = figure_6, width = 11.35,
       height = panel_b$height + height_c + .5, bg = "white")
writeLines(c(paste("Species file:", species_file), "Panel b: supplied q < 0.10",
             paste("Richness source:", rich_source), paste("Change source:", delta_source),
             paste("Exploratory FDR threshold:", fdr_cutoff), capture.output(sessionInfo())),
           file.path(out, "run_info.txt"))
print(stat_dat)
print(results_delta_sig)
