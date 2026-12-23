############################################################
## Figure 5a: Random forest model performance across feature sets
##
## Input:
##   Machine_learning_all_AUCs.txt: AUCs from repeated rounds
##   of random forest classification using 10 feature sets
##
## Feature sets:
##   Clinical risk factors, plasma metabolites, bacterial
##   species, bacterial subspecies, viral SGBs and their
##   selected combinations
##
## Pairwise comparisons:
##   1. NGR vs preD
##   2. preD vs T2D
##   3. NGR vs T2D
##
## Visualization:
##   Individual AUCs across repeated rounds, mean AUCs and
##   corresponding 95% confidence intervals
##
## Statistical analysis:
##   Two-sided paired t-tests comparing each model with the
##   clinical risk factor-only model across matched rounds
##   Bonferroni correction across nine tests within each
##   glycemic comparison
############################################################


AUCs <- read.delim('Inputs/Machine_learning_all_AUCs.txt', header = T, check.names = F)

colnames(AUCs) <- c(
  "Round",
  "Risk factors",
  "Plasma metabolites",
  "Bacterial species",
  "Bacterial subspecies",
  "Viral SGBs",
  "Risk factors + Plasma metabolites",
  "Risk factors + Bacterial species",
  "Risk factors + Bacterial subspecies",
  "Risk factors + Viral SGBs",
  "Risk factors + Bacterial species + Plasma metabolites",
  "Comparison"
)


# ============================================================
# Unified faceted dot-and-interval plot for AUC results
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(forcats)

# ------------------------------------------------------------
# 1. Prepare data
# ------------------------------------------------------------

# Your first column appears to contain "Round 1", "Round 2", etc.
# Rename it if necessary.
names(AUCs)[1] <- "Round"

# Define feature-set order
feature_order <- c(
  "Risk factors",
  "Plasma metabolites",
  "Bacterial species",
  "Bacterial subspecies",
  "Viral SGBs",
  "Risk factors + Plasma metabolites",
  "Risk factors + Bacterial species",
  "Risk factors + Bacterial subspecies",
  "Risk factors + Viral SGBs",
  "Risk factors + Bacterial species + Plasma metabolites"
)

# Convert from wide to long format
AUC_long <- AUCs %>%
  pivot_longer(
    cols = -c(Round, Comparison),
    names_to = "Feature_set",
    values_to = "AUC"
  )

library(stringi)
library(dplyr)

clean_name <- function(x) {
  x %>%
    stri_trans_nfkc() %>%                       # normalize Unicode
    stri_replace_all_regex("\\p{Z}+", " ") %>% # Unicode spaces -> normal space
    stri_replace_all_regex("\\p{C}+", "") %>%  # remove invisible/control chars
    trimws()
}

# Clean both
AUC_long <- AUC_long %>%
  mutate(
    Feature_set = clean_name(as.character(Feature_set))
  )

feature_order <- clean_name(feature_order)

AUC_long <- AUC_long %>%
  mutate(
    Feature_set = factor(Feature_set, levels = rev(feature_order)),
    Comparison = factor(
      Comparison,
      levels = c(
        "NGR vs preD",
        "preD vs T2D",
        "NGR vs T2D"
      )
    )
  )


library(ggplot2)

# Optional: make sure Comparison order is consistent
AUC_long$Comparison <- factor(
  AUC_long$Comparison,
  levels = c("NGR vs preD", "preD vs T2D", "NGR vs T2D")
)

p_AUC_boxplot <- ggplot(
  AUC_long,
  aes(x = Feature_set, y = AUC, fill = Comparison, color = Comparison)
) +
  
  # boxplots
  geom_boxplot(
    width = 0.65,
    alpha = 0.45,
    outlier.shape = NA,
    linewidth = 0.6
  ) +
  
  # jittered individual rounds
  geom_jitter(
    width = 0.12,
    alpha = 0.45,
    size = 1.5
  ) +
  
  # chance-level AUC
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    color = "grey50"
  ) +
  
  # facet by comparison
  facet_wrap(
    ~ Comparison,
    ncol = 1
  ) +
  
  # alternative color scheme: Okabe-Ito
  scale_fill_manual(
    values = c(
      "NGR vs preD" = "#0072B2",   # blue
      "preD vs T2D" = "#009E73",   # bluish green
      "NGR vs T2D" = "#D55E00"     # vermillion
    )
  ) +
  scale_color_manual(
    values = c(
      "NGR vs preD" = "#0072B2",
      "preD vs T2D" = "#009E73",
      "NGR vs T2D" = "#D55E00"
    )
  ) +
  
  scale_y_continuous(
    limits = c(0.4, 1.0),
    breaks = seq(0.4, 1.0, by = 0.1)
  ) +
  
  labs(
    x = NULL,
    y = "Random forest model performance (AUC)"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "none",
    strip.background = element_rect(
      fill = "grey92",
      color = "grey60"
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    )
  )



library(ggplot2)
library(ggbeeswarm)
library(dplyr)

# Make sure ordering is retained
AUC_long$Comparison <- factor(
  AUC_long$Comparison,
  levels = c("NGR vs preD", "preD vs T2D", "NGR vs T2D")
)

# Summary statistics
AUC_summary <- AUC_long %>%
  group_by(Feature_set, Comparison) %>%
  summarise(
    n = sum(!is.na(AUC)),
    mean_AUC = mean(AUC, na.rm = TRUE),
    sd_AUC = sd(AUC, na.rm = TRUE),
    se_AUC = sd_AUC / sqrt(n),
    CI_low = mean_AUC - qt(0.975, df = n - 1) * se_AUC,
    CI_high = mean_AUC + qt(0.975, df = n - 1) * se_AUC,
    .groups = "drop"
  )

# Colorblind-friendly palette
cols <- c(
  "NGR vs preD" = "#3B73B9",
  "preD vs T2D" = "#3AA17E",
  "NGR vs T2D" = "#E56B36"
)

p_AUC_dotplot <- ggplot() +

  # Individual AUC values
  geom_quasirandom(
    data = AUC_long,
    aes(
      x = AUC,
      y = Feature_set,
      color = Comparison
    ),
    width = 0.22,
    alpha = 0.45,
    size = 1.7
  ) +

  # 95% CI
  geom_errorbar(
    data = AUC_summary,
    aes(
      y = Feature_set,
      xmin = CI_low,
      xmax = CI_high
    ),
    orientation = "y",
    width = 0,
    linewidth = 0.8,
    color = "grey20"
  ) +

  # Mean
  geom_point(
    data = AUC_summary,
    aes(
      x = mean_AUC,
      y = Feature_set
    ),
    shape = 23,
    fill = "white",
    color = "black",
    stroke = 0.8,
    size = 2
  ) +

  # Random classifier
  geom_vline(
    xintercept = 0.5,
    linetype = "dashed",
    linewidth = 0.5,
    color = "grey50"
  ) +

  # Three side-by-side comparison panels
  facet_wrap(
    ~ Comparison,
    nrow = 1
  ) +

  scale_color_manual(values = cols) +

  scale_x_continuous(
    limits = c(0.4, 1.0),
    breaks = seq(0.4, 1.0, 0.1),
    expand = expansion(mult = c(0.01, 0.02))
  ) +

  labs(
    x = "Random forest model performance (AUC)",
    y = NULL
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "none",

    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),

    axis.text.x = element_text(
      size = 12,
      color = "black"
    ),

    axis.title.x = element_text(
      size = 14,
      margin = margin(t = 8)
    ),

    strip.background = element_rect(
      fill = "grey94",
      color = "grey65",
      linewidth = 0.5
    ),

    strip.text = element_text(
      face = "bold",
      size = 12
    ),

    panel.grid.major.x = element_line(
      color = "grey90",
      linewidth = 0.35
    ),

    panel.spacing.x = unit(0.7, "cm")
  )

p_AUC_dotplot





# Run statistical analysis
library(dplyr)
library(purrr)
library(tibble)

# Data frame = AUCs

# Columns to compare against "Risk factors"
model_cols <- c(
  "Plasma metabolites",
  "Bacterial species",
  "Bacterial subspecies",
  "Viral SGBs",
  "Risk factors + Plasma metabolites",
  "Risk factors + Bacterial species",
  "Risk factors + Bacterial subspecies",
  "Risk factors + Viral SGBs",
  "Risk factors + Bacterial species + Plasma metabolites"
)

# Function to run paired t-tests for one Comparison
paired_tests <- function(dat) {
  
  results <- map_dfr(model_cols, function(model) {
    
    test <- t.test(
      dat[[model]],
      dat[["Risk factors"]],
      paired = TRUE
    )
    
    tibble(
      Model = model,
      Mean_Risk_factors = mean(dat[["Risk factors"]], na.rm = TRUE),
      Mean_Model = mean(dat[[model]], na.rm = TRUE),
      Mean_difference = mean(
        dat[[model]] - dat[["Risk factors"]],
        na.rm = TRUE
      ),
      t = unname(test$statistic),
      df = unname(test$parameter),
      p_raw = test$p.value
    )
  })
  
  # Bonferroni correction across the 9 tests
  results %>%
    mutate(
      p_Bonferroni = p.adjust(p_raw, method = "bonferroni"),
      
      significance = case_when(
        p_Bonferroni < 0.0001 ~ "****",
        p_Bonferroni < 0.001  ~ "***",
        p_Bonferroni < 0.01   ~ "**",
        p_Bonferroni < 0.05   ~ "*",
        TRUE                  ~ "ns"
      )
    )
}


# ============================================================
# Run separately for each of the three comparisons
# ============================================================

results_NGR_preD <- AUCs %>%
  filter(Comparison == "NGR vs preD") %>%
  paired_tests()

results_preD_T2D <- AUCs %>%
  filter(Comparison == "preD vs T2D") %>%
  paired_tests()

results_NGR_T2D <- AUCs %>%
  filter(Comparison == "NGR vs T2D") %>%
  paired_tests()


# View results
results_NGR_preD
results_preD_T2D
results_NGR_T2D
