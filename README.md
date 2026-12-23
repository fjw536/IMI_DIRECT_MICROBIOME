# IMI-DIRECT | Gut microbial gene family richness and type 2 diabetes

Analysis code accompanying **Fan et al. *A depleted but modifiable gut microbiome predicts incident type 2 diabetes*.**

Published in Nature Metabolism (2027)

This repository contains R and Python code for investigating whether gut microbial gene family richness at baseline is associated with progression from prediabetes to type 2 diabetes (T2D) over four years. The analyses combine stool metagenomics, plasma metabolomics and clinical measurements. They also examine how microbial richness and individual bacterial species respond to dietary interventions.

## Study populations

| Population | Participants | Research question |
|---|---:|---|
| IMI-DIRECT at baseline | 775 | How does microbial gene family richness relate to metabolic health in people with prediabetes? |
| IMI-DIRECT with four-year glycemic outcomes | 637 | Can baseline clinical, microbial and metabolic features distinguish regression to normal glycemic regulation, persistent prediabetes and incident T2D? |
| IMI-DIRECT with paired stool samples | 452 | How do changes in the gut microbiome relate to changes in metabolic traits over 48 months? |
| FINRISK | 5,524 | Does the association between baseline gene family richness and incident T2D replicate over 16 years in an independent population? |

The two IMI-DIRECT follow-up groups are subsets of the baseline cohort. FINRISK provides independent replication of the richness–T2D association. The prediction models are evaluated internally using held-out IMI-DIRECT participants.

## Guide to the code

| File or directory | Analysis |
|---|---|
| [Figure_2.R](./Figure_2.R) | Cross-sectional associations of gene family richness with metabolic traits, microbial taxa and functional pathways. |
| [Figure_3.R](./Figure_3.R) | Odds of incident T2D per standard deviation of baseline richness, clustering of metabolic phenotypes and comparisons of metabolic clusters by richness group. |
| [Codes_FINRISK/](./Codes_FINRISK/) | Independent replication of the prospective association between microbial gene family richness and incident T2D in FINRISK. |
| [Figure_4.R](./Figure_4.R) | Longitudinal mixed-effects models, within-participant changes, identification of microbe–metabolite–clinical trait triplets and bidirectional mediation analyses. |
| [Machine_learning_model.py](./Machine_learning_model.py) | Boruta feature selection, random forest classification, held-out discrimination and SHAP feature importance. |
| [Figure_5.R](./Figure_5.R) | Visualization and comparison of areas under the receiver operating characteristic curve (AUCs) across predictor sets and glycemic outcomes. |
| [Figure_6.R](./Figure_6.R) | Paired changes in richness after Mediterranean and personalized postprandial-targeting diets, dietary responses of SHAP-ranked bacterial species and associations with changes in circulating cytokines. |

### How the analyses connect

- **Figure 4** combines replicated pairwise associations to identify microbial feature–metabolite–clinical trait triplets for mediation analysis.
- **Figure 5** compares model performance using AUC estimates across iterations, predictor sets and glycemic outcome comparisons.
- **Figure 6b** uses `Bacterial_species.txt`, which combines mean absolute SHAP values with adjusted P values for the two dietary interventions. SHAP values determine species order. Bubble size represents the statistical significance of the within-diet change.

### Prediction models

The six models use clinical risk factors alone, microbial features alone, plasma metabolites alone, clinical risk factors plus microbial features, clinical risk factors plus metabolites, or all three feature sets together. The microbial predictors include gene family richness, Shannon diversity, microbial species, bacterial subspecies and viral species-level genome bins.

The workflow uses 20 repeated stratified 70:30 discovery–test splits. Within each discovery set, feature selection and hyperparameter tuning use ten-fold cross-validation. The fitted models are then evaluated on the corresponding held-out participants. Because participants can appear in multiple test sets, the 20 estimates describe variation across data splits.

## Data availability

The repository provides analysis code. Participant-level clinical, metabolomic and linked phenotype tables are not distributed here. See the manuscript’s **Data Availability** statement for cohort-specific access procedures and the sources of the dietary intervention datasets.

## Contact

For questions about the code or study, contact [Yong Fan](yong.fan@sund.ku.dk) or [Oluf Borbye Pedersen](oluf@sund.ku.dk).
