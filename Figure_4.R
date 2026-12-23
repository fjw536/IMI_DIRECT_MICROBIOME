############################################################
## Figure 4a: Longitudinal joint association analysis
## Combined bacterial and pathway features vs clinical traits
##
## Input:
##   bac_path_joint: combined bacterial/pathway abundance matrix
##   meta_joint: clinical metadata
##
## Transformation:
##   Empirical normal quantile transformation of:
##     1. All retained microbial features
##     2. All selected clinical outcomes
##     3. All continuous covariates
##
## Model:
##   transformed outcome ~
##     transformed microbial feature +
##     transformed continuous covariates +
##     categorical covariates +
##     (1 | SubjectID) +
##     (1 | Timepoint)
############################################################


############################################################
## 1. Load packages
############################################################

library(lme4)
library(lmerTest)
library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(readr)


############################################################
## 2. Analysis settings
############################################################

# Minimum prevalence required for a microbial feature
min_prevalence <- 0.10

# Minimum number of samples with non-zero abundance
min_nonzero_samples <- 20

# Minimum number of subjects required in each model
min_subjects <- 20

# FDR threshold
fdr_threshold <- 0.10


# Selected clinical outcomes
outcomes <- c(
  "Waist circumference",
  # "BMI",
  "Systolic blood pressure",
  "Diastolic blood pressure",
  "2-hour plasma glucose following OGTT",
  "Mean plasma glucose",
  "Fasting plasma glucose",
  "Fasting plasma insulin",
  "Mean plasma insulin",
  "OGIS",
  "Matsuda index"
)


# Continuous covariates:
# these will undergo empirical normal quantile transformation
continuous_covariates <- c(
  "Age",
  "BMI",
  "bac_cell_count",
  "LifestyleScore",
  "total_reads",
  "ALT",
  "AST",
  "hsCRP"
)


# Categorical fixed-effect covariates:
# these will remain factors and will not be transformed
categorical_covariates <- c(
  "Study_center",
  "Sex",
  'Timepoint'
)


# Random-effect identifiers:
# these will remain factors and will not be transformed
random_effect_variables <- c(
  "SubjectID"
)


required_covariates <- c(
  random_effect_variables,
  categorical_covariates,
  continuous_covariates
)


# All continuous metadata variables that will be transformed
continuous_meta_variables <- unique(
  c(
    outcomes,
    continuous_covariates
  )
)


# Output directory
output_directory <-
  "Outputs/Joint_analysis_outputs/bac_path_clinical_traits"

dir.create(
  output_directory,
  showWarnings = FALSE,
  recursive = TRUE
)


############################################################
## 3. Helper functions
############################################################

############################################################
## 3.1 Convert a variable safely to numeric
############################################################

to_numeric_clean <- function(x) {

  x_numeric <- suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )

  # Convert the specified missing-value code to NA
  x_numeric[
    is.finite(x_numeric) &
      x_numeric == -999
  ] <- NA_real_

  x_numeric
}


############################################################
## 3.2 Empirical normal quantile transformation
############################################################

empirical_normal_quantile_transform <- function(x) {

  x_numeric <- to_numeric_clean(x)

  transformed <- rep(
    NA_real_,
    length(x_numeric)
  )

  valid <- is.finite(x_numeric)

  n_valid <- sum(valid)

  if (n_valid < 2) {
    return(transformed)
  }

  valid_values <- x_numeric[valid]

  if (
    length(
      unique(valid_values)
    ) < 2
  ) {
    return(transformed)
  }

  # Average ranks preserve tied values, including tied zeros
  ranks <- rank(
    valid_values,
    ties.method = "average"
  )

  # Rank-based inverse normal scores
  normal_scores <- qnorm(
    (ranks - 0.5) / n_valid
  )

  # With many tied values, the inverse-normal scores may not
  # have an exact SD of 1. Rescale them to exact sample mean 0
  # and sample SD 1 while preserving their ranks.
  normal_score_sd <- sd(
    normal_scores,
    na.rm = TRUE
  )

  if (
    !is.finite(normal_score_sd) ||
    normal_score_sd == 0
  ) {
    return(transformed)
  }

  normal_scores <- as.numeric(
    scale(normal_scores)
  )

  transformed[valid] <- normal_scores

  transformed
}


############################################################
## 3.3 Summarize one continuous variable
############################################################

summarize_transformation <- function(
    raw_values,
    transformed_values,
    variable_name,
    variable_group) {

  raw_values <- to_numeric_clean(
    raw_values
  )

  transformed_values <- as.numeric(
    transformed_values
  )

  tibble(
    variable = variable_name,
    variable_group = variable_group,

    n_total = length(raw_values),

    n_observed = sum(
      is.finite(raw_values)
    ),

    n_missing = sum(
      !is.finite(raw_values)
    ),

    n_unique_raw = length(
      unique(
        raw_values[
          is.finite(raw_values)
        ]
      )
    ),

    raw_mean = mean(
      raw_values,
      na.rm = TRUE
    ),

    raw_sd = sd(
      raw_values,
      na.rm = TRUE
    ),

    transformed_mean = mean(
      transformed_values,
      na.rm = TRUE
    ),

    transformed_sd = sd(
      transformed_values,
      na.rm = TRUE
    ),

    transformed_minimum = min(
      transformed_values,
      na.rm = TRUE
    ),

    transformed_maximum = max(
      transformed_values,
      na.rm = TRUE
    )
  )
}


############################################################
## 4. Check input datasets
############################################################

if (!exists("meta_joint")) {
  stop(
    "meta_joint was not found in the R environment."
  )
}


if (!exists("bac_path_joint")) {
  stop(
    "bac_path_joint was not found in the R environment."
  )
}


meta_joint <- as.data.frame(
  meta_joint,
  check.names = FALSE
)


bac_path_joint <- as.data.frame(
  bac_path_joint,
  check.names = FALSE
)


if (
  nrow(meta_joint) !=
    nrow(bac_path_joint)
) {
  stop(
    "meta_joint and bac_path_joint have different numbers ",
    "of rows: ",
    nrow(meta_joint),
    " versus ",
    nrow(bac_path_joint)
  )
}


if (ncol(bac_path_joint) == 0) {
  stop(
    "bac_path_joint contains no columns."
  )
}


if (
  anyDuplicated(
    colnames(bac_path_joint)
  ) > 0
) {

  duplicated_features <- unique(
    colnames(bac_path_joint)[
      duplicated(
        colnames(bac_path_joint)
      )
    ]
  )

  stop(
    "Duplicated column names were detected in ",
    "bac_path_joint: ",
    paste(
      duplicated_features,
      collapse = ", "
    )
  )
}


############################################################
## 5. Check outcomes and covariates
############################################################

missing_outcomes <- setdiff(
  outcomes,
  colnames(meta_joint)
)


if (length(missing_outcomes) > 0) {
  stop(
    "The following outcomes are missing from meta_joint: ",
    paste(
      missing_outcomes,
      collapse = ", "
    )
  )
}


missing_covariates <- setdiff(
  required_covariates,
  colnames(meta_joint)
)


if (length(missing_covariates) > 0) {
  stop(
    "The following covariates are missing from meta_joint: ",
    paste(
      missing_covariates,
      collapse = ", "
    )
  )
}


############################################################
## 6. Confirm and align sample order
############################################################

# First try to align using a SampleID column in bac_path_joint.
# If no SampleID column exists, try row names. Otherwise, assume
# the datasets are already in the same row order.

if (
  "SampleID" %in% colnames(meta_joint) &&
  "SampleID" %in% colnames(bac_path_joint)
) {

  if (
    anyDuplicated(
      as.character(
        meta_joint$SampleID
      )
    ) > 0
  ) {
    stop(
      "Duplicated SampleID values were found in meta_joint."
    )
  }

  if (
    anyDuplicated(
      as.character(
        bac_path_joint$SampleID
      )
    ) > 0
  ) {
    stop(
      "Duplicated SampleID values were found in bac_path_joint."
    )
  }

  sample_match <- match(
    as.character(
      meta_joint$SampleID
    ),
    as.character(
      bac_path_joint$SampleID
    )
  )

  if (anyNA(sample_match)) {
    stop(
      "Some meta_joint SampleID values were not found ",
      "in bac_path_joint."
    )
  }

  bac_path_joint <- bac_path_joint[
    sample_match,
    ,
    drop = FALSE
  ]

  if (
    !identical(
      as.character(
        meta_joint$SampleID
      ),
      as.character(
        bac_path_joint$SampleID
      )
    )
  ) {
    stop(
      "SampleID alignment between meta_joint and ",
      "bac_path_joint failed."
    )
  }

  message(
    "bac_path_joint was aligned to meta_joint ",
    "using the SampleID column."
  )

} else {

  microbial_rownames <- rownames(
    bac_path_joint
  )

  default_rownames <- identical(
    microbial_rownames,
    as.character(
      seq_len(
        nrow(bac_path_joint)
      )
    )
  )

  if (
    "SampleID" %in% colnames(meta_joint) &&
    !is.null(microbial_rownames) &&
    !default_rownames &&
    all(
      as.character(
        meta_joint$SampleID
      ) %in% microbial_rownames
    )
  ) {

    bac_path_joint <- bac_path_joint[
      match(
        as.character(
          meta_joint$SampleID
        ),
        microbial_rownames
      ),
      ,
      drop = FALSE
    ]

    if (
      !identical(
        as.character(
          meta_joint$SampleID
        ),
        rownames(
          bac_path_joint
        )
      )
    ) {
      stop(
        "Alignment using bac_path_joint row names failed."
      )
    }

    message(
      "bac_path_joint was aligned to meta_joint ",
      "using SampleID and row names."
    )

  } else {

    message(
      "Assuming that meta_joint and bac_path_joint rows ",
      "are already in exactly the same sample order."
    )
  }
}


############################################################
## 7. Remove identifier columns from bac_path_joint
############################################################

possible_identifier_columns <- c(
  "SampleID",
  "SubjectID",
  "Timepoint",
  "Sequencingid",
  "SequencingID"
)


identifier_columns <- intersect(
  possible_identifier_columns,
  colnames(bac_path_joint)
)


microbial_raw <- bac_path_joint %>%
  dplyr::select(
    -dplyr::all_of(
      identifier_columns
    )
  )


if (ncol(microbial_raw) == 0) {
  stop(
    "No microbial feature columns remained after ",
    "removing identifier columns."
  )
}


############################################################
## 8. Convert microbial features to numeric
############################################################

microbial_numeric <- microbial_raw %>%
  mutate(
    across(
      everything(),
      to_numeric_clean
    )
  )


microbial_conversion_summary <- tibble(
  feature = colnames(
    microbial_numeric
  ),

  n_missing = map_int(
    microbial_numeric,
    ~ sum(
      !is.finite(.x)
    )
  ),

  proportion_missing = map_dbl(
    microbial_numeric,
    ~ mean(
      !is.finite(.x)
    )
  )
)


if (
  !any(
    is.finite(
      as.matrix(
        microbial_numeric
      )
    )
  )
) {
  stop(
    "No finite numeric microbial abundance values ",
    "were found in bac_path_joint."
  )
}


# Convert -999 to NA before this check.
# Any remaining negative abundance is considered invalid.
if (
  any(
    as.matrix(
      microbial_numeric
    ) < 0,
    na.rm = TRUE
  )
) {
  stop(
    "Negative microbial abundance values were detected ",
    "after converting -999 to NA."
  )
}


############################################################
## 9. Calculate microbial-feature prevalence
############################################################

calculate_feature_information <- function(x) {

  x <- as.numeric(x)

  observed_values <- x[
    is.finite(x)
  ]

  positive_values <- x[
    is.finite(x) &
      x > 0
  ]

  n_observed <- length(
    observed_values
  )

  n_nonzero <- length(
    positive_values
  )

  prevalence <- if (
    n_observed > 0
  ) {

    n_nonzero / n_observed

  } else {

    NA_real_
  }

  n_unique <- length(
    unique(
      observed_values
    )
  )

  raw_sd <- if (
    n_observed > 1
  ) {

    sd(
      observed_values
    )

  } else {

    NA_real_
  }

  tibble(
    n_observed = n_observed,
    n_nonzero = n_nonzero,
    prevalence = prevalence,
    n_unique = n_unique,
    raw_sd = raw_sd
  )
}


feature_information <- map_dfr(
  colnames(
    microbial_numeric
  ),
  function(feature_name) {

    calculate_feature_information(
      microbial_numeric[[feature_name]]
    ) %>%
      mutate(
        feature = feature_name,
        .before = 1
      )
  }
)


############################################################
## 10. Add bacterial/pathway feature type when possible
############################################################

bacterial_feature_names <- if (
  exists("bac_joint")
) {

  setdiff(
    colnames(
      as.data.frame(
        bac_joint,
        check.names = FALSE
      )
    ),
    possible_identifier_columns
  )

} else {

  character(0)
}


pathway_feature_names <- if (
  exists("path_joint")
) {

  setdiff(
    colnames(
      as.data.frame(
        path_joint,
        check.names = FALSE
      )
    ),
    possible_identifier_columns
  )

} else {

  character(0)
}


feature_information <- feature_information %>%
  mutate(
    feature_type = case_when(
      feature %in% bacterial_feature_names &
        feature %in% pathway_feature_names ~
        "bacterium_pathway_name_overlap",

      feature %in% bacterial_feature_names ~
        "bacterium",

      feature %in% pathway_feature_names ~
        "pathway",

      TRUE ~
        "microbial_feature"
    ),
    .after = feature
  )


############################################################
## 11. Filter microbial features
############################################################

feature_information <- feature_information %>%
  mutate(
    retained =
      prevalence >= min_prevalence &
      n_nonzero >= min_nonzero_samples &
      n_unique >= 2 &
      is.finite(raw_sd) &
      raw_sd > 0
  )


retained_features <- feature_information %>%
  filter(
    retained
  ) %>%
  pull(
    feature
  )


message(
  length(retained_features),
  " of ",
  ncol(microbial_numeric),
  " microbial features passed prevalence and ",
  "variation filtering."
)


if (length(retained_features) == 0) {
  stop(
    "No microbial features passed the filtering criteria."
  )
}


############################################################
## 12. Empirical normal quantile transformation of
##     microbial features
############################################################

# No log transformation or pseudocount is needed here.
# The empirical normal quantile transformation is applied
# directly to each retained raw abundance vector.
#
# Genuine zero abundance values are retained and handled
# as tied observations.

microbial_transformed <- microbial_numeric %>%
  dplyr::select(
    all_of(
      retained_features
    )
  ) %>%
  mutate(
    across(
      everything(),
      empirical_normal_quantile_transform
    )
  )


############################################################
## 13. Summarize microbial transformations
############################################################

microbial_transformation_summary <- map_dfr(
  retained_features,
  function(feature_name) {

    summarize_transformation(
      raw_values =
        microbial_numeric[[feature_name]],

      transformed_values =
        microbial_transformed[[feature_name]],

      variable_name =
        feature_name,

      variable_group =
        "microbial_feature"
    )
  }
)


############################################################
## 14. Convert continuous metadata to numeric
############################################################

continuous_meta_raw <- meta_joint %>%
  transmute(
    across(
      all_of(
        continuous_meta_variables
      ),
      to_numeric_clean
    )
  )


############################################################
## 15. Check continuous metadata variation
############################################################

continuous_meta_checks <- map_dfr(
  continuous_meta_variables,
  function(variable_name) {

    x <- continuous_meta_raw[[variable_name]]

    tibble(
      variable = variable_name,

      n_observed = sum(
        is.finite(x)
      ),

      n_unique = length(
        unique(
          x[
            is.finite(x)
          ]
        )
      ),

      standard_deviation = sd(
        x,
        na.rm = TRUE
      )
    )
  }
)


invalid_continuous_variables <-
  continuous_meta_checks %>%
  filter(
    n_observed < 2 |
      n_unique < 2 |
      !is.finite(
        standard_deviation
      ) |
      standard_deviation == 0
  ) %>%
  pull(
    variable
  )


if (
  length(
    invalid_continuous_variables
  ) > 0
) {
  stop(
    "The following continuous metadata variables cannot ",
    "be transformed because they have insufficient valid ",
    "observations or no variation: ",
    paste(
      invalid_continuous_variables,
      collapse = ", "
    )
  )
}


############################################################
## 16. Empirical normal quantile transformation of
##     outcomes and continuous covariates
############################################################

continuous_meta_transformed <-
  continuous_meta_raw %>%
  mutate(
    across(
      everything(),
      empirical_normal_quantile_transform
    )
  )


# Create a transformed metadata copy while preserving:
# SubjectID, Timepoint, Study_center, Sex and other columns.
meta_transformed <- meta_joint


meta_transformed[
  continuous_meta_variables
] <- continuous_meta_transformed[
  continuous_meta_variables
]


meta_transformed <- meta_transformed %>%
  mutate(
    SubjectID = factor(
      SubjectID
    ),

    Timepoint = factor(
      Timepoint
    ),

    Study_center = factor(
      Study_center
    ),

    Sex = factor(
      Sex
    )
  )


############################################################
## 17. Summarize metadata transformations
############################################################

metadata_transformation_summary <- map_dfr(
  continuous_meta_variables,
  function(variable_name) {

    variable_group <- if (
      variable_name %in% outcomes
    ) {

      "clinical_outcome"

    } else {

      "continuous_covariate"
    }

    summarize_transformation(
      raw_values =
        continuous_meta_raw[[variable_name]],

      transformed_values =
        continuous_meta_transformed[[variable_name]],

      variable_name =
        variable_name,

      variable_group =
        variable_group
    )
  }
)


############################################################
## 18. Combine transformed metadata and microbial features
############################################################

duplicated_names <- intersect(
  colnames(
    meta_transformed
  ),
  colnames(
    microbial_transformed
  )
)


if (length(duplicated_names) > 0) {
  stop(
    "The following names occur in both meta_joint and ",
    "bac_path_joint: ",
    paste(
      duplicated_names,
      collapse = ", "
    )
  )
}


analysis_data <- bind_cols(
  meta_transformed,
  microbial_transformed
)


############################################################
## 19. Function to fit one linear mixed model
############################################################

fit_one_feature_lmm <- function(
    outcome,
    feature,
    data,
    min_subjects = 20) {

  model_data <- data %>%
    transmute(
      y = as.numeric(
        .data[[outcome]]
      ),

      x = as.numeric(
        .data[[feature]]
      ),

      Study_center = factor(
        Study_center
      ),

      Sex = factor(
        Sex
      ),

      Age = as.numeric(
        Age
      ),

      BMI = as.numeric(
        BMI
      ),

      HDI = as.numeric(
        HDI
      ),

      LifestyleScore = as.numeric(
        LifestyleScore
      ),

      ALT = as.numeric(
        ALT
      ),

      AST = as.numeric(
        AST
      ),

      hsCRP = as.numeric(
        hsCRP
      ),

      SubjectID = factor(
        SubjectID
      ),

      Timepoint = factor(
        Timepoint
      )
    ) %>%
    filter(
      complete.cases(.)
    ) %>%
    droplevels()


  n_observations <- nrow(
    model_data
  )

  n_subjects_current <- n_distinct(
    model_data$SubjectID
  )

  n_timepoints_current <- n_distinct(
    model_data$Timepoint
  )

  n_repeated_subjects <- sum(
    table(
      model_data$SubjectID
    ) > 1
  )


  empty_result <- function(error_message) {

    tibble(
      beta = NA_real_,
      standard_error = NA_real_,
      confidence_interval_lower = NA_real_,
      confidence_interval_upper = NA_real_,
      degrees_of_freedom = NA_real_,
      t_value = NA_real_,
      p_value = NA_real_,

      n_observations = n_observations,
      n_subjects = n_subjects_current,
      n_timepoints = n_timepoints_current,
      n_repeated_subjects = n_repeated_subjects,

      subject_random_effect_variance =
        NA_real_,

      timepoint_random_effect_variance =
        NA_real_,

      residual_variance =
        NA_real_,

      singular_fit = NA,

      convergence_message =
        NA_character_,

      error = error_message
    )
  }


  ##########################################################
  ## Data-quality checks
  ##########################################################

  if (n_observations < 20) {
    return(
      empty_result(
        "Fewer than 20 complete observations"
      )
    )
  }


  if (
    n_subjects_current <
      min_subjects
  ) {
    return(
      empty_result(
        "Too few subjects"
      )
    )
  }


  if (
    n_timepoints_current < 2
  ) {
    return(
      empty_result(
        "Fewer than two Timepoint levels"
      )
    )
  }


  if (
    n_distinct(
      model_data$y
    ) < 2
  ) {
    return(
      empty_result(
        "The transformed outcome has no variation"
      )
    )
  }


  if (
    n_distinct(
      model_data$x
    ) < 2 ||
      !is.finite(
        sd(
          model_data$x
        )
      ) ||
      sd(
        model_data$x
      ) == 0
  ) {
    return(
      empty_result(
        "The transformed microbial feature has no variation"
      )
    )
  }


  if (
    nlevels(
      model_data$Study_center
    ) < 2
  ) {
    return(
      empty_result(
        "Study_center has fewer than two levels"
      )
    )
  }


  if (
    nlevels(
      model_data$Sex
    ) < 2
  ) {
    return(
      empty_result(
        "Sex has fewer than two levels"
      )
    )
  }


  continuous_model_covariates <- c(
    "Age",
    "BMI",
    "HDI",
    "LifestyleScore",
    "ALT",
    "AST",
    "hsCRP"
  )


  invariant_covariates <-
    continuous_model_covariates[
      vapply(
        model_data[
          continuous_model_covariates
        ],
        function(x) {

          length(
            unique(x)
          ) < 2 ||
            !is.finite(
              sd(x)
            ) ||
            sd(x) == 0
        },
        logical(1)
      )
    ]


  if (
    length(
      invariant_covariates
    ) > 0
  ) {
    return(
      empty_result(
        paste0(
          "The following continuous covariates have no ",
          "variation in the complete-case data: ",
          paste(
            invariant_covariates,
            collapse = ", "
          )
        )
      )
    )
  }


  ##########################################################
  ## Fit linear mixed model
  ##########################################################

  fitted_model <- tryCatch(

    lmerTest::lmer(
      y ~
        x +
        Study_center +
        Sex +
        Timepoint +
        Age +
        BMI +
        HDI +
        LifestyleScore +
        ALT +
        AST +
        hsCRP +
        (1 | SubjectID),

      data = model_data,

      REML = TRUE,

      control = lme4::lmerControl(
        optimizer = "bobyqa",

        optCtrl = list(
          maxfun = 200000
        )
      )
    ),

    error = function(e) e
  )


  if (
    inherits(
      fitted_model,
      "error"
    )
  ) {
    return(
      empty_result(
        conditionMessage(
          fitted_model
        )
      )
    )
  }


  ##########################################################
  ## Extract microbial-feature coefficient
  ##########################################################

  coefficient_table <- coef(
    summary(
      fitted_model
    )
  )


  if (
    !"x" %in%
      rownames(
        coefficient_table
      )
  ) {
    return(
      empty_result(
        "The microbial-feature coefficient was not estimated"
      )
    )
  }


  beta <- coefficient_table[
    "x",
    "Estimate"
  ]


  standard_error <- coefficient_table[
    "x",
    "Std. Error"
  ]


  degrees_of_freedom <- coefficient_table[
    "x",
    "df"
  ]


  t_value <- coefficient_table[
    "x",
    "t value"
  ]


  p_value <- coefficient_table[
    "x",
    "Pr(>|t|)"
  ]


  confidence_critical_value <- if (
    is.finite(
      degrees_of_freedom
    ) &&
    degrees_of_freedom > 0
  ) {

    qt(
      0.975,
      df = degrees_of_freedom
    )

  } else {

    1.96
  }


  ##########################################################
  ## Extract random-effect variances
  ##########################################################

  variance_components <- as.data.frame(
    VarCorr(
      fitted_model
    )
  )


  subject_variance <-
    variance_components$vcov[
      variance_components$grp ==
        "SubjectID" &
        is.na(
          variance_components$var2
        )
    ]


  # timepoint_variance <-
  #   variance_components$vcov[
  #     variance_components$grp ==
  #       "Timepoint" &
  #       is.na(
  #         variance_components$var2
  #       )
  #   ]


  residual_variance <-
    variance_components$vcov[
      variance_components$grp ==
        "Residual"
    ]


  if (
    length(
      subject_variance
    ) == 0
  ) {
    subject_variance <- NA_real_
  }

  # 
  # if (
  #   length(
  #     timepoint_variance
  #   ) == 0
  # ) {
  #   timepoint_variance <- NA_real_
  # }


  if (
    length(
      residual_variance
    ) == 0
  ) {
    residual_variance <- NA_real_
  }


  ##########################################################
  ## Extract convergence information
  ##########################################################

  convergence_message <-
    fitted_model@optinfo$conv$lme4$messages


  if (
    is.null(
      convergence_message
    )
  ) {

    convergence_message <-
      NA_character_

  } else {

    convergence_message <- paste(
      convergence_message,
      collapse = "; "
    )
  }


  ##########################################################
  ## Return model results
  ##########################################################

  tibble(
    beta = beta,

    standard_error =
      standard_error,

    confidence_interval_lower =
      beta -
      confidence_critical_value *
      standard_error,

    confidence_interval_upper =
      beta +
      confidence_critical_value *
      standard_error,

    degrees_of_freedom =
      degrees_of_freedom,

    t_value =
      t_value,

    p_value =
      p_value,

    n_observations =
      nobs(
        fitted_model
      ),

    n_subjects =
      n_distinct(
        model_data$SubjectID
      ),

    n_timepoints =
      n_distinct(
        model_data$Timepoint
      ),

    n_repeated_subjects =
      sum(
        table(
          model_data$SubjectID
        ) > 1
      ),

    subject_random_effect_variance =
      subject_variance[1],

    # timepoint_random_effect_variance =
    #   timepoint_variance[1],

    residual_variance =
      residual_variance[1],

    singular_fit =
      isSingular(
        fitted_model,
        tol = 1e-4
      ),

    convergence_message =
      convergence_message,

    error =
      NA_character_
  )
}


############################################################
## 20. Fit every outcome-feature combination
############################################################

model_grid <- tidyr::crossing(
  outcome = outcomes,
  feature = retained_features
)


bac_path_lmm_results <- model_grid %>%
  mutate(
    model_result = map2(
      outcome,
      feature,
      ~ fit_one_feature_lmm(
        outcome = .x,
        feature = .y,
        data = analysis_data,
        min_subjects = min_subjects
      )
    )
  ) %>%
  unnest(
    model_result
  )


############################################################
## 21. Add microbial feature information
############################################################

bac_path_lmm_results <-
  bac_path_lmm_results %>%
  left_join(
    feature_information %>%
      dplyr::select(
        feature,
        feature_type,
        prevalence,
        n_observed,
        n_nonzero,
        n_unique,
        raw_sd
      ),

    by = "feature"
  )


############################################################
## 22. Multiple-testing correction
############################################################

# BH-FDR correction separately within each outcome
bac_path_lmm_results <-
  bac_path_lmm_results %>%
  group_by(
    outcome
  ) %>%
  mutate(
    q_value_within_outcome =
      p.adjust(
        p_value,
        method = "BH"
      )
  ) %>%
  ungroup()


# BH-FDR correction separately within each
# outcome and feature type
bac_path_lmm_results <-
  bac_path_lmm_results %>%
  group_by(
    outcome,
    feature_type
  ) %>%
  mutate(
    q_value_within_outcome_and_type =
      p.adjust(
        p_value,
        method = "BH"
      )
  ) %>%
  ungroup()


# BH-FDR correction across all outcome-feature tests
bac_path_lmm_results <-
  bac_path_lmm_results %>%
  mutate(
    q_value_global =
      p.adjust(
        p_value,
        method = "BH"
      )
  ) %>%
  arrange(
    outcome,
    q_value_within_outcome,
    p_value
  )


############################################################
## 23. Extract significant results
############################################################

significant_within_outcome <-
  bac_path_lmm_results %>%
  filter(
    is.na(error),
    !is.na(
      q_value_within_outcome
    ),
    q_value_within_outcome <
      fdr_threshold
  ) %>%
  arrange(
    outcome,
    q_value_within_outcome
  )


significant_within_outcome_and_type <-
  bac_path_lmm_results %>%
  filter(
    is.na(error),
    !is.na(
      q_value_within_outcome_and_type
    ),
    q_value_within_outcome_and_type <
      fdr_threshold
  ) %>%
  arrange(
    outcome,
    feature_type,
    q_value_within_outcome_and_type
  )


significant_global <-
  bac_path_lmm_results %>%
  filter(
    is.na(error),
    !is.na(
      q_value_global
    ),
    q_value_global <
      fdr_threshold
  ) %>%
  arrange(
    q_value_global
  )


############################################################
## 24. Identify failed or unstable models
############################################################

failed_models <-
  bac_path_lmm_results %>%
  filter(
    !is.na(error)
  ) %>%
  dplyr::select(
    outcome,
    feature_type,
    feature,
    n_observations,
    n_subjects,
    n_timepoints,
    error
  )


singular_models <-
  bac_path_lmm_results %>%
  filter(
    singular_fit %in% TRUE
  ) %>%
  arrange(
    outcome,
    p_value
  )


convergence_problems <-
  bac_path_lmm_results %>%
  filter(
    !is.na(
      convergence_message
    )
  ) %>%
  arrange(
    outcome,
    p_value
  )


############################################################
## 25. View results
############################################################

print(
  bac_path_lmm_results,
  n = 20
)


print(
  significant_within_outcome,
  n = Inf
)


print(
  significant_within_outcome_and_type,
  n = Inf
)


table(
  bac_path_lmm_results$feature_type,
  useNA = "ifany"
)


table(
  bac_path_lmm_results$singular_fit,
  useNA = "ifany"
)


table(
  bac_path_lmm_results$error,
  useNA = "ifany"
)





############################################################
## Figure 4b: Delta association analysis:
## Delta microbial features vs delta clinical traits
##
## Delta definitions:
##   delta_bac  = bac_48m_452  - bac_0m_452
##   delta_path = path_48m_452 - path_0m_452
##   delta trait = meta_48m_452 - meta_0m_452
##
## Model:
##   transformed delta clinical trait ~
##     transformed delta microbial feature +
##     transformed baseline continuous covariates +
##     baseline Study_center +
##     baseline Sex
##
## No random effects are included.
############################################################


############################################################
## 1. Load packages
############################################################

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(readr)


############################################################
## 2. Analysis settings
############################################################

############################################################
## 2.1 Selected clinical traits
############################################################

outcomes <- c(
  "Waist circumference",
  # "BMI",
  "Systolic blood pressure",
  "Diastolic blood pressure",
  "2-hour plasma glucose following OGTT",
  "Mean plasma glucose",
  "Fasting plasma glucose",
  "Fasting plasma insulin",
  "Mean plasma insulin",
  "OGIS",
  "Matsuda index"
)


############################################################
## 2.2 Baseline continuous covariates
##
## These variables will undergo empirical normal quantile
## transformation before being included in the models.
############################################################

continuous_covariates <- c(
  "Age",
  "BMI",
  "bac_cell_count",
  "LifestyleScore",
  "total_reads",
  "ALT",
  "AST",
  "hsCRP"
)

############################################################
## 2.3 Baseline categorical covariates
############################################################

categorical_covariates <- c(
  "Study_center",
  "Sex"
)


############################################################
## 2.4 Filtering and model settings
############################################################

# Minimum prevalence at baseline or follow-up
min_prevalence_either <- 0.10

# Minimum number of samples in which a microbial feature is
# present at baseline or follow-up
min_detected_samples <- 20

# Minimum number of non-zero delta values
min_nonzero_delta <- 20

# Minimum number of complete observations in each model
min_model_observations <- 20

# Minimum number of unique subjects in each model
min_subjects <- 20

# FDR threshold
fdr_threshold <- 0.10


############################################################
## 2.5 Output directory
############################################################

output_directory <-
  "Outputs/Delta_analysis_outputs/microbial_features_clinical_traits"

dir.create(
  output_directory,
  showWarnings = FALSE,
  recursive = TRUE
)


############################################################
## 3. Helper functions
############################################################

############################################################
## 3.1 Convert a variable safely to numeric
############################################################

to_numeric_clean <- function(x) {

  x_numeric <- suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )

  # Convert the missing-value code to NA
  x_numeric[
    is.finite(x_numeric) &
      x_numeric == -999
  ] <- NA_real_

  x_numeric
}


############################################################
## 3.2 Empirical normal quantile transformation
############################################################

empirical_normal_quantile_transform <- function(x) {

  x_numeric <- to_numeric_clean(x)

  transformed <- rep(
    NA_real_,
    length(x_numeric)
  )

  valid <- is.finite(x_numeric)

  n_valid <- sum(valid)

  if (n_valid < 2) {
    return(transformed)
  }

  valid_values <- x_numeric[valid]

  if (
    length(
      unique(valid_values)
    ) < 2
  ) {
    return(transformed)
  }

  # Average ranks preserve tied observations,
  # including genuine zero delta values
  ranks <- rank(
    valid_values,
    ties.method = "average"
  )

  normal_scores <- qnorm(
    (ranks - 0.5) / n_valid
  )

  normal_score_sd <- sd(
    normal_scores,
    na.rm = TRUE
  )

  if (
    !is.finite(normal_score_sd) ||
      normal_score_sd == 0
  ) {
    return(transformed)
  }

  # Ensure exact sample mean 0 and SD 1
  normal_scores <- as.numeric(
    scale(normal_scores)
  )

  transformed[valid] <- normal_scores

  transformed
}


############################################################
## 3.3 Summarize a transformation
############################################################

summarize_transformation <- function(
    raw_values,
    transformed_values,
    variable_name,
    variable_group) {

  raw_values <- to_numeric_clean(
    raw_values
  )

  transformed_values <- as.numeric(
    transformed_values
  )

  raw_valid <- raw_values[
    is.finite(raw_values)
  ]

  transformed_valid <- transformed_values[
    is.finite(transformed_values)
  ]

  tibble(
    variable = variable_name,
    variable_group = variable_group,

    n_total = length(raw_values),

    n_observed = length(raw_valid),

    n_missing = sum(
      !is.finite(raw_values)
    ),

    n_unique_raw = length(
      unique(raw_valid)
    ),

    n_zero_raw = sum(
      raw_valid == 0
    ),

    raw_mean = if (
      length(raw_valid) > 0
    ) {
      mean(raw_valid)
    } else {
      NA_real_
    },

    raw_sd = if (
      length(raw_valid) > 1
    ) {
      sd(raw_valid)
    } else {
      NA_real_
    },

    transformed_mean = if (
      length(transformed_valid) > 0
    ) {
      mean(transformed_valid)
    } else {
      NA_real_
    },

    transformed_sd = if (
      length(transformed_valid) > 1
    ) {
      sd(transformed_valid)
    } else {
      NA_real_
    },

    transformed_minimum = if (
      length(transformed_valid) > 0
    ) {
      min(transformed_valid)
    } else {
      NA_real_
    },

    transformed_maximum = if (
      length(transformed_valid) > 0
    ) {
      max(transformed_valid)
    } else {
      NA_real_
    }
  )
}


############################################################
## 3.4 Align baseline and follow-up omics matrices
############################################################

align_followup_to_baseline <- function(
    baseline_data,
    followup_data,
    data_name) {

  baseline_data <- as.data.frame(
    baseline_data,
    check.names = FALSE
  )

  followup_data <- as.data.frame(
    followup_data,
    check.names = FALSE
  )


  if (
    nrow(baseline_data) !=
      nrow(followup_data)
  ) {
    stop(
      data_name,
      " baseline and follow-up matrices have different ",
      "numbers of rows: ",
      nrow(baseline_data),
      " versus ",
      nrow(followup_data)
    )
  }


  if (
    anyDuplicated(
      colnames(baseline_data)
    ) > 0 ||
      anyDuplicated(
        colnames(followup_data)
      ) > 0
  ) {
    stop(
      "Duplicated feature names were detected in ",
      data_name,
      "."
    )
  }


  if (
    !setequal(
      colnames(baseline_data),
      colnames(followup_data)
    )
  ) {
    stop(
      data_name,
      " baseline and follow-up matrices contain ",
      "different feature names."
    )
  }


  # Reorder follow-up columns to match baseline
  followup_data <- followup_data[
    ,
    colnames(baseline_data),
    drop = FALSE
  ]


  baseline_rownames <- rownames(
    baseline_data
  )

  followup_rownames <- rownames(
    followup_data
  )


  baseline_default_rownames <- identical(
    baseline_rownames,
    as.character(
      seq_len(
        nrow(baseline_data)
      )
    )
  )


  followup_default_rownames <- identical(
    followup_rownames,
    as.character(
      seq_len(
        nrow(followup_data)
      )
    )
  )


  # Align follow-up rows to baseline when informative
  # row names are available
  if (
    !is.null(baseline_rownames) &&
      !is.null(followup_rownames) &&
      !baseline_default_rownames &&
      !followup_default_rownames
  ) {

    if (
      !setequal(
        baseline_rownames,
        followup_rownames
      )
    ) {
      stop(
        data_name,
        " baseline and follow-up row names differ."
      )
    }

    followup_data <- followup_data[
      match(
        baseline_rownames,
        followup_rownames
      ),
      ,
      drop = FALSE
    ]

    if (
      !identical(
        rownames(baseline_data),
        rownames(followup_data)
      )
    ) {
      stop(
        "Row-name alignment failed for ",
        data_name,
        "."
      )
    }
  }


  list(
    baseline = baseline_data,
    followup = followup_data
  )
}


############################################################
## 3.5 Align an omics pair to baseline metadata
############################################################

align_pair_to_metadata <- function(
    baseline_data,
    followup_data,
    metadata,
    data_name) {

  metadata_ids <- as.character(
    metadata$SubjectID
  )

  baseline_rownames <- rownames(
    baseline_data
  )


  default_rownames <- identical(
    baseline_rownames,
    as.character(
      seq_len(
        nrow(baseline_data)
      )
    )
  )


  if (
    !is.null(baseline_rownames) &&
      !default_rownames &&
      setequal(
        baseline_rownames,
        metadata_ids
      )
  ) {

    row_order <- match(
      metadata_ids,
      baseline_rownames
    )

    baseline_data <- baseline_data[
      row_order,
      ,
      drop = FALSE
    ]

    followup_data <- followup_data[
      row_order,
      ,
      drop = FALSE
    ]

    if (
      !identical(
        rownames(baseline_data),
        metadata_ids
      )
    ) {
      stop(
        "Alignment of ",
        data_name,
        " with baseline metadata failed."
      )
    }

    message(
      data_name,
      " matrices were aligned to meta_0m_452 using SubjectID."
    )

  } else {

    message(
      "Assuming that ",
      data_name,
      " matrices and meta_0m_452 are already in ",
      "the same participant order."
    )
  }


  list(
    baseline = baseline_data,
    followup = followup_data
  )
}


############################################################
## 4. Check required input objects
############################################################

required_objects <- c(
  "bac_0m_452",
  "bac_48m_452",
  "path_0m_452",
  "path_48m_452",
  "meta_0m_452",
  "meta_48m_452"
)


missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]


if (
  length(missing_objects) > 0
) {
  stop(
    "The following input objects were not found: ",
    paste(
      missing_objects,
      collapse = ", "
    )
  )
}


############################################################
## 5. Prepare and check metadata
############################################################

meta_0m_452 <- as.data.frame(
  meta_0m_452,
  check.names = FALSE
)


meta_48m_452 <- as.data.frame(
  meta_48m_452,
  check.names = FALSE
)


if (
  nrow(meta_0m_452) !=
    nrow(meta_48m_452)
) {
  stop(
    "meta_0m_452 and meta_48m_452 have different ",
    "numbers of rows."
  )
}


required_baseline_variables <- c(
  "SubjectID",
  outcomes,
  continuous_covariates,
  categorical_covariates
)


missing_baseline_variables <- setdiff(
  required_baseline_variables,
  colnames(meta_0m_452)
)


if (
  length(missing_baseline_variables) > 0
) {
  stop(
    "The following variables are missing from meta_0m_452: ",
    paste(
      missing_baseline_variables,
      collapse = ", "
    )
  )
}


missing_followup_outcomes <- setdiff(
  c(
    "SubjectID",
    outcomes
  ),
  colnames(meta_48m_452)
)


if (
  length(missing_followup_outcomes) > 0
) {
  stop(
    "The following variables are missing from meta_48m_452: ",
    paste(
      missing_followup_outcomes,
      collapse = ", "
    )
  )
}


if (
  anyDuplicated(
    as.character(
      meta_0m_452$SubjectID
    )
  ) > 0
) {
  stop(
    "Duplicated SubjectID values were detected in meta_0m_452."
  )
}


if (
  anyDuplicated(
    as.character(
      meta_48m_452$SubjectID
    )
  ) > 0
) {
  stop(
    "Duplicated SubjectID values were detected in meta_48m_452."
  )
}


# Require the same participant order at both time points
if (
  !identical(
    as.character(
      meta_0m_452$SubjectID
    ),
    as.character(
      meta_48m_452$SubjectID
    )
  )
) {
  stop(
    "SubjectID order differs between meta_0m_452 and ",
    "meta_48m_452. Align the two metadata tables before ",
    "calculating delta values."
  )
}


############################################################
## 6. Align bacterial matrices
############################################################

bac_aligned <- align_followup_to_baseline(
  baseline_data = bac_0m_452,
  followup_data = bac_48m_452,
  data_name = "Bacterial"
)


bac_aligned <- align_pair_to_metadata(
  baseline_data = bac_aligned$baseline,
  followup_data = bac_aligned$followup,
  metadata = meta_0m_452,
  data_name = "Bacterial"
)


bac_0m_452 <- bac_aligned$baseline
bac_48m_452 <- bac_aligned$followup


############################################################
## 7. Align pathway matrices
############################################################

path_aligned <- align_followup_to_baseline(
  baseline_data = path_0m_452,
  followup_data = path_48m_452,
  data_name = "Pathway"
)


path_aligned <- align_pair_to_metadata(
  baseline_data = path_aligned$baseline,
  followup_data = path_aligned$followup,
  metadata = meta_0m_452,
  data_name = "Pathway"
)


path_0m_452 <- path_aligned$baseline
path_48m_452 <- path_aligned$followup


############################################################
## 8. Check row numbers across all datasets
############################################################

input_row_numbers <- c(
  metadata_baseline = nrow(meta_0m_452),
  metadata_followup = nrow(meta_48m_452),
  bacteria_baseline = nrow(bac_0m_452),
  bacteria_followup = nrow(bac_48m_452),
  pathways_baseline = nrow(path_0m_452),
  pathways_followup = nrow(path_48m_452)
)


if (
  length(
    unique(input_row_numbers)
  ) != 1
) {
  stop(
    "The input datasets contain inconsistent row numbers:\n",
    paste(
      names(input_row_numbers),
      input_row_numbers,
      sep = " = ",
      collapse = "; "
    )
  )
}


############################################################
## 9. Convert microbial matrices to numeric
############################################################

bac_0m_numeric <- bac_0m_452 %>%
  mutate(
    across(
      everything(),
      to_numeric_clean
    )
  )


bac_48m_numeric <- bac_48m_452 %>%
  mutate(
    across(
      everything(),
      to_numeric_clean
    )
  )


path_0m_numeric <- path_0m_452 %>%
  mutate(
    across(
      everything(),
      to_numeric_clean
    )
  )


path_48m_numeric <- path_48m_452 %>%
  mutate(
    across(
      everything(),
      to_numeric_clean
    )
  )


############################################################
## 10. Validate baseline and follow-up abundances
############################################################

if (
  any(
    as.matrix(bac_0m_numeric) < 0,
    na.rm = TRUE
  ) ||
    any(
      as.matrix(bac_48m_numeric) < 0,
      na.rm = TRUE
    )
) {
  stop(
    "Negative bacterial abundances were detected in ",
    "the baseline or follow-up matrices."
  )
}


if (
  any(
    as.matrix(path_0m_numeric) < 0,
    na.rm = TRUE
  ) ||
    any(
      as.matrix(path_48m_numeric) < 0,
      na.rm = TRUE
    )
) {
  stop(
    "Negative pathway abundances were detected in ",
    "the baseline or follow-up matrices."
  )
}


############################################################
## 11. Construct delta microbial matrices
############################################################

delta_bac <- as.data.frame(
  as.matrix(bac_48m_numeric) -
    as.matrix(bac_0m_numeric),

  check.names = FALSE
)


delta_path <- as.data.frame(
  as.matrix(path_48m_numeric) -
    as.matrix(path_0m_numeric),

  check.names = FALSE
)


colnames(delta_bac) <- colnames(
  bac_0m_numeric
)


colnames(delta_path) <- colnames(
  path_0m_numeric
)


############################################################
## 12. Construct delta clinical-trait data
############################################################

delta_meta <- meta_0m_452


for (
  outcome_name in outcomes
) {

  baseline_values <- to_numeric_clean(
    meta_0m_452[[outcome_name]]
  )

  followup_values <- to_numeric_clean(
    meta_48m_452[[outcome_name]]
  )

  delta_meta[[outcome_name]] <- followup_values -
    baseline_values
}


############################################################
## 13. Create unique microbial feature names
############################################################

bacterial_internal_names <- paste0(
  "bacterium__",
  colnames(delta_bac)
)


pathway_internal_names <- paste0(
  "pathway__",
  colnames(delta_path)
)


if (
  anyDuplicated(
    bacterial_internal_names
  ) > 0 ||
    anyDuplicated(
      pathway_internal_names
    ) > 0
) {
  stop(
    "Internal microbial feature names are not unique."
  )
}


delta_bac_internal <- delta_bac
delta_path_internal <- delta_path

bac_0m_internal <- bac_0m_numeric
bac_48m_internal <- bac_48m_numeric

path_0m_internal <- path_0m_numeric
path_48m_internal <- path_48m_numeric


colnames(delta_bac_internal) <-
  bacterial_internal_names

colnames(delta_path_internal) <-
  pathway_internal_names

colnames(bac_0m_internal) <-
  bacterial_internal_names

colnames(bac_48m_internal) <-
  bacterial_internal_names

colnames(path_0m_internal) <-
  pathway_internal_names

colnames(path_48m_internal) <-
  pathway_internal_names


delta_microbial_raw <- bind_cols(
  delta_bac_internal,
  delta_path_internal
)


baseline_microbial_raw <- bind_cols(
  bac_0m_internal,
  path_0m_internal
)


followup_microbial_raw <- bind_cols(
  bac_48m_internal,
  path_48m_internal
)


feature_map <- bind_rows(
  tibble(
    feature_internal =
      bacterial_internal_names,

    feature =
      colnames(delta_bac),

    feature_type =
      "bacterium"
  ),

  tibble(
    feature_internal =
      pathway_internal_names,

    feature =
      colnames(delta_path),

    feature_type =
      "pathway"
  )
)


############################################################
## 14. Calculate microbial feature information
############################################################

calculate_delta_feature_information <- function(
    delta_values,
    baseline_values,
    followup_values) {

  delta_values <- to_numeric_clean(
    delta_values
  )

  baseline_values <- to_numeric_clean(
    baseline_values
  )

  followup_values <- to_numeric_clean(
    followup_values
  )


  valid_abundance_pair <-
    is.finite(baseline_values) &
    is.finite(followup_values)


  n_abundance_pairs <- sum(
    valid_abundance_pair
  )


  detected_either <-
    valid_abundance_pair &
    (
      baseline_values > 0 |
        followup_values > 0
    )


  n_detected_either <- sum(
    detected_either
  )


  prevalence_either <- if (
    n_abundance_pairs > 0
  ) {

    n_detected_either /
      n_abundance_pairs

  } else {

    NA_real_
  }


  observed_delta <- delta_values[
    is.finite(delta_values)
  ]


  n_observed_delta <- length(
    observed_delta
  )


  n_nonzero_delta <- sum(
    observed_delta != 0
  )


  proportion_nonzero_delta <- if (
    n_observed_delta > 0
  ) {

    n_nonzero_delta /
      n_observed_delta

  } else {

    NA_real_
  }


  n_unique_delta <- length(
    unique(observed_delta)
  )


  delta_sd <- if (
    n_observed_delta > 1
  ) {

    sd(observed_delta)

  } else {

    NA_real_
  }


  tibble(
    n_abundance_pairs =
      n_abundance_pairs,

    n_detected_either =
      n_detected_either,

    prevalence_either =
      prevalence_either,

    n_observed_delta =
      n_observed_delta,

    n_nonzero_delta =
      n_nonzero_delta,

    proportion_nonzero_delta =
      proportion_nonzero_delta,

    n_unique_delta =
      n_unique_delta,

    delta_sd =
      delta_sd
  )
}


feature_information <- map_dfr(
  colnames(delta_microbial_raw),
  function(feature_internal_name) {

    calculate_delta_feature_information(
      delta_values =
        delta_microbial_raw[[feature_internal_name]],

      baseline_values =
        baseline_microbial_raw[[feature_internal_name]],

      followup_values =
        followup_microbial_raw[[feature_internal_name]]
    ) %>%
      mutate(
        feature_internal =
          feature_internal_name,

        .before = 1
      )
  }
) %>%
  left_join(
    feature_map,
    by = "feature_internal"
  )


############################################################
## 15. Filter delta microbial features
############################################################

feature_information <- feature_information %>%
  mutate(
    retained =
      prevalence_either >=
        min_prevalence_either &

      n_detected_either >=
        min_detected_samples &

      n_nonzero_delta >=
        min_nonzero_delta &

      n_unique_delta >= 2 &

      is.finite(delta_sd) &

      delta_sd > 0
  )


retained_internal_features <-
  feature_information %>%
  filter(
    retained
  ) %>%
  pull(
    feature_internal
  )


message(
  length(retained_internal_features),
  " of ",
  ncol(delta_microbial_raw),
  " delta microbial features passed filtering."
)


print(
  feature_information %>%
    count(
      feature_type,
      retained
    ),
  n = Inf
)


if (
  length(
    retained_internal_features
  ) == 0
) {
  stop(
    "No delta microbial features passed filtering."
  )
}


############################################################
## 16. Transform delta microbial features
############################################################

delta_microbial_transformed <-
  delta_microbial_raw %>%
  dplyr::select(
    all_of(
      retained_internal_features
    )
  ) %>%
  mutate(
    across(
      everything(),
      empirical_normal_quantile_transform
    )
  )


############################################################
## 17. Prepare delta clinical traits
############################################################

delta_outcome_raw <- delta_meta %>%
  transmute(
    across(
      all_of(outcomes),
      to_numeric_clean
    )
  )


delta_outcome_information <- map_dfr(
  outcomes,
  function(outcome_name) {

    outcome_values <- delta_outcome_raw[[outcome_name]]

    observed_values <- outcome_values[
      is.finite(outcome_values)
    ]

    tibble(
      outcome = outcome_name,

      n_observed =
        length(observed_values),

      n_missing =
        length(outcome_values) -
        length(observed_values),

      n_unique =
        length(
          unique(observed_values)
        ),

      n_zero =
        sum(
          observed_values == 0
        ),

      delta_mean = if (
        length(observed_values) > 0
      ) {
        mean(observed_values)
      } else {
        NA_real_
      },

      delta_sd = if (
        length(observed_values) > 1
      ) {
        sd(observed_values)
      } else {
        NA_real_
      }
    )
  }
)


invalid_outcomes <-
  delta_outcome_information %>%
  filter(
    n_observed < 2 |
      n_unique < 2 |
      !is.finite(delta_sd) |
      delta_sd == 0
  ) %>%
  pull(
    outcome
  )


if (
  length(invalid_outcomes) > 0
) {
  stop(
    "The following delta clinical traits cannot be ",
    "transformed because they have insufficient valid ",
    "observations or no variation: ",
    paste(
      invalid_outcomes,
      collapse = ", "
    )
  )
}


delta_outcome_transformed <-
  delta_outcome_raw %>%
  mutate(
    across(
      everything(),
      empirical_normal_quantile_transform
    )
  )


############################################################
## 18. Prepare baseline continuous covariates
############################################################

baseline_covariate_raw <-
  meta_0m_452 %>%
  transmute(
    across(
      all_of(
        continuous_covariates
      ),
      to_numeric_clean
    )
  )


baseline_covariate_information <- map_dfr(
  continuous_covariates,
  function(covariate_name) {

    covariate_values <- baseline_covariate_raw[[covariate_name]]

    observed_values <- covariate_values[
      is.finite(covariate_values)
    ]

    tibble(
      covariate =
        covariate_name,

      n_observed =
        length(observed_values),

      n_unique =
        length(
          unique(observed_values)
        ),

      baseline_sd = if (
        length(observed_values) > 1
      ) {
        sd(observed_values)
      } else {
        NA_real_
      }
    )
  }
)


invalid_covariates <-
  baseline_covariate_information %>%
  filter(
    n_observed < 2 |
      n_unique < 2 |
      !is.finite(baseline_sd) |
      baseline_sd == 0
  ) %>%
  pull(
    covariate
  )


if (
  length(invalid_covariates) > 0
) {
  stop(
    "The following baseline continuous covariates cannot ",
    "be transformed: ",
    paste(
      invalid_covariates,
      collapse = ", "
    )
  )
}


baseline_covariate_transformed <-
  baseline_covariate_raw %>%
  mutate(
    across(
      everything(),
      empirical_normal_quantile_transform
    )
  )


############################################################
## 19. Prepare baseline model metadata
############################################################

analysis_metadata <- tibble(
  SubjectID = factor(
    meta_0m_452$SubjectID
  ),

  Study_center = factor(
    meta_0m_452$Study_center
  ),

  Sex = factor(
    meta_0m_452$Sex
  )
) %>%
  bind_cols(
    baseline_covariate_transformed
  )


############################################################
## 20. Transformation summaries
############################################################

microbial_transformation_summary <- map_dfr(
  retained_internal_features,
  function(feature_internal_name) {

    feature_details <- feature_map %>%
      filter(
        feature_internal ==
          feature_internal_name
      )

    summarize_transformation(
      raw_values =
        delta_microbial_raw[[feature_internal_name]],

      transformed_values =
        delta_microbial_transformed[[feature_internal_name]],

      variable_name =
        feature_details$feature,

      variable_group =
        feature_details$feature_type
    ) %>%
      mutate(
        feature_internal =
          feature_internal_name,

        .after = variable
      )
  }
)


outcome_transformation_summary <- map_dfr(
  outcomes,
  function(outcome_name) {

    summarize_transformation(
      raw_values =
        delta_outcome_raw[[outcome_name]],

      transformed_values =
        delta_outcome_transformed[[outcome_name]],

      variable_name =
        outcome_name,

      variable_group =
        "delta_clinical_trait"
    )
  }
)


baseline_covariate_transformation_summary <- map_dfr(
  continuous_covariates,
  function(covariate_name) {

    summarize_transformation(
      raw_values =
        baseline_covariate_raw[[covariate_name]],

      transformed_values =
        baseline_covariate_transformed[[covariate_name]],

      variable_name =
        covariate_name,

      variable_group =
        "baseline_continuous_covariate"
    )
  }
)


############################################################
## 21. Fit one delta microbial–clinical model
############################################################

fit_one_delta_microbe_clinical_lm <- function(
    outcome,
    feature_internal,
    outcome_data,
    microbial_data,
    metadata,
    min_observations = 20,
    min_subjects = 20) {

  model_data <- tibble(
    y = as.numeric(
      outcome_data[[outcome]]
    ),

    x = as.numeric(
      microbial_data[[feature_internal]]
    ),

    SubjectID = factor(
      metadata$SubjectID
    ),

    Study_center = factor(
      metadata$Study_center
    ),

    Sex = factor(
      metadata$Sex
    ),

    Age = as.numeric(
      metadata$Age
    ),

    BMI = as.numeric(
      metadata$BMI
    ),

    HDI = as.numeric(
      metadata$HDI
    ),

    LifestyleScore = as.numeric(
      metadata$LifestyleScore
    ),

    ALT = as.numeric(
      metadata$ALT
    ),

    AST = as.numeric(
      metadata$AST
    ),

    hsCRP = as.numeric(
      metadata$hsCRP
    )
  ) %>%
    filter(
      complete.cases(.)
    ) %>%
    droplevels()


  n_observations_current <- nrow(
    model_data
  )


  n_subjects_current <- n_distinct(
    model_data$SubjectID
  )


  empty_result <- function(error_message) {

    tibble(
      beta = NA_real_,
      standard_error = NA_real_,
      confidence_interval_lower = NA_real_,
      confidence_interval_upper = NA_real_,
      degrees_of_freedom = NA_real_,
      t_value = NA_real_,
      p_value = NA_real_,

      n_observations =
        n_observations_current,

      n_subjects =
        n_subjects_current,

      r_squared =
        NA_real_,

      adjusted_r_squared =
        NA_real_,

      residual_standard_error =
        NA_real_,

      rank_deficient =
        NA,

      error =
        error_message
    )
  }


  ##########################################################
  ## Model-data checks
  ##########################################################

  if (
    n_observations_current <
      min_observations
  ) {
    return(
      empty_result(
        paste0(
          "Fewer than ",
          min_observations,
          " complete observations"
        )
      )
    )
  }


  if (
    n_subjects_current <
      min_subjects
  ) {
    return(
      empty_result(
        "Too few unique subjects"
      )
    )
  }


  if (
    n_distinct(model_data$y) < 2 ||
      !is.finite(sd(model_data$y)) ||
      sd(model_data$y) == 0
  ) {
    return(
      empty_result(
        "The transformed delta clinical trait has no variation"
      )
    )
  }


  if (
    n_distinct(model_data$x) < 2 ||
      !is.finite(sd(model_data$x)) ||
      sd(model_data$x) == 0
  ) {
    return(
      empty_result(
        paste0(
          "The transformed delta microbial feature ",
          "has no variation"
        )
      )
    )
  }


  if (
    nlevels(
      model_data$Study_center
    ) < 2
  ) {
    return(
      empty_result(
        "Study_center has fewer than two levels"
      )
    )
  }


  if (
    nlevels(
      model_data$Sex
    ) < 2
  ) {
    return(
      empty_result(
        "Sex has fewer than two levels"
      )
    )
  }


  continuous_model_covariates <- c(
    "Age",
    "BMI",
    "HDI",
    "LifestyleScore",
    "ALT",
    "AST",
    "hsCRP"
  )


  invariant_covariates <-
    continuous_model_covariates[
      vapply(
        model_data[
          continuous_model_covariates
        ],
        function(x) {

          length(
            unique(x)
          ) < 2 ||
            !is.finite(sd(x)) ||
            sd(x) == 0
        },
        logical(1)
      )
    ]


  if (
    length(invariant_covariates) > 0
  ) {
    return(
      empty_result(
        paste0(
          "The following baseline covariates have no ",
          "variation in the complete-case dataset: ",
          paste(
            invariant_covariates,
            collapse = ", "
          )
        )
      )
    )
  }


  ##########################################################
  ## Fit ordinary linear model
  ##########################################################

  fitted_model <- tryCatch(

    stats::lm(
      y ~
        x +
        Study_center +
        Sex +
        Age +
        BMI +
        HDI +
        LifestyleScore +
        ALT +
        AST +
        hsCRP,

      data = model_data
    ),

    error = function(e) e
  )


  if (
    inherits(
      fitted_model,
      "error"
    )
  ) {
    return(
      empty_result(
        conditionMessage(
          fitted_model
        )
      )
    )
  }


  coefficient_table <- coef(
    summary(
      fitted_model
    )
  )


  if (
    !"x" %in%
      rownames(coefficient_table)
  ) {
    return(
      empty_result(
        "The delta microbial feature coefficient was not estimated"
      )
    )
  }


  beta <- coefficient_table[
    "x",
    "Estimate"
  ]


  standard_error <- coefficient_table[
    "x",
    "Std. Error"
  ]


  t_value <- coefficient_table[
    "x",
    "t value"
  ]


  p_value <- coefficient_table[
    "x",
    "Pr(>|t|)"
  ]


  if (
    !is.finite(beta) ||
      !is.finite(standard_error) ||
      !is.finite(p_value)
  ) {
    return(
      empty_result(
        "The delta microbial feature coefficient is non-finite"
      )
    )
  }


  degrees_of_freedom <-
    fitted_model$df.residual


  confidence_critical_value <- qt(
    0.975,
    df = degrees_of_freedom
  )


  model_summary <- summary(
    fitted_model
  )


  rank_deficient <-
    fitted_model$rank <
    ncol(
      model.matrix(
        fitted_model
      )
    )


  tibble(
    beta =
      beta,

    standard_error =
      standard_error,

    confidence_interval_lower =
      beta -
      confidence_critical_value *
      standard_error,

    confidence_interval_upper =
      beta +
      confidence_critical_value *
      standard_error,

    degrees_of_freedom =
      degrees_of_freedom,

    t_value =
      t_value,

    p_value =
      p_value,

    n_observations =
      stats::nobs(
        fitted_model
      ),

    n_subjects =
      n_distinct(
        model_data$SubjectID
      ),

    r_squared =
      model_summary$r.squared,

    adjusted_r_squared =
      model_summary$adj.r.squared,

    residual_standard_error =
      model_summary$sigma,

    rank_deficient =
      rank_deficient,

    error =
      NA_character_
  )
}


############################################################
## 22. Fit all microbial feature–clinical trait models
############################################################

model_grid <- tidyr::crossing(
  outcome = outcomes,

  feature_internal =
    retained_internal_features
)


delta_microbe_clinical_results <-
  model_grid %>%
  mutate(
    model_result = map2(
      outcome,
      feature_internal,

      ~ fit_one_delta_microbe_clinical_lm(
        outcome = .x,

        feature_internal = .y,

        outcome_data =
          delta_outcome_transformed,

        microbial_data =
          delta_microbial_transformed,

        metadata =
          analysis_metadata,

        min_observations =
          min_model_observations,

        min_subjects =
          min_subjects
      )
    )
  ) %>%
  unnest(
    model_result
  )


############################################################
## 23. Add microbial and clinical-trait information
############################################################

delta_microbe_clinical_results <-
  delta_microbe_clinical_results %>%
  left_join(
    feature_information %>%
      dplyr::select(
        feature_internal,
        feature,
        feature_type,
        n_abundance_pairs,
        n_detected_either,
        prevalence_either,
        n_observed_delta,
        n_nonzero_delta,
        proportion_nonzero_delta,
        n_unique_delta,
        microbial_delta_sd = delta_sd
      ),

    by = "feature_internal"
  ) %>%
  left_join(
    delta_outcome_information %>%
      dplyr::select(
        outcome,
        outcome_n_observed =
          n_observed,

        outcome_n_missing =
          n_missing,

        outcome_n_unique =
          n_unique,

        outcome_n_zero =
          n_zero,

        outcome_delta_mean =
          delta_mean,

        outcome_delta_sd =
          delta_sd
      ),

    by = "outcome"
  ) %>%
  relocate(
    outcome,
    feature_type,
    feature,
    feature_internal
  )


############################################################
## 24. Multiple-testing correction
############################################################

############################################################
## 24.1 Within each clinical trait
##
## All microbial features tested against one clinical trait
## constitute one testing family.
############################################################

delta_microbe_clinical_results <-
  delta_microbe_clinical_results %>%
  group_by(
    outcome
  ) %>%
  mutate(
    q_value_within_outcome =
      p.adjust(
        p_value,
        method = "BH"
      )
  ) %>%
  ungroup()


############################################################
## 24.2 Within each microbial feature type
##
## All bacterium–clinical trait tests are corrected together,
## and all pathway–clinical trait tests are corrected together.
############################################################

delta_microbe_clinical_results <-
  delta_microbe_clinical_results %>%
  group_by(
    feature_type
  ) %>%
  mutate(
    q_value_within_type =
      p.adjust(
        p_value,
        method = "BH"
      )
  ) %>%
  ungroup()


############################################################
## 24.3 Within each clinical trait and feature type
##
## For example, all bacterial associations with Matsuda
## index constitute one testing family.
############################################################

delta_microbe_clinical_results <-
  delta_microbe_clinical_results %>%
  group_by(
    outcome,
    feature_type
  ) %>%
  mutate(
    q_value_within_outcome_and_type =
      p.adjust(
        p_value,
        method = "BH"
      )
  ) %>%
  ungroup()


############################################################
## 24.4 Across all tests
############################################################

delta_microbe_clinical_results <-
  delta_microbe_clinical_results %>%
  mutate(
    q_value_global =
      p.adjust(
        p_value,
        method = "BH"
      )
  ) %>%
  arrange(
    outcome,
    feature_type,
    q_value_within_outcome_and_type,
    p_value
  )


############################################################
## 25. Extract significant associations
############################################################

significant_within_outcome <-
  delta_microbe_clinical_results %>%
  filter(
    is.na(error),
    !is.na(
      q_value_within_outcome
    ),
    q_value_within_outcome <
      fdr_threshold
  ) %>%
  arrange(
    outcome,
    q_value_within_outcome,
    p_value
  )


significant_within_type <-
  delta_microbe_clinical_results %>%
  filter(
    is.na(error),
    !is.na(
      q_value_within_type
    ),
    q_value_within_type <
      fdr_threshold
  ) %>%
  arrange(
    feature_type,
    q_value_within_type,
    p_value
  )


significant_within_outcome_and_type <-
  delta_microbe_clinical_results %>%
  filter(
    is.na(error),
    !is.na(
      q_value_within_outcome_and_type
    ),
    q_value_within_outcome_and_type <
      fdr_threshold
  ) %>%
  arrange(
    outcome,
    feature_type,
    q_value_within_outcome_and_type,
    p_value
  )


significant_global <-
  delta_microbe_clinical_results %>%
  filter(
    is.na(error),
    !is.na(
      q_value_global
    ),
    q_value_global <
      fdr_threshold
  ) %>%
  arrange(
    q_value_global,
    p_value
  )


############################################################
## 26. Identify failed or unstable models
############################################################

failed_models <-
  delta_microbe_clinical_results %>%
  filter(
    !is.na(error)
  ) %>%
  dplyr::select(
    outcome,
    feature_type,
    feature,
    feature_internal,
    n_observations,
    n_subjects,
    error
  )


rank_deficient_models <-
  delta_microbe_clinical_results %>%
  filter(
    rank_deficient %in% TRUE
  ) %>%
  arrange(
    outcome,
    p_value
  )


############################################################
## 27. View results
############################################################

print(
  delta_microbe_clinical_results,
  n = 20
)


print(
  significant_within_outcome,
  n = Inf
)


print(
  significant_within_type,
  n = Inf
)


print(
  significant_within_outcome_and_type,
  n = Inf
)


print(
  significant_global,
  n = Inf
)


table(
  delta_microbe_clinical_results$feature_type,
  useNA = "ifany"
)


table(
  delta_microbe_clinical_results$error,
  useNA = "ifany"
)


table(
  delta_microbe_clinical_results$rank_deficient,
  useNA = "ifany"
)



############################################################
## Figure 4c: Identify cross-association triangles directly from:
##
## all_replicated_associations_joint_FDR_
## delta_nominal_same_direction.csv
##
## Each row in the input file already satisfies:
##   Joint analysis FDR < 0.10
##   Delta analysis nominal p < 0.05
##   Same direction between joint and delta analyses
##
## For triangle identification, no requirement is imposed
## on directional coherence among the three edges.
############################################################


############################################################
## 1. Load packages
############################################################

library(dplyr)
library(tidyr)
library(tibble)
library(readr)


############################################################
## 2. Input file
############################################################

input_file_candidates <- c(
  file.path(
    "Outputs",
    "Post_analysis_outputs",
    "joint_FDR_delta_nominal_replication",
    paste0(
      "all_replicated_associations_",
      "joint_FDR_delta_nominal_same_direction.csv"
    )
  ),

  paste0(
    "all_replicated_associations_",
    "joint_FDR_delta_nominal_same_direction.csv"
  )
)


existing_input_files <- input_file_candidates[
  file.exists(input_file_candidates)
]


if (length(existing_input_files) == 0) {

  stop(
    paste0(
      "The input file was not found. Checked:\n",
      paste(
        input_file_candidates,
        collapse = "\n"
      )
    )
  )
}


input_file <- existing_input_files[1]


message(
  "Reading input file: ",
  input_file
)


############################################################
## 3. Output directory
############################################################

output_directory <- file.path(
  "Outputs",
  "Post_analysis_outputs",
  "replicated_cross_association_triangles"
)


dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)


############################################################
## 4. Read the replicated associations
############################################################

all_replicated_associations <- readr::read_csv(
  input_file,
  show_col_types = FALSE,
  na = c(
    "",
    "NA",
    "NaN",
    "NULL"
  ),
  name_repair = "minimal"
) %>%
  as.data.frame(
    check.names = FALSE
  )


############################################################
## 5. Check required columns
############################################################

required_columns <- c(
  "association_family",
  "feature_type",
  "feature",
  "metabolite",
  "outcome",
  "joint_beta",
  "joint_p_value",
  "joint_q_value",
  "delta_beta",
  "delta_p_value"
)


missing_columns <- setdiff(
  required_columns,
  colnames(all_replicated_associations)
)


if (length(missing_columns) > 0) {

  stop(
    "The following required columns are missing: ",
    paste(
      missing_columns,
      collapse = ", "
    ),
    "\n\nAvailable columns are:\n",
    paste(
      colnames(all_replicated_associations),
      collapse = ", "
    )
  )
}


# Delta q-value is optional and is retained for reference.
if (
  !"delta_q_value" %in%
    colnames(all_replicated_associations)
) {

  all_replicated_associations$delta_q_value <-
    NA_real_
}


############################################################
## 6. Helper functions
############################################################

to_numeric_clean <- function(x) {

  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}


clean_text <- function(x) {

  x <- trimws(
    as.character(x)
  )

  x[
    is.na(x) |
      x == "" |
      x == "NA" |
      x == "NULL"
  ] <- NA_character_

  x
}


has_text <- function(x) {

  !is.na(x) &
    nzchar(x)
}


check_duplicate_edges <- function(
    data,
    key_columns,
    data_name) {

  duplicated_edges <- data %>%
    count(
      across(
        all_of(key_columns)
      ),
      name = "n_rows"
    ) %>%
    filter(
      n_rows > 1
    )


  if (nrow(duplicated_edges) > 0) {

    print(
      duplicated_edges,
      n = 20
    )

    stop(
      data_name,
      " contains duplicated association pairs based on: ",
      paste(
        key_columns,
        collapse = ", "
      )
    )
  }
}


############################################################
## 7. Standardize the combined association table
############################################################

replicated_associations_standardized <-
  all_replicated_associations %>%
  transmute(
    association_family =
      clean_text(
        association_family
      ),

    feature_type =
      clean_text(
        feature_type
      ),

    feature =
      clean_text(
        feature
      ),

    metabolite =
      clean_text(
        metabolite
      ),

    clinical_trait =
      clean_text(
        outcome
      ),

    joint_beta =
      to_numeric_clean(
        joint_beta
      ),

    joint_p_value =
      to_numeric_clean(
        joint_p_value
      ),

    joint_q_value =
      to_numeric_clean(
        joint_q_value
      ),

    delta_beta =
      to_numeric_clean(
        delta_beta
      ),

    delta_p_value =
      to_numeric_clean(
        delta_p_value
      ),

    delta_q_value =
      to_numeric_clean(
        delta_q_value
      ),

    joint_n_observations = if (
      "joint_n_observations" %in%
        colnames(all_replicated_associations)
    ) {

      suppressWarnings(
        as.integer(
          all_replicated_associations[["joint_n_observations"]]
        )
      )

    } else {

      NA_integer_
    },

    delta_n_observations = if (
      "delta_n_observations" %in%
        colnames(all_replicated_associations)
    ) {

      suppressWarnings(
        as.integer(
          all_replicated_associations[["delta_n_observations"]]
        )
      )

    } else {

      NA_integer_
    }
  )


############################################################
## 8. Classify the association rows
############################################################

replicated_associations_standardized <-
  replicated_associations_standardized %>%
  mutate(
    edge_type = case_when(

      # Microbial feature–metabolite association
      has_text(feature_type) &
        has_text(feature) &
        has_text(metabolite) &
        !has_text(clinical_trait) ~
        "microbe_metabolite",

      # Microbial feature–clinical trait association
      has_text(feature_type) &
        has_text(feature) &
        !has_text(metabolite) &
        has_text(clinical_trait) ~
        "microbe_clinical",

      # Metabolite–clinical trait association
      !has_text(feature_type) &
        !has_text(feature) &
        has_text(metabolite) &
        has_text(clinical_trait) ~
        "metabolite_clinical",

      TRUE ~
        "unclassified"
    )
  )


############################################################
## 9. Inspect classification
############################################################

edge_type_counts <-
  replicated_associations_standardized %>%
  count(
    edge_type,
    name = "n_associations"
  )


print(
  edge_type_counts,
  n = Inf
)


unclassified_associations <-
  replicated_associations_standardized %>%
  filter(
    edge_type ==
      "unclassified"
  )


if (nrow(unclassified_associations) > 0) {

  warning(
    nrow(unclassified_associations),
    " rows could not be classified. ",
    "See unclassified_replicated_associations.csv."
  )
}


############################################################
## 10. Prepare microbial feature–metabolite edges
############################################################

microbe_metabolite_edges <-
  replicated_associations_standardized %>%
  filter(
    edge_type ==
      "microbe_metabolite"
  ) %>%
  transmute(
    feature_type,
    feature,
    metabolite,

    joint_beta_microbe_metabolite =
      joint_beta,

    joint_p_microbe_metabolite =
      joint_p_value,

    joint_q_microbe_metabolite =
      joint_q_value,

    delta_beta_microbe_metabolite =
      delta_beta,

    delta_p_microbe_metabolite =
      delta_p_value,

    delta_q_microbe_metabolite =
      delta_q_value,

    joint_n_microbe_metabolite =
      joint_n_observations,

    delta_n_microbe_metabolite =
      delta_n_observations
  )


check_duplicate_edges(
  data =
    microbe_metabolite_edges,

  key_columns = c(
    "feature_type",
    "feature",
    "metabolite"
  ),

  data_name =
    "Microbial feature–metabolite edge table"
)


############################################################
## 11. Prepare microbial feature–clinical trait edges
############################################################

microbe_clinical_edges <-
  replicated_associations_standardized %>%
  filter(
    edge_type ==
      "microbe_clinical"
  ) %>%
  transmute(
    feature_type,
    feature,
    clinical_trait,

    joint_beta_microbe_clinical =
      joint_beta,

    joint_p_microbe_clinical =
      joint_p_value,

    joint_q_microbe_clinical =
      joint_q_value,

    delta_beta_microbe_clinical =
      delta_beta,

    delta_p_microbe_clinical =
      delta_p_value,

    delta_q_microbe_clinical =
      delta_q_value,

    joint_n_microbe_clinical =
      joint_n_observations,

    delta_n_microbe_clinical =
      delta_n_observations
  )


check_duplicate_edges(
  data =
    microbe_clinical_edges,

  key_columns = c(
    "feature_type",
    "feature",
    "clinical_trait"
  ),

  data_name =
    "Microbial feature–clinical trait edge table"
)


############################################################
## 12. Prepare metabolite–clinical trait edges
############################################################

metabolite_clinical_edges <-
  replicated_associations_standardized %>%
  filter(
    edge_type ==
      "metabolite_clinical"
  ) %>%
  transmute(
    metabolite,
    clinical_trait,

    joint_beta_metabolite_clinical =
      joint_beta,

    joint_p_metabolite_clinical =
      joint_p_value,

    joint_q_metabolite_clinical =
      joint_q_value,

    delta_beta_metabolite_clinical =
      delta_beta,

    delta_p_metabolite_clinical =
      delta_p_value,

    delta_q_metabolite_clinical =
      delta_q_value,

    joint_n_metabolite_clinical =
      joint_n_observations,

    delta_n_metabolite_clinical =
      delta_n_observations
  )


check_duplicate_edges(
  data =
    metabolite_clinical_edges,

  key_columns = c(
    "metabolite",
    "clinical_trait"
  ),

  data_name =
    "Metabolite–clinical trait edge table"
)


message(
  "Microbial feature–metabolite edges: ",
  nrow(microbe_metabolite_edges)
)


message(
  "Microbial feature–clinical trait edges: ",
  nrow(microbe_clinical_edges)
)


message(
  "Metabolite–clinical trait edges: ",
  nrow(metabolite_clinical_edges)
)


############################################################
## 13. Identify complete cross-association triangles
##
## No directional-coherence condition is imposed.
############################################################

cross_association_triangles <-
  microbe_metabolite_edges %>%

  # Match microbial features that are also associated with
  # clinical traits
  inner_join(
    microbe_clinical_edges,

    by = c(
      "feature_type",
      "feature"
    ),

    relationship = "many-to-many"
  ) %>%

  # Require the same metabolite to be associated with the
  # same clinical trait
  inner_join(
    metabolite_clinical_edges,

    by = c(
      "metabolite",
      "clinical_trait"
    ),

    relationship = "many-to-many"
  ) %>%

  distinct(
    feature_type,
    feature,
    metabolite,
    clinical_trait,
    .keep_all = TRUE
  ) %>%

  mutate(
    triangle_id = paste(
      feature_type,
      feature,
      metabolite,
      clinical_trait,
      sep = " | "
    ),

    .before = 1
  )


############################################################
## 14. Check for duplicated triangles
############################################################

duplicated_triangles <-
  cross_association_triangles %>%
  count(
    feature_type,
    feature,
    metabolite,
    clinical_trait,
    name = "n_rows"
  ) %>%
  filter(
    n_rows > 1
  )


if (nrow(duplicated_triangles) > 0) {

  print(
    duplicated_triangles,
    n = 20
  )

  stop(
    "Duplicated cross-association triangles were detected."
  )
}


############################################################
## 15. Add descriptive triangle-level statistics
##
## These statistics are only used for ranking.
## They do not impose a directional criterion.
############################################################

cross_association_triangles <-
  cross_association_triangles %>%
  mutate(
    maximum_joint_q_value = pmax(
      joint_q_microbe_metabolite,
      joint_q_microbe_clinical,
      joint_q_metabolite_clinical,
      na.rm = TRUE
    ),

    maximum_delta_p_value = pmax(
      delta_p_microbe_metabolite,
      delta_p_microbe_clinical,
      delta_p_metabolite_clinical,
      na.rm = TRUE
    ),

    minimum_joint_q_value = pmin(
      joint_q_microbe_metabolite,
      joint_q_microbe_clinical,
      joint_q_metabolite_clinical,
      na.rm = TRUE
    ),

    minimum_delta_p_value = pmin(
      delta_p_microbe_metabolite,
      delta_p_microbe_clinical,
      delta_p_metabolite_clinical,
      na.rm = TRUE
    ),

    mean_absolute_joint_beta = rowMeans(
      cbind(
        abs(
          joint_beta_microbe_metabolite
        ),

        abs(
          joint_beta_microbe_clinical
        ),

        abs(
          joint_beta_metabolite_clinical
        )
      ),
      na.rm = TRUE
    ),

    mean_absolute_delta_beta = rowMeans(
      cbind(
        abs(
          delta_beta_microbe_metabolite
        ),

        abs(
          delta_beta_microbe_clinical
        ),

        abs(
          delta_beta_metabolite_clinical
        )
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(
    maximum_delta_p_value,
    maximum_joint_q_value,
    clinical_trait,
    feature_type,
    feature,
    metabolite
  )


############################################################
## 16. Extract cross-associated microbial features
############################################################

cross_associated_microbial_features <-
  cross_association_triangles %>%
  group_by(
    feature_type,
    feature
  ) %>%
  summarise(
    n_triangles =
      n(),

    n_metabolites =
      n_distinct(
        metabolite
      ),

    n_clinical_traits =
      n_distinct(
        clinical_trait
      ),

    best_maximum_joint_q =
      min(
        maximum_joint_q_value,
        na.rm = TRUE
      ),

    best_maximum_delta_p =
      min(
        maximum_delta_p_value,
        na.rm = TRUE
      ),

    .groups = "drop"
  ) %>%
  arrange(
    desc(n_triangles),
    best_maximum_delta_p
  )


############################################################
## 17. Extract cross-associated plasma metabolites
############################################################

cross_associated_plasma_metabolites <-
  cross_association_triangles %>%
  group_by(
    metabolite
  ) %>%
  summarise(
    n_triangles =
      n(),

    n_microbial_features =
      n_distinct(
        paste(
          feature_type,
          feature,
          sep = " | "
        )
      ),

    n_clinical_traits =
      n_distinct(
        clinical_trait
      ),

    best_maximum_joint_q =
      min(
        maximum_joint_q_value,
        na.rm = TRUE
      ),

    best_maximum_delta_p =
      min(
        maximum_delta_p_value,
        na.rm = TRUE
      ),

    .groups = "drop"
  ) %>%
  arrange(
    desc(n_triangles),
    best_maximum_delta_p
  )


############################################################
## 18. Extract cross-associated clinical traits
############################################################

cross_associated_clinical_traits <-
  cross_association_triangles %>%
  group_by(
    clinical_trait
  ) %>%
  summarise(
    n_triangles =
      n(),

    n_microbial_features =
      n_distinct(
        paste(
          feature_type,
          feature,
          sep = " | "
        )
      ),

    n_metabolites =
      n_distinct(
        metabolite
      ),

    best_maximum_joint_q =
      min(
        maximum_joint_q_value,
        na.rm = TRUE
      ),

    best_maximum_delta_p =
      min(
        maximum_delta_p_value,
        na.rm = TRUE
      ),

    .groups = "drop"
  ) %>%
  arrange(
    desc(n_triangles),
    best_maximum_delta_p
  )


############################################################
## 19. Summary by clinical trait and feature type
############################################################

cross_association_summary_by_trait_type <-
  cross_association_triangles %>%
  group_by(
    clinical_trait,
    feature_type
  ) %>%
  summarise(
    n_triangles =
      n(),

    n_microbial_features =
      n_distinct(
        feature
      ),

    n_metabolites =
      n_distinct(
        metabolite
      ),

    .groups = "drop"
  ) %>%
  arrange(
    desc(n_triangles)
  )


############################################################
## 20. Overall summary
############################################################

cross_association_summary <- tibble(
  n_input_replicated_associations =
    nrow(
      replicated_associations_standardized
    ),

  n_classified_replicated_associations =
    sum(
      replicated_associations_standardized$edge_type !=
        "unclassified"
    ),

  n_microbe_metabolite_edges =
    nrow(
      microbe_metabolite_edges
    ),

  n_microbe_clinical_edges =
    nrow(
      microbe_clinical_edges
    ),

  n_metabolite_clinical_edges =
    nrow(
      metabolite_clinical_edges
    ),

  n_cross_association_triangles =
    nrow(
      cross_association_triangles
    ),

  n_cross_associated_microbial_features =
    n_distinct(
      cross_association_triangles$feature_type,
      cross_association_triangles$feature
    ),

  n_cross_associated_metabolites =
    n_distinct(
      cross_association_triangles$metabolite
    ),

  n_cross_associated_clinical_traits =
    n_distinct(
      cross_association_triangles$clinical_trait
    )
)


############################################################
## 21. Create network node table
############################################################

cross_association_nodes <-
  bind_rows(
    cross_association_triangles %>%
      distinct(
        feature_type,
        feature
      ) %>%
      transmute(
        node =
          feature,

        node_type =
          feature_type
      ),

    cross_association_triangles %>%
      distinct(
        metabolite
      ) %>%
      transmute(
        node =
          metabolite,

        node_type =
          "plasma_metabolite"
      ),

    cross_association_triangles %>%
      distinct(
        clinical_trait
      ) %>%
      transmute(
        node =
          clinical_trait,

        node_type =
          "clinical_trait"
      )
  ) %>%
  distinct(
    node,
    node_type
  )


############################################################
## 22. Create network edge table
############################################################

cross_association_edges <-
  bind_rows(
    cross_association_triangles %>%
      transmute(
        from =
          feature,

        to =
          metabolite,

        from_type =
          feature_type,

        to_type =
          "plasma_metabolite",

        association_type =
          "microbial_feature_metabolite",

        joint_beta =
          joint_beta_microbe_metabolite,

        joint_p_value =
          joint_p_microbe_metabolite,

        joint_q_value =
          joint_q_microbe_metabolite,

        delta_beta =
          delta_beta_microbe_metabolite,

        delta_p_value =
          delta_p_microbe_metabolite,

        delta_q_value =
          delta_q_microbe_metabolite
      ),

    cross_association_triangles %>%
      transmute(
        from =
          feature,

        to =
          clinical_trait,

        from_type =
          feature_type,

        to_type =
          "clinical_trait",

        association_type =
          "microbial_feature_clinical_trait",

        joint_beta =
          joint_beta_microbe_clinical,

        joint_p_value =
          joint_p_microbe_clinical,

        joint_q_value =
          joint_q_microbe_clinical,

        delta_beta =
          delta_beta_microbe_clinical,

        delta_p_value =
          delta_p_microbe_clinical,

        delta_q_value =
          delta_q_microbe_clinical
      ),

    cross_association_triangles %>%
      transmute(
        from =
          metabolite,

        to =
          clinical_trait,

        from_type =
          "plasma_metabolite",

        to_type =
          "clinical_trait",

        association_type =
          "metabolite_clinical_trait",

        joint_beta =
          joint_beta_metabolite_clinical,

        joint_p_value =
          joint_p_metabolite_clinical,

        joint_q_value =
          joint_q_metabolite_clinical,

        delta_beta =
          delta_beta_metabolite_clinical,

        delta_p_value =
          delta_p_metabolite_clinical,

        delta_q_value =
          delta_q_metabolite_clinical
      )
  ) %>%
  distinct(
    from,
    to,
    from_type,
    to_type,
    association_type,
    .keep_all = TRUE
  )


############################################################
## 23. View results
############################################################

print(
  cross_association_summary,
  n = Inf
)


print(
  cross_association_triangles,
  n = 20
)


print(
  cross_associated_microbial_features,
  n = Inf
)


print(
  cross_associated_plasma_metabolites,
  n = Inf
)


print(
  cross_associated_clinical_traits,
  n = Inf
)


############################################################
## Figure 4d: Bidirectional mediation analysis using cross-associated
## microbial feature–metabolite–clinical trait triangles
##
## Forward direction:
##   Microbial feature -> metabolite -> clinical trait
##
## Inverse direction:
##   Microbial feature -> clinical trait -> metabolite
##
## Joint datasets:
##   meta_joint
##   bac_joint
##   path_joint
##   metab_joint
##
## Covariates:
##   Study_center + Sex + Age + BMI + HDI +
##   LifestyleScore + ALT + AST + hsCRP
##
## Random effect:
##   (1 | Timepoint)
##
## Primary selection:
##   Forward ACME BH q < 0.10
##   Inverse ACME BH q >= 0.10
############################################################


############################################################
## 1. Load packages
############################################################

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(readr)
library(lme4)
library(mediation)


############################################################
## 2. Analysis settings
############################################################

continuous_covariates <- c(
  "Age",
  "BMI",
  "bac_cell_count",
  "LifestyleScore",
  "total_reads",
  "ALT",
  "AST",
  "hsCRP"
)


# Categorical covariates
categorical_covariates <- c(
  "Study_center",
  "Sex"
)


# Random-effect variable
random_effect_variable <- "SubjectID"


# Mediation simulation settings
number_of_simulations <- 2000

random_seed <- 20260801


# The microbial predictor is transformed and standardized.
# Therefore, this estimates mediation for a one-SD increase
# from 0 to 1 in the transformed microbial feature.
control_value <- 0
treat_value <- 1


# Minimum complete observations for one triangle
minimum_complete_observations <- 50


# FDR threshold
fdr_threshold <- 0.10


############################################################
## 2.1 Input cross-association triangle file
############################################################

triangle_file_candidates <- c(
  file.path(
    "Outputs",
    "Post_analysis_outputs",
    "replicated_cross_association_triangles",
    "cross_association_triangles.csv"
  ),

  file.path(
    "Outputs",
    "Post_analysis_outputs",
    "replicated_cross_associated_features",
    "cross_association_triangles_all.csv"
  ),

  "cross_association_triangles.csv"
)


############################################################
## 2.2 Output directory
############################################################

output_directory <- file.path(
  "Outputs",
  "Mediation_analysis_outputs",
  "bidirectional_mediation_cross_associated_features"
)


dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)


############################################################
## 3. Helper functions
############################################################

############################################################
## 3.1 Convert a variable safely to numeric
############################################################

to_numeric_clean <- function(x) {

  x_numeric <- suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )

  # Convert predefined missing-value code to NA
  x_numeric[
    is.finite(x_numeric) &
      x_numeric == -999
  ] <- NA_real_

  x_numeric
}


############################################################
## 3.2 Clean character variables
############################################################

clean_text <- function(x) {

  x <- trimws(
    as.character(x)
  )

  x[
    is.na(x) |
      x == "" |
      x == "NA" |
      x == "NULL"
  ] <- NA_character_

  x
}


############################################################
## 3.3 Empirical normal quantile transformation
############################################################

empirical_normal_quantile_transform <- function(x) {

  x_numeric <- to_numeric_clean(x)

  transformed <- rep(
    NA_real_,
    length(x_numeric)
  )

  valid <- is.finite(
    x_numeric
  )

  n_valid <- sum(
    valid
  )


  if (n_valid < 2) {
    return(transformed)
  }


  valid_values <- x_numeric[
    valid
  ]


  if (
    length(
      unique(valid_values)
    ) < 2
  ) {
    return(transformed)
  }


  ranks <- rank(
    valid_values,
    ties.method = "average"
  )


  normal_scores <- qnorm(
    (ranks - 0.5) /
      n_valid
  )


  score_sd <- sd(
    normal_scores,
    na.rm = TRUE
  )


  if (
    !is.finite(score_sd) ||
      score_sd == 0
  ) {
    return(transformed)
  }


  # Standardize to mean 0 and SD 1
  normal_scores <- as.numeric(
    scale(normal_scores)
  )


  transformed[
    valid
  ] <- normal_scores


  transformed
}


############################################################
## 3.4 Normalize microbial feature type
############################################################

normalize_feature_type <- function(x) {

  x_lower <- tolower(
    clean_text(x)
  )


  case_when(
    grepl(
      "bacter|species|tax",
      x_lower
    ) ~
      "bacterium",

    grepl(
      "pathway|path",
      x_lower
    ) ~
      "pathway",

    TRUE ~
      NA_character_
  )
}


############################################################
## 3.5 Check required columns
############################################################

check_required_columns <- function(
    data,
    required_columns,
    data_name) {

  missing_columns <- setdiff(
    required_columns,
    colnames(data)
  )


  if (
    length(missing_columns) > 0
  ) {
    stop(
      "The following columns are missing from ",
      data_name,
      ": ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }
}


############################################################
## 3.6 Align one joint omics matrix with meta_joint
############################################################

align_joint_matrix_to_metadata <- function(
    omics_data,
    metadata,
    data_name) {

  omics_data <- as.data.frame(
    omics_data,
    check.names = FALSE
  )

  metadata <- as.data.frame(
    metadata,
    check.names = FALSE
  )


  ##########################################################
  ## Try SampleID column
  ##########################################################

  if (
    "SampleID" %in%
      colnames(omics_data) &&
      "SampleID" %in%
      colnames(metadata)
  ) {

    omics_ids <- as.character(
      omics_data$SampleID
    )

    metadata_ids <- as.character(
      metadata$SampleID
    )


    if (
      anyDuplicated(omics_ids) > 0 ||
        anyDuplicated(metadata_ids) > 0
    ) {
      stop(
        "Duplicated SampleID values were detected while ",
        "aligning ",
        data_name,
        "."
      )
    }


    row_match <- match(
      metadata_ids,
      omics_ids
    )


    if (anyNA(row_match)) {
      stop(
        "Some SampleID values in meta_joint were not found ",
        "in ",
        data_name,
        "."
      )
    }


    omics_data <- omics_data[
      row_match,
      ,
      drop = FALSE
    ]


    message(
      data_name,
      " was aligned with meta_joint using SampleID."
    )

  } else {

    ########################################################
    ## Try SubjectID + Timepoint
    ########################################################

    joint_key_columns <- c(
      "SubjectID",
      "Timepoint"
    )


    if (
      all(
        joint_key_columns %in%
          colnames(omics_data)
      ) &&
        all(
          joint_key_columns %in%
            colnames(metadata)
        )
    ) {

      omics_key <- paste(
        omics_data$SubjectID,
        omics_data$Timepoint,
        sep = "___"
      )


      metadata_key <- paste(
        metadata$SubjectID,
        metadata$Timepoint,
        sep = "___"
      )


      if (
        anyDuplicated(omics_key) > 0 ||
          anyDuplicated(metadata_key) > 0
      ) {
        stop(
          "Duplicated SubjectID–Timepoint combinations were ",
          "detected while aligning ",
          data_name,
          "."
        )
      }


      row_match <- match(
        metadata_key,
        omics_key
      )


      if (anyNA(row_match)) {
        stop(
          "Some SubjectID–Timepoint combinations from ",
          "meta_joint were not found in ",
          data_name,
          "."
        )
      }


      omics_data <- omics_data[
        row_match,
        ,
        drop = FALSE
      ]


      message(
        data_name,
        " was aligned using SubjectID and Timepoint."
      )

    } else {

      ######################################################
      ## Try informative row names
      ######################################################

      omics_rownames <- rownames(
        omics_data
      )


      default_rownames <- identical(
        omics_rownames,
        as.character(
          seq_len(
            nrow(omics_data)
          )
        )
      )


      aligned_by_rownames <- FALSE


      if (
        !is.null(omics_rownames) &&
          !default_rownames &&
          "SampleID" %in%
            colnames(metadata)
      ) {

        metadata_ids <- as.character(
          metadata$SampleID
        )


        if (
          length(unique(metadata_ids)) ==
            length(metadata_ids) &&
            setequal(
              metadata_ids,
              omics_rownames
            )
        ) {

          omics_data <- omics_data[
            match(
              metadata_ids,
              omics_rownames
            ),
            ,
            drop = FALSE
          ]


          aligned_by_rownames <- TRUE


          message(
            data_name,
            " was aligned using row names and SampleID."
          )
        }
      }


      ######################################################
      ## Otherwise require identical row numbers
      ######################################################

      if (!aligned_by_rownames) {

        if (
          nrow(omics_data) !=
            nrow(metadata)
        ) {
          stop(
            data_name,
            " and meta_joint contain different row numbers: ",
            nrow(omics_data),
            " versus ",
            nrow(metadata),
            "."
          )
        }


        message(
          "No explicit sample identifiers were available in ",
          data_name,
          ". Assuming that its rows are already aligned ",
          "with meta_joint."
        )
      }
    }
  }


  ##########################################################
  ## Remove identifier columns from the omics matrix
  ##########################################################

  possible_identifier_columns <- c(
    "SampleID",
    "SubjectID",
    "Timepoint",
    "Sequencingid",
    "SequencingID"
  )


  identifier_columns <- intersect(
    possible_identifier_columns,
    colnames(omics_data)
  )


  if (
    length(identifier_columns) > 0
  ) {

    omics_data <- omics_data %>%
      dplyr::select(
        -all_of(
          identifier_columns
        )
      )
  }


  if (
    anyDuplicated(
      colnames(omics_data)
    ) > 0
  ) {
    stop(
      "Duplicated feature names were detected in ",
      data_name,
      "."
    )
  }


  omics_data
}


############################################################
## 3.7 Extract one fixed-effect coefficient
############################################################

extract_model_coefficient <- function(
    fitted_model,
    coefficient_name) {

  coefficient_table <- coef(
    summary(
      fitted_model
    )
  )


  if (
    !coefficient_name %in%
      rownames(coefficient_table)
  ) {
    return(
      c(
        beta = NA_real_,
        standard_error = NA_real_
      )
    )
  }


  c(
    beta =
      coefficient_table[
        coefficient_name,
        "Estimate"
      ],

    standard_error =
      coefficient_table[
        coefficient_name,
        "Std. Error"
      ]
  )
}


############################################################
## 3.8 Safely extract mediation results
############################################################

extract_mediate_results <- function(
    mediation_object,
    prefix) {

  get_scalar <- function(name) {

    value <- mediation_object[[name]]


    if (
      is.null(value) ||
        length(value) == 0
    ) {
      return(NA_real_)
    }


    as.numeric(value[1])
  }


  get_ci_lower <- function(name) {

    value <- mediation_object[[name]]


    if (
      is.null(value) ||
        length(value) < 2
    ) {
      return(NA_real_)
    }


    as.numeric(value[1])
  }


  get_ci_upper <- function(name) {

    value <- mediation_object[[name]]


    if (
      is.null(value) ||
        length(value) < 2
    ) {
      return(NA_real_)
    }


    as.numeric(value[2])
  }


  output <- tibble(
    acme =
      get_scalar("d.avg"),

    acme_ci_lower =
      get_ci_lower("d.avg.ci"),

    acme_ci_upper =
      get_ci_upper("d.avg.ci"),

    acme_p_value =
      get_scalar("d.avg.p"),

    ade =
      get_scalar("z.avg"),

    ade_ci_lower =
      get_ci_lower("z.avg.ci"),

    ade_ci_upper =
      get_ci_upper("z.avg.ci"),

    ade_p_value =
      get_scalar("z.avg.p"),

    total_effect =
      get_scalar("tau.coef"),

    total_effect_ci_lower =
      get_ci_lower("tau.ci"),

    total_effect_ci_upper =
      get_ci_upper("tau.ci"),

    total_effect_p_value =
      get_scalar("tau.p"),

    proportion_mediated =
      get_scalar("n.avg"),

    proportion_mediated_ci_lower =
      get_ci_lower("n.avg.ci"),

    proportion_mediated_ci_upper =
      get_ci_upper("n.avg.ci"),

    proportion_mediated_p_value =
      get_scalar("n.avg.p")
  )


  colnames(output) <- paste0(
    prefix,
    "_",
    colnames(output)
  )


  output
}


############################################################
## 3.9 Create an empty mediation result
############################################################

create_empty_mediation_result <- function(
    n_complete,
    n_timepoints,
    error_message) {

  tibble(
    n_complete =
      n_complete,

    n_timepoints =
      n_timepoints,

    forward_a_path_beta =
      NA_real_,

    forward_a_path_se =
      NA_real_,

    forward_b_path_beta =
      NA_real_,

    forward_b_path_se =
      NA_real_,

    forward_direct_x_beta =
      NA_real_,

    forward_direct_x_se =
      NA_real_,

    inverse_a_path_beta =
      NA_real_,

    inverse_a_path_se =
      NA_real_,

    inverse_b_path_beta =
      NA_real_,

    inverse_b_path_se =
      NA_real_,

    inverse_direct_x_beta =
      NA_real_,

    inverse_direct_x_se =
      NA_real_,

    forward_mediator_model_singular =
      NA,

    forward_outcome_model_singular =
      NA,

    inverse_mediator_model_singular =
      NA,

    inverse_outcome_model_singular =
      NA,

    forward_acme =
      NA_real_,

    forward_acme_ci_lower =
      NA_real_,

    forward_acme_ci_upper =
      NA_real_,

    forward_acme_p_value =
      NA_real_,

    forward_ade =
      NA_real_,

    forward_ade_ci_lower =
      NA_real_,

    forward_ade_ci_upper =
      NA_real_,

    forward_ade_p_value =
      NA_real_,

    forward_total_effect =
      NA_real_,

    forward_total_effect_ci_lower =
      NA_real_,

    forward_total_effect_ci_upper =
      NA_real_,

    forward_total_effect_p_value =
      NA_real_,

    forward_proportion_mediated =
      NA_real_,

    forward_proportion_mediated_ci_lower =
      NA_real_,

    forward_proportion_mediated_ci_upper =
      NA_real_,

    forward_proportion_mediated_p_value =
      NA_real_,

    inverse_acme =
      NA_real_,

    inverse_acme_ci_lower =
      NA_real_,

    inverse_acme_ci_upper =
      NA_real_,

    inverse_acme_p_value =
      NA_real_,

    inverse_ade =
      NA_real_,

    inverse_ade_ci_lower =
      NA_real_,

    inverse_ade_ci_upper =
      NA_real_,

    inverse_ade_p_value =
      NA_real_,

    inverse_total_effect =
      NA_real_,

    inverse_total_effect_ci_lower =
      NA_real_,

    inverse_total_effect_ci_upper =
      NA_real_,

    inverse_total_effect_p_value =
      NA_real_,

    inverse_proportion_mediated =
      NA_real_,

    inverse_proportion_mediated_ci_lower =
      NA_real_,

    inverse_proportion_mediated_ci_upper =
      NA_real_,

    inverse_proportion_mediated_p_value =
      NA_real_,

    error =
      error_message
  )
}


############################################################
## 4. Load the cross-associated triangles
############################################################

if (
  exists(
    "cross_association_triangles",
    inherits = TRUE
  )
) {

  mediation_triangles <- get(
    "cross_association_triangles",
    inherits = TRUE
  )


  message(
    "Using the existing R object: cross_association_triangles"
  )

} else {

  existing_triangle_files <-
    triangle_file_candidates[
      file.exists(
        triangle_file_candidates
      )
    ]


  if (
    length(existing_triangle_files) == 0
  ) {
    stop(
      "No cross-association triangle object or CSV file was found.\n",
      "Checked:\n",
      paste(
        triangle_file_candidates,
        collapse = "\n"
      )
    )
  }


  triangle_file <- existing_triangle_files[1]


  mediation_triangles <- readr::read_csv(
    triangle_file,
    show_col_types = FALSE,
    name_repair = "minimal"
  )


  message(
    "Reading cross-associated triangles from: ",
    triangle_file
  )
}


mediation_triangles <- as.data.frame(
  mediation_triangles,
  check.names = FALSE
)


############################################################
## 5. Standardize triangle identifiers
############################################################

# Accept either clinical_trait or outcome as the phenotype
# column name.
if (
  !"clinical_trait" %in%
    colnames(mediation_triangles) &&
    "outcome" %in%
      colnames(mediation_triangles)
) {

  mediation_triangles <- mediation_triangles %>%
    rename(
      clinical_trait =
        outcome
    )
}


check_required_columns(
  data =
    mediation_triangles,

  required_columns = c(
    "feature_type",
    "feature",
    "metabolite",
    "clinical_trait"
  ),

  data_name =
    "cross-association triangle table"
)


mediation_triangles <- mediation_triangles %>%
  transmute(
    feature_type =
      normalize_feature_type(
        feature_type
      ),

    feature =
      clean_text(feature),

    metabolite =
      clean_text(metabolite),

    clinical_trait =
      clean_text(clinical_trait)
  ) %>%
  filter(
    !is.na(feature_type),
    !is.na(feature),
    !is.na(metabolite),
    !is.na(clinical_trait)
  ) %>%
  distinct(
    feature_type,
    feature,
    metabolite,
    clinical_trait
  ) %>%
  mutate(
    triangle_id = paste(
      feature_type,
      feature,
      metabolite,
      clinical_trait,
      sep = " | "
    ),

    triangle_number =
      row_number(),

    .before = 1
  )


if (
  nrow(mediation_triangles) == 0
) {
  stop(
    "No valid cross-association triangles were identified."
  )
}


message(
  "Number of unique cross-associated triangles: ",
  nrow(mediation_triangles)
)


############################################################
## 6. Check the joint input datasets
############################################################

required_joint_objects <- c(
  "meta_joint",
  "bac_joint",
  "path_joint",
  "metab_joint"
)


missing_joint_objects <- required_joint_objects[
  !vapply(
    required_joint_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]


if (
  length(missing_joint_objects) > 0
) {
  stop(
    "The following joint datasets were not found: ",
    paste(
      missing_joint_objects,
      collapse = ", "
    )
  )
}


meta_joint <- as.data.frame(
  meta_joint,
  check.names = FALSE
)


############################################################
## 7. Check required metadata variables
############################################################

required_metadata_variables <- c(
  random_effect_variable,
  continuous_covariates,
  categorical_covariates,
  unique(
    mediation_triangles$clinical_trait
  )
)


missing_metadata_variables <- setdiff(
  required_metadata_variables,
  colnames(meta_joint)
)


if (
  length(missing_metadata_variables) > 0
) {
  stop(
    "The following variables are missing from meta_joint: ",
    paste(
      missing_metadata_variables,
      collapse = ", "
    )
  )
}


############################################################
## 8. Align joint omics matrices with meta_joint
############################################################

bac_joint_aligned <- align_joint_matrix_to_metadata(
  omics_data =
    bac_joint,

  metadata =
    meta_joint,

  data_name =
    "bac_joint"
)


path_joint_aligned <- align_joint_matrix_to_metadata(
  omics_data =
    path_joint,

  metadata =
    meta_joint,

  data_name =
    "path_joint"
)


metab_joint_aligned <- align_joint_matrix_to_metadata(
  omics_data =
    metab_joint,

  metadata =
    meta_joint,

  data_name =
    "metab_joint"
)


############################################################
## 9. Check common row numbers
############################################################

joint_row_numbers <- c(
  meta_joint =
    nrow(meta_joint),

  bac_joint =
    nrow(bac_joint_aligned),

  path_joint =
    nrow(path_joint_aligned),

  metab_joint =
    nrow(metab_joint_aligned)
)


if (
  length(
    unique(joint_row_numbers)
  ) != 1
) {
  stop(
    "The aligned joint datasets contain different row numbers:\n",
    paste(
      names(joint_row_numbers),
      joint_row_numbers,
      sep = " = ",
      collapse = "; "
    )
  )
}


############################################################
## 10. Identify features required for mediation
############################################################

selected_bacterial_features <-
  mediation_triangles %>%
  filter(
    feature_type ==
      "bacterium"
  ) %>%
  pull(
    feature
  ) %>%
  unique()


selected_pathway_features <-
  mediation_triangles %>%
  filter(
    feature_type ==
      "pathway"
  ) %>%
  pull(
    feature
  ) %>%
  unique()


selected_metabolites <-
  unique(
    mediation_triangles$metabolite
  )


selected_clinical_traits <-
  unique(
    mediation_triangles$clinical_trait
  )


############################################################
## 11. Check that selected variables exist
############################################################

missing_bacterial_features <- setdiff(
  selected_bacterial_features,
  colnames(bac_joint_aligned)
)


missing_pathway_features <- setdiff(
  selected_pathway_features,
  colnames(path_joint_aligned)
)


missing_metabolites <- setdiff(
  selected_metabolites,
  colnames(metab_joint_aligned)
)


if (
  length(missing_bacterial_features) > 0
) {
  stop(
    "The following bacterial features are missing from bac_joint: ",
    paste(
      missing_bacterial_features,
      collapse = ", "
    )
  )
}


if (
  length(missing_pathway_features) > 0
) {
  stop(
    "The following pathway features are missing from path_joint: ",
    paste(
      missing_pathway_features,
      collapse = ", "
    )
  )
}


if (
  length(missing_metabolites) > 0
) {
  stop(
    "The following metabolites are missing from metab_joint: ",
    paste(
      missing_metabolites,
      collapse = ", "
    )
  )
}


############################################################
## 12. Transform selected microbial features
############################################################

if (
  length(selected_bacterial_features) > 0
) {

  bac_joint_selected_transformed <-
    bac_joint_aligned %>%
    dplyr::select(
      all_of(
        selected_bacterial_features
      )
    ) %>%
    mutate(
      across(
        everything(),
        empirical_normal_quantile_transform
      )
    )

} else {

  bac_joint_selected_transformed <- tibble()
}


if (
  length(selected_pathway_features) > 0
) {

  path_joint_selected_transformed <-
    path_joint_aligned %>%
    dplyr::select(
      all_of(
        selected_pathway_features
      )
    ) %>%
    mutate(
      across(
        everything(),
        empirical_normal_quantile_transform
      )
    )

} else {

  path_joint_selected_transformed <- tibble()
}


############################################################
## 13. Transform selected metabolites
############################################################

metab_joint_selected_transformed <-
  metab_joint_aligned %>%
  dplyr::select(
    all_of(
      selected_metabolites
    )
  ) %>%
  mutate(
    across(
      everything(),
      empirical_normal_quantile_transform
    )
  )


############################################################
## 14. Transform selected clinical traits
############################################################

clinical_traits_transformed <-
  meta_joint %>%
  transmute(
    across(
      all_of(
        selected_clinical_traits
      ),
      empirical_normal_quantile_transform
    )
  )


############################################################
## 15. Prepare and transform covariates
############################################################

joint_covariate_data <- meta_joint %>%
  transmute(
    Timepoint =
      factor(
        .data[[random_effect_variable]]
      ),

    Study_center =
      factor(
        Study_center
      ),

    Sex =
      factor(
        Sex
      ),

    Age =
      empirical_normal_quantile_transform(
        Age
      ),

    BMI =
      empirical_normal_quantile_transform(
        BMI
      ),

    HDI =
      empirical_normal_quantile_transform(
        HDI
      ),

    LifestyleScore =
      empirical_normal_quantile_transform(
        LifestyleScore
      ),

    ALT =
      empirical_normal_quantile_transform(
        ALT
      ),

    AST =
      empirical_normal_quantile_transform(
        AST
      ),

    hsCRP =
      empirical_normal_quantile_transform(
        hsCRP
      )
  )


############################################################
## 16. Define mediation model formulas
############################################################

# Forward mediator model:
# metabolite ~ microbial feature + covariates + random effect
forward_mediator_formula <- stats::as.formula(
  paste(
    "m ~ x +",
    paste(
      c(
        categorical_covariates,
        continuous_covariates
      ),
      collapse = " + "
    ),
    "+ (1 | Timepoint)"
  )
)


# Forward outcome model:
# clinical trait ~ microbial feature + metabolite +
# covariates + random effect
forward_outcome_formula <- stats::as.formula(
  paste(
    "y ~ x + m +",
    paste(
      c(
        categorical_covariates,
        continuous_covariates
      ),
      collapse = " + "
    ),
    "+ (1 | Timepoint)"
  )
)


# Inverse mediator model:
# clinical trait ~ microbial feature + covariates +
# random effect
inverse_mediator_formula <- stats::as.formula(
  paste(
    "y ~ x +",
    paste(
      c(
        categorical_covariates,
        continuous_covariates
      ),
      collapse = " + "
    ),
    "+ (1 | Timepoint)"
  )
)


# Inverse outcome model:
# metabolite ~ microbial feature + clinical trait +
# covariates + random effect
inverse_outcome_formula <- stats::as.formula(
  paste(
    "m ~ x + y +",
    paste(
      c(
        categorical_covariates,
        continuous_covariates
      ),
      collapse = " + "
    ),
    "+ (1 | Timepoint)"
  )
)


message(
  "Forward mediator model: ",
  deparse(
    forward_mediator_formula
  )
)


message(
  "Forward outcome model: ",
  deparse(
    forward_outcome_formula
  )
)


message(
  "Inverse mediator model: ",
  deparse(
    inverse_mediator_formula
  )
)


message(
  "Inverse outcome model: ",
  deparse(
    inverse_outcome_formula
  )
)


############################################################
## 17. Fit mediation for one cross-associated triangle
############################################################

fit_one_bidirectional_mediation <- function(
    triangle_number,
    triangle_id,
    feature_type,
    feature,
    metabolite,
    clinical_trait) {

  ##########################################################
  ## 17.1 Retrieve the transformed microbial feature
  ##########################################################

  if (
    feature_type ==
      "bacterium"
  ) {

    x_values <-
      bac_joint_selected_transformed[[feature]]

  } else if (
    feature_type ==
      "pathway"
  ) {

    x_values <-
      path_joint_selected_transformed[[feature]]

  } else {

    return(
      bind_cols(
        tibble(
          triangle_number =
            triangle_number,

          triangle_id =
            triangle_id,

          feature_type =
            feature_type,

          feature =
            feature,

          metabolite =
            metabolite,

          clinical_trait =
            clinical_trait
        ),

        create_empty_mediation_result(
          n_complete =
            0,

          n_timepoints =
            0,

          error_message =
            "Unknown microbial feature type"
        )
      )
    )
  }


  ##########################################################
  ## 17.2 Construct model data
  ##########################################################

  model_data <- tibble(
    x =
      as.numeric(
        x_values
      ),

    m =
      as.numeric(
        metab_joint_selected_transformed[[metabolite]]
      ),

    y =
      as.numeric(
        clinical_traits_transformed[[clinical_trait]]
      )
  ) %>%
    bind_cols(
      joint_covariate_data
    ) %>%
    filter(
      complete.cases(.)
    ) %>%
    droplevels()


  n_complete_current <- nrow(
    model_data
  )


  n_timepoints_current <- nlevels(
    model_data$Timepoint
  )


  base_identifiers <- tibble(
    triangle_number =
      triangle_number,

    triangle_id =
      triangle_id,

    feature_type =
      feature_type,

    feature =
      feature,

    metabolite =
      metabolite,

    clinical_trait =
      clinical_trait
  )


  ##########################################################
  ## 17.3 Data checks
  ##########################################################

  if (
    n_complete_current <
      minimum_complete_observations
  ) {

    return(
      bind_cols(
        base_identifiers,

        create_empty_mediation_result(
          n_complete =
            n_complete_current,

          n_timepoints =
            n_timepoints_current,

          error_message =
            paste0(
              "Fewer than ",
              minimum_complete_observations,
              " complete observations"
            )
        )
      )
    )
  }


  if (
    n_distinct(
      model_data$x
    ) < 2 ||
      !is.finite(
        sd(model_data$x)
      ) ||
      sd(model_data$x) == 0
  ) {

    return(
      bind_cols(
        base_identifiers,

        create_empty_mediation_result(
          n_complete =
            n_complete_current,

          n_timepoints =
            n_timepoints_current,

          error_message =
            "Microbial feature has no variation"
        )
      )
    )
  }


  if (
    n_distinct(
      model_data$m
    ) < 2 ||
      !is.finite(
        sd(model_data$m)
      ) ||
      sd(model_data$m) == 0
  ) {

    return(
      bind_cols(
        base_identifiers,

        create_empty_mediation_result(
          n_complete =
            n_complete_current,

          n_timepoints =
            n_timepoints_current,

          error_message =
            "Metabolite has no variation"
        )
      )
    )
  }


  if (
    n_distinct(
      model_data$y
    ) < 2 ||
      !is.finite(
        sd(model_data$y)
      ) ||
      sd(model_data$y) == 0
  ) {

    return(
      bind_cols(
        base_identifiers,

        create_empty_mediation_result(
          n_complete =
            n_complete_current,

          n_timepoints =
            n_timepoints_current,

          error_message =
            "Clinical trait has no variation"
        )
      )
    )
  }


  if (
    n_timepoints_current < 2
  ) {

    return(
      bind_cols(
        base_identifiers,

        create_empty_mediation_result(
          n_complete =
            n_complete_current,

          n_timepoints =
            n_timepoints_current,

          error_message =
            "Timepoint has fewer than two levels"
        )
      )
    )
  }


  if (
    nlevels(
      model_data$Study_center
    ) < 2
  ) {

    return(
      bind_cols(
        base_identifiers,

        create_empty_mediation_result(
          n_complete =
            n_complete_current,

          n_timepoints =
            n_timepoints_current,

          error_message =
            "Study_center has fewer than two levels"
        )
      )
    )
  }


  if (
    nlevels(
      model_data$Sex
    ) < 2
  ) {

    return(
      bind_cols(
        base_identifiers,

        create_empty_mediation_result(
          n_complete =
            n_complete_current,

          n_timepoints =
            n_timepoints_current,

          error_message =
            "Sex has fewer than two levels"
        )
      )
    )
  }


  invariant_continuous_covariates <-
    continuous_covariates[
      vapply(
        model_data[
          continuous_covariates
        ],
        function(x) {

          length(
            unique(x)
          ) < 2 ||
            !is.finite(
              sd(x)
            ) ||
            sd(x) == 0
        },
        logical(1)
      )
    ]


  if (
    length(
      invariant_continuous_covariates
    ) > 0
  ) {

    return(
      bind_cols(
        base_identifiers,

        create_empty_mediation_result(
          n_complete =
            n_complete_current,

          n_timepoints =
            n_timepoints_current,

          error_message =
            paste0(
              "No variation in covariates: ",
              paste(
                invariant_continuous_covariates,
                collapse = ", "
              )
            )
        )
      )
    )
  }


  ##########################################################
  ## 17.4 Fit all four mixed models
  ##########################################################

  mediation_result <- tryCatch({

    model_control <- lme4::lmerControl(
      optimizer =
        "bobyqa",

      optCtrl = list(
        maxfun = 200000
      )
    )


    forward_mediator_model <- lme4::lmer(
      formula =
        forward_mediator_formula,

      data =
        model_data,

      REML =
        FALSE,

      control =
        model_control
    )


    forward_outcome_model <- lme4::lmer(
      formula =
        forward_outcome_formula,

      data =
        model_data,

      REML =
        FALSE,

      control =
        model_control
    )


    inverse_mediator_model <- lme4::lmer(
      formula =
        inverse_mediator_formula,

      data =
        model_data,

      REML =
        FALSE,

      control =
        model_control
    )


    inverse_outcome_model <- lme4::lmer(
      formula =
        inverse_outcome_formula,

      data =
        model_data,

      REML =
        FALSE,

      control =
        model_control
    )


    ########################################################
    ## 17.5 Perform forward mediation
    ########################################################

    set.seed(
      random_seed +
        triangle_number
    )


    forward_mediation <- mediation::mediate(
      model.m =
        forward_mediator_model,

      model.y =
        forward_outcome_model,

      treat =
        "x",

      mediator =
        "m",

      control.value =
        control_value,

      treat.value =
        treat_value,

      sims =
        number_of_simulations,

      boot =
        FALSE,

      conf.level =
        0.95,

      long =
        FALSE
    )


    ########################################################
    ## 17.6 Perform inverse mediation
    ########################################################

    set.seed(
      random_seed +
        100000 +
        triangle_number
    )


    inverse_mediation <- mediation::mediate(
      model.m =
        inverse_mediator_model,

      model.y =
        inverse_outcome_model,

      treat =
        "x",

      mediator =
        "y",

      control.value =
        control_value,

      treat.value =
        treat_value,

      sims =
        number_of_simulations,

      boot =
        FALSE,

      conf.level =
        0.95,

      long =
        FALSE
    )


    ########################################################
    ## 17.7 Extract fixed-effect path coefficients
    ########################################################

    forward_a <-
      extract_model_coefficient(
        forward_mediator_model,
        "x"
      )


    forward_b <-
      extract_model_coefficient(
        forward_outcome_model,
        "m"
      )


    forward_direct_x <-
      extract_model_coefficient(
        forward_outcome_model,
        "x"
      )


    inverse_a <-
      extract_model_coefficient(
        inverse_mediator_model,
        "x"
      )


    inverse_b <-
      extract_model_coefficient(
        inverse_outcome_model,
        "y"
      )


    inverse_direct_x <-
      extract_model_coefficient(
        inverse_outcome_model,
        "x"
      )


    ########################################################
    ## 17.8 Extract mediation estimates
    ########################################################

    forward_estimates <-
      extract_mediate_results(
        mediation_object =
          forward_mediation,

        prefix =
          "forward"
      )


    inverse_estimates <-
      extract_mediate_results(
        mediation_object =
          inverse_mediation,

        prefix =
          "inverse"
      )


    bind_cols(
      base_identifiers,

      tibble(
        n_complete =
          n_complete_current,

        n_timepoints =
          n_timepoints_current,

        forward_a_path_beta =
          unname(
            forward_a[
              "beta"
            ]
          ),

        forward_a_path_se =
          unname(
            forward_a[
              "standard_error"
            ]
          ),

        forward_b_path_beta =
          unname(
            forward_b[
              "beta"
            ]
          ),

        forward_b_path_se =
          unname(
            forward_b[
              "standard_error"
            ]
          ),

        forward_direct_x_beta =
          unname(
            forward_direct_x[
              "beta"
            ]
          ),

        forward_direct_x_se =
          unname(
            forward_direct_x[
              "standard_error"
            ]
          ),

        inverse_a_path_beta =
          unname(
            inverse_a[
              "beta"
            ]
          ),

        inverse_a_path_se =
          unname(
            inverse_a[
              "standard_error"
            ]
          ),

        inverse_b_path_beta =
          unname(
            inverse_b[
              "beta"
            ]
          ),

        inverse_b_path_se =
          unname(
            inverse_b[
              "standard_error"
            ]
          ),

        inverse_direct_x_beta =
          unname(
            inverse_direct_x[
              "beta"
            ]
          ),

        inverse_direct_x_se =
          unname(
            inverse_direct_x[
              "standard_error"
            ]
          ),

        forward_mediator_model_singular =
          lme4::isSingular(
            forward_mediator_model,
            tol = 1e-4
          ),

        forward_outcome_model_singular =
          lme4::isSingular(
            forward_outcome_model,
            tol = 1e-4
          ),

        inverse_mediator_model_singular =
          lme4::isSingular(
            inverse_mediator_model,
            tol = 1e-4
          ),

        inverse_outcome_model_singular =
          lme4::isSingular(
            inverse_outcome_model,
            tol = 1e-4
          )
      ),

      forward_estimates,
      inverse_estimates,

      tibble(
        error =
          NA_character_
      )
    )

  }, error = function(e) {

    bind_cols(
      base_identifiers,

      create_empty_mediation_result(
        n_complete =
          n_complete_current,

        n_timepoints =
          n_timepoints_current,

        error_message =
          conditionMessage(e)
      )
    )
  })


  mediation_result
}


############################################################
## 18. Run bidirectional mediation for all triangles
############################################################

bidirectional_mediation_results <-
  mediation_triangles %>%
  mutate(
    mediation_result = pmap(
      list(
        triangle_number,
        triangle_id,
        feature_type,
        feature,
        metabolite,
        clinical_trait
      ),

      fit_one_bidirectional_mediation
    )
  ) %>%
  dplyr::select(
    mediation_result
  ) %>%
  unnest(
    mediation_result
  )


############################################################
## 19. Multiple-testing correction
############################################################

bidirectional_mediation_results <-
  bidirectional_mediation_results %>%
  mutate(
    ########################################################
    ## Primary ACME FDR correction
    ########################################################

    forward_acme_q_value =
      p.adjust(
        forward_acme_p_value,
        method = "BH"
      ),

    inverse_acme_q_value =
      p.adjust(
        inverse_acme_p_value,
        method = "BH"
      ),


    ########################################################
    ## Additional FDR corrections
    ########################################################

    forward_ade_q_value =
      p.adjust(
        forward_ade_p_value,
        method = "BH"
      ),

    inverse_ade_q_value =
      p.adjust(
        inverse_ade_p_value,
        method = "BH"
      ),

    forward_total_effect_q_value =
      p.adjust(
        forward_total_effect_p_value,
        method = "BH"
      ),

    inverse_total_effect_q_value =
      p.adjust(
        inverse_total_effect_p_value,
        method = "BH"
      ),

    forward_proportion_mediated_q_value =
      p.adjust(
        forward_proportion_mediated_p_value,
        method = "BH"
      ),

    inverse_proportion_mediated_q_value =
      p.adjust(
        inverse_proportion_mediated_p_value,
        method = "BH"
      )
  )


############################################################
## 20. Define bidirectional mediation status
############################################################

bidirectional_mediation_results <-
  bidirectional_mediation_results %>%
  mutate(
    forward_acme_significant =
      is.na(error) &
      is.finite(
        forward_acme_q_value
      ) &
      forward_acme_q_value <
        fdr_threshold,

    inverse_acme_significant =
      is.na(error) &
      is.finite(
        inverse_acme_q_value
      ) &
      inverse_acme_q_value <
        fdr_threshold,

    inverse_acme_nonsignificant =
      is.na(error) &
      is.finite(
        inverse_acme_q_value
      ) &
      inverse_acme_q_value >=
        fdr_threshold,


    ########################################################
    ## Primary requested selection
    ########################################################

    selected_forward_specific_mediation =
      forward_acme_significant &
      inverse_acme_nonsignificant,


    mediation_classification = case_when(
      !is.na(error) ~
        "Model failed",

      forward_acme_significant &
        inverse_acme_nonsignificant ~
        paste0(
          "Forward significant; inverse non-significant"
        ),

      forward_acme_significant &
        inverse_acme_significant ~
        "Both directions significant",

      !forward_acme_significant &
        inverse_acme_significant ~
        "Inverse significant only",

      !forward_acme_significant &
        inverse_acme_nonsignificant ~
        "Neither direction significant",

      TRUE ~
        "Not classifiable"
    )
  ) %>%
  arrange(
    forward_acme_q_value,
    inverse_acme_q_value,
    forward_acme_p_value
  )


############################################################
## 21. Extract primary selected mediation results
############################################################

selected_forward_specific_mediation <-
  bidirectional_mediation_results %>%
  filter(
    selected_forward_specific_mediation
  ) %>%
  arrange(
    forward_acme_q_value,
    inverse_acme_q_value,
    forward_acme_p_value
  )


############################################################
## 22. Additional result subsets
############################################################

forward_acme_significant_results <-
  bidirectional_mediation_results %>%
  filter(
    forward_acme_significant
  ) %>%
  arrange(
    forward_acme_q_value
  )


inverse_acme_significant_results <-
  bidirectional_mediation_results %>%
  filter(
    inverse_acme_significant
  ) %>%
  arrange(
    inverse_acme_q_value
  )


both_directions_significant <-
  bidirectional_mediation_results %>%
  filter(
    forward_acme_significant,
    inverse_acme_significant
  ) %>%
  arrange(
    forward_acme_q_value,
    inverse_acme_q_value
  )


failed_mediation_models <-
  bidirectional_mediation_results %>%
  filter(
    !is.na(error)
  ) %>%
  dplyr::select(
    triangle_number,
    triangle_id,
    feature_type,
    feature,
    metabolite,
    clinical_trait,
    n_complete,
    n_timepoints,
    error
  )


singular_mediation_models <-
  bidirectional_mediation_results %>%
  filter(
    forward_mediator_model_singular %in% TRUE |
      forward_outcome_model_singular %in% TRUE |
      inverse_mediator_model_singular %in% TRUE |
      inverse_outcome_model_singular %in% TRUE
  )


############################################################
## 23. Create summary table
############################################################

bidirectional_mediation_summary <- tibble(
  n_cross_associated_triangles =
    nrow(
      mediation_triangles
    ),

  n_successfully_analyzed =
    sum(
      is.na(
        bidirectional_mediation_results$error
      )
    ),

  n_failed =
    sum(
      !is.na(
        bidirectional_mediation_results$error
      )
    ),

  n_forward_acme_significant =
    sum(
      bidirectional_mediation_results$
        forward_acme_significant,
      na.rm = TRUE
    ),

  n_inverse_acme_significant =
    sum(
      bidirectional_mediation_results$
        inverse_acme_significant,
      na.rm = TRUE
    ),

  n_both_directions_significant =
    sum(
      bidirectional_mediation_results$
        forward_acme_significant &
        bidirectional_mediation_results$
        inverse_acme_significant,
      na.rm = TRUE
    ),

  n_forward_significant_inverse_nonsignificant =
    sum(
      bidirectional_mediation_results$
        selected_forward_specific_mediation,
      na.rm = TRUE
    ),

  n_with_any_singular_model =
    sum(
      bidirectional_mediation_results$
        forward_mediator_model_singular %in% TRUE |
        bidirectional_mediation_results$
        forward_outcome_model_singular %in% TRUE |
        bidirectional_mediation_results$
        inverse_mediator_model_singular %in% TRUE |
        bidirectional_mediation_results$
        inverse_outcome_model_singular %in% TRUE,
      na.rm = TRUE
    )
)


############################################################
## 24. View results
############################################################

print(
  bidirectional_mediation_summary,
  n = Inf
)


print(
  selected_forward_specific_mediation,
  n = Inf
)


print(
  forward_acme_significant_results,
  n = Inf
)


table(
  bidirectional_mediation_results$
    mediation_classification,
  useNA = "ifany"
)
