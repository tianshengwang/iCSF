# iCSF User Guide

**Citation (manuscript under preparation)**

**Wang T, Sverdrup E, Xu Y, Edwards J, Buse J, Kosorok MR, Stürmer T, Cui Y. POSTER. ((A-172)) (A-172) Iterative Causal Survival Forest: A Novel Subgrouping Algorithm for Survival Data Allowing for Censoring. Abstracts of ISPEs 2025, 41st International Conference, 22-26 August 2025, Washington DC. Pharmacoepidemiol Drug Saf. 2025 Aug;34 Suppl 1:e70186. doi: 10.1002/pds.70186. PMID: 40830742.**

## 1. Introduction

iCSF identifies treatment effect subgroups in right-censored survival data. Subgroup rules use baseline covariates, targeting differences in survival probability (the inverse of cumulative risk difference) or restricted mean survival time (RMST). Outputs include the rules, stability measures, and diagnostic plots.

The workflow is: set up the environment → prepare the data → select covariates → tune the minimum node size → fit iCSF → inspect and save the results. Section 4 provides a step-by-step walkthrough, Section 5 explains the outputs, and Section 6 provides additional details on the algorithm.

### 1.1 Workflow overview

The diagram pairs each analysis step on the left with the corresponding R calls, settings, or outputs on the right. After loading the packages and core functions, prepare the data, choose the analysis settings, select covariates, and tune D2–D5. Pass the four denominators to `iGRFCV()`, called through the alias `iCSFCV()` in the walkthrough.

The main function handles forest fitting, tree selection, rule construction, cross-validation, and final selection. The illustrated tree structure voting applies when `iterationNo > 1`. Inspect the returned rules, stability measures, and diagnostic plots, check subgroup sizes, coverage, and overlap, then save the fitted object. The optional module at the bottom estimates the conditional average treatment effect in differences of RMST or cumulative risk.

<img src = images/iCSF_User_Pipeline_With_Functions_EN.jpeg width=1000>

## 2. Setup

### 2.1 R and package dependencies

Use R version 4.1 or later, subject to the version requirements of the dependencies. The following packages are required:

`caret`, `dplyr`, `ggplot2`, `grf`, `pROC`, `rlist`, `rlang`, `stringr`, `tibble`, `tidyr`, `tidyverse`, `glmnet`, `survival`, and `tidyselect`.

Install the dependencies before loading iCSF. `grf` fits forests, `caret` provides cross-validation utilities, and `ggplot2` produces plots. Section 4.1 also requires `fastDummies` to encode categorical variables.

### 2.2 Load the function files

Place the following function files in a separate source directory and set that directory as the R working directory.

| Purpose | Files |
|---|---|
| Forests and candidate trees | `best_tree_GRF.R`, `get_survival_scores.R`, `iGRF_TREE_build.R` |
| Tree structures and rule extraction | `iGRF_PARENT_node.R`, `iGRF_PRE_majority.R`, `iGRF_MAJORITY_VOTE.R` |
| Subgroup analysis and selection | `iGRF_SUBGROUP_ANALYSIS.R`, `iGRF_SUBGROUP_MODEL.R`, `iGRF_SUBGROUP_DECISION.R` |
| Main workflow and plotting | `iGRF_SUBGROUP_PIPELINE.R`, `iGRF_CV.R`, `iGRF_GG_toolbox.R` |

Run the following code in that directory:

```r
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/get_survival_scores.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_CV.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_GG_toolbox.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_MAJORITY_VOTE.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_PARENT_node.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_PRE_majority.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_SUBGROUP_ANALYSIS.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_SUBGROUP_DECISION.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_SUBGROUP_MODEL.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_SUBGROUP_PIPELINE.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/iGRF_TREE_build.R")
source("/local/projects/SGLTvGLP_HHF/programs/iCSF/iGRF Nov 2026/best_tree_GRF.R")
```

After loading the files, you can call functions such as `GRF_RAW_key()`, `MinLeafSizeTune()`, and `iGRFCV()`, etc. 

### 2.3 Define the walkthrough entry point

The core entry point is `iGRFCV()`. Define the alias used in Section 4 before fitting:

```r
iCSFCV <- function(...) {
  iGRFCV(...)
}
```

`iCSFCV()` forwards its arguments to `iGRFCV()` without changing the analysis.

## 3. Data Structure and Analysis Settings

### 3.1 Input objects

The walkthrough uses four objects: `X`, `Y`, `D`, and `W`. Let n denote the number of observations and p the number of baseline covariates.

| Object | Type and dimensions | Contents | Values and format requirements |
|---|---|---|---|
| `X` | Numeric matrix or data frame with n rows and p columns | Baseline covariates | At least one column; unique, syntactically valid R column names; categorical variables encoded before analysis. |
| `Y` | Numeric vector of length n | Observed time from study entry to the event or censoring | Finite, nonnegative values in a consistent time unit. |
| `D` | Numeric or integer vector of length n | Event indicator | 1 = event observed; 0 = censored. |
| `W` | Numeric or integer vector of length n | Treatment assignment | Coded as 0/1, with observations in both arms; specify which treatment each code represents before analysis. |

Use the same observations and row order for all four objects. `X` contains only baseline covariates; keep identifiers, treatment, events, and follow-up separate. All inputs must be finite with no missing values. Reserve the names `Y`, `D`, `W`, and `ID` for the main workflow.

The tuning function requires a data frame containing `Y`, `D`, and `W`. In Section 4, `as.data.frame(cbind(X, Y, D, W))` combines the inputs and converts them to a data frame.

### 3.2 Time horizon and sample requirements

The example uses `horizon = 730` with follow-up measured in days (could be in months or years; it must use the same time unit as your outcome variable Y). Keep this horizon consistent throughout variable selection, tuning, and fitting.

The sample must support the chosen number of cross-validation folds and forest fitting. Each training set should contain sufficient observations from both treatment arms and sufficient observed events. 

Section 4 distinguishes parameter requirements from recommendations. Practical limits also depend on sample size and computing resources.

## 4. Data Analysis Walkthrough

The real-world data example uses `HHF_SGLTvGLP_iCFCV.RData`: 16,270 observations with follow-up in days and `horizon = 730`. All results below refer to this dataset.

| Step | Objects produced | Results and use in this example |
|---|---|---|
| Prepare the analysis data | `hte_data`, `X`, `Y`, `D`, `W` | 99 variables in X and 3 variables for time (Y), event (D), and treatment (W) inputs. |
| Select covariates | `raw_key`, `selected_f.idx` | Retain 30 covariates for running causal survival forest. |
| Tune the minimum node size | `leafsize_tuned` | Obtain tuning results for D2–D5. |
| Extract the denominators | `denominator` | Pass the four values, 25, 45, 70, and 95, to the main fit. |
| Fit iCSF | `iCSF_fit` | Select four rules from D4 and return stability measures and diagnostic plots. |

Section 5 presents the results, including diagnostic plots and the TOC curve.

### 4.1 Prepare the real-data example

Load `HHF_SGLTvGLP_iCFCV.RData` to obtain `dta_baseline`, with 28,547 rows and 225 columns.

**Select the covariates**

`hte_data` holds the analysis data. The character vector `x_adjusted_var_t0` specifies the 43 input fields, whose names must exist in `hte_data`.

```r

load("HHF_SGLTvGLP_iCFCV.RData")

Train1 <<-  hfp_2yr_all_sgltvglp %>% 
  dplyr::filter(IndexDate >= 10359 & # & 1/2/2013   
      FillDate2 <= (21914-365*2) & #& #31DEC2019 due to limited sample size
      is.na(FillDate2)==F &
      excludeFlag_preFill2Initiator ==0 &
      excludeFlag_sameDayInitiator==0 &
      excludeFlag_prevalentUser==0 
  ) %>%
  dplyr::mutate(   HHF   = ifelse( is.nan( hfprimary_date) != T & #has event date
                                     hfprimary_date >= FillDate2, #event date is later than Filldate2
                                   1, 0),
                   failure.time = ifelse(is.nan(hfprimary_date)==T,
                                         pmin(censorDate_ITT,21184) - FillDate2,
                                         pmin(censorDate_ITT, hfprimary_date, FillDate2 + 365*2) - FillDate2),
                   death.time   =ifelse( is.nan( death_dt) == T, FillDate2+ 365*2, death_dt),
                   
                   censor.time= pmin(censorDate_ITT, 21184),
                   
                   age = as.numeric( cut(age, c(65,70,75,80,85,Inf) ,
                                         labels=c("65<age<=70 ","70<age<=75","75<age<=80","80<age<=85", "age>85")
                   )
                   ),
                   D= ifelse( is.na(as.integer(hfprimary_date <= censor.time)), 0, as.integer(hfprimary_date <= censor.time) ),
                   Y = pmin(failure.time, censor.time)
  ) #%>% #defined in the beginning of analysis_MACE SAS macro
table(Train1$hfprimary_date,useNA = "always")
table(Train1$D,useNA = "always")  

table(Train1$failure.time,useNA = "always")  

Train <- Train1 %>% dplyr::rename(W=SGLT) %>%
  mutate( #pmin(hfprimary_date, abenddt, death_dt, FillDate2+365*2)-FillDate2+1,
    #D = ifelse(HHF == 1 & (
    #  # Case 1: death_dt is NaN and the primary HF date is within FillDate2 + 730 days or censorDate_ITT
    #  ( is.nan(death_dt) & hfprimary_date <= pmin(FillDate2 + 730, censorDate_ITT)) |
    #    # Case 2: death_dt is not NaN and the primary HF date is within FillDate2 + 730 days, censorDate_ITT, or death_dt
    #  !is.nan(death_dt) & hfprimary_date <= pmin(FillDate2 + 730, censorDate_ITT, death_dt)),
    #   1, 
    #   0 
    #   ) 
  ) %>% 
  dplyr::select(#,numfill,lastFillDT,discontDate, startEnrol, endPartD, abenddt,censorDate_ITT,dob,numClaims_index,SMR,
    W,Y, D, #failure.time, censor.time,
    age, #agesq 
    race2, 
    sex, #/*bl_lics2*/ 
    #bl_lics,
    #/*DM severity/complication*/
    bl_DIABRETINOPATHY,  bl_NEPHROPATHY,  bl_NEUROPATHY,   bl_DIABCOMPLICATIONS,
    ###############
    bl_nodrugs,  bl_HYPERGLYCEMIA, #added 4/9/2022
    ###############  
    baselinecvd,
    baselinechf,
    bl_HYPOGLYCEMIA, 
    bl_FOOTULCER,
    bl_angina2,   
    bl_mi2,
    bl_INTERVENTION, 
    bl_atherosclerosis2, 
    bl_ischemichtdz2, 
    bl_cerebrovasculardz2, 
    bl_cardiomyopathy2, 
    bl_chf2, 
    bl_pvdnew,
    bl_AF,
    bl_ARRHYTHMIA,
    bl_CARDIACARREST, 
    bl_DEFIBRILLATOR,
    #/*Comorbid conditions*/
    bl_ANEMIA,
    bl_ALCOHOL, 
    bl_ASTHMA,
    bl_BRAININJ,
    bl_CANCER,  
    bl_CHRLUNG, 
    bl_CKD,  
    bl_COAGULOPATHY, 
    bl_CONNECTIVE, 
    bl_DEMENTIA, 
    bl_DEFANEMIA, 
    bl_DEPRESSION, 
    bl_DIFFWALK,
    bl_DYSLIPIDEMIA, 
    bl_hypothyroidism, #bl_hypothyroidism, 
    bl_EDEMA, 
    bl_ELECTROLYTES, 
    bl_HIV, 
    bl_HEMATOLOGICAL, 
    bl_HYPERTENSION,
    bl_HYPOTENSION,
    bl_IMMUNE, 
    bl_METABOLIC, 
    bl_METASTATICCA,
    bl_MILDLIVER, 
    bl_MODLIVER, 
    bl_NUTRITIONAL, 
    bl_NERVOUS, 
    bl_PARAPLEGIA, 
    bl_PARKINSON,   
    bl_PNEUMONIA, 
    bl_PSYCHOSIS, 
    bl_PULCIRC,  
    bl_REHABILITATION, 
    bl_RENAL, 
    bl_RHEUMATIC, 
    bl_smokingfinal, 
    bl_THROMBOEMBOLISM, 
    bl_VULVULAR, 
    bl_WTLOSS, 
    #durable medical equipment clims*/
    bl_AMBULANCE, 
    bl_HOSPITALBED, 
    bl_OXYGEN, 
    bl_WHEELCHAIR,  
    #History of medications use*/ 
    bl_METFORMIN,
    bl_SAINSULIN, 
    bl_LAI, 
    bl_TZD, 
    bl_MEGLITINIDE, 
    bl_SULF, 
    bl_DPP, 
    bl_IMMUNOSUPPRESSIVE,
    bl_STEROIDS,
    bl_ACEI, 
    bl_ARB, 
    bl_CCB, 
    bl_BB, 
    bl_NSAIDS, 
    bl_ASPIRIN, 
    bl_ORALCONTRAC, 
    bl_ESTROGEN, 
    bl_LOOP, 
    bl_OTHERDIURETICS, 
    bl_STATIN,
    #measures of healthcare utilization*/ 
    #12/28/2022 remove health care utilization for easier explanation
    bl_HBA1C,  bl_FLUSHOT , bl_LIPIDTEST,  bl_HOSP, bl_HOSPDAYS,bl_ED,bl_ERDM,bl_outpt, bl_outptdm#added 4/9/2022
  ) %>% 
  as.data.frame.matrix() %>%
  mutate(sex=as.numeric(sex)) 

```

The fields cover demographics, laboratory measurements, medical history, medication use, healthcare utilization, and calendar year.

**Calculate follow-up time**

```r
hte_data <- hte_data %>%
    mutate(
        followup = as.numeric(end_date - index_date) / 365.25 * 12
    )
```

| Field or operation | Type | Description |
|---|---|---|
| `index_date`, `end_date` | Dates | Start and end of follow-up in this example. |
| `end_date - index_date` | Time difference | Number of days between the start and end dates. |
| `/ 365.25 * 12` | Numeric operation | Converts days to months, matching the unit used for `horizon = 60`. |
| `followup` | Numeric column | Stores the resulting observed follow-up time. |

**Construct the model inputs**

```r
X <- fastDummies::dummy_cols(hte_data[, c(x_adjusted_var_t0)])
X <- X[, !colnames(X) %in% c('calendar_year')]
X <- as.matrix(X)
str(X)
Y <- as.numeric(hte_data$followup)
str(Y)
D <- hte_data$outcome
str(D)
W <- as.numeric(hte_data$exposure)
str(W)
```

| Object or operation | Input fields in this example | Description |
|---|---|---|
| `fastDummies::dummy_cols()` | Fields listed in `x_adjusted_var_t0` | Expands categorical fields into indicator variables. Here, `calendar_year` becomes 14 columns for 2008–2021. |
| Remove the original `calendar_year` column | `calendar_year` | Retains the year indicators and the other 42 variables, yielding 56 covariate columns. |
| `X <- as.matrix(X)` | Encoded covariates | Produces a numeric matrix with 28,547 rows and 56 columns. |
| `Y` | `followup` | Numeric vector of length 28,547, measured in months. |
| `D` | `outcome` | Event indicator: 1 = event observed; 0 = censored. |
| `W` | `exposure` | Treatment assignment. This field is already coded numerically as 0/1, so `as.numeric()` preserves its coding. |
| `str()` | `X`, `Y`, `D`, `W` | Displays object types and structures to check that the inputs were created as intended. |

**Data preparation results**

| Check | Result in this example |
|---|---|
| Dimensions of `X` | 28,547 rows × 56 columns |
| Missing values in `X` | 0 |
| `D = 1` / `D = 0` | 1,431 / 27,116 observations |
| `W = 1` / `W = 0` | 11,772 / 16,775 observations |
| Median observed follow-up | Approximately 40.38 months |

### 4.2 Select covariates for tuning

Select covariates using importance scores from an initial forest.

```r
set.seed(123)
raw_key <- GRF_RAW_key(
    Train_f = cbind(X, Y, D, W),
    min.split.var = 5,
    variable_type = "non-hd",
    hdPctTop = 5,
    horizon = 60,
    vars_forest = colnames(X),
    foresttype = "causal-survival"
)
selected_f.idx <- raw_key$selected_f.idx
```

**Arguments**

| Argument | Value in the walkthrough | Type | Description |
|---|---|---|---|
| `Train_f` | `cbind(X, Y, D, W)` | Data frame or numeric matrix | Data containing `Y`, `D`, `W`, and the specified covariates. Column names must match those expected by the function. |
| `min.split.var` | `5` | Integer scalar | Target minimum number of covariates to retain in `non-hd` mode. Values from 1 to p are recommended; the target is constrained to this range internally. |
| `variable_type` | `"non-hd"` | Character scalar | Selection mode: `non-hd` uses an importance threshold; `hd` selects the top N covariates or uses an importance quantile threshold; `hdshrink` retains covariates with positive importance and falls back to all covariates if none are selected. |
| `hdPctTop` | `5` | Numeric scalar | Controls `hd` mode. An integer N ≥ 1 selects the top N covariates, capped at p. A value 0 ≤ q < 1 specifies the q-quantile of importance as the threshold. Supply a valid numeric value in `non-hd` mode as well. |
| `horizon` | `60` | Numeric scalar | RMST time horizon. Use a positive, finite value within the study's chosen time range and supported by follow-up. |
| `vars_forest` | `colnames(X)` | Character vector | Names of the modeling covariates. Must be nonempty, present in `Train_f`, and exclude `Y`, `D`, and `W`. |
| `foresttype` | `"causal-survival"` | Character scalar | Use `causal-survival` for survival analysis. The function also accepts `causal` for the non-survival outcome branch. |

`set.seed(123)` sets an integer seed for selection and subsequent tuning. Section 6.5 describes the main function’s internal seed.

**Outputs**

| Object or field | Type | Description |
|---|---|---|
| `raw_key` | Named list | Stores the data used in this step, variable importance, selection results, and related predictions. |
| `raw_key$varimp_f` | Numeric vector or single-column matrix | Importance scores in covariate column order. |
| `raw_key$selected_f.idx` | Integer vector | Column indices of the selected covariates in `X`, ranging from 1 to p. |
| `selected_f.idx` | Integer vector | Indices extracted from the return value and passed to `MinLeafSizeTune()` in the next step. |

**Variable selection output**

The resulting `selected_f.idx` is:

```text
[1] 1 3 4 5 6 7 8 23 35 38 40 41 42
```

This selection retains 13 of the 56 covariates. The indices correspond to the following variables:

| Column index in `X` | Variable name |
|---|---|
| 1 | `age` |
| 3 | `cov_hba1c_t0` |
| 4 | `cov_eGFR_t0` |
| 5 | `cov_UACR_t0` |
| 6 | `cov_eGFR_decline_rate` |
| 7 | `cov_UACR_log_decline_rate` |
| 8 | `cov_diabetes_duration` |
| 23 | `cov_diuretics` |
| 35 | `cov_metformin_t0` |
| 38 | `cov_insulin_t0` |
| 40 | `cov_number_of_medications_t0` |
| 41 | `cov_inhospital_utilization_t0` |
| 42 | `cov_outpatient_utilization_t0` |

These indices are used in the next tuning step. The final subgroup rules need not use every selected covariate.

### 4.3 Tune the minimum node size for D2–D5

Tune one denominator for each target depth, D2–D5.

```r
leafsize_tuned <- lapply(2:5, function(d) {
  MinLeafSizeTune(
    dat = as.data.frame(cbind(X, Y, D, W)),
    treeNo = 200,
    iterationNo = 10,
    depth = d,
    horizon = 60,
    selected_f.idx = selected_f.idx,
    foresttype = "causal-survival",
    grid_steps = 10,
    max_refinements = 10,
    color = "blue",
    frequency_target = 1,
    depth_tolerance = 0
  )
})
```

`lapply(2:5, ...)` assigns `d` the values 2, 3, 4, and 5 in turn, corresponding to D2, D3, D4, and D5.

**Arguments**

| Argument | Value in the walkthrough | Type | Description |
|---|---|---|---|
| `dat` | Combined analysis data | `data.frame` | Must contain `Y`, `D`, `W`, and at least one covariate. The tuning search requires n ≥ 4 and data suitable for forest fitting. |
| `treeNo` | `200` | Positive integer | Number of trees in each candidate forest fitted during tuning; ≥ 1. Larger values increase computation. |
| `iterationNo` | `10` | Positive integer | Number of repeated forest fits for each candidate denominator; ≥ 1. These fits determine the distribution of representative tree depths. |
| `depth` | `d` | Integer or character scalar | Target depth: 2, 3, 4, or 5, or the corresponding label `"D2"`, `"D3"`, `"D4"`, or `"D5"`. |
| `horizon` | `60` | Numeric scalar | Positive, finite time horizon. Use the same value as in Section 4.2 and the same time unit as `Y`. |
| `selected_f.idx` | Selection result from the preceding step | Integer vector, character vector, or `NULL` | Valid covariate column indices from 1 to p, or valid covariate names. `NULL` uses all covariates. |
| `foresttype` | `"causal-survival"` | Character scalar | Use `causal-survival` for the survival branch. The function also accepts `causal`. |
| `grid_steps` | `10` | Nonnegative integer | Number of grid steps on each side of the search center in each round. A value of 0 checks only the center. A value of 10 gives up to 21 grid positions, restricted to the valid denominator range. |
| `max_refinements` | `10` | Positive integer | Maximum number of search rounds; ≥ 1. The search may stop early when the tuning criteria are met. |
| `color` | `"blue"` | Character scalar | Fill color for the depth distribution plot. Use an R-supported color name or color code. This argument does not affect candidate selection. |
| `frequency_target` | `1` | Numeric scalar | Minimum proportion of representative trees that must have exactly the target depth; in (0, 1]. A value of 1 requires all repeated fits to yield that depth. |
| `depth_tolerance` | `0` | Nonnegative numeric scalar | Allowed absolute difference between the mean representative tree depth and the target depth. A value of 0 requires the mean to equal the target exactly. |

Both `frequency_target` and `depth_tolerance` must be satisfied. Some datasets may not yield the requested depth.

**Outputs**

`leafsize_tuned` is a list of length four, containing results for D2, D3, D4, and D5 in that order. Each element includes:

| Field | Type or range | Description |
|---|---|---|
| `depth`, `depth_target` | Character label and integer from 2 to 5, respectively | Target depth for the tuning run. |
| `selected_denominator` | Positive number in [4, n] for this search | Selected denominator to use in the main fit. |
| `selected_leafsize` | Integer, ≥ 1 | Minimum node size parameter implied by the selected denominator and the tuning sample size. |
| `depth_mean` | Positive number | Mean representative tree depth for the selected candidate. |
| `depth_gap` | Nonnegative number | Absolute difference between the mean depth and the target depth. |
| `target_frequency` | Numeric value in [0, 1] | Proportion of representative trees with exactly the target depth. |
| `frequency_target` | Numeric value in (0, 1] | Required proportion specified for this tuning run. |
| `exact_match` | Logical value, `TRUE` or `FALSE` | Whether both the required proportion and the depth tolerance are satisfied. |
| `search_rounds` | Integer from 1 to `max_refinements` | Number of search rounds performed. |
| `depth_table`, `depth_gg` | Data frame and plot object, respectively | Depth distribution for the selected candidate. The `Frequency` column contains proportions. |
| `search_history` | List | Candidates and evaluation results from each search round. |

If the function issues a `No ideal denominator` warning, it may still return the best candidate found, with `exact_match = FALSE`. Inspect `depth_gap` and `target_frequency` to assess whether the result is suitable for the analysis.

### 4.4 Extract the denominators for the main fit

This step names the four tuning results and extracts `selected_denominator` from each one.

```r
depth_names <- paste0("D", 2:5)
names(leafsize_tuned) <- depth_names
denominator <- setNames(
  lapply(leafsize_tuned, `[[`, "selected_denominator"),
  depth_names
)
```

| Operation | Purpose | Result |
|---|---|---|
| `paste0("D", 2:5)` | Concatenates `D` with each of the four depth values. | Character vector containing `D2`, `D3`, `D4`, and `D5`. |
| `names(leafsize_tuned) <- depth_names` | Names the tuning results. | Each result can be identified by its target depth. |
| ``lapply(leafsize_tuned, `[[`, "selected_denominator")`` | Extracts the same field from each tuning result. | A list of four selected denominators. |
| `setNames(..., depth_names)` | Assigns the depth labels to the denominator list. | The `denominator` object to pass to the main function. |

`denominator` must contain four positive, finite numeric scalars named `D2`–`D5`. Pass this list to the main function. `selected_leafsize` describes the implied node size in the tuning data; see Section 6.2.

**Denominator output**

The four selected denominators and the corresponding node size parameters at n = 28,547 are:

| Target depth | `denominator` | Calculated `min.node.size` |
|---|---:|---:|
| D2 | 20 | 1,427 |
| D3 | 36 | 793 |
| D4 | 50 | 571 |
| D5 | 79 | 361 |

For D4, `round(28547 / 50) = 571`. The calculated node sizes apply to the full sample and change with training fold size.

### 4.5 Fit iCSF

Fit iCSF by cross-validation using the selected denominators.

```r
iCSF_fit <- iCSFCV(
    dat = as.data.frame(cbind(X, Y, D, W)),
    K = 5,
    treeNo = 50,
    iterationNo = 10,
    min.split.var = 5,
    split_val_round_posi = 6,
    variable_type = "non-hd",
    hdPctTop = 5,
    time = "Y",
    event = "D",
    treatment = "W",
    horizon = 60,
    vars_forest = colnames(X),
    denominator = denominator,
    foresttype = "causal-survival"
  )
```

**Data and target arguments**

| Argument | Value in the walkthrough | Type | Description |
|---|---|---|---|
| `dat` | Combined analysis data | `data.frame` | Contains the specified time, event, treatment, and covariate columns, with one observation per row. |
| `time` | `"Y"` | Character scalar | Name of the observed time column; must exist in `dat`. |
| `event` | `"D"` | Character scalar | Name of the 0/1 event indicator column; must exist in `dat`. |
| `treatment` | `"W"` | Character scalar | Name of the 0/1 treatment column; must exist in `dat`. |
| `horizon` | `60` | Numeric scalar | Positive, finite RMST time horizon. Use the same horizon as in the preceding steps and the same unit as the observed times. |
| `vars_forest` | `colnames(X)` | Character vector | Nonempty vector of baseline covariate names, all present in `dat`. |
| `foresttype` | `"causal-survival"` | Character scalar | Forest type for this survival analysis workflow. |

**Repeated fitting and cross-validation arguments**

| Argument | Value in the walkthrough | Type | Description |
|---|---|---|---|
| `K` | `5` | Integer | Number of cross-validation folds. Use 2 ≤ K ≤ n and ensure that each training fold supports fitting a survival forest with observations from both treatment arms. |
| `treeNo` | `50` | Positive integer | Number of trees in each candidate forest; ≥ 1. This argument does not set the tree count for the initial forest or all other internal forests. |
| `iterationNo` | `10` | Positive integer | Number of repeated fits for each candidate; ≥ 1. Values greater than 1 enable voting on tree structures; a value of 1 uses the single-fit branch. |
| `denominator` | Result from the preceding step | Named list or `NULL` | The list must contain D2–D5, each with a positive, finite numeric value. `NULL` performs tuning within each training fold. |

Tuning uses 200 trees (Section 4.3); the main candidate forests use 50. Record these settings separately.

**Variable selection and rule formatting arguments**

| Argument | Value in the walkthrough | Type | Description |
|---|---|---|---|
| `min.split.var` | `5` | Integer | Target minimum number of covariates retained by `non-hd` selection within each training fold. Values from 1 to p are recommended; the target is constrained to this range internally. |
| `variable_type` | `"non-hd"` | Character scalar | `non-hd`, `hd`, or `hdshrink`: selection by an importance threshold, a specified count or quantile, or positive importance, respectively. If `hdshrink` selects no covariates, all covariates are used. |
| `hdPctTop` | `5` | Numeric scalar | Controls `hd` selection: an integer N ≥ 1 selects the top N covariates; a value 0 ≤ q < 1 specifies an importance quantile threshold. |
| `split_val_round_posi` | `6` | Integer | Rounding precision for split thresholds. Usually a nonnegative integer: 0 rounds to whole numbers and 6 to six decimal places. Negative values round to tens, hundreds, and so on. |

Each training fold selects its own covariates. `selected_f.idx` from Section 4.2 is used only for the preceding tuning step.

**Outputs**

`iCSF_fit` contains the final rules, candidates, three stability summaries, and plots for each fold. PNG files use fixed names in the working directory; all fold-specific plots remain available in the returned list.

**Fitted result example**

The fitted object `iCSF_fit` contains the following results:

| Item | Result |
|---|---|
| Number of cross-validation folds | 5 |
| Candidate corresponding to the final rules | D4 |
| Number of final subgroup rules | 4 |
| Transformed outcome plots for the test folds | 5, one per fold |

## 5. Inspect and Save Results

### 5.1 Inspect the final subgroup rules

Inspect the selected rule object:

```r
iCSF_fit$selectedSG_ori
```

`selectedSG_ori` is a list whose `majority` element contains the rule table. The main fields in that table are:

| Field | Type | Description |
|---|---|---|
| `subgroupID` | Integer | Subgroup identifier used to reference the corresponding rule. The numbering does not rank subgroups by treatment benefit. |
| `subgroup` | Character string | A condition composed of variable names, comparison operators, and logical operators. |

Each row defines one subgroup rule. `>` and `<=` specify threshold comparisons; `&` requires all linked conditions to hold. Interpret thresholds using the variables' original units and coding. Check subgroup sizes, coverage, and overlap in the analysis sample.

**Final rule output**

The example yields four rules:

| `subgroupID` | `subgroup` | Matched observations |
|---|---|---:|
| 1 | `cov_outpatient_utilization_t0>0 & cov_eGFR_decline_rate<=1.103543` | 5,322 |
| 2 | `cov_outpatient_utilization_t0>0 & cov_eGFR_decline_rate>1.103543` | 5,397 |
| 3 | `cov_UACR_t0<=8.73 & cov_outpatient_utilization_t0<=0` | 6,368 |
| 4 | `cov_UACR_t0>8.73 & cov_outpatient_utilization_t0<=0` | 11,460 |

For example, subgroup 1 requires both `cov_outpatient_utilization_t0 > 0` and `cov_eGFR_decline_rate <= 1.103543`. Subgroup 2 shares the first condition but lies on the other side of the second threshold. Subgroups 3 and 4 split observations with `cov_outpatient_utilization_t0 <= 0` according to `cov_UACR_t0`.

Counts are calculated by applying the rules to the example data; they are not stored in the rule table. All 28,547 observations match exactly one rule. The rules alone do not identify which subgroup benefits most from treatment.

### 5.2 Inspect rules for each candidate depth

Compare the candidate rules for D2–D5:

```r
iCSF_fit$vote_D2_subgroup.CVmajority
iCSF_fit$vote_D3_subgroup.CVmajority
iCSF_fit$vote_D4_subgroup.CVmajority
iCSF_fit$vote_D5_subgroup.CVmajority
```

Each item is a candidate rule object with a `majority` rule table. Its fields are described in Section 5.1. D2–D5 identify target depth configurations; the actual number of rules depends on fitting and selection. Use `selectedSG_ori` as the final selected rule set for reporting.

**Candidate rule output: D2**

| `subgroupID` | `subgroup` |
|---|---|
| 1 | `cov_diabetes_duration<=6.643982` |
| 2 | `cov_diabetes_duration>6.643982` |

The D2 candidate uses one threshold for `cov_diabetes_duration` to define two groups. The final selection in this example is D4.

Check each candidate for empty groups, incomplete coverage, and overlapping rules before use. In the saved example, D5 contains empty groups, leaves 3,840 observations unmatched, and assigns 5,611 observations to more than one rule; it is not a valid partition. The final D4 rules shown in Section 5.1 cover every observation exactly once.

### 5.3 Inspect rule and tree structure stability

Inspect the three stability measures:

```r
iCSF_fit$stability_D2345_CV
iCSF_fit$stability_D2345_vote
iCSF_fit$stability_vote_across_CV
```

| Object | Structure and range | Description | Interpretation example |
|---|---|---|---|
| `stability_D2345_CV` | Data frame with 1 row and 4 columns; theoretical values from 1/K to 1, returned to three decimal places | For each candidate depth, the highest proportion of folds sharing an identical rule set. The comparison includes split thresholds. | With K = 5, a value of 0.6 means that one rule set occurs in 3 folds; 0.2 means that all 5 folds yield different rule sets. |
| `stability_D2345_vote` | Data frame with 1 row and 4 columns; valid values in [0, 1], returned to three decimal places | Mean within-fold tree structure stability, calculated only over folds whose rules match the rule set selected across folds. | A value of 0.7 means that the winning structures occur with a mean proportion of 0.7 across those folds. |
| `stability_vote_across_CV` | Data frame with K rows and 4 columns; valid values in [0, 1] | Proportion of repeated fits yielding the winning tree structure, for each fold and candidate depth. | With 10 repeated fits, a value of 0.7 means that the structure occurs 7 times in that fold. |

The four columns correspond to D2, D3, D4, and D5. The across-fold measure compares complete rules, including thresholds. The within-fold measures compare tree structures without their numeric thresholds. Higher values indicate greater agreement under the corresponding definition. Treatment effect magnitude and statistical uncertainty require separate assessment.

**Stability output**

The analysis yields the following summary measures:

| Measure | D2 | D3 | D4 | D5 |
|---|---:|---:|---:|---:|
| `stability_D2345_CV` | 0.2 | 0.2 | 0.2 | 0.2 |
| `stability_D2345_vote` | 0.7 | 0.3 | 0.1 | 0.1 |

The corresponding rows of `stability_vote_across_CV` are:

| Fold | D2 | D3 | D4 | D5 |
|---|---:|---:|---:|---:|
| 1 | 0.3 | 0.2 | 0.1 | 0.1 |
| 2 | 0.4 | 0.2 | 0.1 | 0.1 |
| 3 | 0.4 | 0.1 | 0.1 | 0.1 |
| 4 | 0.7 | 0.1 | 0.1 | 0.1 |
| 5 | 0.3 | 0.3 | 0.1 | 0.1 |

Across-fold rule stability is 0.2 at every depth: all five complete rule sets differ. D4 has structure stability of 0.1, meaning that the winning structure occurs only once in 10 fits per fold. This indicates low structural agreement. Although D2 is more stable, final selection is based on evaluation error.

### 5.4 Inspect diagnostic plots

Diagnostic plots help assess overlap, large weights, and extreme transformed outcomes. Each plot field contains one element per fold.

| Field | Contents and purpose |
|---|---|
| `PS_distribution`, `PS_distribution_test` | Propensity score distributions for training and test folds, respectively. Use these to assess overlap between treatment arms. |
| `IPTW_distribution`, `IPTW_distribution_test` | Treatment weight distributions for training and test folds, respectively. Inspect concentration and long tails. |
| `Y_star_distribution`, `Y_star_distribution_test` | Transformed outcome distributions for training and test folds, respectively. Inspect extreme values and differences between arms. |
| `time_iGRFCV` | A `difftime` object recording the elapsed time of the main workflow. |

#### 5.4.1 Propensity score distributions

The propensity score is the estimated probability of receiving treatment `W = 1`, conditional on the covariates. The horizontal axis shows the propensity score, the vertical axis shows density, and the colors identify the two treatment arms.

**Training fold: 22,837 observations**

![Propensity score distributions by treatment arm in a training fold](assets/guide/PS_trainCV.png)

**Test fold: 5,710 observations**

![Propensity score distributions by treatment arm in a test fold](assets/guide/PS_testCV.png)

In this example, the `W = 0` arm is concentrated at lower scores and the `W = 1` arm at higher scores, with overlap in the middle. The training and test plots have similar overall shapes. Inspect the score range shared by both arms and the regions near 0 and 1.

Both captions report an AUC of 0.808. This measures how well the propensity scores distinguish treatment assignments; it does not establish the accuracy of treatment effect estimates. The caption count, “Number of variables: 57,” includes the event indicator. The covariate matrix `X` has 56 columns.

#### 5.4.2 Treatment weight distributions

The IPTW plots show inverse probability of treatment weights on the horizontal axis, with density on the vertical axis. Larger weights give observations greater influence in a weighted analysis.

**Training fold**

![Inverse probability of treatment weight distributions by arm in a training fold](assets/guide/iptw_trainCV.png)

**Test fold**

![Inverse probability of treatment weight distributions by arm in a test fold](assets/guide/iptw_testCV.png)

Most weights are small, with long right tails. Maximum weights in the two arms are approximately 18.01 and 14.89 in the training fold, versus 11.32 and 10.32 in the test fold. Use the propensity score plots to help assess whether a few large weights could dominate the analysis. These plots do not assess covariate balance after weighting.

#### 5.4.3 Transformed outcome distributions

Retrieve the transformed outcome plots for the test folds:

```r
iCSF_fit$Y_star_distribution_test
```

The list contains one plot per test fold; training plots are in `Y_star_distribution`. The figures below show the first fold: 22,838 training observations and 5,709 test observations. The preceding PS and IPTW figures show a different fold pair.

**Training fold**

![Transformed outcome distributions by treatment arm in the first training fold](assets/guide/transformed_outcome_train_fold1.png)

**Test fold**

![Transformed outcome distributions by treatment arm in the first test fold](assets/guide/transformed_outcome_test_fold1.png)

Extreme values widen the horizontal range, especially in the training fold. Check each axis scale before comparing dispersion. The transformed outcome is not directly interpretable as follow-up time or a subgroup treatment effect; see Section 6.3 for its role.

### 5.5 TOC plot for treatment effect ranking

The targeting operator characteristic (TOC) curve evaluates how well a separate causal survival forest ranks observations by predicted treatment effect. This forest uses `target = "survival.probability"` with `horizon = 60`, so the effects are **survival probability differences at 60 months**. The iCSF workflow above targets RMST differences.

![TOC curve for observations ranked by decreasing predicted treatment effect, with 95% confidence limits](assets/guide/TOC_plot.png)

| Plot element | Interpretation |
|---|---|
| Horizontal axis, q | Fraction of observations included when ranked from highest to lowest predicted treatment effect. For example, q = 0.2 denotes the top 20% of the ranking, not the observed proportion receiving treatment. |
| Vertical axis, TOC | Average treatment effect among the top-ranked fraction q minus the overall average treatment effect, here on the survival probability difference scale. |
| Solid curve | TOC point estimates. Values above 0 indicate a higher estimated average effect in the top-ranked group than in the full population. |
| Two dashed curves | 95% confidence limits for the TOC estimates. |
| Horizontal zero line | Equal average effects in the ranked group and the full population. At q = 1, the group includes everyone, so TOC equals 0. |

The curve is positive near the top of the ranking, approaching 0 as more observations are included. Confidence limits span zero at several points; the plot alone does not establish statistically significant treatment effect heterogeneity overall. It does not estimate RMST effects for the four subgroups in Section 5.1.

### 5.6 Save the fitted results

Save the fitted object to an R data file:

```r
save(
  iCSF_fit,
  file = "iCSF_hte_fit.Rdata"
)
```

| Argument | Type | Description |
|---|---|---|
| `iCSF_fit` | Existing R object | The named list returned by the fit, including rules, stability measures, and diagnostics. |
| `file` | Character scalar | Output filename or path. The directory must exist and be writable. This example saves to the current working directory. |

This creates `iCSF_hte_fit.Rdata`, overwriting any existing file at that path. Only `iCSF_fit` is saved; `X`, `Y`, `D`, `W`, and `leafsize_tuned` are not saved as separate objects.

### 5.7 Load saved results

Load the saved objects into the R session:

```r
load("iCSF_hte_fit.Rdata")
```

Specify the path to an existing file; this example reads from the current working directory. Loading the file from Section 5.6 restores `iCSF_fit` for inspection, replacing any object with the same name in the session.

## 6. Algorithm and Additional Details

### 6.1 Interpreting the RMST horizon

RMST is the mean survival time restricted to a specified horizon, calculated as the area under the survival curve up to that time. The treatment-minus-control RMST difference has the same unit as `Y`.

For example, `horizon = 60` with time measured in months compares restricted mean survival over the first 60 months. For an adverse event outcome, a positive treatment-minus-control difference generally indicates longer event-free survival in the treatment arm. Interpretation depends on the event definition and treatment coding.

### 6.2 Target depth, minimum node size, and the denominator

Tree depth is counted from the root, so a tree consisting of a single leaf has depth 1. A binary tree with actual depth 2, 3, 4, or 5 can have at most 2, 4, 8, or 16 leaves, respectively. D2–D5 are tuning targets, not enforced depth limits. Actual tree depth and the number of final rules can differ from these targets.

The forest's minimum node size parameter is calculated from the sample size used for the fit and the denominator:

$$
m=\max\{1,\operatorname{round}(n/d)\}.
$$

Here, m is `min.node.size`, n is the current forest's sample size, and d is `denominator`. A larger denominator reduces the minimum node size parameter, generally allowing finer partitions. Actual leaf sizes need not equal this parameter.

Section 4.3 performs tuning on the full dataset, so `selected_leafsize` is calculated using the full sample size. When the same denominator is used in the cross-validation training folds in Section 4.5, the smaller training sample size changes the corresponding node size parameter. `denominator` is the argument passed to the main function; `selected_leafsize` describes its effect at the sample size used for tuning.

The tuning function has three additional arguments that are not explicitly set in the walkthrough:

| Argument | Default and calculation | Type and conditions | Purpose |
|---|---|---|---|
| `initial` | `NULL`: calculated as `5 × 2^D` for target depth D, then constrained to [4, n] | `NULL` or a positive integer | Center of the first denominator search grid. |
| `tune_unit` | `NULL`: calculated as `2^(D−1)` | `NULL` or a positive integer, ≥ 1 | Initial spacing between candidate denominators. |
| `refine_factor` | `2` | Numeric; a value > 1 is recommended to progressively refine the grid | When refinement conditions are met, divides the spacing by this value, rounds down, and enforces a minimum spacing of 1. |

Each search round evaluates candidate denominators on both sides of the center. If no candidate meets the depth and proportion criteria, the next round searches around a promising candidate from the current round. The search continues until the criteria are met or the maximum number of rounds is reached.

### 6.3 From forests to subgroup rules

The main iCSF workflow has five steps:

1. **Prepare the folds.** Create training and test sets for cross-validation and select covariates within each training fold.
2. **Process survival outcomes.** Use survival and censoring models to construct the quantities needed for analysis, then incorporate treatment propensity scores to obtain the transformed outcome `Y_star` for subgroup evaluation.
3. **Construct candidate rules.** Repeatedly fit forests under the node size settings for D2–D5, select a representative tree from each forest, vote on tree structures, and combine split thresholds.
4. **Compare results across folds.** Compare fold-specific rules to obtain a rule set for each candidate depth and calculate the corresponding evaluation error.
5. **Select the final result.** Compare errors across candidate depths and return the selected subgroup rules and diagnostics.

For each candidate depth, errors are aggregated only over folds whose rules match the rule set selected across folds. This may exclude some folds. Final rules come from the cross-validation candidates; the workflow does not automatically refit a forest on the full dataset.

### 6.4 Rule discovery and effect estimation

`selectedSG_ori` provides subgroup rules. Stability measures describe agreement across repeated fits and folds. Subgroup treatment effects and their uncertainty are separate analysis outputs.

`CATE_SG_RMST()` in `iCSF_final_subgroup_IPTW_RMST.R` estimates subgroup RMST differences using IPTW. It requires fixed rules, an evaluation sample, propensity scores, and a time horizon. Each subgroup must contain both treatment arms, with follow-up supporting that horizon in each arm.

This module returns point estimates. It does not provide confidence intervals, p-values, or adjustments for inference after subgroup selection. The main workflow also does not formally compare candidate subgroup rules against a model with no subgroup partition. Identifying a rule set alone therefore does not establish statistically significant treatment effect heterogeneity.

### 6.5 Randomness and reproducibility

Section 4.2 uses `set.seed(123)` to control variable selection and the subsequent tuning steps. Internally, `iGRFCV()` calls `set.seed(1234)`. Changing the external seed does not directly change this internal setting.

For reproducibility, record the data version, row order, covariate coding, time unit, and `horizon`. Also retain the tuning settings, selected denominators, fitting arguments, and R/package versions.

Section 4 tunes denominators on the full sample before cross-validation. For tuning within training folds, use `denominator = NULL`. State where tuning takes place when reporting the methods.
