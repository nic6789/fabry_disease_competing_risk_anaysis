#### R script analysis AFD data

library(dplyr)
library(tidyr)
library(gtools)
library(ggplot2)
library(ggsurvfit)
library(forcats)
library(gtsummary)
library(tableone)
library(writexl)
library(foreign)
library(survival)
library(survminer)
library(cmprsk)
library(tidycmprsk)
library(riskRegression)
library(prodlim)
library(xtable)
library(geepack)

#### 1. Data Import ####

## Overview of the Datasets:
##
## 1. "data_cox" contains the data prepared to fit a cause-specific Cox model
## (0 = censored observation, 1 = CV event)
##
## 2. "data_cr" contains the data prepared to fit Fine - Gray regression model
## (0 = censored observation, 1 = CV event, 2 = competing event)
## 
## 3. "covariates" contains all the covariatess presented in the descriptive table;
## some of this variables are also used as covariatess in the regression models
##
## 4. "heart" contains the variables related to ECG and echo characteristics
##

#data_cox$group <- as.factor(data_cox$group)

data_cr$group <- as.factor(data_cr$group)
data_cr$endpoint <- as.factor(data_cr$endpoint)
data_cr$Meucci <- as.factor(data_cr$Meucci)

## Conversion to factor
factor_vars <- c(
  "Sex",
  "phenotype",
  "Arterial_hypertension",
  "Smoke_status",
  "Dyslipidemia",
  "Diabetes_Mellitus",
  "Fam_hist_CVD",
  "NYHA",
  "meucci",
  "treatment_ongoing",
  "treatment_fup",
  "Mutation",
  "Group",
  "Prev_PM",
  "Prev_AFF",
  "Prev_Dialysis",
  "Prev_HF_Hospit",
  "Prev_TIA_stroke"
)

covariates <- lapply(covariates[factor_vars], as.factor)

heart$ProlongedQT <- as.factor(heart$ProlongedQT)
heart$Ravl <- as.factor(heart$Ravl)
heart$LVH <- as.factor(heart$LVH)
heart$LBBB <- as.factor(heart$LBBB)

## Subsetting covariates to keep only observations with fup > 0.5 years
covariates <- covariates[covariates$ID %in% data_cox$ID, ]

#### 2. Descriptive Tables ####
CreateTableOne(data = covariates[,-1])
CreateTableOne(vars = colnames(covariates[,-1]), strata = "Group", 
               data = covariates,
               includeNA = T)

CreateTableOne(data = heart)
CreateTableOne(vars = colnames(heart), strata = "group.x",
               data = heart,
               includeNA = T)

#### 3. Cumulative Incidence Function (CIF) ####
cif <- cuminc(Surv(time, endpoint) ~ group, data = data_cr)

windows()
ggcuminc(cif, outcome = "1") +
  add_confidence_interval() +
  scale_color_manual(values = c("0" = "blue", "1" = "red"),
                     labels = c("0" = "Low risk", "1" = "High risk")) +
  scale_fill_manual(values = c("0" = "blue", "1" = "red")) +
  scale_x_continuous(
    limits = c(0, 10.5),
    breaks = c(2, 4, 6, 8, 10)
  ) +
  labs(
    x = "Time (years)",
    y = "Cumulative Incidence",
    color = "Group"
  ) +
  theme_classic(base_size = 14) 

## Grey's Test
cif2 <- cmprsk :: cuminc(
  ftime = data_cr$time,
  fstatus = data_cr$endpoint,
  group = data_cr$group
)

#### 4. Inference Using Fine - Gray ####
data_cr$age <- covariates$age
data_cr$Sex <- covariates$Sex

## Model 1: ECG only
model1 <- FGR( Hist(time, endpoint) ~ group, 
                  data = data_cr, 
                  cause = 1)
summary(model1)

## Model 2: Echo + ECG
model2 <- FGR( Hist(time, endpoint) ~ group + Meucci, 
               data = data_cr, 
               cause = 1)
summary(model2)

## Model 3: Age + Sex + ECG
model3 <- FGR( Hist(time, endpoint) ~ group + Sex + age, 
               data = data_cr, 
               cause = 1)
summary(model3)

#### 5. Added value of ECG over echo ####
## Model 1: Echo 
fg_model1 <- FGR(Hist(time, endpoint) ~ Meucci, 
                      data = data_cr, 
                      cause = 1)
summary(fg_model1)

## Model 2: Echo + ECG
fg_model2 <- FGR(Hist(time, endpoint) ~ Meucci + group, 
                  data = data_cr, 
                  cause = 1)
summary(fg_model2)

## Model Evaluation: Discrimination, Calibration, Brier Score
##
## Discrimination is evaluated with a time-dependent AUC
## Calibration at 10years is evaluated with calibration bars
## Overall predictive accuracy is evaluated using Brier Score
## All the models are internally validated using Bootstrap CV
##
set.seed(22)

score1 <- Score(
  object = list(
    "Model 1: echo" = fg_model1,
    "Model 2: echo + ECG Group" = fg_model2
  ),
  formula = Hist(time, endpoint) ~ 1,
  data = data_cr,
  metrics = c("auc", "brier"),
  plots = "calibration",
  times = 1:10,
  cause = 1,
  cens.method = c("ipcw", "pseudo"),
  split.method = "bootcv",
  B = 500,
  seed = 22
)

windows()
plotAUC(score1, col = c("#59C7EB","gold"), ylim = c(0.60,0.90),
        xlab = c(2,4,6,8,10)) 

windows()
plotCalibration(
  score1,
  times = 10,
  models = "Model 1: echo",
  method = "quantile",
  q = 5,
  bars = FALSE,
  col = c("steelblue","red"),
  main = "Calibration at 10 years, Model 1",
  show.frequencies = T,
  auc.in.legend = FALSE,
  brier.in.legend = FALSE,
  ylim = c(0, 0.75),
  ylab = " "
)
title("Calibration at 10 years, Model 1")

windows()
plotCalibration(
  score1,
  times = 10,
  models = "Model 2: echo + ECG Group",
  method = "quantile",
  q = 5,
  bars = FALSE,
  col = c("steelblue","red"),
  main = "Calibration at 10 years, Model 2",
  show.frequencies = T,
  auc.in.legend = FALSE,
  brier.in.legend = FALSE,
  ylim = c(0, 0.75),
  ylab = " "
)
title("Calibration at 10 years, Model 2")

windows()
plotBrier(score1, col = c("black","#59C7EB","gold"))

## 6 Calibration Slope and Intercept ####
pseudos <- data.frame(score1$Calibration$plotframe)

# Sanity checks
names(pseudos)
unique(pseudos$model)
unique(pseudos$times)

# Function to estimate calibration intercept and slope
# Credits https://github.com/stephenrho/pmcalibration
calculate_calibration <- function(pseudos) {
  
  # Complementary log-log transformation
  pseudos$cll_pred <- log(-log(1 - pseudos$risk))
  
  # Calibration intercept
  fit_cal_int <- geepack::geese(
    pseudovalue ~ offset(cll_pred),
    data = pseudos,
    id = riskRegression_ID,
    scale.fix = TRUE,
    family = gaussian,
    mean.link = "cloglog",
    corstr = "independence",
    jack = TRUE
  )
  
  # Calibration slope
  fit_cal_slope <- geepack::geese(
    pseudovalue ~ offset(cll_pred) + cll_pred,
    data = pseudos,
    id = riskRegression_ID,
    scale.fix = TRUE,
    family = gaussian,
    mean.link = "cloglog",
    corstr = "independence",
    jack = TRUE
  )
  
  # Extract estimates and standard errors
  int_tab <- summary(fit_cal_int)$mean
  slope_tab <- summary(fit_cal_slope)$mean
  
  int_est <- int_tab[1, "estimate"]
  int_se  <- int_tab[1, "san.se"]
  
  slope_est <- 1 + slope_tab["cll_pred", "estimate"]
  slope_se  <- slope_tab["cll_pred", "san.se"]
  
  # Return estimates and 95% confidence intervals
  data.frame(
    Parameter = c("Calibration intercept", "Calibration slope"),
    Estimate = c(int_est, slope_est),
    Lower_95 = c(
      int_est - 1.96 * int_se,
      slope_est - 1.96 * slope_se
    ),
    Upper_95 = c(
      int_est + 1.96 * int_se,
      slope_est + 1.96 * slope_se
    )
  )
}

# Extract pseudo-observations at 10 years
pseudo_m1 <- pseudos %>%
  filter(model == "Model 1: echo", times == 10)

pseudo_m2 <- pseudos %>%
  filter(model == "Model 2: echo + ECG Group", times == 10)

# Calculate calibration parameters
cal_m1 <- calculate_calibration(pseudo_m1)
cal_m2 <- calculate_calibration(pseudo_m2)

# Combine results
calibration_results <- bind_rows(
  mutate(cal_m1, Model = "Model 1: echo"),
  mutate(cal_m2, Model = "Model 2: echo + ECG Group")
) %>%
  select(Model, everything())

print(calibration_results)
