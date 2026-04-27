library(tidyverse)
library(vdemdata)
library(fixest)
library(fwildclusterboot)
library(Synth)
library(modelsummary)
library(psych)
library(lme4)

# data V-dem

data("vdem")  
countries <- c("Georgia",
               "Ukraine",
               "Moldova",
               "Armenia",
               "Azerbaijan",
               "Belarus",
               "Kazakhstan")

dataset <- vdem %>%
  filter(country_name %in% countries) %>%
  filter(year >= 2010 & year <= 2024) %>%
  select(
    country_name,
    year,
    v2juhcind, 
    v2juncind, 
    v2jucomp, 
    v2x_libdem,
    v2x_corr,
    v2elmulpar
  ) %>%
  arrange(country_name, year)

dataset <- dataset %>%
  mutate(
    eu_aa = ifelse(country_name %in% c("Georgia","Ukraine","Moldova"),1,0),
    post2014 = ifelse(year >= 2014,1,0),
    did = eu_aa * post2014,
    event_time = year - 2014
  )

# data WB

dataset2 <- read.csv("d://data_gdppc_wb.csv")
dataset$gdp_pc <- dataset2$gdp_pc
dataset$ln_gdp_pc <- log(dataset$gdp_pc)


# ------------- composite judicial independence index using PCA --------------

pca_data <- dataset %>%
  select(v2juhcind,
         v2juncind,
         v2jucomp
         )

pca_scaled <- scale(pca_data)

pca_model <- prcomp(pca_scaled, center = TRUE, scale. = TRUE)

summary(pca_model)
pca_model$rotation

dataset$judicial_ind <- pca_model$x[,1]
dataset <- dataset %>%
  mutate(judicial_ind = scale(judicial_ind)[,1])

# Kaiser–Meyer–Olkin test
kmo_result <- KMO(pca_data)
kmo_result

# Bartlett’s Test
cortest.bartlett(pca_data)

# Cronbach’s Alpha
alpha(pca_data)

# ----------------- Difference-in-Differences --------------------------

# Convert ID variables 
dataset$country_name <- as.factor(dataset$country_name)
dataset$year         <- as.integer(dataset$year)

# model 1: DID
m1 <- feols(judicial_ind ~ eu_aa:post2014 | country_name + year, data = dataset)
summary(m1)

# bootstrap for model1
boot_test <- boottest(
  m1,
  param = "eu_aa:post2014",
  clustid = "country_name",
  B = 9999,
  type = "webb"
)

boot_test

# model 2: + controls
m2 <- feols(judicial_ind ~ eu_aa*post2014 + v2x_libdem + v2x_corr + ln_gdp_pc |
              country_name + year,
            cluster = ~country_name,
            data = dataset)
summary(m2)

# bootstrap for model2
boot_test2 <- boottest(
  m2,
  param = "eu_aa:post2014",
  clustid = "country_name",
  B = 9999,
  type = "webb"
)

boot_test2


# ----- Alternative (AA entry into force)--------------------
# Moldova: Post = 1 from 2016; Georgia + Ukraine: Post = 1 from 2017

dataset <- dataset %>%
  mutate(
    post_alt = case_when(
      country_name == "Moldova"  & year >= 2016 ~ 1,
      country_name == "Georgia"  & year >= 2017 ~ 1,
      country_name == "Ukraine"  & year >= 2017 ~ 1,
      TRUE ~ 0
    ),
    did_alt = eu_aa * post_alt
  )

m3 <- feols(
  judicial_ind ~ did_alt | country_name + year,
  cluster = ~country_name,
  data = dataset
)
summary(m3)

m4 <- feols(
  judicial_ind ~ did_alt + v2x_libdem + v2x_corr + ln_gdp_pc |
    country_name + year,
  cluster = ~country_name,
  data = dataset
)
summary(m4)

boot_m3 <- boottest(
  m3,
  param    = "did_alt",
  clustid  = "country_name",
  B        = 9999,
  type     = "webb"
)
boot_m3

boot_m4 <- boottest(
  m4,
  param    = "did_alt",
  clustid  = "country_name",
  B        = 9999,
  type     = "webb"
)
boot_m4

modelsummary(
  list(
    "Baseline (Post = 2014)"        = m2,
    "Alt. Timing (Post = 2016/17)"  = m4
  ),
  coef_map = c(
    "eu_aa:post2014"  = "EU AA × Post-2014",
    "did_alt"         = "EU AA × Post (Alt. Timing)",
    "v2x_libdem"      = "Liberal Democracy Index",
    "v2x_corr"        = "Political Corruption",
    "ln_gdp_pc"       = "ln(GDP per capita)"
  ),
  stars    = c("*" = 0.1, "**" = 0.05, "***" = 0.01),
  gof_map  = c("nobs", "r.squared", "adj.r.squared"),
  title    = "Table Robustness: Alternative Treatment Timing"
)

# ---------------------------------- Event Study ---------------------------

dataset <- dataset |>
  mutate(treat_year = ifelse(eu_aa == 1, 2014, Inf))
 
event_model <- feols(
  judicial_ind ~ sunab(treat_year, year) + v2x_libdem + v2x_corr + ln_gdp_pc |
    country_name + year,
  cluster = ~country_name,
  data = dataset
)

summary(event_model)

# joint wild bootstrap test - post-effect
boot_post <- boottest(
  event_model,
  param = c("year::-4:cohort::2014",
            "year::-3:cohort::2014",
            "year::-2:cohort::2014",
#           "year::-1:cohort::2014",
            "year::0:cohort::2014",
            "year::1:cohort::2014",
            "year::2:cohort::2014",
            "year::3:cohort::2014",
            "year::4:cohort::2014",
            "year::5:cohort::2014",
            "year::6:cohort::2014",
            "year::7:cohort::2014",
            "year::8:cohort::2014",
            "year::9:cohort::2014",
            "year::10:cohort::2014"),
  clustid = "country_name",
  B = 9999,
  type = "webb"
)

boot_post

# joint wild bootstrap test - parallel trends
boot_pretrend <- boottest(
  event_model,
  param = c("year::-4:cohort::2014",
            "year::-3:cohort::2014",
            "year::-2:cohort::2014"),
  clustid = "country_name",
  B = 9999,
  type = "webb"
)

boot_pretrend

# figure
iplot(
  event_model,
  ref.line = -1,
  ci_level = 0.95,
  xlab = "Years Relative to Treatment",
  ylab = "Estimated Effect on Judicial Independence",
  main = "Event Study: EU Association Agreements and Judicial Independence",
  col = "black",
  pch = 16,
  lwd = 2,
  grid = TRUE
)


# ----------------Placebo Test (false treatment year 2011 and 2012)----------

dataset <- dataset %>%
  mutate(
    post_placebo2011 = ifelse(year >= 2011, 1, 0),
    did_placebo2011  = eu_aa * post_placebo2011
  )

m_placebo2011 <- feols(
  judicial_ind ~ did_placebo2011 + v2x_libdem + v2x_corr + ln_gdp_pc |
    country_name + year,
  cluster = ~country_name,
  data = dataset
)
summary(m_placebo2011)

boot_placebo2011 <- boottest(
  m_placebo2011,
  param   = "did_placebo2011",
  clustid = "country_name",
  B       = 9999,
  type    = "webb"
)
boot_placebo2011


dataset <- dataset %>%
  mutate(
    post_placebo2012 = ifelse(year >= 2012, 1, 0),
    did_placebo2012  = eu_aa * post_placebo2012
  )

m_placebo2012 <- feols(
  judicial_ind ~ did_placebo2012 + v2x_libdem + v2x_corr + ln_gdp_pc |
    country_name + year,
  cluster = ~country_name,
  data = dataset
)
summary(m_placebo2012)

boot_placebo2012 <- boottest(
  m_placebo2012,
  param   = "did_placebo2012",
  clustid = "country_name",
  B       = 9999,
  type    = "webb"
)
boot_placebo2012

modelsummary(
  list(
    "Baseline (Post = 2014)"   = m2,
    "Placebo (Post = 2011)"    = m_placebo2011,
    "Placebo (Post = 2012)"    = m_placebo2012
  ),
  coef_map = c(
    "eu_aa:post2014"    = "EU AA × Post-2014 (Baseline)",
    "did_placebo2011"   = "EU AA × Post-2011 (Placebo)",
    "did_placebo2012"   = "EU AA × Post-2012 (Placebo)",
    "v2x_libdem"        = "Liberal Democracy Index",
    "v2x_corr"          = "Political Corruption",
    "ln_gdp_pc"         = "ln(GDP per capita)"
  ),
  stars   = c("*" = 0.1, "**" = 0.05, "***" = 0.01),
  gof_map = c("nobs", "r.squared", "adj.r.squared"),
  title   = "Table  Placebo Tests: False Treatment Years"
)



# ----------------Robustness: excluding Armenia (SUTVA concern)---------------


dataset_no_arm <- dataset %>%
  filter(country_name != "Armenia")

m_no_arm <- feols(
  judicial_ind ~ eu_aa*post2014 + v2x_libdem + v2x_corr + ln_gdp_pc |
    country_name + year,
  cluster = ~country_name,
  data = dataset_no_arm
)
summary(m_no_arm)

modelsummary(
  list(
    "Baseline"          = m2,
    "Alt. Timing"       = m4,
    "Placebo 2011"      = m_placebo2011,
    "Placebo 2012"      = m_placebo2012,
    "Excl. Armenia"     = m_no_arm
  ),
  coef_map = c(
    "eu_aa:post2014"  = "EU AA × Post-2014",
    "did_alt"         = "EU AA × Post (Alt. Timing)",
    "did_placebo2011" = "EU AA × Post-2011 (Placebo)",
    "did_placebo2012" = "EU AA × Post-2012 (Placebo)",
    "v2x_libdem"      = "Liberal Democracy Index",
    "v2x_corr"        = "Political Corruption",
    "ln_gdp_pc"       = "ln(GDP per capita)"
  ),
  stars   = c("*" = 0.1, "**" = 0.05, "***" = 0.01),
  gof_map = c("nobs", "r.squared", "adj.r.squared"),
  title   = "Table  Robustness Checks: Alternative Timing, Placebo Tests, and Exclusion of Armenia"
)


# ---------------Minimum Detectable Effect (MDE) / Power Analysis--------------

n_total    <- 105      
n_clusters <- 7        
n_treated  <- 3       
t_periods  <- 15     
alpha      <- 0.05     
power      <- 0.80   

sigma <- sigma(m2)  

icc_model <- lmer(
  judicial_ind ~ (1 | country_name),
  data = dataset
)
icc_val <- as.numeric(
  VarCorr(icc_model)$country_name[1] /
    (VarCorr(icc_model)$country_name[1] + sigma(icc_model)^2)
)
cat("Estimated ICC:", round(icc_val, 3), "\n")


m_per_cluster <- t_periods
deff <- 1 + (m_per_cluster - 1) * icc_val
cat("Design Effect (DEFF):", round(deff, 3), "\n")

n_eff <- n_total / deff
cat("Effective N:", round(n_eff, 2), "\n")

df    <- n_clusters - 2
t_crit <- qt(1 - alpha / 2, df = df)
t_pow  <- qt(power, df = df)
cat("t critical (alpha=0.05, df=5):", round(t_crit, 3), "\n")
cat("t power    (80%, df=5):",        round(t_pow,  3), "\n")

p_treat <- n_treated / n_clusters
mde <- (t_crit + t_pow) * sigma / sqrt(n_eff * p_treat * (1 - p_treat))
cat("\n--- MDE Results ---\n")
cat("Sigma (RMSE from m2):    ", round(sigma, 4),   "\n")
cat("ICC:                     ", round(icc_val, 4), "\n")
cat("Proportion treated (p):  ", round(p_treat, 4), "\n")
cat("MDE (in SD units):       ", round(mde, 4),     "\n")

baseline_coef <- 0.152
cat("\nBaseline coefficient:    ", baseline_coef, "\n")
cat("MDE as % of baseline:    ",
    round(mde / baseline_coef * 100, 1), "%\n")
cat("MDE vs 1 SD of outcome:  ",
    round(mde, 3), "SD\n")

effect_sizes <- seq(0.1, 1.5, by = 0.05)
power_vals   <- pt(
  sqrt(n_eff * p_treat * (1 - p_treat)) *
    effect_sizes / sigma - t_crit,
  df = df
)


# ------------- Robustness test: Synthetic Control (Ukraine) -----------------

dataset$country_id <- as.numeric(as.factor(dataset$country_name))

countries <- dataset %>%
  select(country_name, country_id) %>%
  distinct()
treat_ua <- countries$country_id[countries$country_name == "Ukraine"]

controls <- countries$country_id[
  countries$country_name %in% c(
    "Armenia",
    "Azerbaijan",
    "Kazakhstan",
    "Belarus"
  )
]

dataprep_ua <- dataprep(
  foo = dataset,
  
  predictors = c("v2x_libdem","v2x_corr","ln_gdp_pc"),
  predictors.op = "mean",
  
  dependent = "judicial_ind",
  
  unit.variable = "country_id",
  time.variable = "year",
  
  treatment.identifier = treat_ua,
  controls.identifier = controls,
  
  time.predictors.prior = 2010:2013,
  time.optimize.ssr = 2010:2013,
  
  time.plot = 2010:2024
)

synth_ua <- synth(dataprep_ua)

path.plot(
  synth.res = synth_ua,
  dataprep.res = dataprep_ua,
  Ylab = "Judicial Independence",
  Xlab = "Year",
  Legend = c("Ukraine","Synthetic Ukraine")
)
abline(v = 2014, lty = 2)

gaps.plot(
  synth.res = synth_ua,
  dataprep.res = dataprep_ua,
  Ylab = "Gap in Judicial Independence",
  Xlab = "Year"
)
abline(v = 2014, lty = 2)
 


# write_csv(dataset, "d://judicial_independence_dataset.csv")

