################################################################################
# REVISION SCRIPT  
################################################################################

library(tidyverse)
library(vdemdata)
library(fixest)
library(fwildclusterboot)
library(plm)
library(psych)
library(readxl)

set.seed(123)
dqrng::dqset.seed(123)

safe_boottest <- function(model, param, clustid = "country_name",
                           B = 9999, type = "webb") {

  shadowed <- intersect(c("year", "country_name", clustid), ls(envir = .GlobalEnv))
  if (length(shadowed) > 0) {
    warning("Global object(s) shadow FE/cluster variable name(s): ",
            paste(shadowed, collapse = ", "),
            ". Consider rm()-ing them or restarting a clean R session.")
  }

  boot <- tryCatch(
    boottest(model, param = param, clustid = clustid, B = B, type = type),
    error = function(e) {
      message("boottest() failed (", conditionMessage(e),
               "); falling back to cluster-robust p-value.")
      NULL
    }
  )

  if (is.null(boot)) {
    ct <- coeftable(summary(model, cluster = clustid))
    list(p_val  = if (param %in% rownames(ct)) ct[param, "Pr(>|t|)"] else NA,
         method = "cluster-robust (bootstrap unavailable)")
  } else {
    list(p_val = boot$p_val, method = "wild cluster bootstrap")
  }
}

# ------------------------------------------------------------------------
# 0. Base data  
# ------------------------------------------------------------------------

data("vdem")

countries <- c("Georgia", "Ukraine", "Moldova",
               "Armenia", "Azerbaijan", "Belarus", "Kazakhstan")

dataset <- vdem %>%
  filter(country_name %in% countries) %>%
  filter(year >= 2010 & year <= 2024) %>%
  select(country_name, year, v2juhcind, v2juncind, v2jucomp,
         v2x_libdem, v2x_corr) %>%
  arrange(country_name, year)

dataset <- dataset %>%
  mutate(
    eu_aa      = ifelse(country_name %in% c("Georgia", "Ukraine", "Moldova"), 1, 0),
    post2014   = ifelse(year >= 2014, 1, 0),
    did        = eu_aa * post2014,
    event_time = year - 2014,
    treat_year = ifelse(eu_aa == 1, 2014, Inf)
  )

# World Bank GDP per capita  
dataset2 <- read.csv("d://data_gdppc_wb.csv")
dataset$gdp_pc    <- dataset2$gdp_pc
dataset$ln_gdp_pc <- log(dataset$gdp_pc)

dataset$country_name <- as.factor(dataset$country_name)
dataset$year         <- as.integer(dataset$year)

# Composite Judicial Independence Index (PCA) 
pca_data   <- dataset %>% select(v2juhcind, v2juncind, v2jucomp)
pca_scaled <- scale(pca_data)
pca_model  <- prcomp(pca_scaled, center = TRUE, scale. = TRUE)

dataset$judicial_ind <- scale(pca_model$x[, 1])[, 1]


################################################################################
# 1  
################################################################################

components  <- c("v2juhcind", "v2juncind", "v2jucomp")
comp_labels <- c(v2juhcind = "High court independence",
                  v2juncind = "Lower court independence",
                  v2jucomp  = "Compliance with judiciary")

run_component_models <- function(dv) {
  f_base <- as.formula(paste0(dv, " ~ eu_aa:post2014 | country_name + year"))
  f_ext  <- as.formula(paste0(dv,
              " ~ eu_aa*post2014 + v2x_libdem + v2x_corr + ln_gdp_pc | country_name + year"))

  m_base <- feols(f_base, data = dataset, cluster = ~country_name)
  m_ext  <- feols(f_ext,  data = dataset, cluster = ~country_name)

  boot_base <- safe_boottest(m_base, param = "eu_aa:post2014")
  boot_ext  <- safe_boottest(m_ext,  param = "eu_aa:post2014")

  tibble(
    dv          = dv,
    label       = comp_labels[[dv]],
    beta_base   = coef(m_base)["eu_aa:post2014"],
    se_base     = se(m_base)["eu_aa:post2014"],
    p_base_boot = boot_base$p_val,
    beta_ext    = coef(m_ext)["eu_aa:post2014"],
    se_ext      = se(m_ext)["eu_aa:post2014"],
    p_ext_boot  = boot_ext$p_val
  )
}

component_results <- map_dfr(components, run_component_models) %>%
  mutate(
    p_base_holm = p.adjust(p_base_boot, method = "holm"),
    p_ext_holm  = p.adjust(p_ext_boot,  method = "holm")
  )

print(component_results, width = Inf)


################################################################################
# 2
################################################################################

dataset <- dataset %>%
  arrange(country_name, year) %>%
  group_by(country_name) %>%
  mutate(d_ln_gdp_pc = ln_gdp_pc - dplyr::lag(ln_gdp_pc)) %>%
  ungroup()

m_ext_level <- feols(
  judicial_ind ~ eu_aa*post2014 + v2x_libdem + v2x_corr + ln_gdp_pc |
    country_name + year,
  cluster = ~country_name, data = dataset
)

m_ext_diff <- feols(
  judicial_ind ~ eu_aa*post2014 + v2x_libdem + v2x_corr + d_ln_gdp_pc |
    country_name + year,
  cluster = ~country_name, data = dataset
)

etable(m_ext_level, m_ext_diff, headers = c("Level ln(GDP pc)", "\u0394 ln(GDP pc)"))

boot_ext_level <- safe_boottest(m_ext_level, param = "eu_aa:post2014")
boot_ext_diff  <- safe_boottest(m_ext_diff,  param = "eu_aa:post2014")
boot_ext_level
boot_ext_diff

pdata <- pdata.frame(dataset, index = c("country_name", "year"))

check_unit_root <- function(varname) {
  res <- tryCatch(
    purtest(pdata[[varname]], test = "madwu", lags = "SIC", pmax = 1, exo = "trend"),
    error = function(e) NULL
  )
  tibble(variable = varname,
         statistic = if (!is.null(res)) res$statistic$statistic else NA,
         p_value   = if (!is.null(res)) res$statistic$p.value   else NA)
}

unit_root_results <- map_dfr(c("ln_gdp_pc", "d_ln_gdp_pc", "v2x_libdem", "v2x_corr"),
                              check_unit_root)
print(unit_root_results, width = Inf)


################################################################################
# 3 
################################################################################

wid_raw <- read_excel("d://WID_Data_25082026-081338.xlsx", sheet = "Data")
names(wid_raw) <- trimws(names(wid_raw))

wid_wide <- wid_raw %>%
  mutate(country_name = trimws(Country),
         var_code     = str_extract(Variable, "^[a-z]+"),
         year         = Year, value = Value) %>%
  filter(country_name %in% countries) %>%
  select(country_name, year, var_code, value) %>%
  pivot_wider(names_from = var_code, values_from = value) %>%
  rename(sptinc_top10 = sptinc, gini_wid = gptinc)

cor(wid_wide$sptinc_top10, wid_wide$gini_wid, use = "complete.obs")

dataset <- dataset %>%
  left_join(wid_wide %>% select(country_name, year, gini_wid),
            by = c("country_name", "year"))

m_ext_gini <- feols(
  judicial_ind ~ eu_aa*post2014 + v2x_libdem + v2x_corr + d_ln_gdp_pc + gini_wid |
    country_name + year,
  cluster = ~country_name, data = dataset
)

etable(m_ext_diff, m_ext_gini, headers = c("No inequality control", "WID Gini"))

boot_ext_gini <- safe_boottest(m_ext_gini, param = "eu_aa:post2014")
boot_ext_gini

flag_extrapolated <- function(df) {
  df <- df %>% arrange(year)
  v  <- round(df$gini_wid, 6)
  k  <- 0
  while (k < length(v) - 1 && v[length(v) - k - 1] == v[length(v)]) k <- k + 1
  df$last_live_year  <- df$year[length(v) - k] - 1
  df
}

wid_wide <- wid_wide %>%
  group_by(country_name) %>%
  group_modify(~ flag_extrapolated(.x)) %>%
  ungroup()

dataset <- dataset %>%
  left_join(wid_wide %>% select(country_name, year, last_live_year),
            by = c("country_name", "year")) %>%
  mutate(gini_wid_live = ifelse(year > last_live_year, NA, gini_wid))

m_ext_gini_live <- feols(
  judicial_ind ~ eu_aa*post2014 + v2x_libdem + v2x_corr + d_ln_gdp_pc + gini_wid_live |
    country_name + year,
  cluster = ~country_name,
  data = dataset %>% filter(!is.na(gini_wid_live))
)

etable(m_ext_gini, m_ext_gini_live,
       headers = c("Full WID series", "Non-extrapolated years only"))


################################################################################
# ROBUSTNESS 
################################################################################

final_summary <- tibble(
  specification = c("Level GDP, no inequality control (original)",
                     "\u0394 GDP, no inequality control",
                     "\u0394 GDP + WID Gini"),
  beta   = c(coef(m_ext_level)["eu_aa:post2014"],
             coef(m_ext_diff)["eu_aa:post2014"],
             coef(m_ext_gini)["eu_aa:post2014"]),
  se     = c(se(m_ext_level)["eu_aa:post2014"],
             se(m_ext_diff)["eu_aa:post2014"],
             se(m_ext_gini)["eu_aa:post2014"]),
  p_val           = c(boot_ext_level$p_val, boot_ext_diff$p_val, boot_ext_gini$p_val),
  inference_method = c(boot_ext_level$method, boot_ext_diff$method, boot_ext_gini$method),
  n_obs  = c(nobs(m_ext_level), nobs(m_ext_diff), nobs(m_ext_gini))
)

print(final_summary, width = Inf)

#write_csv(component_results, "component_results.csv")
#write_csv(final_summary, "final_robustness_summary.csv")
