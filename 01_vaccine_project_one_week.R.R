# ============================================================
# Vaccine Efficacy, Waning Protection and Trial Design in R
# Project setup
# ============================================================

folders <- c("data","data/raw","data/processed","R","outputs",
  "outputs/figures","outputs/tables","report")

purrr::walk(folders, ~ if (!dir.exists(.x)) dir.create(.x, recursive = TRUE))

packages <- c(
  "tidyverse",
  "survival",
  "survminer",
  "broom",
  "scales",
  "patchwork",
  "gt",
  "gsDesign",
  "knitr",
  "rmarkdown")

new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]

if (length(new_packages) > 0) {
  install.packages(new_packages)
}

invisible(lapply(packages, library, character.only = TRUE))

source("R/01_vaccine_project_one_week.R")

# ============================================================
# Vaccine Efficacy, Waning Protection and Trial Design in R
# One-week portfolio project
# Author: Antonio Hegar
# ============================================================

library(tidyverse)
library(survival)
library(survminer)
library(broom)
library(scales)
library(patchwork)
library(gt)
library(gsDesign)
library(knitr)

set.seed(20260513)

# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

save_plot <- function(plot, filename, width = 9, height = 6, dpi = 320) {
  ggsave(
    filename = file.path("outputs/figures", filename),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi
  )
}

risk_ratio_ci <- function(cases_vax, n_vax, cases_placebo, n_placebo) {
  risk_vax <- cases_vax / n_vax
  risk_placebo <- cases_placebo / n_placebo
  
  rr <- risk_vax / risk_placebo
  ve <- 1 - rr
  
  se_log_rr <- sqrt(
    (1 / cases_vax) - (1 / n_vax) +
      (1 / cases_placebo) - (1 / n_placebo)
  )
  
  rr_low <- exp(log(rr) - 1.96 * se_log_rr)
  rr_high <- exp(log(rr) + 1.96 * se_log_rr)
  
  tibble(
    risk_vax = risk_vax,
    risk_placebo = risk_placebo,
    rr = rr,
    ve = ve,
    ve_low = 1 - rr_high,
    ve_high = 1 - rr_low
  )
}

bayesian_ve_posterior <- function(cases_vax, cases_placebo, prior_a = 1, prior_b = 1, n_draws = 100000) {
  total_cases <- cases_vax + cases_placebo
  
  # theta = proportion of all observed cases that occurred in vaccine arm
  theta <- rbeta(n_draws, prior_a + cases_vax, prior_b + cases_placebo)
  
  # For equal allocation, VE = 1 - theta / (1 - theta)
  ve_draws <- 1 - theta / (1 - theta)
  
  tibble(ve = ve_draws)
}

# ------------------------------------------------------------
# MODULE 1: Vaccine efficacy from trial-style case counts
# ------------------------------------------------------------

trial_counts <- tribble(
  ~product,              ~cases_vax, ~n_vax, ~cases_placebo, ~n_placebo,
  "Vaccine A",           8,          18000,  160,            18000,
  "Vaccine B",           14,         15000,  120,            15000,
  "Vaccine C",           35,         12000,  95,             12000,
  "Vaccine D",           55,         10000,  105,            10000
)

ve_estimates <- trial_counts %>%
  rowwise() %>%
  mutate(stats = list(risk_ratio_ci(cases_vax, n_vax, cases_placebo, n_placebo))) %>%
  unnest(stats) %>%
  ungroup() %>%
  mutate(
    ve_percent = ve * 100,
    ve_low_percent = ve_low * 100,
    ve_high_percent = ve_high * 100
  )

write_csv(ve_estimates, "outputs/tables/frequentist_ve_estimates.csv")

ve_table <- ve_estimates %>%
  transmute(
    Product = product,
    `Cases vaccinated` = cases_vax,
    `Cases placebo` = cases_placebo,
    `VE (%)` = round(ve_percent, 1),
    `Lower 95% CI (%)` = round(ve_low_percent, 1),
    `Upper 95% CI (%)` = round(ve_high_percent, 1))

write_csv(ve_table, "outputs/tables/frequentist_ve_table.csv")

p_ve_forest <- ve_estimates %>%
  mutate(product = fct_reorder(product, ve_percent)) %>%
  ggplot(aes(x = ve_percent, y = product)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 50, linetype = "dotted") +
  geom_errorbarh(aes(xmin = ve_low_percent, xmax = ve_high_percent), height = 0.18) +
  geom_point(size = 3) +
  scale_x_continuous(labels = function(x) paste0(x, "%")) +
  labs(
    title = "Estimated Vaccine Efficacy from Trial-Style Case Counts",
    subtitle = "Frequentist VE estimate using 1 - risk ratio, with approximate 95% confidence intervals",
    x = "Vaccine efficacy",
    y = NULL,
    caption = "Portfolio analysis using hypothetical trial-style counts for demonstration."
  ) +
  theme_minimal(base_size = 12)

save_plot(p_ve_forest, "01_frequentist_ve_forest_plot.png")

# ------------------------------------------------------------
# MODULE 2: Bayesian probability that VE exceeds thresholds
# ------------------------------------------------------------

bayes_results <- trial_counts %>%
  mutate(draws = pmap(
    list(cases_vax, cases_placebo),
    ~ bayesian_ve_posterior(..1, ..2)
  )) %>%
  select(product, draws) %>%
  unnest(draws)

bayes_summary <- bayes_results %>%
  group_by(product) %>%
  summarise(
    median_ve = median(ve),
    lower_95 = quantile(ve, 0.025),
    upper_95 = quantile(ve, 0.975),
    prob_ve_gt_30 = mean(ve > 0.30),
    prob_ve_gt_50 = mean(ve > 0.50),
    prob_ve_gt_70 = mean(ve > 0.70),
    .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write_csv(bayes_summary, "outputs/tables/bayesian_ve_summary.csv")

p_bayes_density <- bayes_results %>%
  filter(ve > -0.5, ve < 1) %>%
  ggplot(aes(x = ve, fill = product)) +
  geom_density(alpha = 0.35) +
  geom_vline(xintercept = 0.30, linetype = "dashed") +
  geom_vline(xintercept = 0.50, linetype = "dotted") +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    title = "Bayesian Posterior Distributions for Vaccine Efficacy",
    subtitle = "Posterior probability that VE exceeds clinically meaningful thresholds",
    x = "Vaccine efficacy",
    y = "Posterior density",
    fill = "Product",
    caption = "Beta-binomial posterior using case distribution between vaccine and placebo arms."
  ) +
  theme_minimal(base_size = 12)

save_plot(p_bayes_density, "02_bayesian_ve_posterior_density.png")

p_bayes_thresholds <- bayes_summary %>%
  select(product, prob_ve_gt_30, prob_ve_gt_50, prob_ve_gt_70) %>%
  pivot_longer(
    cols = starts_with("prob"),
    names_to = "threshold",
    values_to = "probability") %>%
  mutate(
    threshold = recode(
      threshold,
      prob_ve_gt_30 = "P(VE > 30%)",
      prob_ve_gt_50 = "P(VE > 50%)",
      prob_ve_gt_70 = "P(VE > 70%)")
  ) %>%
  ggplot(aes(x = product, y = probability, fill = threshold)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(
    title = "Posterior Probability That VE Exceeds Key Thresholds",
    subtitle = "Decision-oriented Bayesian summary for regulatory or strategic interpretation",
    x = NULL,
    y = "Posterior probability",
    fill = "Threshold") +
  theme_minimal(base_size = 12)

save_plot(p_bayes_thresholds, "03_bayesian_threshold_probabilities.png")

# ------------------------------------------------------------
# MODULE 3: Simulated real-world cohort VE using Cox model
# ------------------------------------------------------------

n <- 8000

cohort <- tibble(
  id = seq_len(n),
  age = round(rnorm(n, mean = 58, sd = 16)),
  sex = sample(c("Female", "Male"), n, replace = TRUE),
  risk_group = sample(c("Standard risk", "High risk"), n, replace = TRUE, prob = c(0.75, 0.25)),
  vaccinated = rbinom(n, 1, 0.62)) %>%
  mutate(
    age = pmax(age, 18),
    baseline_hazard = 0.0025,
    age_effect = exp((age - 50) * 0.018),
    risk_effect = if_else(risk_group == "High risk", 1.8, 1),
    vaccine_hr = 0.38,
    individual_hazard = baseline_hazard * age_effect * risk_effect * if_else(vaccinated == 1, vaccine_hr, 1),
    event_time = rexp(n, rate = individual_hazard),
    censor_time = runif(n, 90, 240),
    time = pmin(event_time, censor_time),
    outcome = as.integer(event_time <= censor_time),
    vaccinated = factor(vaccinated, levels = c(0, 1), labels = c("Unvaccinated", "Vaccinated"))
  ) %>%
  select(id, age, sex, risk_group, vaccinated, time, outcome)

write_csv(cohort, "data/processed/simulated_vaccine_cohort.csv")

cox_model <- coxph(
  Surv(time, outcome) ~ vaccinated + age + sex + risk_group,
  data = cohort)

cox_summary <- tidy(cox_model, exponentiate = TRUE, conf.int = TRUE)

ve_cox <- cox_summary %>%
  filter(term == "vaccinatedVaccinated") %>%
  transmute(
    term,
    hazard_ratio = estimate,
    conf_low = conf.low,
    conf_high = conf.high,
    ve = 1 - hazard_ratio,
    ve_low = 1 - conf_high,
    ve_high = 1 - conf_low)

write_csv(cox_summary, "outputs/tables/cox_model_summary.csv")
write_csv(ve_cox, "outputs/tables/cox_model_ve_estimate.csv")

km_fit <- survfit(Surv(time, outcome) ~ vaccinated, data = cohort)

p_km <- ggsurvplot(
  km_fit,
  data = cohort,
  conf.int = TRUE,
  risk.table = TRUE,
  ggtheme = theme_minimal(base_size = 12),
  xlab = "Days since cohort entry",
  ylab = "Event-free survival probability",
  title = "Simulated Real-World Vaccine Effectiveness Cohort",
  subtitle = "Kaplan-Meier curves by vaccination status")

ggsave(
  filename = "outputs/figures/04_real_world_cohort_survival_curve.png",
  plot = p_km$plot,
  width = 9,
  height = 6,
  dpi = 320)

# ------------------------------------------------------------
# MODULE 4: Waning protection and booster-timing scenarios
# ------------------------------------------------------------

weeks <- seq(0, 52, by = 1)

waning <- tibble(
  week = weeks,
  ve_no_booster = 0.88 * exp(-0.025 * week),
  ve_booster_26 = if_else(
    week < 26,
    0.88 * exp(-0.025 * week),
    0.82 * exp(-0.018 * (week - 26))
  ),
  ve_booster_39 = if_else(
    week < 39,
    0.88 * exp(-0.025 * week),
    0.82 * exp(-0.018 * (week - 39))
  ),
  ve_high_risk_booster_26 = if_else(
    week < 26,
    0.78 * exp(-0.03 * week),
    0.76 * exp(-0.022 * (week - 26))
  )
) %>%
  pivot_longer(
    cols = starts_with("ve_"),
    names_to = "scenario",
    values_to = "ve"
  ) %>%
  mutate(
    scenario = recode(
      scenario,
      ve_no_booster = "No booster",
      ve_booster_26 = "Booster at 6 months",
      ve_booster_39 = "Booster at 9 months",
      ve_high_risk_booster_26 = "High-risk booster at 6 months"
    )
  )

write_csv(waning, "outputs/tables/waning_scenarios.csv")

p_waning <- waning %>%
  ggplot(aes(x = week, y = ve, linetype = scenario)) +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = 0.50, linetype = "dashed") +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(
    title = "Waning Vaccine Protection and Booster-Timing Scenarios",
    subtitle = "Illustrative scenarios for translating VE decline into strategic booster planning",
    x = "Weeks since primary vaccination",
    y = "Estimated vaccine efficacy",
    linetype = "Scenario",
    caption = "Illustrative simulation for portfolio use; not product-specific."
  ) +
  theme_minimal(base_size = 12)

save_plot(p_waning, "05_waning_booster_scenarios.png")

waning_threshold_table <- waning %>%
  group_by(scenario) %>%
  summarise(
    first_week_below_50 = if_else(
      any(ve < 0.50),
      min(week[ve < 0.50]),
      NA_real_),
    .groups = "drop")

write_csv(waning_threshold_table, "outputs/tables/waning_threshold_table.csv")

# ------------------------------------------------------------
# MODULE 5: Group sequential vaccine trial decision rules
# ------------------------------------------------------------

# This uses a standard group sequential z-boundary design to demonstrate
# interim efficacy/futility thinking. It is a simplified portfolio version
# of vaccine trial operating-characteristic work.

gs <- gsDesign(
  k = 3,
  test.type = 4,
  alpha = 0.025,
  beta = 0.10,
  sfu = gsDesign::sfLDOF,
  sfl = gsDesign::sfLDPocock)

gs_table <- tibble(
  analysis = seq_len(gs$k),
  information_fraction = round(gs$timing, 2),
  efficacy_z_boundary = round(gs$upper$bound, 3),
  futility_z_boundary = round(gs$lower$bound, 3),
  nominal_p_upper = signif(gs$upper$prob[, 1], 3),
  nominal_p_lower = signif(gs$lower$prob[, 1], 3))

write_csv(gs_table, "outputs/tables/group_sequential_boundaries.csv")

gs_plot_data <- gs_table %>%
  select(analysis, information_fraction, efficacy_z_boundary, futility_z_boundary) %>%
  pivot_longer(
    cols = c(efficacy_z_boundary, futility_z_boundary),
    names_to = "boundary_type",
    values_to = "z_boundary") %>%
  mutate(
    boundary_type = recode(
      boundary_type,
      efficacy_z_boundary = "Efficacy boundary",
      futility_z_boundary = "Futility boundary"))

p_gs <- gs_plot_data %>%
  ggplot(aes(x = information_fraction, y = z_boundary, linetype = boundary_type)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  labs(
    title = "Illustrative Group Sequential Trial Boundaries",
    subtitle = "Interim decision rules for efficacy and futility monitoring",
    x = "Information fraction",
    y = "Z boundary",
    linetype = "Boundary",
    caption = "Simplified group sequential design using gsDesign."
  ) +
  theme_minimal(base_size = 12)

save_plot(p_gs, "06_group_sequential_trial_boundaries.png")

# ------------------------------------------------------------
# MODULE 6: Executive summary outputs
# ------------------------------------------------------------

executive_summary <- tibble(
  section = c(
    "Vaccine efficacy",
    "Bayesian decision metric",
    "Real-world effectiveness",
    "Waning protection",
    "Trial decision rules",
    "Strategic interpretation"
  ),
  key_message = c(
    "Frequentist VE estimates summarise relative reduction in risk under trial-style conditions.",
    "Posterior probabilities help express confidence that VE exceeds clinically meaningful thresholds.",
    "Cox-based cohort analysis estimates vaccine effectiveness while adjusting for age, sex and risk group.",
    "Waning scenarios show how durability of protection can affect booster timing and recurring demand.",
    "Group sequential designs demonstrate how interim analyses support stop/go decisions.",
    "The strongest vaccine value story links disease burden, durable protection, evidence certainty, target population and implementation feasibility."
  )
)

write_csv(executive_summary, "outputs/tables/executive_summary_messages.csv")

# Save combined visual panel

combined_panel <- (p_ve_forest / p_bayes_thresholds / p_waning / p_gs) +
  plot_annotation(
    title = "Vaccine Analytics Portfolio: Efficacy, Waning and Trial Decisions",
    subtitle = "R-based workflow for infectious disease evidence generation and strategic interpretation"
  )

save_plot(combined_panel, "00_combined_vaccine_analytics_panel.png", width = 11, height = 14)

# ------------------------------------------------------------
# Print concise console summary
# ------------------------------------------------------------

cat("\nProject complete.\n")
cat("Figures saved to: outputs/figures\n")
cat("Tables saved to: outputs/tables\n")
cat("Main outputs:\n")
cat("- 01_frequentist_ve_forest_plot.png\n")
cat("- 02_bayesian_ve_posterior_density.png\n")
cat("- 03_bayesian_threshold_probabilities.png\n")
cat("- 04_real_world_cohort_survival_curve.png\n")
cat("- 05_waning_booster_scenarios.png\n")
cat("- 06_group_sequential_trial_boundaries.png\n")
cat("- 00_combined_vaccine_analytics_panel.png\n")