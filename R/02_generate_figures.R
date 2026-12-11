# ==============================================================================
# 02_generate_figures.R
# 300-dpi figures: prevalence by age group with exact CIs, eye-level IOP and
# CDR by diagnosis, risk-factor forest plot and awareness by age group.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
dir.create(file.path("output", "figures"), recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 12))

dat <- read.csv(file.path("data", "synthetic_eye_survey_n430.csv"))
dat$age_group <- factor(dat$age_group, levels = c("40-49", "50-59", "60-69", "70+"))

# Figure 1: prevalence by age group
prev <- dat %>% group_by(age_group) %>% summarise(x = sum(any_glaucoma), n = n(), .groups = "drop") %>%
  rowwise() %>% mutate(p = x / n, lo = binom.test(x, n)$conf.int[1], hi = binom.test(x, n)$conf.int[2]) %>% ungroup()
f1 <- ggplot(prev, aes(age_group, p)) +
  geom_col(fill = "#0072B2", width = 0.6) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  geom_text(aes(y = hi, label = sprintf("%d/%d", x, n)), vjust = -0.6, size = 3.6) +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Age group (years)", y = "Glaucoma prevalence (exact 95% CI)")
ggsave(file.path("output", "figures", "Figure1_prevalence_by_age.png"), f1, width = 6.5, height = 5, dpi = 300)

# Figure 2: eye-level IOP and CDR by diagnosis
eyes <- dat %>%
  select(participant_id, starts_with("right_"), starts_with("left_")) %>%
  pivot_longer(-participant_id, names_to = c("eye", ".value"), names_pattern = "(right|left)_(.*)") %>%
  filter(!is.na(diagnosis)) %>% mutate(diagnosis = factor(diagnosis, levels = c("Normal", "Suspect", "Glaucoma")))
dx_cols <- c(Normal = "#56B4E9", Suspect = "#F0E442", Glaucoma = "#D55E00")
panel <- function(v, lab) ggplot(eyes, aes(diagnosis, .data[[v]], fill = diagnosis)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) + geom_jitter(width = 0.15, height = 0, size = 0.6, alpha = 0.35) +
  scale_fill_manual(values = dx_cols, guide = "none") + labs(x = "Eye diagnosis", y = lab)
f2 <- panel("iop_mmHg", "IOP (mmHg)") + panel("cdr", "Cup-to-disc ratio") + plot_annotation(tag_levels = "A")
ggsave(file.path("output", "figures", "Figure2_eye_measures_by_diagnosis.png"), f2, width = 10, height = 4.8, dpi = 300)

# Figure 3: Firth risk-factor model
rf <- read.csv(file.path("output", "tables", "Table5_firth_risk_factor_model.csv"))
rf$Term <- factor(rf$Term, levels = rev(rf$Term))
f3 <- ggplot(rf, aes(OR, Term)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = Lower_95CI, xmax = Upper_95CI), colour = "#0072B2") +
  scale_x_log10() + labs(x = "Odds ratio (Firth, log scale)", y = NULL)
ggsave(file.path("output", "figures", "Figure3_risk_factor_forest.png"), f3, width = 7, height = 4.5, dpi = 300)

# Figure 4: awareness by age group
aw <- dat %>% filter(!is.na(heard_of_glaucoma)) %>% group_by(age_group) %>%
  summarise(p = mean(heard_of_glaucoma == "Yes"), .groups = "drop")
f4 <- ggplot(aw, aes(age_group, p)) + geom_col(fill = "#009E73", width = 0.6) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  labs(x = "Age group (years)", y = "Had heard of glaucoma")
ggsave(file.path("output", "figures", "Figure4_awareness_by_age.png"), f4, width = 6, height = 4.5, dpi = 300)

message("Figures written to output/figures")
