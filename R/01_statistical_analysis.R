# ==============================================================================
# 01_statistical_analysis.R
# Tables 1-6 for a cross-sectional prevalence survey: participant
# characteristics, prevalence with exact CIs and an age trend test, case
# detection profile, eye-level analysis with GEE and inter-eye agreement,
# penalised risk-factor model, and awareness.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(logistf)
  library(geepack)
})
source(file.path("R", "utils_stats.R"))
dir.create(file.path("output", "tables"), recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_eye_survey_n430.csv"))
dat$age_group <- factor(dat$age_group, levels = c("40-49", "50-59", "60-69", "70+"))
dat$glaucoma <- factor(ifelse(dat$any_glaucoma == 1, "Glaucoma", "No glaucoma"), levels = c("No glaucoma", "Glaucoma"))
N <- nrow(dat)

exact_prev <- function(x, n) {
  ci <- binom.test(x, n)$conf.int
  sprintf("%d/%d, %.1f%% (%.1f–%.1f)", x, n, 100 * x / n, 100 * ci[1], 100 * ci[2])
}

# ---- Table 1: characteristics by glaucoma status -------------------------------
cont <- c("age_years", "right_iop_mmHg", "left_iop_mmHg", "right_cdr", "left_cdr", "right_va_logmar", "left_va_logmar")
t1a <- do.call(rbind, lapply(cont, function(v) {
  data.frame(Variable = v, Overall = median_iqr(dat[[v]], 2),
             t(tapply(dat[[v]], dat$glaucoma, median_iqr, d = 2)),
             P_value = fmt_p(suppressWarnings(wilcox.test(dat[[v]] ~ dat$glaucoma, exact = FALSE))$p.value),
             check.names = FALSE)
}))
set.seed(2026)  # Monte Carlo Fisher tests
cats <- c("age_group", "diabetes", "hypertension", "cardiac_disease", "smoking", "family_history_glaucoma",
          "corticosteroid_use", "high_myopia", "hyperopia", "iop_ever_measured")
t1b <- do.call(rbind, lapply(cats, function(v) {
  tab <- table(dat[[v]], dat$glaucoma)
  cells <- t(apply(tab, 1, function(r) sprintf("%d (%.1f%%)", r, 100 * r / colSums(tab))))
  colnames(cells) <- colnames(tab)
  data.frame(Variable = paste0(v, ": ", rownames(tab)),
             Overall = sprintf("%d (%.1f%%)", rowSums(tab), 100 * rowSums(tab) / sum(tab)), cells,
             P_value = c(fmt_p(fisher.test(tab, simulate.p.value = nrow(tab) > 2, B = 20000)$p.value),
                         rep("", nrow(tab) - 1)), check.names = FALSE)
}))
save_table(rbind(t1a, t1b), "Table1_characteristics_by_glaucoma_status")

# ---- Table 2: prevalence with exact (Clopper-Pearson) 95% CIs -------------------
by_age <- dat %>% group_by(age_group) %>% summarise(x = sum(any_glaucoma), n = n(), .groups = "drop")
trend <- prop.trend.test(by_age$x, by_age$n)
t2 <- rbind(
  data.frame(Stratum = "Overall (participant level)", Prevalence_95CI = exact_prev(sum(dat$any_glaucoma), N)),
  data.frame(Stratum = paste("Age", by_age$age_group), Prevalence_95CI = mapply(exact_prev, by_age$x, by_age$n)),
  data.frame(Stratum = c("Right eyes", "Left eyes"),
             Prevalence_95CI = c(exact_prev(sum(dat$right_diagnosis == "Glaucoma", na.rm = TRUE), sum(!is.na(dat$right_diagnosis))),
                                 exact_prev(sum(dat$left_diagnosis == "Glaucoma", na.rm = TRUE), sum(!is.na(dat$left_diagnosis))))),
  data.frame(Stratum = "Bilateral among participants with glaucoma",
             Prevalence_95CI = exact_prev(sum(dat$bilateral_glaucoma), sum(dat$any_glaucoma)))
)
t2$Note <- c("", "", "", "", sprintf("Cochran-Armitage trend P = %s", fmt_p(trend$p.value)), "", "", "")
save_table(t2, "Table2_prevalence_exact_CI")

# ---- Table 3: detection profile among participants with glaucoma ---------------
g <- dat[dat$any_glaucoma == 1, ]
t3 <- rbind(
  data.frame(Measure = "Previously diagnosed", Value = exact_prev(sum(g$previous_glaucoma_diagnosis == "Yes"), nrow(g))),
  data.frame(Measure = "Newly detected at survey", Value = exact_prev(sum(g$previous_glaucoma_diagnosis == "No"), nrow(g))),
  data.frame(Measure = paste("Type:", names(table(g$glaucoma_type))),
             Value = sapply(table(g$glaucoma_type), function(k) exact_prev(k, nrow(g))))
)
save_table(t3, "Table3_case_detection_profile")

# ---- Table 4: eye-level analysis ----------------------------------------------
eyes <- dat %>%
  select(participant_id, age_years, starts_with("right_"), starts_with("left_")) %>%
  pivot_longer(-c(participant_id, age_years), names_to = c("eye", ".value"), names_pattern = "(right|left)_(.*)") %>%
  filter(!is.na(diagnosis)) %>%
  mutate(glaucoma_eye = as.integer(diagnosis == "Glaucoma"), iop_per_5 = iop_mmHg / 5) %>%
  arrange(participant_id)
save_table(do.call(rbind, lapply(c("iop_mmHg", "cdr", "va_logmar"), function(v) {
  data.frame(Measure = v, t(tapply(eyes[[v]], eyes$diagnosis, median_iqr, d = 2)), check.names = FALSE)
})), "Table4_eye_level_measures_by_diagnosis")

# GEE logistic model: eyes nested within participants, exchangeable working correlation
gee_fit <- geeglm(glaucoma_eye ~ iop_per_5 + age_years, id = factor(participant_id), data = eyes,
                  family = binomial, corstr = "exchangeable")
co <- summary(gee_fit)$coefficients
gee_tab <- data.frame(Term = rownames(co), OR = round(exp(co$Estimate), 2),
                      Lower_95CI = round(exp(co$Estimate - 1.96 * co$Std.err), 2),
                      Upper_95CI = round(exp(co$Estimate + 1.96 * co$Std.err), 2),
                      P_value = fmt_p(co$`Pr(>|W|)`))
gee_tab <- gee_tab[-1, ]
gee_tab$Working_correlation_alpha <- c(round(gee_fit$geese$alpha, 3), rep("", nrow(gee_tab) - 1))
save_table(gee_tab, "Table4B_GEE_eye_level_model")

# Inter-eye agreement: ICC(1) for IOP and CDR from one-way ANOVA
icc1 <- function(a, b) {
  long <- data.frame(id = rep(seq_along(a), 2), y = c(a, b))
  long <- long[complete.cases(long), ]
  m <- anova(lm(y ~ factor(id), data = long))
  msb <- m["factor(id)", "Mean Sq"]; msw <- m["Residuals", "Mean Sq"]
  (msb - msw) / (msb + msw)
}
save_table(data.frame(Measure = c("IOP", "CDR", "Visual acuity (logMAR)"),
                      ICC1 = round(c(icc1(dat$right_iop_mmHg, dat$left_iop_mmHg), icc1(dat$right_cdr, dat$left_cdr),
                                     icc1(dat$right_va_logmar, dat$left_va_logmar)), 3)),
           "Table4C_inter_eye_ICC")

# ---- Table 5: participant-level risk factors (Firth penalised logistic) --------
rf <- dat %>% mutate(age_per_10y = age_years / 10,
                     family_history_yes = as.integer(family_history_glaucoma == "Yes"),
                     steroid_yes = as.integer(corticosteroid_use == "Yes"))
rf <- rf[complete.cases(rf[, c("any_glaucoma", "age_per_10y", "diabetes", "hypertension", "family_history_yes", "high_myopia", "steroid_yes")]), ]
firth <- logistf(any_glaucoma ~ age_per_10y + diabetes + hypertension + family_history_yes + high_myopia + steroid_yes, data = rf)
t5 <- data.frame(Term = names(coef(firth)), OR = round(exp(coef(firth)), 2),
                 Lower_95CI = round(exp(firth$ci.lower), 2), Upper_95CI = round(exp(firth$ci.upper), 2),
                 P_value = fmt_p(firth$prob))[-1, ]
t5$N <- nrow(rf); t5$Events <- sum(rf$any_glaucoma)
save_table(t5, "Table5_firth_risk_factor_model")

# ---- Table 6: awareness ---------------------------------------------------------
heard <- dat$heard_of_glaucoma == "Yes"
t6 <- rbind(
  data.frame(Measure = "Heard of glaucoma (all)", Value = exact_prev(sum(heard, na.rm = TRUE), sum(!is.na(heard)))),
  data.frame(Measure = paste("Heard of glaucoma:", levels(dat$glaucoma)),
             Value = sapply(levels(dat$glaucoma), function(l) {
               h <- heard[dat$glaucoma == l]; exact_prev(sum(h, na.rm = TRUE), sum(!is.na(h))) })),
  data.frame(Measure = paste("Heard of glaucoma: age", levels(dat$age_group)),
             Value = sapply(levels(dat$age_group), function(l) {
               h <- heard[dat$age_group == l]; exact_prev(sum(h, na.rm = TRUE), sum(!is.na(h))) })),
  data.frame(Measure = "Knows glaucoma can cause blindness (among those who had heard)",
             Value = exact_prev(sum(dat$knows_blindness_risk == "Yes", na.rm = TRUE), sum(!is.na(dat$knows_blindness_risk))))
)
t6$P_value <- c("", fmt_p(fisher.test(table(dat$glaucoma, dat$heard_of_glaucoma))$p.value), "",
                fmt_p(prop.trend.test(tapply(heard, dat$age_group, sum, na.rm = TRUE),
                                      tapply(!is.na(heard), dat$age_group, sum))$p.value),
                rep("", 4))
save_table(t6, "Table6_awareness")

message("Tables written to output/tables")
