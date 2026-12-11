# ==============================================================================
# 00_generate_synthetic_data.R
# Builds a synthetic community-based eye survey of adults aged 40 years or
# older (n = 430): risk factors, glaucoma awareness, and per-eye intraocular
# pressure (IOP), cup-to-disc ratio (CDR), best-corrected visual acuity and
# final diagnosis.
#
# All variables are drawn from a Gaussian copula built only from aggregate
# parameters (quantiles, category proportions and latent correlations), so
# the two eyes of one participant stay correlated. Glaucoma subtype is drawn
# from aggregate proportions. Simple consistency rules are then applied.
# No real participant record is used.
# ==============================================================================

source(file.path("R", "utils_synthetic.R"))

# ---- Aggregate simulation parameters (quantile curves + latent correlations) ----
spec_margins <- list(
  age_years = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(40, 40, 40, 41, 42, 44, 45, 47, 48, 49, 51, 54, 55, 56.4, 59.85, 61, 63, 65, 67, 70, 73, 80, 81.75)),
  diabetes = list(type = "categorical",
    levels = c("No", "Yes"),
    prob = c(0.79, 0.21)),
  hypertension = list(type = "categorical",
    levels = c("No", "Yes"),
    prob = c(0.747, 0.253)),
  cardiac_disease = list(type = "categorical",
    levels = c("No", "Yes"),
    prob = c(0.93, 0.07)),
  smoking = list(type = "categorical",
    levels = c("No", "Yes"),
    prob = c(0.853, 0.147)),
  family_history_glaucoma = list(type = "categorical",
    levels = c("No", "Don't know", "Yes"),
    prob = c(0.668, 0.283, 0.049)),
  corticosteroid_use = list(type = "categorical",
    levels = c("No", "Don't know", "Yes"),
    prob = c(0.438, 0.375, 0.186)),
  high_myopia = list(type = "categorical",
    levels = c("No", "Yes"),
    prob = c(0.851, 0.149)),
  hyperopia = list(type = "categorical",
    levels = c("No", "Yes"),
    prob = c(0.891, 0.109)),
  previous_glaucoma_diagnosis = list(type = "categorical",
    levels = c("No", "Yes"),
    prob = c(0.9, 0.1)),
  heard_of_glaucoma = list(type = "categorical",
    levels = c("No", "Yes"),
    prob = c(0.585, 0.415)),
  knows_blindness_risk = list(type = "categorical",
    levels = c("No", "Don't know", "Yes"),
    prob = c(0.112, 0.439, 0.45)),
  iop_ever_measured = list(type = "categorical",
    levels = c("No", "Don't know", "Yes"),
    prob = c(0.771, 0.044, 0.185)),
  right_iop_mmHg = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(10, 10, 10, 11, 11, 11, 11, 11, 12, 12, 12, 12, 12, 13, 13, 13, 13, 13, 14, 14, 16, 25.72, 28.15)),
  left_iop_mmHg = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 12, 13, 13, 13, 13, 13, 14, 14, 15, 16, 26, 28.5)),
  right_cdr = list(type = "numeric", digits = 2,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.35, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.45, 0.7, 0.9, 0.95)),
  left_cdr = list(type = "numeric", digits = 2,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.35, 0.35, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.45, 0.6, 0.8, 0.85)),
  right_va_logmar = list(type = "numeric", digits = 3,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0, 0, 0, 0, 0, 0, 0.176, 0.176, 0.176, 0.176, 0.301, 0.301, 0.301, 0.301, 0.477, 0.477, 0.602, 0.602, 0.778, 1, 1.301, 1.727, 1.834)),
  left_va_logmar = list(type = "numeric", digits = 3,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0, 0, 0, 0, 0, 0, 0.176, 0.176, 0.176, 0.176, 0.176, 0.301, 0.301, 0.477, 0.477, 0.477, 0.602, 0.6408, 0.778, 1, 1.301, 1.778, 1.897)),
  right_diagnosis = list(type = "categorical",
    levels = c("Normal", "Suspect", "Glaucoma"),
    prob = c(0.895, 0.007, 0.098)),
  left_diagnosis = list(type = "categorical",
    levels = c("Normal", "Suspect", "Glaucoma"),
    prob = c(0.9, 0.009, 0.091))
)

# Latent (normal-scale) correlation matrix, rows/columns in the order above
spec_corr <- matrix(c(
   1.00, 0.41, 0.52, 0.48,-0.14, 0.09, 0.09, 0.19, 0.12, 0.15, 0.05,-0.04, 0.25, 0.13, 0.16, 0.07, 0.11, 0.51, 0.50, 0.14, 0.20,
   0.41, 1.00, 0.56, 0.17, 0.09, 0.02, 0.02, 0.10,-0.24, 0.05, 0.06,-0.15, 0.15,-0.07, 0.05, 0.03, 0.09, 0.33, 0.23, 0.02, 0.12,
   0.52, 0.56, 1.00, 0.54,-0.20, 0.05,-0.02, 0.10, 0.02, 0.09, 0.11, 0.07, 0.14,-0.04, 0.03, 0.05, 0.15, 0.32, 0.30, 0.10, 0.16,
   0.48, 0.17, 0.54, 1.00,-0.12, 0.13,-0.04, 0.35,-0.11, 0.01, 0.19, 0.06, 0.13, 0.01, 0.03,-0.11,-0.05, 0.32, 0.38, 0.02, 0.04,
  -0.14, 0.09,-0.20,-0.12, 1.00,-0.35,-0.16,-0.06,-0.18,-0.12,-0.01,-0.03,-0.14,-0.11,-0.03,-0.10,-0.04,-0.08,-0.04,-0.13,-0.11,
   0.09, 0.02, 0.05, 0.13,-0.35, 1.00, 0.07, 0.05,-0.04, 0.04,-0.02, 0.19, 0.16, 0.06,-0.01, 0.03, 0.06, 0.07, 0.09, 0.10, 0.08,
   0.09, 0.02,-0.02,-0.04,-0.16, 0.07, 1.00,-0.11,-0.04, 0.20, 0.00, 0.13, 0.17, 0.13, 0.10, 0.13, 0.13, 0.12, 0.09, 0.20, 0.21,
   0.19, 0.10, 0.10, 0.35,-0.06, 0.05,-0.11, 1.00,-0.53,-0.02, 0.07,-0.10, 0.04, 0.03, 0.07,-0.08,-0.09, 0.44, 0.50,-0.06,-0.02,
   0.12,-0.24, 0.02,-0.11,-0.18,-0.04,-0.04,-0.53, 1.00, 0.08,-0.00, 0.07,-0.14, 0.05,-0.01, 0.17, 0.10,-0.06, 0.03, 0.12, 0.05,
   0.15, 0.05, 0.09, 0.01,-0.12, 0.04, 0.20,-0.02, 0.08, 1.00, 0.66, 0.61, 0.90, 0.66, 0.67, 0.89, 0.87, 0.21, 0.09, 0.98, 0.98,
   0.05, 0.06, 0.11, 0.19,-0.01,-0.02, 0.00, 0.07,-0.00, 0.66, 1.00, 0.85, 0.71, 0.20, 0.25, 0.41, 0.40, 0.02,-0.05, 0.58, 0.54,
  -0.04,-0.15, 0.07, 0.06,-0.03, 0.19, 0.13,-0.10, 0.07, 0.61, 0.85, 1.00, 0.61, 0.24, 0.22, 0.39, 0.37,-0.05,-0.12, 0.57, 0.52,
   0.25, 0.15, 0.14, 0.13,-0.14, 0.16, 0.17, 0.04,-0.14, 0.90, 0.71, 0.61, 1.00, 0.47, 0.50, 0.79, 0.75, 0.23, 0.13, 0.85, 0.86,
   0.13,-0.07,-0.04, 0.01,-0.11, 0.06, 0.13, 0.03, 0.05, 0.66, 0.20, 0.24, 0.47, 1.00, 0.57, 0.63, 0.49, 0.19, 0.13, 0.76, 0.73,
   0.16, 0.05, 0.03, 0.03,-0.03,-0.01, 0.10, 0.07,-0.01, 0.67, 0.25, 0.22, 0.50, 0.57, 1.00, 0.49, 0.54, 0.17, 0.17, 0.64, 0.76,
   0.07, 0.03, 0.05,-0.11,-0.10, 0.03, 0.13,-0.08, 0.17, 0.89, 0.41, 0.39, 0.79, 0.63, 0.49, 1.00, 0.84, 0.17, 0.06, 0.91, 0.87,
   0.11, 0.09, 0.15,-0.05,-0.04, 0.06, 0.13,-0.09, 0.10, 0.87, 0.40, 0.37, 0.75, 0.49, 0.54, 0.84, 1.00, 0.17, 0.09, 0.87, 0.87,
   0.51, 0.33, 0.32, 0.32,-0.08, 0.07, 0.12, 0.44,-0.06, 0.21, 0.02,-0.05, 0.23, 0.19, 0.17, 0.17, 0.17, 1.00, 0.67, 0.21, 0.26,
   0.50, 0.23, 0.30, 0.38,-0.04, 0.09, 0.09, 0.50, 0.03, 0.09,-0.05,-0.12, 0.13, 0.13, 0.17, 0.06, 0.09, 0.67, 1.00, 0.10, 0.13,
   0.14, 0.02, 0.10, 0.02,-0.13, 0.10, 0.20,-0.06, 0.12, 0.98, 0.58, 0.57, 0.85, 0.76, 0.64, 0.91, 0.87, 0.21, 0.10, 1.00, 0.98,
   0.20, 0.12, 0.16, 0.04,-0.11, 0.08, 0.21,-0.02, 0.05, 0.98, 0.54, 0.52, 0.86, 0.73, 0.76, 0.87, 0.87, 0.26, 0.13, 0.98, 1.00
), nrow = 21, byrow = TRUE, dimnames = list(names(spec_margins), names(spec_margins)))

spec <- list(margins = spec_margins, corr = spec_corr)

n <- 430
dat <- simulate_copula(spec, n = n, seed = 2026)

# Measurement grids: CDR in steps of 0.05; visual acuity on the Snellen logMAR ladder
logmar_ladder <- c(0, 0.176, 0.301, 0.477, 0.602, 0.778, 1, 1.301, 1.477, 1.602, 1.778)
snap <- function(x, grid) grid[findInterval(x, (head(grid, -1) + tail(grid, -1)) / 2) + 1]
for (e in c("right", "left")) {
  dat[[paste0(e, "_cdr")]] <- round(dat[[paste0(e, "_cdr")]] * 20) / 20
  dat[[paste0(e, "_va_logmar")]] <- snap(dat[[paste0(e, "_va_logmar")]], logmar_ladder)
}

dat$any_glaucoma <- as.integer(dat$right_diagnosis == "Glaucoma" | dat$left_diagnosis == "Glaucoma")
dat$bilateral_glaucoma <- as.integer(dat$right_diagnosis == "Glaucoma" & dat$left_diagnosis == "Glaucoma")
# A previous diagnosis is only possible in participants with glaucoma
dat$previous_glaucoma_diagnosis[dat$any_glaucoma == 0] <- "No"
# The blindness-risk question was asked only of participants who had heard of glaucoma
dat$knows_blindness_risk[dat$heard_of_glaucoma == "No"] <- NA

set.seed(2027)
dat$glaucoma_type <- NA_character_
dat$glaucoma_type[dat$any_glaucoma == 1] <- sample(
  c("Angle-closure", "Open-angle", "Unknown", "Secondary/other"),
  sum(dat$any_glaucoma), replace = TRUE, prob = c(0.47, 0.30, 0.16, 0.07))

dat$age_group <- cut(dat$age_years, c(40, 50, 60, 70, Inf), right = FALSE,
                     labels = c("40-49", "50-59", "60-69", "70+"))
dat <- cbind(participant_id = sprintf("SYN-%03d", seq_len(n)), dat)
dir.create("data", showWarnings = FALSE)
write.csv(dat, file.path("data", "synthetic_eye_survey_n430.csv"), row.names = FALSE, na = "")
message("Synthetic survey written: ", n, " participants; glaucoma in ", sum(dat$any_glaucoma))
