# Project: feeding behaviour, growth performance and nutrient utilisation of abalone with dietary Ulva sp. supplementation: A meta-analysis 

## Step 4: Running meta-analysis

## Load required packages
packages_cran <- c(
  "here",         
  "readr",         
  "dplyr",               
  "metafor",       
  "ggplot2",       
  "ggcorrplot",    
  "patchwork",     
  "car",
  "devtools",
  "ggtext",
  "ragg"
)

# Install and load any missing CRAN packages
installed_packages <- rownames(installed.packages())
for (p in packages_cran) {
  if (!(p %in% installed_packages)) {
    install.packages(p, dependencies = TRUE)
  }
  library(p, character.only = TRUE)
}

# Install orchaRd from GitHub if not already installed
if (!("orchaRd" %in% installed_packages)) {
  devtools::install_github("daniel1noble/orchaRd", ref = "main", force = TRUE)
}
library(orchaRd)

### HELPER FUNCTIONS FOR PLOTS

## Set font so that all plots are in TNR
font_ms <- "Times New Roman"

# theme_minimal() defaults to TNR for any plot that calls it directly
theme_minimal <- function(base_size = 11, base_family = font_ms, ...) {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family, ...)
}

# Default theme 
theme_update(text = element_text(family = font_ms))
update_geom_defaults("text",  list(family = font_ms))
update_geom_defaults("label", list(family = font_ms))

# Save every ggplot with ragg so the saved file uses the system font
ggsave <- function(..., device = ragg::agg_png) ggplot2::ggsave(..., device = device)

# Text sizes for k labels, precision key and axis text
k_size_all     <- 6
key_size_all   <- 6
axis_text_size <- 12

# Shared theme used by every plot
theme_ms <- function(title_size = 14, axis_size = axis_text_size,
                     key_size = NULL, font = font_ms) {
  th <- theme(
    text             = element_text(family = font),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.x     = element_text(size = title_size),
    axis.title.y     = element_text(size = title_size),
    axis.text.x      = element_text(size = axis_size),
    axis.text.y      = element_text(size = axis_size)
  )
  if (!is.null(key_size)) {
    th <- th + theme(
      legend.text  = element_text(size = key_size * ggplot2::.pt),
      legend.title = element_text(size = key_size * ggplot2::.pt)
    )
  }
  th
}

# Shared text-layer styling for orchaRd plots
style_text_layers <- function(p, size, shift = 0, font = font_ms) {
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, c("GeomText", "GeomLabel"))) {
      p$layers[[i]]$aes_params$size   <- size
      p$layers[[i]]$aes_params$family <- font
      if (shift != 0) p$layers[[i]]$data$y <- p$layers[[i]]$data$y + shift
    }
  }
  p
}

# Apply to orchaRd bubble_plot() outputs: k label, precision key, axis text
style_bubble <- function(p, k_size = k_size_all, title_size = 14,
                         key_size = key_size_all, axis_size = axis_text_size,
                         font = font_ms) {
  p <- style_text_layers(p, size = k_size, font = font)
  p + theme_ms(title_size = title_size, axis_size = axis_size,
               key_size = key_size, font = font)
}

### Please download GitHub repository and then run the following
here()

# Load data
clean_data <- read_csv(here("Data", "cleaned_data_for_meta_analysis.csv"))
head(clean_data)

## Prepare data for modelling

# Calculate effect size (lnRR) and variance
clean_data <- clean_data %>%
  mutate(
    lnRR = log(treatment_mean / control_mean),
    vi_lnRR = (treatment_SD^2) / (treatment_n * treatment_mean^2) +
              (control_SD^2) / (control_n * control_mean^2)
  )

# Reverse the sign of FCR effect size (negative result indicates positive biological improvement)
clean_data <- clean_data %>%
  mutate(lnRR = ifelse(outcome == "FCR", -lnRR, lnRR))

# Calculate quadratic Ulva inclusion level
clean_data$intervention_dose2 <- clean_data$intervention_dose^2

# Preserve relevant un-scaled moderators 
clean_data$publication_year_raw <- clean_data$publication_year
clean_data$intervention_dose_raw <- clean_data$intervention_dose  
clean_data$study_duration_days_raw <- clean_data$study_duration_days
clean_data$initial_size_g_raw <- clean_data$initial_size_g
clean_data$intervention_dose2_raw <- clean_data$intervention_dose^2

# Scale continious moderators
clean_data$publication_year <- as.numeric(scale(clean_data$publication_year))
clean_data$intervention_dose <- as.numeric(scale(clean_data$intervention_dose))
clean_data$study_duration_days <- as.numeric(scale(clean_data$study_duration_days))
clean_data$initial_size_g <- as.numeric(scale(clean_data$initial_size_g))
clean_data$intervention_dose2 <- clean_data$intervention_dose^2

# Create check to make sure that direction of lnRR are biologically correct
clean_data %>%
  mutate(
    expected_direction = case_when(
      outcome == "FCR" ~ control_mean - treatment_mean, 
      TRUE ~ treatment_mean - control_mean
    ),
    consistency = sign(expected_direction) == sign(lnRR)
  ) %>%
  group_by(outcome) %>%
  summarise(
    agreement = mean(consistency, na.rm = TRUE)
  )

## Check distribution of effect sizes overall and for each outcome category
lnRR_feeding    <- clean_data %>% filter(outcome_category == "feeding behaviour")
lnRR_growth  <- clean_data %>% filter(outcome_category == "growth performance")
lnRR_nutrient <- clean_data %>% filter(outcome_category == "nutrient utilisation")

# Create histograms
par(family = font_ms)
hist(clean_data$lnRR,    breaks = 30, main = "all data")  
hist(lnRR_feeding$lnRR,    breaks = 30, main = "feeding behaviour")  
hist(lnRR_growth$lnRR,  breaks = 30, main = "Growth performance")  
hist(lnRR_nutrient$lnRR, breaks = 30, main = "Nutrient utilisation") 

# Check highly negative effect sizes
clean_data %>%
  arrange(desc(abs(lnRR))) %>%
  dplyr::select(ES_ID, short_citation, treatment_name, outcome_long,
         treatment_mean, control_mean,
         treatment_SD, control_SD,
         treatment_n, control_n,
         lnRR, vi_lnRR) %>%
  head(5)  # Flag S004.12, S004.13, S004.4, S001.30 and S004.5 for sensitivity analysis

# Check distribution of variances overall and for each outcome category
vi_lnRR_feeding    <- clean_data %>% filter(outcome_category == "feeding behaviour")
vi_lnRR_growth  <- clean_data %>% filter(outcome_category == "growth performance")
vi_lnRR_nutrient <- clean_data %>% filter(outcome_category == "nutrient utilisation")

# Create histograms
par(family = font_ms)
hist(clean_data$vi_lnRR,     breaks = 30, main = "all data")  
hist(vi_lnRR_feeding$vi_lnRR,   breaks = 30, main = "feeding behaviour")  
hist(vi_lnRR_growth$vi_lnRR, breaks = 30, main = "Growth performance")  
hist(vi_lnRR_nutrient$vi_lnRR, breaks = 30, main = "Nutrient utilisation") 

# Check very low vi_lnRR
clean_data %>%
  arrange(vi_lnRR) %>%
  dplyr::select(ES_ID, short_citation, outcome,
         treatment_mean, control_mean,
         treatment_SD, control_SD,
         treatment_n, control_n,
         lnRR, vi_lnRR) %>%
  head(5) # Flag S004.11, S001.18, S006.23, S006.26, S008.3 for sensitivity analysis

## Plot specific outcomes within each dataset (feeding behaviour, nutrient utilisation, growth performance)

# Create function for plots
plot_outcome_distribution <- function(data, outcome_cat, x_label_pos = 1.2) {

  # Filter data
  dat <- data %>% filter(outcome_category == outcome_cat)

  # Build k and n labels
  labels <- dat %>%
    group_by(outcome_long) %>%
    summarise(
      k         = n(),
      n_studies = n_distinct(study_ID),
      .groups   = "drop"
    ) %>%
    mutate(label = paste0("k = ", k, ", n = ", n_studies))
  
  # Shared theme
  base_theme <- theme_minimal() +
    theme_ms() +
    theme(
      axis.line         = element_line(colour = "black"),
      axis.ticks        = element_line(colour = "black", linewidth = 0.8),
      axis.ticks.length = unit(0.25, "cm"),
      axis.text         = element_text(colour = "black"),
      panel.border      = element_blank(),
      plot.title        = element_text(face = "bold")
    )
  
  # Histogram
  p_hist <- ggplot(dat, aes(x = lnRR, fill = outcome_long)) +
    geom_histogram(bins = 20, colour = "white", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    labs(title = "A)", x = "Effect size (lnRR)", y = "Frequency", fill = "Outcome") +
    base_theme +
    theme(legend.position = "right")
  
  # Forest-like plot
  p_outcomes <- ggplot(dat, aes(x = lnRR,
                                 y = reorder(outcome_long, lnRR, median),
                                 colour = outcome_long)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_jitter(height = 0.15, size = 2.5, alpha = 0.7) +
    stat_summary(fun = median, geom = "point", shape = 18,
                 size = 4, colour = "black") +
    geom_text(
      data        = labels,
      aes(x = x_label_pos, y = outcome_long, label = label),
      hjust       = 1.05,
      vjust       = -0.6,
      size        = 6,
      colour      = "grey30",
      family      = font_ms,
      inherit.aes = FALSE
    ) +
    labs(title = "B)", x = "Effect size (lnRR)", y = "Outcome") +
    base_theme +
    theme(
      legend.position = "none",
      plot.margin     = margin(5, 80, 5, 5)
    )
  
  # Combine
  p_hist / p_outcomes + plot_layout(guides = "collect")
}

# Print all plots 
combined_fb   <- plot_outcome_distribution(clean_data, "feeding behaviour",x_label_pos = 1.2)
combined_fb
combined_nutr <- plot_outcome_distribution(clean_data, "nutrient utilisation", x_label_pos = 1.2)
combined_nutr
combined_gp   <- plot_outcome_distribution(clean_data, "growth performance", x_label_pos = 1.2)
combined_gp

# Save plots
ggsave(here("Figures", "combined_nutr.png"), plot = combined_nutr, dpi = 300, width = 8, height = 10, units = "in")
ggsave(here("Figures", "combined_fb.png"), plot = combined_fb, dpi = 300, width = 8, height = 10, units = "in")
ggsave(here("Figures", "combined_gp.png"), plot = combined_gp, dpi = 300, width = 8, height = 10, units = "in")

# Respirometer measurements neutral-positive, FCR and PER both negative and positive, PD and ED only negative
# See what studies are contributing what outcomes - e.g. is this a study-level or just outcome difference
clean_data %>%
  filter(outcome_category == "nutrient utilisation") %>%
  group_by(study_ID, short_citation, outcome, outcome_long) %>%
  summarise(k = n(), mean_lnRR = round(mean(lnRR), 3), .groups = "drop") %>%
  arrange(outcome, study_ID) %>%
  print(n = 20)

## Run overall meta-analysis

# Many ES_ID compare to the same control (e.g., S001 compares three different Ulva doses to the same 0% control)
# Calculate variance covariance (VCV) matrix to account for this
VCV <- vcalc(
  vi = vi_lnRR,
  cluster = cohort_ID,
  obs = ES_ID,
  rho = 0.5,
  data = clean_data
)

# Run overall meta-analysis
res_3L_all <- rma.mv(yi = lnRR, V = VCV,
                     random = ~ 1 | study_ID / ES_ID,
                     test = "t",
                     data = clean_data,
                     method = "REML")
res_3L_all

# Check VCV
dim(res_3L_all$V)        # should be n x n
is.matrix(res_3L_all$V)  # should return TRUE
str(res_3L_all$V)

# Function: extract variance components (3-level model)
  calc_I2_3level <- function(model) {
  sigma <- model$sigma2
  mean_vi <- mean(diag(model$V), na.rm = TRUE)
  total_var <- sum(sigma) + mean_vi
  data.frame(
    I2_study = sigma[1] / total_var * 100,
    I2_ES    = sigma[2] / total_var * 100,
    I2_total = sum(sigma) / total_var * 100
  )
}

# Extract variance components for res_3L_all
I2_all <- calc_I2_3level(res_3L_all)
print(I2_all)

# Function: generate orchard plots 
run_orchard_plot <- function(model, I2, 
                             mod = "1",
                             title = "Orchard Plot",
                             xlab = "Effect Size (lnRR)",
                             x_pos = 0.7,
                             y_pos = 0.5,
                             y_limits = c(-1.5, 1.5),
                             colour = NULL,
                             font = font_ms,
                             k_size  = 5,      
                             key_size = 4.5,   
                             k_shift = 0.25,    
                             label_size = 16,  
                             I2_size = 5)  {
  if (is.null(colour)) {
    if (identical(mod, "1")) {
      n_groups <- 1
    } else {
      mod_var <- model$data[[mod]]
      n_groups <- if (is.factor(mod_var)) nlevels(mod_var) else length(unique(mod_var))
    }
    # Default palette: grey for 1 group, otherwise a colour-blind-friendly set
    colour <- if (n_groups == 1) {
      "grey"
    } else {
      grDevices::hcl.colors(n_groups, palette = "Dark 3")
    }
  }
  
  p <- orchaRd::orchard_plot(
    model,
    mod = mod,
    xlab = xlab,
    group = "study_ID"
  )

  p <- style_text_layers(p, size = k_size, shift = k_shift, font = font)

  p <- p +
    annotate(
      geom  = "text",
      x     = x_pos,
      y     = y_pos,
      label = paste0("italic(I)^2 == ", round(I2$I2_total, 2), "*\"%\""),
      color    = "black",
      parse    = TRUE,
      size     = I2_size,
      fontface = "bold",
      family   = font
    ) +
    ggtitle(title) +
    scale_fill_manual(values = colour) +
    scale_colour_manual(values = colour) +
    scale_y_continuous(limits = y_limits) +
    theme_ms(key_size = key_size, font = font) +
    theme(axis.text.y = element_text(size = label_size))

  return(p)
}

# Create and save orchard plot for full dataset
all_data_plot <- run_orchard_plot(model = res_3L_all, I2 = I2_all)
all_data_plot
ggsave(here("Figures", "all_data_orchard_plot.png"), plot = all_data_plot, width = 9, height = 8, units = "in")

## Test the effect of species (as both a fixed and random effect)

# MLMA with species as fixed effect (no-intercept: estimate per level)
res_species_fixed <- rma.mv(
  yi     = lnRR,
  V      = VCV,
  mods   = ~ 0 + species,
  random = ~ 1 | study_ID / ES_ID,
  test   = "t",
  data   = clean_data,
  method = "REML"
)
summary(res_species_fixed)

# R² for species as fixed moderator
r2_res_species_fixed <- r2_ml(res_species_fixed, res_3L_all)
cat("R2 (Meta-regression vs base model): ", r2_res_species_fixed, "\n")

# MLMA with species as random effect
res_species_random <- rma.mv(
  yi     = lnRR,
  V      = VCV,
  random = list(
    ~ 1 | species,
    ~ 1 | study_ID / ES_ID
  ),
  test   = "t",
  data   = clean_data,
  method = "REML"
)
summary(res_species_random)

# Function: extract variance components (4-level model with species)
calc_I2_4level <- function(model) {
  sigma <- model$sigma2
  mean_vi <- mean(diag(model$V), na.rm = TRUE)
  total_var <- sum(sigma) + mean_vi
  data.frame(
    I2_species = sigma[1] / total_var * 100,
    I2_study   = sigma[2] / total_var * 100,
    I2_ES      = sigma[3] / total_var * 100,
    I2_total   = sum(sigma) / total_var * 100
  )
}

I2_species_model <- calc_I2_4level(res_species_random)
print(I2_species_model)

# Compare models — species random effect does not improve fit
anova(res_3L_all, res_species_random)

### Adding species as a random effect does not improve model fit; continue without

## Publication bias

# Publication bias function
run_bias_models <- function(data, 
                             yi = "lnRR",
                             vi = "vi_lnRR",
                             vcv = NULL,
                             study_id = "study_ID",
                             es_id = "ES_ID",
                             n_treatment = "treatment_n",
                             n_control = "control_n",
                             year_var = "publication_year",
                             bio_moderators = NULL) {
  
  # Compute sqrt_inv_e_n
  data$sqrt_inv_e_n <- sqrt(
    (data[[n_treatment]] + data[[n_control]]) /
    (data[[n_treatment]] * data[[n_control]])
  )
  
  # Build random effects formula
  random_fx <- list(
    as.formula(paste0("~1 | ", study_id)),
    as.formula(paste0("~1 | ", es_id))
  )
  
  # Egger's test (uses scalar V, not VCV, as per standard practice)
  egger_mod <- rma.mv(
    yi     = data[[yi]],
    V      = data[[vi]],
    mods   = ~ 1 + sqrt_inv_e_n,
    random = random_fx,
    test   = "t",
    method = "REML",
    sparse = TRUE,
    data   = data
  )
  
  # Decline effect 
  year_formula <- as.formula(paste0("~ 1 + ", year_var))
  
  year_mod <- rma.mv(
    yi     = data[[yi]],
    V      = if (!is.null(vcv)) vcv else data[[vi]],
    mods   = year_formula,
    random = random_fx,
    test   = "t",
    method = "REML",
    sparse = TRUE,
    data   = data
  )
  
  # Multivariate bias model — biological moderators + Egger + scaled year
  if (!is.null(bio_moderators)) {
    multi_formula <- as.formula(
      paste0("~ ",
             paste(bio_moderators, collapse = " + "),
             " + sqrt_inv_e_n + ", year_var)
    )
    multi_mod <- rma.mv(
      yi     = data[[yi]],
      V      = if (!is.null(vcv)) vcv else data[[vi]],
      mods   = multi_formula,
      random = random_fx,
      test   = "t",
      method = "REML",
      sparse = TRUE,
      data   = data
    )
  } else {
    multi_mod <- NULL
  }
  
  # Bubble plots (shared styling comes from style_bubble)
  x_egger <- "Square root of inverse effective sample size"
  x_year  <- "Publication year (scaled)"

  bubble_fig <- function(model, mod, xlab, title_size) {
    style_bubble(
      bubble_plot(model, mod = mod, group = study_id,
                  xlab = xlab, ylab = "Effect size (lnRR)"),
      title_size = title_size
    )
  }

  plots <- list(
    egger = bubble_fig(egger_mod, "sqrt_inv_e_n", x_egger, 14),
    year  = bubble_fig(year_mod,  year_var,       x_year,  16)
  )
  if (!is.null(multi_mod)) {
    plots$multi_egger <- bubble_fig(multi_mod, "sqrt_inv_e_n", x_egger, 16)
    plots$multi_year  <- bubble_fig(multi_mod, year_var,       x_year,  16)
  }

  list(
    egger_model = egger_mod,
    year_model  = year_mod,
    multi_model = multi_mod,
    plots       = plots   # named list: egger, year, multi_egger, multi_year
  )
}

# Helpers for the publication bias outputs

# A) / B) panel tags for the combined bias figures
bias_tags <- plot_annotation(
  tag_levels = list(c("A)", "B)")),
  theme = theme(plot.tag = element_text(face = "bold", family = font_ms))
)

# Print and save every bubble plot from run_bias_models() (suffix e.g. "_sens")
save_bias_plots <- function(res, suffix = "") {
  for (nm in names(res$plots)) {
    print(res$plots[[nm]])
    ggsave(here("Figures", paste0("plot_", nm, suffix, ".png")),
           plot = res$plots[[nm]], dpi = 300, width = 8, height = 6, units = "in")
  }
}

# Save a funnel plot for a fitted model
save_funnel <- function(model, file) {
  ragg::agg_png(here("Figures", file), width = 8, height = 6, units = "in", res = 600)
  on.exit(dev.off())
  par(family = font_ms, cex.lab = 14 / 12)
  funnel(model,
         yaxis    = "seinv",
         xlab     = "Standardised residuals (lnRR)",
         ylab     = "Precision (inverse of SE)",
         col      = alpha("black", 0.5),
         cex      = 1.0,
         grid     = FALSE,
         xaxt     = "n",
         yaxt     = "n",
         font.lab = 1)
  axis(1, at = axTicks(1), labels = formatC(axTicks(1), digits = 1, format = "f"))
  axis(2, at = axTicks(2), labels = formatC(axTicks(2), digits = 1, format = "f"))
}

# Run publication bias models — full dataset
results_all_data <- run_bias_models(
  data           = clean_data,
  vcv            = VCV,
  year_var       = "publication_year",
  bio_moderators = c("intervention_dose",
                     "intervention_dose2",
                     "study_duration_days")
)

# Print results — full dataset
summary(results_all_data$egger_model)
summary(results_all_data$year_model)
summary(results_all_data$multi_model)

# Save publication bias plots — full dataset
save_bias_plots(results_all_data)

# Stacked combined plot — full dataset
combined_plot <- results_all_data$plots$egger + results_all_data$plots$year + bias_tags

combined_plot
ggsave(here("Figures", "combined_plot.png"), plot = combined_plot, dpi = 300, width = 16, height = 8, units = "in")

# Funnel plot — full dataset
save_funnel(res_3L_all, "funnel_plot_all.png")

## Sensitivity analysis
 
# Leave-one-out sensitivity analysis with VCV subsetting

# Create study list
study_list <- unique(clean_data$study_ID)

# Create VCV for sensitivity test
sensitivity_results_VCV <- lapply(study_list, function(S) {
  
  dat_sub  <- subset(clean_data, study_ID != S)
  keep_idx <- which(clean_data$study_ID != S)
  V_sub    <- VCV[keep_idx, keep_idx]
  
  res_sub <- rma.mv(
    yi     = lnRR,
    V      = V_sub,
    random = ~ 1 | study_ID / ES_ID,
    data   = dat_sub,
    method = "REML"
  )
  
  data.frame(
    study_removed = S,
    est           = res_sub$beta,
    se            = res_sub$se,
    tau2_study    = res_sub$sigma2[1],
    tau2_ES       = res_sub$sigma2[2],
    pct_change    = (100 * (res_sub$beta - res_3L_all$beta) / res_3L_all$beta)
  )
  
}) %>% bind_rows()

print(sensitivity_results_VCV)

# S004 is highly influential (69%% change in estimate)
# Author (D. Francis) noted poor performance was linked to poor diet stability

## Re-run MLMA without S004

# Create filtered dataset
clean_data_sens <- clean_data %>% filter(study_ID != "S004")

# Rescale continious moderators in the reduced dataset 
clean_data_sens$publication_year <- as.numeric(scale(clean_data_sens$publication_year_raw))
clean_data_sens$intervention_dose <- as.numeric(scale(clean_data_sens$intervention_dose_raw))
clean_data_sens$intervention_dose2 <- clean_data_sens$intervention_dose^2
clean_data_sens$study_duration_days <- as.numeric(scale(clean_data_sens$study_duration_days_raw))
clean_data_sens$initial_size_g <- as.numeric(scale(clean_data_sens$initial_size_g_raw))

# VCV for the reduced dataset
VCV_sens <- vcalc(
  vi      = vi_lnRR,
  cluster = cohort_ID,
  obs     = ES_ID,
  rho     = 0.5,
  data    = clean_data_sens
)

# 3-level MLMA — the reduced dataset
res_3L_sens <- rma.mv(yi = lnRR, V = VCV_sens,
                      random = ~ 1 | study_ID / ES_ID,
                      test   = "t",
                      data   = clean_data_sens,
                      method = "REML")
res_3L_sens

# Check VCV
dim(res_3L_sens$V)
is.matrix(res_3L_sens$V)
str(res_3L_sens$V)

# Comparison table: full vs the reduced model
sensitivity_compare <- data.frame(
  Model      = c("Full", "S004 removed"),
  k          = c(res_3L_all$k,       res_3L_sens$k),
  Estimate   = c(res_3L_all$beta,    res_3L_sens$beta),
  pval       = c(res_3L_all$pval,    res_3L_sens$pval),
  SE         = c(res_3L_all$se,      res_3L_sens$se),
  CI_low     = c(res_3L_all$ci.lb,   res_3L_sens$ci.lb),
  CI_high    = c(res_3L_all$ci.ub,   res_3L_sens$ci.ub),
  tau2_study = c(res_3L_all$sigma2[1], res_3L_sens$sigma2[1]),
  tau2_ES    = c(res_3L_all$sigma2[2], res_3L_sens$sigma2[2]),
  Q          = c(res_3L_all$QE,      res_3L_sens$QE),
  Q_pval     = c(res_3L_all$QEp,     res_3L_sens$QEp)
)
sensitivity_compare

# Variance components — the reduced model
I2_sens <- calc_I2_3level(res_3L_sens)
print(I2_sens)

# Orchard plot — the reduced dataset
sens_data_plot <- run_orchard_plot(
  model = res_3L_sens,
  I2    = I2_sens,
  title = "B) All Outcome Categories (S004 removed)"
)
sens_data_plot
ggsave(here("Figures", "sens_data_orchard_plot.png"), plot = sens_data_plot, width = 9, height = 8, units = "in")

# Publication bias — the reduced dataset
results_sens_data <- run_bias_models(
  data           = clean_data_sens,
  vcv            = VCV_sens,
  year_var       = "publication_year",
  bio_moderators = c("intervention_dose",
                     "intervention_dose2",
                     "study_duration_days")
)

# Print results — the reduced dataset
summary(results_sens_data$egger_model)
summary(results_sens_data$year_model)
summary(results_sens_data$multi_model)

# Save publication bias plots — the reduced dataset
save_bias_plots(results_sens_data, "_sens")

# Stacked combined plot — the reduced dataset
combined_plot_sens <- results_sens_data$plots$egger / results_sens_data$plots$year + bias_tags

combined_plot_sens
ggsave(here("Figures", "combined_plot_sens.png"), plot = combined_plot_sens, dpi = 300, width = 12, height = 14, units = "in")

# Funnel plot — the reduced dataset
save_funnel(res_3L_sens, "funnel_plot_sens.png")

## Outcome category as moderator (MLMR) 

#   Model A — no-intercept (mods = ~ 0 + outcome_category)
#   Model B — with-intercept (mods = ~ outcome_category):

#  Full dataset 

# Model A: no-intercept — does each outcome category differ from zero (full dataset)
res_meta_reg <- rma.mv(yi = lnRR, V = VCV,
  mods   = ~ 0 + outcome_category,
  random = list(~ 1 | study_ID / ES_ID),
  test   = "t",
  data   = clean_data,
  method = "REML"
)
res_meta_reg

# Model B: with-intercept to compare between full dataset (full dataset)
# Reference level = feeding behaviour
res_meta_reg_contrasts <- rma.mv(yi = lnRR, V = VCV,
  mods   = ~ outcome_category,
  random = list(~ 1 | study_ID / ES_ID),
  test   = "t",
  data   = clean_data,
  method = "REML"
)
res_meta_reg_contrasts

# Intercept                              = feeding behaviour estimate
# outcome_categorygrowth performance     = growth vs feeding behaviour
# outcome_categorynutrient utilisation   = nutrient utilisation vs feeding behaviour

# Re-level to get growth performance as reference (nutrient vs growth contrast)
clean_data$outcome_category <- relevel(factor(clean_data$outcome_category),
                                       ref = "growth performance")

res_meta_reg_contrasts_gp <- rma.mv(yi = lnRR, V = VCV,
  mods   = ~ outcome_category,
  random = list(~ 1 | study_ID / ES_ID),
  test   = "t",
  data   = clean_data,
  method = "REML"
)
res_meta_reg_contrasts_gp

# Intercept                              = growth performance estimate
# outcome_categoryfeeding behaviour         = feeding behaviour vs growth performance
# outcome_categorynutrient utilisation   = nutrient utilisation vs growth performance

# Restore original factor ordering 
clean_data$outcome_category <- factor(clean_data$outcome_category, levels = c("feeding behaviour", "growth performance", "nutrient utilisation"))

# R² and variance components for full-dataset MLMR (no-intercept model)
r2_meta_reg <- r2_ml(res_meta_reg, res_3L_all)
cat("R2 (outcome category moderator, full dataset): ", r2_meta_reg, "\n")

I2_all_data_mlmr <- calc_I2_3level(res_meta_reg)
print(I2_all_data_mlmr)

# Orchard plot — full dataset, categorical (uses with-intercept model)
all_data_mlmr_plot <- run_orchard_plot(
  model = res_meta_reg_contrasts,
  I2    = I2_all_data_mlmr,
  mod   = "outcome_category",
  title = "All data — outcome category"
)
all_data_mlmr_plot
ggsave(here("Figures", "all_data_mlmr_plot.png"), plot = all_data_mlmr_plot, dpi = 500, width = 9, height = 8, units = "in")

## the reduced dataset 

# Model A: no-intercept — estimate per outcome category (the reduced dataset)
res_meta_reg_sens <- rma.mv(yi = lnRR, V = VCV_sens,
  mods   = ~ 0 + outcome_category,
  random = list(~ 1 | study_ID / ES_ID),
  test   = "t",
  data   = clean_data_sens,
  method = "REML"
)
res_meta_reg_sens

# Model B: with-intercept — contrasts between outcome categories (the reduced dataset)
# Reference level = feeding behaviour
res_meta_reg_sens_contrasts <- rma.mv(yi = lnRR, V = VCV_sens,
  mods   = ~ outcome_category,
  random = list(~ 1 | study_ID / ES_ID),
  test   = "t",
  data   = clean_data_sens,
  method = "REML"
)
res_meta_reg_sens_contrasts

# Intercept                              = feeding behaviour estimate
# outcome_categorygrowth performance     = growth vs feeding behaviour
# outcome_categorynutrient utilisation   = nutrient utilisation vs feeding behaviour

# Re-level to get growth performance as reference (the reduced dataset)
clean_data_sens$outcome_category <- relevel(factor(clean_data_sens$outcome_category),
                                            ref = "growth performance")

res_meta_reg_sens_contrasts_gp <- rma.mv(yi = lnRR, V = VCV_sens,
  mods   = ~ outcome_category,
  random = list(~ 1 | study_ID / ES_ID),
  test   = "t",
  data   = clean_data_sens,
  method = "REML"
)
res_meta_reg_sens_contrasts_gp

# Intercept                              = growth performance estimate
# outcome_categoryfeeding behaviour         = feeding behaviour vs growth performance
# outcome_categorynutrient utilisation   = nutrient utilisation vs growth performance

# Restore original factor ordering for downstream code
clean_data_sens$outcome_category <- factor(clean_data_sens$outcome_category,
                                           levels = c("feeding behaviour",
                                                      "growth performance",
                                                      "nutrient utilisation"))

# R² and variance components for the reduced MLMR (no-intercept model)
I2_sens_mlmr <- calc_I2_3level(res_meta_reg_sens)
print(I2_sens_mlmr)

# Orchard plot — the reduced dataset, categorical (uses with-intercept model)
sens_mlmr_plot <- run_orchard_plot(
  model = res_meta_reg_sens_contrasts,
  I2    = I2_sens_mlmr,
  mod   = "outcome_category",
  title = "the reduced dataset — outcome category (S004 removed)"
)
sens_mlmr_plot
ggsave(here("Figures", "sens_mlmr_plot.png"), plot = sens_mlmr_plot, dpi = 300, width = 9, height = 8, units = "in")

## Subgroup MLMA for each outcome category 

# Create subgroup datasets
clean_data_sens_feeding         <- clean_data_sens %>% filter(outcome_category == "feeding behaviour")
clean_data_sens_growth       <- clean_data_sens %>% filter(outcome_category == "growth performance")
clean_data_sens_nutr         <- clean_data_sens %>% filter(outcome_category == "nutrient utilisation")

# Function: run subgroup MLMA for a given outcome category
run_mlma <- function(data, outcome_cat, rho = 0.5,
                     random_structure = "~1 | study_ID/ES_ID") {
  
  dat_sub <- data %>% filter(outcome_category == outcome_cat)
  
  if (nrow(dat_sub) < 2) {
    warning(paste("Not enough data for outcome:", outcome_cat))
    return(NULL)
  }
  
  V_sub <- vcalc(
    vi      = vi_lnRR,
    cluster = cohort_ID,
    obs     = ES_ID,
    rho     = rho,
    data    = dat_sub
  )
  
  res <- rma.mv(
    yi     = lnRR,
    V      = V_sub,
    random = as.formula(random_structure),
    test   = "t",
    data   = dat_sub,
    method = "REML"
  )
  
  list(model = res, VCV = res$V, data = dat_sub)
}

# Run subgroup MLMA for all three outcome categories
outcome_list <- c("feeding behaviour", "growth performance", "nutrient utilisation")
results_mlma <- lapply(outcome_list, function(cat) run_mlma(clean_data_sens, cat))
names(results_mlma) <- outcome_list

# Print subgroup results
results_mlma[["feeding behaviour"]]$model
results_mlma[["growth performance"]]$model
results_mlma[["nutrient utilisation"]]$model

# Extract variance components for all subgroups
I2_results_subgroups <- lapply(results_mlma, function(x) {
  if (is.null(x)) return(NULL)
  calc_I2_3level(x$model)
})
names(I2_results_subgroups) <- outcome_list
I2_results_subgroups

## Sensitivity test for PD and ED outcomes

# Create nutrient utilisation dataset with PD and ED removed
clean_data_sens_nodeposition <- clean_data_sens %>%   filter(outcome_category == "nutrient utilisation",!outcome %in% c("PD", "ED"))

# VCV for no-deposition nutrient utilisation dataset
VCV_nodeposition <- vcalc(
  vi      = vi_lnRR,
  cluster = cohort_ID,
  obs     = ES_ID,
  rho     = 0.5,
  data    = clean_data_sens_nodeposition
)

# MLMA — nutrient utilisation with ED and PD removed
res_nodeposition <- rma.mv(
  yi     = lnRR,
  V      = VCV_nodeposition,
  random = ~ 1 | study_ID / ES_ID,
  test   = "t",
  data   = clean_data_sens_nodeposition,
  method = "REML"
)

# Comparison
results_mlma[["nutrient utilisation"]]$model
res_nodeposition

## MLMR models

# Untransformed correlation matrix
corr_cont <- round(
  cor(clean_data_sens %>%
        dplyr::select(intervention_dose_raw, study_duration_days_raw, initial_size_g_raw) %>%
        rename("Ulva dose (%)"         = intervention_dose_raw,
               "Study duration (days)" = study_duration_days_raw,
               "Initial abalone size (g)" = initial_size_g_raw)), 2)

p_cont <- ggcorrplot(corr_cont, hc.order = TRUE, lab = TRUE,
                     outline.col = "white",
                     colors = c("#6D9EC1", "white", "#E46726"),
                     title = "A)") +
  scale_x_discrete(labels = c(
    "Ulva dose (%)"         = expression(italic("Ulva") ~ "dose (%)"),
    "Study duration (days)" = "Study duration (days)",
    "Initial abalone size (g)" = "Initial abalone size (g)"
  )) +
  scale_y_discrete(labels = c(
    "Ulva dose (%)"         = expression(italic("Ulva") ~ "dose (%)"),
    "Study duration (days)" = "Study duration (days)",
    "Initial abalone size (g)" = "Initial abalone size (g)"
  )) +
  theme(plot.title = element_text(face = "bold"),
        text = element_text(family = font_ms))

# Log-transformed correlation matrix
corr_cont_log <- round(
  cor(log1p(clean_data_sens %>%
              dplyr::select(intervention_dose_raw, study_duration_days_raw, initial_size_g_raw) %>%
              rename("Ulva dose (%)"         = intervention_dose_raw,
                     "Study duration (days)" = study_duration_days_raw,
                     "Initial abalone size (g)" = initial_size_g_raw))), 2)

p_cont_log <- ggcorrplot(corr_cont_log, hc.order = TRUE, lab = TRUE,
                         outline.col = "white",
                         colors = c("#6D9EC1", "white", "#E46726"),
                         title = "B)") +
  scale_x_discrete(labels = c(
    "Ulva dose (%)"         = expression(italic("Ulva") ~ "dose (%)"),
    "Study duration (days)" = "Study duration (days)",
    "Initial abalone size (g)" = "Initial abalone size (g)"
  )) +
  scale_y_discrete(labels = c(
    "Ulva dose (%)"         = expression(italic("Ulva") ~ "dose (%)"),
    "Study duration (days)" = "Study duration (days)",
    "Initial body size (g)" = "Initial abalone size (g)"
  )) +
  theme(plot.title = element_text(face = "bold"),
        text = element_text(family = font_ms))

# Combine correlation plot, print and save
combined_corr <- p_cont + p_cont_log + plot_layout(guides = "collect")
combined_corr
ggsave(here("Figures", "combined_corr.png"), plot = combined_corr, dpi = 300, width = 12, height = 6, units  = "in")

# VIF check
lm_check <- lm(lnRR ~ study_duration_days_raw + initial_size_g_raw + intervention_dose_raw,
               data = clean_data_sens)
car::vif(lm_check)

### initial_size_g and study_duration_days are moderately correlated
### Fit size and duration models separately, then compare

# MLMR with continuous moderators

fixed_vars_size     <- c("intervention_dose", "initial_size_g", "intervention_dose2")
fixed_vars_duration <- c("study_duration_days", "intervention_dose", "intervention_dose2")
fixed_vars_all      <- c("study_duration_days", "intervention_dose", "intervention_dose2", "initial_size_g")

# Function: run MLMR with fixed effects (no-intercept for continuous moderators)
run_mlmr_fe <- function(data, outcome_cat = NULL, fixed_effects = NULL,
                        rho = 0.5, random_structure = "~1 | study_ID/ES_ID") {
  
  if (!is.null(outcome_cat)) {
    dat_sub <- data %>% filter(outcome_category == outcome_cat)
  } else {
    dat_sub <- data
  }
  
  V_sub <- vcalc(
    vi      = vi_lnRR,
    cluster = cohort_ID,
    obs     = ES_ID,
    rho     = rho,
    data    = dat_sub
  )
  
  if (is.null(fixed_effects)) {
    mods_formula <- NULL
  } else {
    mods_formula <- as.formula(paste("~ 0 +", paste(fixed_effects, collapse = " + ")))
  }
  
  res <- rma.mv(
    yi     = lnRR,
    V      = V_sub,
    mods   = mods_formula,
    random = as.formula(random_structure),
    test   = "t",
    data   = dat_sub,
    method = "REML"
  )
  
  list(model = res, VCV = res$V, data = dat_sub)
}

# Overall models — size, duration, combined
size_MLMR     <- run_mlmr_fe(clean_data_sens, outcome_cat = NULL, fixed_effects = fixed_vars_size)
duration_MLMR <- run_mlmr_fe(clean_data_sens, outcome_cat = NULL, fixed_effects = fixed_vars_duration)
all_MLMR      <- run_mlmr_fe(clean_data_sens, outcome_cat = NULL, fixed_effects = fixed_vars_all)

summary(size_MLMR$model)
summary(duration_MLMR$model)
summary(all_MLMR$model)

# R² for overall MLMR models
r2_size_all     <- r2_ml(size_MLMR$model,     res_3L_sens)
r2_duration_all <- r2_ml(duration_MLMR$model, res_3L_sens)
r2_combined_all <- r2_ml(all_MLMR$model,      res_3L_sens)

cat("R2 size MLMR:        ", r2_size_all,     "\n")
cat("R2 duration MLMR:    ", r2_duration_all, "\n")
cat("R2 combined MLMR:    ", r2_combined_all, "\n")

## Dose-response estimates are robust regardless of whether initial_size_g or
## study_duration_days is retained (AIC difference < 2). Inspect by subgroup.

## Run additional model to check if abalone responded differently if experiments were conducted on a farm vs laboratory

fixed_vars_setting <- c("intervention_dose", "intervention_dose2", "experimental_system")

setting_MLMR <- run_mlmr_fe(clean_data_sens, outcome_cat = NULL, fixed_effects = fixed_vars_setting)

summary(setting_MLMR$model)

# Run ANOVA to see if settings differ from each other
setting_contrast <- anova(setting_MLMR$model, L = c(0, 0, 1, -1))
setting_contrast

r2_setting_all <- r2_ml(setting_MLMR$model, res_3L_sens)
cat("R2 setting MLMR:     ", r2_setting_all, "\n")

## Run remaining MLMR

outcome_list_all <- c("overall", "feeding behaviour", "growth performance", "nutrient utilisation")

# Duration models by subgroup
results_mlmr_duration <- lapply(outcome_list_all, function(cat) {
  if (cat == "overall") {
    run_mlmr_fe(clean_data_sens, outcome_cat = NULL,  fixed_effects = fixed_vars_duration)
  } else {
    run_mlmr_fe(clean_data_sens, outcome_cat = cat,   fixed_effects = fixed_vars_duration)
  }
})
names(results_mlmr_duration) <- outcome_list_all

results_mlmr_duration$overall$model
results_mlmr_duration$`feeding behaviour`$model
results_mlmr_duration$`growth performance`$model
results_mlmr_duration$`nutrient utilisation`$model

# Size models by subgroup
results_mlmr_size <- lapply(outcome_list_all, function(cat) {
  if (cat == "overall") {
    run_mlmr_fe(clean_data_sens, outcome_cat = NULL,  fixed_effects = fixed_vars_size)
  } else {
    run_mlmr_fe(clean_data_sens, outcome_cat = cat,   fixed_effects = fixed_vars_size)
  }
})
names(results_mlmr_size) <- outcome_list_all

results_mlmr_size$overall$model
results_mlmr_size$`feeding behaviour`$model
results_mlmr_size$`growth performance`$model
results_mlmr_size$`nutrient utilisation`$model

## Bubble plot — Ulva inclusion level vs effect size

# Run MLMR with unscaled Ulva inclusion level 
res_meta_dose_plot <- rma.mv(yi = lnRR, V = VCV_sens,
  mods   = ~ intervention_dose_raw + I(intervention_dose_raw^2),
  random = list(~ 1 | study_ID / ES_ID),
  test   = "t",
  data   = clean_data_sens,
  method = "REML"
)

# Plot
ulva_inclusion <- bubble_plot(res_meta_dose_plot,
                  mod      = "intervention_dose_raw",
                  group    = "study_ID",
                  xlab     = expression(italic(Ulva) ~ "inclusion level (% w/w)"),
                  ylab     = "Effect size (lnRR)",
                  est.lwd  = 1.2,
                  est.col  = "deeppink3") +
  scale_x_continuous(breaks = seq(0, 30, by = 5), limits = c(0, 30)) +
  scale_y_continuous(breaks = seq(floor(min(clean_data_sens$lnRR)),
                                   ceiling(max(clean_data_sens$lnRR)), 0.5)) +
  theme_minimal() +
  theme(axis.line = element_line(color = "black"))
ulva_inclusion <- style_bubble(ulva_inclusion)

ulva_inclusion
ggsave(here("Figures", "ulva_inclusion_relationship.png"), plot = ulva_inclusion, width = 10, height = 6, units = "in")

## Ulva inclusion level vs effect size bubble plot with one panel per outcome category

outcome_cats <- c("feeding behaviour"    = "Feeding behaviour",
                  "nutrient utilisation" = "Nutrient utilisation",
                  "growth performance"   = "Growth performance")

# Shared bubble-size scale 
precision_limits <- range(1 / sqrt(clean_data_sens$vi_lnRR))

# Function: fit the dose MLMR within each outcome category and draw its bubble plot
plot_dose_by_category <- function(cat_name, panel_title, x_max = 30) {

  dat_cat <- clean_data_sens %>%
    filter(outcome_category == cat_name) %>%
    mutate(precision = 1 / sqrt(vi_lnRR))

  # VCV for this subset
  V_cat <- vcalc(vi = vi_lnRR, cluster = cohort_ID, obs = ES_ID,
                 rho = 0.5, data = dat_cat)

  # MLMR with unscaled Ulva inclusion level (same specification as the overall model)
  res_cat <- rma.mv(yi = lnRR, V = V_cat,
                    mods   = ~ intervention_dose_raw + I(intervention_dose_raw^2),
                    random = list(~ 1 | study_ID / ES_ID),
                    test   = "t",
                    data   = dat_cat,
                    method = "REML")

  # Predicted curve, 95% CI and prediction interval across the observed dose range
  dose_grid <- seq(min(dat_cat$intervention_dose_raw),
                   max(dat_cat$intervention_dose_raw), length.out = 200)
  pred <- predict(res_cat, newmods = cbind(dose_grid, dose_grid^2))
  pred <- data.frame(dose = dose_grid, est = pred$pred,
                     ci_lb = pred$ci.lb, ci_ub = pred$ci.ub,
                     pi_lb = pred$pi.lb, pi_ub = pred$pi.ub)

  p <- ggplot() +
    geom_point(data = dat_cat,
               aes(x = intervention_dose_raw, y = lnRR, size = precision),
               shape = 21, fill = "grey90", colour = "grey20",
               stroke = 0.4, alpha = 0.7) +
    geom_line(data = pred, aes(x = dose, y = pi_lb), linetype = "dotted") +
    geom_line(data = pred, aes(x = dose, y = pi_ub), linetype = "dotted") +
    geom_line(data = pred, aes(x = dose, y = ci_lb), linetype = "dashed") +
    geom_line(data = pred, aes(x = dose, y = ci_ub), linetype = "dashed") +
    geom_line(data = pred, aes(x = dose, y = est), colour = "deeppink3", linewidth = 1.2) +
    annotate("text", x = x_max, y = Inf, hjust = 1, vjust = 1.5,
             label = paste0("italic(k) == ", nrow(dat_cat)), parse = TRUE,
             size = k_size_all) +
    scale_size_continuous(range = c(1, 6), limits = precision_limits,
                          name = "Precision (1/SE)") +
    scale_x_continuous(breaks = seq(0, x_max, by = 5)) +
    scale_y_continuous(breaks = seq(-0.5, 0.5, by = 0.5)) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(-0.7, 0.7)) +
    labs(title = "",
         x = expression(italic(Ulva) ~ "inclusion level (% w/w)"),
         y = "Effect size (lnRR)") +
    theme_minimal() +
    theme_ms(key_size = key_size_all) +
    theme(
      axis.line  = element_line(color = "black"),
      plot.title = element_text(face = "bold")
    )

  list(model = res_cat, plot = p)
}

# Run function to create bubble plot for each outcome category
dose_by_category <- lapply(names(outcome_cats), function(cc)
  plot_dose_by_category(cc, outcome_cats[[cc]],
  x_max = if (cc == "nutrient utilisation") 20 else 30))
  names(dose_by_category) <- names(outcome_cats)

# Summaries
  lapply(dose_by_category, function(x) x$model)

# Plot each outcome individually
mlmr_feeding_behaviour    <- dose_by_category[["feeding behaviour"]]$plot
mlmr_feeding_behaviour
mlmr_nutrient_utilisation <- dose_by_category[["nutrient utilisation"]]$plot
mlmr_nutrient_utilisation
mlmr_growth_performance   <- dose_by_category[["growth performance"]]$plot         
mlmr_growth_performance

ggsave(here("Figures", "mlmr_feeding_behaviour.png"), plot = mlmr_feeding_behaviour, width = 10, height = 9, units = "in", dpi = 300)
ggsave(here("Figures", "mlmr_nutrient_utilisation.png"), plot = mlmr_nutrient_utilisation, width = 10, height = 9, units = "in", dpi = 300)
ggsave(here("Figures", "mlmr_growth_performance.png"), plot = mlmr_growth_performance, width = 10, height = 9, units = "in", dpi = 300)
         
# Create figure panel
ulva_inclusion_by_category <-
  dose_by_category[["feeding behaviour"]]$plot +
  dose_by_category[["nutrient utilisation"]]$plot +
  dose_by_category[["growth performance"]]$plot +
  plot_layout(nrow = 1, guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = list(c("A)", "B)", "C)")),
                  theme = theme(plot.tag = element_text(face = "bold", family = font_ms, size = 16)))

ulva_inclusion_by_category
ggsave(here("Figures", "ulva_inclusion_by_category.png"), plot = ulva_inclusion_by_category, width = 16, height = 6, units = "in", dpi = 300)

### Save all model outputs as CSV files
# Create output directory
dir.create(here("Outputs"), showWarnings = FALSE)

## Helper 1: coefficient-level table from an rma.mv model
tidy_rma <- function(model, model_name, dataset = NA_character_) {
  data.frame(
    model    = model_name,
    dataset  = dataset,
    term     = rownames(model$beta),
    estimate = as.numeric(model$beta),
    se       = as.numeric(model$se),
    stat     = as.numeric(model$zval),
    df       = if (!is.null(model$ddf)) as.numeric(model$ddf) else NA_real_,
    pval     = as.numeric(model$pval),
    ci_lb    = as.numeric(model$ci.lb),
    ci_ub    = as.numeric(model$ci.ub),
    pct_change    = (exp(as.numeric(model$beta))  - 1) * 100,
    pct_change_lb = (exp(as.numeric(model$ci.lb)) - 1) * 100,
    pct_change_ub = (exp(as.numeric(model$ci.ub)) - 1) * 100,
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

## Helper 2: model-level summary 
glance_rma <- function(model, model_name, dataset = NA_character_) {
  sigma     <- model$sigma2
  mean_vi   <- mean(diag(model$V), na.rm = TRUE)
  total_var <- sum(sigma) + mean_vi
  I2_total  <- sum(sigma) / total_var * 100

  R2_marginal <- tryCatch(
    as.numeric(orchaRd::r2_ml(model)["R2_marginal"]),
    error = function(e) NA_real_
  )

  data.frame(
    model       = model_name,
    dataset     = dataset,
    k           = model$k,
    n_levels    = paste(model$s.nlevels, collapse = "/"),
    n_coef      = model$p,
    sigma2_1    = if (length(sigma) >= 1) sigma[1] else NA_real_,
    sigma2_2    = if (length(sigma) >= 2) sigma[2] else NA_real_,
    I2_total    = I2_total,
    R2_marginal = R2_marginal,
    QE          = model$QE,
    QE_pval     = model$QEp,
    QM          = model$QM,
    QM_pval     = model$QMp,
    logLik      = as.numeric(logLik(model)),
    AIC         = AIC(model),
    BIC         = BIC(model),
    row.names   = NULL,
    stringsAsFactors = FALSE
  )
}

## MLMA models 
  mlma_models <- list(
  list("Overall",                          "full", res_3L_all),
  list("Overall (S004 removed)",           "sens", res_3L_sens),
  list("feeding behaviour",                   "sens", results_mlma[["feeding behaviour"]]$model),
  list("Growth performance",               "sens", results_mlma[["growth performance"]]$model),
  list("Nutrient utilisation",             "sens", results_mlma[["nutrient utilisation"]]$model),
  list("Nutrient utilisation (PD/ED removed)", "sens", res_nodeposition)
)

# Drop any NULL models 
mlma_models <- Filter(function(m) !is.null(m[[3]]), mlma_models)

mlma_coefs  <- do.call(rbind, lapply(mlma_models, function(m) tidy_rma(m[[3]],  m[[1]], m[[2]])))
mlma_glance <- do.call(rbind, lapply(mlma_models, function(m) glance_rma(m[[3]], m[[1]], m[[2]])))

write_csv(mlma_coefs,  here("Outputs", "MLMA_coefficients.csv"))
write_csv(mlma_glance, here("Outputs", "MLMA_model_summary.csv"))

## MLMR models (moderator tests) 
# Fixed models built manually - continuous-moderator subgroup models pulled
mlmr_models <- list(
  list("Species (fixed)",                       "full", res_species_fixed),
  list("Species (random)",                      "full", res_species_random),
  list("Outcome category",                      "full", res_meta_reg),
  list("Outcome category (contrasts, ref = feeding)",   "full", res_meta_reg_contrasts),
  list("Outcome category (contrasts, ref = growth)", "full", res_meta_reg_contrasts_gp),
  list("Outcome category",                      "sens", res_meta_reg_sens),
  list("Outcome category (contrasts, ref = feeding)",   "sens", res_meta_reg_sens_contrasts),
  list("Outcome category (contrasts, ref = growth)", "sens", res_meta_reg_sens_contrasts_gp),
  list("Dose + dose^2 + initial size (overall)",     "sens", size_MLMR$model),
  list("Dose + dose^2 + experimental system (overall)", "sens", setting_MLMR$model),
  list("Dose + dose^2 + duration (overall)",         "sens", duration_MLMR$model),
  list("Dose + dose^2 + size + duration (overall)",  "sens", all_MLMR$model),
  list("Dose + dose^2 (unscaled, bubble plot)",      "sens", res_meta_dose_plot)
)

# Add the duration and size MLMRs by outcome-category subgroup
for (cat in names(results_mlmr_duration)) {
  mlmr_models <- c(mlmr_models, list(
    list(paste0("Dose + dose^2 + duration (", cat, ")"), "sens",
         results_mlmr_duration[[cat]]$model)
  ))
}
for (cat in names(results_mlmr_size)) {
  mlmr_models <- c(mlmr_models, list(
    list(paste0("Dose + dose^2 + initial size (", cat, ")"), "sens",
         results_mlmr_size[[cat]]$model)
  ))
}

mlmr_models <- Filter(function(m) !is.null(m[[3]]), mlmr_models)

mlmr_coefs  <- do.call(rbind, lapply(mlmr_models, function(m) tidy_rma(m[[3]],  m[[1]], m[[2]])))
mlmr_glance <- do.call(rbind, lapply(mlmr_models, function(m) glance_rma(m[[3]], m[[1]], m[[2]])))

write_csv(mlmr_coefs,  here("Outputs", "MLMR_coefficients.csv"))
write_csv(mlmr_glance, here("Outputs", "MLMR_model_summary.csv"))

# Record session information for reproducibility
sessionInfo()

# R version 4.6.2 (2026-10-29 ucrt)
# Platform: x86_64-w64-mingw32/x64
# Running under: Windows 11 x64 (build 26200)

# Matrix products: default
# LAPACK version 3.12.1

# locale:
# [1] LC_COLLATE=English_Australia.utf8  LC_CTYPE=English_Australia.utf8    LC_MONETARY=English_Australia.utf8 LC_NUMERIC=C                       LC_TIME=English_Australia.utf8    

# time zone: Australia/Adelaide
# tzcode source: internal

# attached base packages:
# [1] grid      stats     graphics  grDevices utils     datasets  methods   base     

# other attached packages:
# [1] orchaRd_2.2.0           ggtext_0.2.0            devtools_2.5.1          usethis_3.2.1           car_3.1-5               carData_3.0-6           ggcorrplot_0.3.0       
# [8] metafor_5.0-1           numDeriv_2016.8-1.1     metadat_1.4-0           Matrix_1.7-6            systemfonts_1.3.2       ragg_1.5.2              ggsankey_0.0.99999     
# [15] patchwork_1.3.2         sf_1.1-4                rnaturalearthdata_1.0.0 rnaturalearth_1.2.0     lubridate_1.9.5         forcats_1.0.1           stringr_1.6.0          
# [22] purrr_1.2.2             readr_2.2.0             tibble_3.3.1            ggplot2_4.0.5           tidyverse_2.0.0         tidyr_1.3.2             dplyr_1.2.1            
# [29] here_1.0.2             

# loaded via a namespace (and not attached):
# [1] DBI_1.3.0          remotes_2.5.0      sandwich_3.1-1     rlang_1.2.0        magrittr_2.0.5     multcomp_1.4-30    otel_0.2.0         e1071_1.7-17       compiler_4.6.2    
# [10] mgcv_1.9-4         reshape2_1.4.5     vctrs_0.7.3        pkgconfig_2.0.3    crayon_1.5.3       fastmap_1.2.0      ellipsis_0.3.3     labeling_0.4.3     utf8_1.2.6        
# [19] markdown_2.0       sessioninfo_1.2.3  tzdb_0.5.0         ggbeeswarm_0.7.3   bit_4.6.0          xfun_0.57          cachem_1.1.0       litedown_0.9       parallel_4.6.2    
# [28] R6_2.6.1           stringi_1.8.7      RColorBrewer_1.1-3 pkgload_1.5.2      estimability_1.5.1 Rcpp_1.1.1-1.1     zoo_1.8-15         splines_4.6.2      timechange_0.4.0  
# [37] tidyselect_1.2.1   abind_1.4-8        codetools_0.2-20   curl_7.1.0         pkgbuild_1.4.8     plyr_1.8.9         lattice_0.23-1     withr_3.0.2        S7_0.2.2          
# [46] coda_0.19-4.1      survival_3.8-12    units_1.0-1        proxy_0.4-29       xml2_1.5.2         pillar_1.11.1      KernSmooth_2.23-27 generics_0.1.4     vroom_1.7.1       
# [55] rprojroot_2.1.1    mathjaxr_2.0-0     hms_1.1.4          commonmark_2.0.0   scales_1.4.0       xtable_1.8-8       class_7.3-24       glue_1.8.1         emmeans_2.0.4     
# [64] tools_4.6.2        fs_2.1.0           mvtnorm_1.3-7      nlme_3.1-170       beeswarm_0.4.0     vipor_0.4.7        latex2exp_0.9.8    Formula_1.2-5      cli_3.6.6         
# [73] textshaping_1.0.5  gtable_0.3.6       digest_0.6.39      classInt_0.4-11    TH.data_1.1-5      farver_2.1.2       memoise_2.0.1      lifecycle_1.0.5    gridtext_0.1.6    
# [82] bit64_4.8.0        MASS_7.3-65    

### End of script ###
