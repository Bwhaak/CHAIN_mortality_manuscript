## Figure 2 - Cox survival models for mortality-associated taxa
## CHAIN mortality manuscript

source(file.path("R", "setup_paths.R"))


packages <- c("data.table","knitr", "ggplot2", "glmnet", "readr", "tibble",
              "phyloseq", "microbiome","vegan","biomformat",
              "survival","survminer", "readxl", "rngtools", "foreach",
              "cmprsk", "glmnet","RColorBrewer","cowplot","ggpubr","ggrepel",
              "scales","kableExtra","tableone", "tidyverse", "broom")
sapply(packages, library, character.only = TRUE)

load(file.path(rdata_dir, "XGBoost_environment.RData"))

source(file.path("R", "functions.R"))
rm(packages)

load(file.path(rdata_dir, "final_species_CHAIN_mortality_data_v3.RData"))


# ---cox wrapper: per-predictor fit + PH test for that term
cox_wrapper2 <- function(data,
                         predictors,
                         covariates = character(0),
                         status,
                         time_to_event,
                         weights = NULL,              # NEW
                         alpha_level = 0.05,
                         normalize = FALSE,
                         test_ph_assumption = FALSE) {
  require(survival); require(broom); require(dplyr); require(purrr); require(rlang)
  
  w_vec <- if (!is.null(weights)) dplyr::pull(data, !!rlang::sym(weights)) else NULL
  
  results <- map_dfr(predictors, function(pred) {
    rhs <- paste(c(pred, covariates), collapse = " + ")
    fml <- as.formula(paste0("Surv(", time_to_event, ", ", status, ") ~ ", rhs))
    
    fit <- try(
      coxph(
        fml,
        data    = data,
        ties    = "efron",
        weights = w_vec,         # NEW
        robust  = !is.null(w_vec) # NEW (sandwich SEs when weighted)
      ),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) return(NULL)
    
    tidy_fit <- broom::tidy(fit, exponentiate = FALSE)
    row_pred <- tidy_fit %>% filter(.data$term == pred)
    if (nrow(row_pred) == 0) return(NULL)
    
    out <- row_pred %>%
      transmute(
        predictor = pred,
        estimate  = estimate,
        std.error = std.error,
        z         = if ("statistic" %in% names(row_pred)) statistic else estimate / std.error,
        p.value   = p.value,
        HR        = exp(estimate),
        lower95   = exp(estimate - 1.96 * std.error),
        upper95   = exp(estimate + 1.96 * std.error)
      )
    
    if (test_ph_assumption) {
      ph <- try(cox.zph(fit), silent = TRUE)
      if (!inherits(ph, "try-error")) {
        rn <- rownames(ph$table)
        idx <- which(rn == pred)
        ph_p <- if (length(idx) == 1) as.numeric(ph$table[idx, "p"]) else as.numeric(ph$table["GLOBAL", "p"])
        out <- mutate(out, ph_pvalue = ph_p)
      }
    }
    out
  })
  
  if (!is.null(results) && nrow(results) > 0) {
    results <- results %>% mutate(P_adjusted = p.adjust(p.value, method = "BH"))
  } else {
    results <- tibble()
  }
  
  list(results = results)
}


# Helper functions
clean_tax_label <- function(x) {
  x %>% gsub("^s__", "", .) %>% gsub("_", " ", .)
}

make_forest_with_q  <- function(df_results, title_txt = "", q_thresh = 0.05) {
  library(ggplot2)
  library(dplyr)
  
  # Keep only significant taxa
  plt_df <- df_results %>%
    filter(P_adjusted < q_thresh) %>%
    filter(lower95 > 1 | upper95 < 1) %>%
    mutate(
      direction = if_else(HR > 1, "Mortality", "Survival")
    ) %>%
    arrange(HR) %>%
    mutate(
      predictor_label = clean_tax_label(predictor),
      predictor_label = factor(predictor_label, levels = unique(predictor_label))
    )
  
  #if (nrow(plt_df) == 0) {
   # return(
    #  ggplot() +
     #   theme_void() +
      #  ggtitle(paste0(title_txt, "\n(no taxa at FDR < ", q_thresh, ")"))
    #)
  #}
  
  # Fixed axis limits for visual consistency:
   upper <- 1.43
   lower <- 0.5
  
  ggplot(
    plt_df,
    aes(
      y    = predictor_label,
      x    = HR,
      xmin = lower95,
      xmax = upper95,
      colour = direction
    )
  ) +
    geom_point(size = 3) +
    geom_errorbarh(height = 0.25) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    coord_cartesian(xlim = c(lower, upper), clip = "off") +
    scale_x_continuous(
      trans = "log10",
      breaks = c(0.5, 0.75, 1, 1.25, 1.5),
      minor_breaks = NULL
    ) +
    scale_color_manual(
      values = c("Mortality" = "#ca0020", "Survival" = "#0571b0")
    ) +
    labs(
      x = "Hazard ratio (log scale)",
      y = NULL,
      title = title_txt
    ) +
    theme_bw() +
    theme(
      plot.margin = margin(5.5, 20, 5.5, 5.5),
      axis.text.y = element_text(size = 9),
      legend.position = "none",
      plot.title = element_text(size = 12, face = "bold")
    )
}

save_forest <- function(p, path, width = 7.5, height = 6, dpi = 300) {
  ggsave(filename = path, plot = p, width = width, height = height, dpi = dpi)
}


core_taxa <- physeq_b20 %>%
  microbiome::transform("compositional") %>%
  core(detection = .01/100, prevalence = 10/100) %>%
  taxa_names()

#CLR transformation
P.clr <- microbiome::transform(physeq_b20, "clr")

#Prune
P.core.clr <- phyloseq::prune_taxa(core_taxa, P.clr) 

genus_name <- as.data.frame(tax_table(P.core.clr)) %>%
  rownames_to_column("name") %>% 
  pull(name, Species)
name_genus <- setNames(names(genus_name), genus_name) #reverse order, both are needed.

rm(core_taxa)

#Convert otu table to data frame and change to genus name  
core_genera_clr <- otu_table(P.core.clr) %>% 
  t() %>%
  as.data.frame() %>% 
  #dplyr::select(-ends_with("g__")) %>% # remove taxa without name at genus levvel
  rownames_to_column("lane_id") %>%
  rename_with(~gsub(" ", "_", .)) %>%
  rename_with(~gsub("#", "_", .)) %>%
  rename_with(~gsub("-", "_", .))#"-" is reserved word in formula notation
#rename_at(vars(-sample_id), ~str_replace(., "^", "g__")) # some Genera start with a number


## Metadata + survival endpoints (30d, 180d) + core genera

# 1) Core metadata
metadata <- samp %>%
  mutate(
    log_age  = log(age_adm),   # avoid log(0)
    log_muac = log(muac),
    sex_num = if_else(sex =="Male", 1, 0),
    abx7d = med_last7days_antibiotic_adm,
    impaired_consciousness = complaints_altered_consciousness_adm,
    malaria = diag_malaria_adm,
    site = as.factor(site),
    
    # 30-day categorical outcome (used in ML earlier)
    dead_30 = if_else(
      study_time < 31 & dead == 1, "Dead",
      if_else(ltfu == 1 & study_time < 31, "Lost to follow up", "Not dead")
    ),
    
    # 30- and 180-day numeric indicators (for convenience)
    dead_30_num  = if_else(study_time <= 30 & dead == 1, 1L, 0L),
    dead_180_num = if_else(study_time <= 180 & dead == 1, 1L, 0L),
    
    circulat = case_when(
      circulat_adm == "Normal" ~ 1L,
      circulat_adm == "Some"   ~ 2L,
      TRUE                     ~ 3L       # "Poor"/"Severe" etc.
    ),
    site = as.factor(site),
    HIV  = if_else(hiv_stat == "neg", 0L, 1L),
    
    # Survival times (in days), truncated at 30 and 180
    time_30   = pmin(study_time, 30),
    status_30 = if_else(dead == 1 & study_time <= 30, 1L, 0L),
    
    time_180   = pmin(study_time, 180),
    status_180 = if_else(dead == 1 & study_time <= 180, 1L, 0L),
    weights_180 = case_when(status_180 == 1 & group_adm  == 3 ~ 1.00,
                            status_180 == 1 & group_adm  == 2 ~ 0.40,
                            status_180 == 1 & group_adm  == 1 ~ 0.39,
                            status_180 == 0 & group_adm  == 3 ~ 4.17,
                            status_180 == 0 & group_adm  == 2 ~ 1.67,
                            status_180 == 0 & group_adm  == 1 ~ 1.63),
    weights_30  = case_when(status_30  == 1 & group_adm  == 3 ~ 1.00,
                            status_30  == 1 & group_adm  == 2 ~ 0.40,
                            status_30  == 1 & group_adm  == 1 ~ 0.39,
                            status_30  == 0 & group_adm  == 3 ~ 4.17,
                            status_30  == 0 & group_adm  == 2 ~ 1.67,
                            status_30  == 0 & group_adm  == 1 ~ 1.63),
    
    # Optional: overall time and late event (death after discharge)
    time       = as.numeric(study_time),
    hosp_event = as.numeric(adm_dead),                        # in-hospital death
    late_event = if_else(adm_dead == 0 & dead == 1, 1L, 0L)   # death after discharge
  ) %>%
  dplyr::select(
    lane_id, muac, haz_adm, site, country, africa, age_adm,
    log_age, log_muac, sex, sex_num, HIV,
    abx7d, hypoxia_adm, impaired_consciousness, dehydration_adm, malaria,
    dead, dead_30, dead_30_num, dead_180_num,
    study_time, ltfu, adm_dead, circulat, urban,
    time, time_30, status_30, time_180, status_180,
    hosp_event, late_event,  kwash_adm, breast_feeding_adm, complaints_diarrhoea_under14days_adm,
    weights_180, weights_30, group_adm
  )

# 2) Join with core genera (CLR)
df.core <- metadata %>%
  left_join(core_genera_clr, by = "lane_id")

# MODEL SETS

# predictors
taxa_cols <- names(core_genera_clr)[-1]  # drop lane_id

# Minimal covariates 
cov_minimal_base  <- c("muac","log_age","sex_num","HIV","site", "abx7d",  "kwash_adm", "breast_feeding_adm")
cov_minimal<- cov_minimal_base[cov_minimal_base %in% names(df.core)]

# Extended covariates
cov_extended_all <- c("muac","log_age","sex_num","HIV","site", "abx7d", "circulat","kwash_adm", "breast_feeding_adm",
                      "hypoxia_adm", "malaria", "impaired_consciousness", "dehydration_adm")

cov_extended <- cov_extended_all[cov_extended_all %in% names(df.core)]


# RUN MODELS: 30-day and 180-day


# 30-day uncorrected
cox_unc_30 <- cox_wrapper2(
  data = df.core,
  predictors = taxa_cols,
  #covariates = cov_minimal,
  status = "status_30",
  weights = "weights_30",
  time_to_event = "time_30",
  test_ph_assumption = TRUE
)

# 180-day uncorrected
cox_unc_180 <- cox_wrapper2(
  data = df.core,
  predictors = taxa_cols,
  #covariates = cov_minimal,
  weights = "weights_180",
  status = "status_180",
  time_to_event = "time_180",
  test_ph_assumption = TRUE
)

# 30-day minimal
cox_min_30 <- cox_wrapper2(
  data = df.core,
  predictors = taxa_cols,
  covariates = cov_minimal,
  status = "status_30",
  weights = "weights_30",
  time_to_event = "time_30",
  test_ph_assumption = TRUE
)

# 180-day minimal
cox_min_180 <- cox_wrapper2(
  data = df.core,
  predictors = taxa_cols,
  covariates = cov_minimal,
  status = "status_180",
  weights = "weights_180",
  time_to_event = "time_180",
  test_ph_assumption = TRUE
)

# 30-day extended
cox_ext_30 <- cox_wrapper2(
  data = df.core,
  predictors = taxa_cols,
  covariates = cov_extended,
  status = "status_30",
  weights = "weights_30",
  time_to_event = "time_30",
  test_ph_assumption = TRUE
)

# 180-day extended
cox_ext_180 <- cox_wrapper2(
  data = df.core,
  predictors = taxa_cols,
  covariates = cov_extended,
  status = "status_180",
  weights = "weights_180",
  time_to_event = "time_180",
  test_ph_assumption = TRUE
)

# -------------------------------------------
# EXPORT RESULTS
# -------------------------------------------
readr::write_csv(cox_unc_30$results,  "outputs/tables/cox_uncorrected_30d.csv")
readr::write_csv(cox_unc_180$results, "outputs/tables/cox_uncorrected_180d.csv")
readr::write_csv(cox_min_30$results,  "outputs/tables/cox_minimal_30d.csv")
readr::write_csv(cox_min_180$results, "outputs/tables/cox_minimal_180d.csv")
readr::write_csv(cox_ext_30$results,  "outputs/tables/cox_extended_30d.csv")
readr::write_csv(cox_ext_180$results, "outputs/tables/cox_extended_180d.csv")

# -------------------------------------------
# FOREST PLOTS (q<0.05), factor order preserved
# -------------------------------------------
fig_unc_30  <- make_forest_with_q(cox_unc_30$results,  "Uncorrected Cox model — 30-day")
fig_unc_180  <- make_forest_with_q(cox_unc_180$results,  "Uncorrected Cox model — 180-day")
fig_min_30  <- make_forest_with_q(cox_min_30$results,  "Corrected Cox model — 30-day")
fig_min_180 <- make_forest_with_q(cox_min_180$results, "Corrected Cox model — 180-day")
fig_ext_30  <- make_forest_with_q(cox_ext_30$results,  "Extended Cox model — 30-day")
fig_ext_180 <- make_forest_with_q(cox_ext_180$results, "Extended Cox model — 180-day")

fig_2D <- fig_unc_180 +
  labs(title = "Unadjusted Cox model — 180-day") +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    legend.position = "bottom"
  )

fig_2E <- fig_min_180 +
  labs(title = "Baseline adjustment — 180-day") +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    legend.position = "bottom"
  )

fig_2F <- fig_ext_180 +
  labs(title = "Extended adjustment — 180-day") +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    legend.position = "bottom"
  )

Ext_fig_5A <- fig_unc_30 +
  labs(title = "Unadjusted Cox model — 30-day") +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    legend.position = "bottom"
  )
Ext_fig_5B <- fig_min_30 +
  labs(title = "Baseline adjustment — 30-day") +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    legend.position = "bottom"
  )
Ext_fig_5C <- fig_ext_30 +
  labs(title = "Extended adjustment — 30-day") +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    legend.position = "bottom"
  )
library(patchwork)


fig_full <- (fig_2A + fig_2B + fig_2C) /
  (fig_2D + fig_2E + fig_2F) +
  plot_layout(
    heights = c(1, 1),

    axes = "collect"
  ) +
  plot_annotation(tag_levels = "A")

# Add borders + clean theme to all panels
fig_full <- fig_full & theme(
  panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.4),
  panel.background = element_blank(),
  axis.title       = element_text(size = 11),
  axis.text        = element_text(size = 10),
  plot.margin      = margin(5, 5, 5, 5)
)

fig_full

fig_full <- (fig_2A + fig_2B + fig_2C) /
  (fig_2D + fig_2E + fig_2F) +
  plot_layout(
    heights = c(1, 1),

    axes = "collect"
  ) +
  plot_annotation(tag_levels = "A")

# Save plots
save_forest(fig_min_30,  "outputs/figures/Figure2_minimal_30d_forest.png")
save_forest(fig_min_180, "outputs/figures/Figure2_minimal_180d_forest.png")
save_forest(fig_ext_30,  "outputs/figures/Figure2_extended_30d_forest.png")
save_forest(fig_ext_180, "outputs/figures/Figure2_extended_180d_forest.png")

# Optional: side-by-side montage (top row 30d, bottom row 180d)
library(cowplot)
panel_unc <- plot_grid(fig_unc_30, fig_unc_180, ncol = 2, labels = c("A", "B"))
panel_min <- plot_grid(fig_min_30, fig_min_180, ncol = 2, labels = c("C", "D"))
panel_ext <- plot_grid(fig_ext_30, fig_ext_180, ncol = 2, labels = c("E", "F"))
panel_all <- plot_grid(panel_unc, panel_min, panel_ext, ncol = 1)
panel_all

ggsave("outputs/figures/Figure2_minimal_extended_panel.png", plot = panel_all, width = 14, height = 10, dpi = 300)


## ============================================================
## CHAIN – Supplemental Cox sensitivity analyses (180-day)
## Sup Fig: Africa + Asia
## Sup Fig: 5: Age 2–12 months + 12–24 months
## ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(broom)
  library(purrr)
  library(rlang)
  library(ggplot2)
  library(patchwork)
})


## Output path for final figures

out_fig <- figures_dir
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

## Helpers


# Drop covariates that are constant in a subset
drop_constant_covars <- function(dat, covars) {
  covars <- covars[covars %in% names(dat)]
  keep <- covars[vapply(covars, function(v) {
    x <- dat[[v]]
    if (all(is.na(x))) return(FALSE)
    if (is.factor(x) || is.character(x)) {
      length(unique(x[!is.na(x)])) > 1
    } else {
      sd(x, na.rm = TRUE) > 0
    }
  }, logical(1))]
  keep
}

clean_tax_label <- function(x) {
  x %>%
    gsub("^s__", "", .) %>%
    gsub("_", " ", .)
}

# Forest plot: significant taxa only, and exclude CIs that cross 1
make_forest_with_q_free <- function(df_results, title_txt = "", q_thresh = 0.05) {
  library(ggplot2)
  library(dplyr)
  
  plt_df <- df_results %>%
    filter(P_adjusted < q_thresh) %>%
    filter(lower95 > 1 | upper95 < 1) %>%
    mutate(
      direction = if_else(HR > 1, "Mortality", "Survival")
    ) %>%
    arrange(HR) %>%
    mutate(
      predictor_label = clean_tax_label(predictor),
      predictor_label = factor(predictor_label, levels = unique(predictor_label))
    )
  
  if (nrow(plt_df) == 0) {
    return(
      ggplot() +
        theme_void() +
        ggtitle(paste0(title_txt, "\n(no taxa at FDR < ", q_thresh, ")"))
    )
  }
  
  ggplot(
    plt_df,
    aes(
      y = predictor_label,
      x = HR,
      xmin = lower95,
      xmax = upper95,
      colour = direction
    )
  ) +
    geom_point(size = 3) +
    geom_errorbarh(height = 0.25) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    scale_x_continuous(
      trans = "log10",
      breaks = c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 3, 4),
      minor_breaks = NULL
    ) +
    scale_color_manual(
      values = c("Mortality" = "#ca0020", "Survival" = "#0571b0")
    ) +
    labs(
      x = "Hazard ratio (log scale)",
      y = NULL,
      title = title_txt
    ) +
    theme_bw() +
    theme(
      plot.margin = margin(5.5, 18, 5.5, 5.5),
      axis.text.y = element_text(size = 9),
      legend.position = "none",
      plot.title = element_text(size = 12, face = "bold")
    )
}

# Run one model and return results + plot
run_model_180 <- function(dat, covars, label,
                          predictors = taxa_cols,
                          q_thresh = 0.05) {
  
  cov_use <- drop_constant_covars(dat, covars)
  
  res <- cox_wrapper2(
    data = dat,
    predictors = predictors,
    covariates = cov_use,
    status = "status_180",
    time_to_event = "time_180",
    test_ph_assumption = TRUE
  )$results
  
  p <- make_forest_with_q_free(res, title_txt = label, q_thresh = q_thresh)
  
  invisible(list(results = res, plot = p))
}

# Run unadjusted + baseline + extended and return one 3-panel patchwork
run_triplet_panel_180 <- function(dat, base_label,
                                  cov_min = cov_minimal,
                                  cov_ext = cov_extended,
                                  predictors = taxa_cols,
                                  q_thresh = 0.05) {
  
  r_unc <- run_model_180(
    dat = dat,
    covars = character(0),
    label = paste0(base_label, "_unc"),
    predictors = predictors,
    q_thresh = q_thresh
  )
  
  r_min <- run_model_180(
    dat = dat,
    covars = cov_min,
    label = paste0(base_label, "_min"),
    predictors = predictors,
    q_thresh = q_thresh
  )
  
  r_ext <- run_model_180(
    dat = dat,
    covars = cov_ext,
    label = paste0(base_label, "_ext"),
    predictors = predictors,
    q_thresh = q_thresh
  )
  
  p_unc <- r_unc$plot + labs(title = "Unadjusted")
  p_min <- r_min$plot + labs(title = "Baseline adjustment")
  p_ext <- r_ext$plot + labs(title = "Extended adjustment")
  
  panel <- (p_unc | p_min | p_ext) +
    plot_annotation(
      title = base_label,
      theme = theme(
        plot.title = element_text(
          size = 16,
          face = "bold",
          hjust = 0.5,
          margin = margin(b = 8)
        )
      )
    )
  
  invisible(panel)
}


## Data subsets
df_africa <- df.core %>% filter(africa == 1)
df_asia   <- df.core %>% filter(africa == 0)

df_age_bin <- df.core %>%
  mutate(
    age_bin = cut(
      age_adm,
      breaks = c(2, 12, 24),
      include.lowest = TRUE,
      right = TRUE,
      labels = c("2to12m", "12to24m")
    )
  )

df_age_2to12  <- df_age_bin %>% filter(age_bin == "2to12m")
df_age_12to24 <- df_age_bin %>% filter(age_bin == "12to24m")


## Build panels
panel_africa <- run_triplet_panel_180(df_africa, "Africa")
panel_asia   <- run_triplet_panel_180(df_asia,   "Asia")

panel_age_2to12  <- run_triplet_panel_180(df_age_2to12,  "Age 2 to 12 months")
panel_age_12to24 <- run_triplet_panel_180(df_age_12to24, "Age 12 to 24 months")

## Africa + Asia


sup_fig_4 <- wrap_elements(panel_africa) / wrap_elements(panel_asia) +
  plot_annotation(tag_levels = "A")

ggsave(
  filename = file.path(out_fig, "Sup_Fig_4_region.pdf"),
  plot = ext_data_fig_4,
  width = 16,
  height = 14,
  units = "in",
  device = cairo_pdf
)

## ============================================================
## Sup Fig. 5: Age 2–12m + 12–24m
## ============================================================

sup_fig_5 <- wrap_elements(panel_age_2to12) / wrap_elements(panel_age_12to24) +
  plot_annotation(tag_levels = "A")

sup_fig_5

ggsave(
  filename = file.path(out_fig, "Sup_Fig_5_age.pdf"),
  plot = ext_data_fig_5,
  width = 16,
  height = 14,
  units = "in",
  device = cairo_pdf
)


# Diarrhoea
panel_no_diarr  <- run_triplet_panel_180(df_no_diarr,  "No diarrhoea")
panel_yes_diarr <- run_triplet_panel_180(df_yes_diarr, "Diarrhoea")

# Exclude early deaths (<48h)
panel_excl48h <- run_triplet_panel_180(df_excl48h, "Excluding deaths <48 hours")

# No antibiotics in last 7 days
panel_noABX <- run_triplet_panel_180(df_noABX, "Excluding antibiotic exposure <7 days")


## Sup Data Fig. 6: No diarrhoea + Diarrhoea
sup_fig_6 <- wrap_elements(panel_no_diarr) / wrap_elements(panel_yes_diarr) +
  plot_annotation(tag_levels = "A")

sup_fig_6

ggsave(
  filename = file.path(out_fig, "Sup_Fig_6_diarrhoea.pdf"),
  plot = ext_data_fig_6,
  width = 16,
  height = 14,
  units = "in",
  device = cairo_pdf
)


## Sup Fig. 7: Excluding deaths <48h + No ABX <7 days


sup_fig_7 <- wrap_elements(panel_excl48h) / wrap_elements(panel_noABX) +
  plot_annotation(tag_levels = "A")

sup_fig_7

ggsave(
  filename = file.path(out_fig, "Sup_Fig_7_earlydeath_abx.pdf"),
  plot = ext_data_fig_7,
  width = 16,
  height = 14,
  units = "in",
  device = cairo_pdf
)
