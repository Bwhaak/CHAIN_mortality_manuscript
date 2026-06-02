## Figure 3 - survival analyses
## CHAIN mortality manuscript


source(file.path("R", "setup_paths.R"))


packages <- c("data.table","knitr", "ggplot2",
              "phyloseq", "microbiome","vegan","biomformat",
              "survival","survminer", "readxl", "rngtools", "foreach",
              "cmprsk", "glmnet","RColorBrewer","cowplot","ggpubr","ggrepel",
              "scales","kableExtra","tableone", "tidyverse", "broom")
sapply(packages, library, character.only = TRUE)


load(file.path(rdata_dir, "final_species_CHAIN_mortality_data_v3.RData"))

core_taxa <- physeq_b20 %>%
  microbiome::transform("compositional") %>%
  core(detection = .01/100, prevalence = 10/100) %>%
  taxa_names()

#CLR transformation *before* pruning.
P.clr <- microbiome::transform(physeq_b20, "clr")

#Prune
P.core.clr <- phyloseq::prune_taxa(core_taxa, P.clr) 

#Create vector that maps rownames to Genus names 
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

metadata <- samp %>%
  mutate(
    log_age  = log(age_adm + 1),   # avoid log(0)
    log_muac = log(muac + 1),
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
    abx7d = med_last7days_antibiotic_adm,
    impaired_consciousness = complaints_altered_consciousness_adm,
    
    # Survival times (in days), truncated at 30 and 180
    time_30   = pmin(study_time, 30),
    status_30 = if_else(dead == 1 & study_time <= 30, 1L, 0L),
    
    time_180   = pmin(study_time, 180),
    status_180 = if_else(dead == 1 & study_time <= 180, 1L, 0L),
    
    # Optional: overall time and late event (death after discharge)
    time       = as.numeric(study_time),
    hosp_event = as.numeric(adm_dead),                        # in-hospital death
    late_event = if_else(adm_dead == 0 & dead == 1, 1L, 0L)   # death after discharge
  ) %>%
  dplyr::select(
    lane_id, muac, haz_adm, site, country, africa, age_adm, kwash_adm,
    log_age, log_muac, sex, sex_num, HIV, breast_feeding_adm,
    abx7d, hypoxia_adm, impaired_consciousness, dehydration_adm, malaria,
    dead, dead_30, dead_30_num, dead_180_num,
    study_time, ltfu, adm_dead, circulat, urban,
    time, time_30, status_30, time_180, status_180,
    hosp_event, late_event
  )

# 2) Join with core genera (CLR)
df.core <- metadata %>%
  left_join(core_genera_clr, by = "lane_id")

## --- 1) Relative abundance (row-wise; guards zero-depth samples) ---
otu_rel <- reads_b20 %>% as.data.frame()
row_tot <- rowSums(otu_rel, na.rm = TRUE)
denom   <- ifelse(row_tot == 0 | is.na(row_tot), 1, row_tot)   # avoid divide-by-zero
otu_rel <- sweep(otu_rel, 1, denom, "/")
otu_rel[!is.finite(as.matrix(otu_rel))] <- 0                   # clean NaN/Inf

otu_rel <- otu_rel %>%
  rownames_to_column("lane_id") %>%
  mutate(
    saliv_abund   = `s__Ligilactobacillus salivarius`,
    ferment_abund = `s__Limosilactobacillus fermentum`,
    kleb_abund    = `s__Klebsiella pneumoniae`,
    campy_abund   = `s__Campylobacter_D jejuni`,
    faecali_abund = `s__Faecalibacterium longum`,
    p_copri_abund = `s__Prevotella copri`,
    ruminis_abund = `s__Ligilactobacillus ruminis`
  ) %>%
  select(lane_id, saliv_abund, ferment_abund, kleb_abund, campy_abund, faecali_abund, p_copri_abund, ruminis_abund)

## --- 2) Rebuild df.surv with strata + events + abundances ---
df.surv <- reads_b20 %>%
  rownames_to_column("lane_id") %>%
  left_join(otu_rel, by = "lane_id") %>%                       # adds *_abund
  mutate(
    Salivarius      = `s__Ligilactobacillus salivarius`,
    Fermentum       = `s__Limosilactobacillus fermentum`,
    Klebsiella      = `s__Klebsiella pneumoniae`,
    Campylobacter   = `s__Campylobacter_D jejuni`,
    Faecalibacterium= `s__Faecalibacterium longum`,
    Prevotella      = `s__Prevotella copri`,
    Ruminis         = `s__Ligilactobacillus ruminis`
  ) %>%
  select(lane_id, Salivarius, Fermentum, Klebsiella, Campylobacter, Faecalibacterium, Prevotella, Ruminis,
         saliv_abund, ferment_abund, kleb_abund, campy_abund, faecali_abund, p_copri_abund, ruminis_abund) %>%
  right_join(df.core, by = "lane_id") %>%                      # bring in outcomes/times
  mutate(
    Salivarius_strata      = if_else(Salivarius > 0,  "Present", "Absent"),
    Fermentum_strata       = if_else(Fermentum > 0,  "Present", "Absent"),
    Klebsiella_strata      = if_else(Klebsiella > 0,  "Present", "Absent"),
    Campylobacter_strata   = if_else(Campylobacter > 0, "Present", "Absent"),
    Faecalibacterium_strata= if_else(Faecalibacterium > 0, "Present", "Absent"),
    Prevotella_strata      = if_else(Prevotella > 0, "Present", "Absent"),
    Ruminis_strata = if_else(Ruminis > 0, "Present", "Absent"),
  ) %>%
  mutate(
    time      = as.numeric(study_time),
    time_180  = pmin(time, 180),
    time_30   = pmin(time, 30)
  ) %>%
  select(lane_id, log_age, muac, sex_num, HIV, site, malaria, abx7d, impaired_consciousness, hypoxia_adm,
         dehydration_adm, status_180, status_30, study_time, ltfu, breast_feeding_adm, kwash_adm, circulat,
         Salivarius_strata, Fermentum_strata, Klebsiella_strata, Campylobacter_strata,
         Faecalibacterium_strata, Prevotella_strata,  Ruminis_strata ,
         Salivarius, Fermentum, Klebsiella, Campylobacter, Faecalibacterium, Prevotella, Ruminis,
         saliv_abund, ferment_abund, kleb_abund, campy_abund, faecali_abund, p_copri_abund,ruminis_abund,
         time, time_180, time_30)
# ===========================
# Figure 3 
# ===========================


# --- Data prep 
data <- df.surv %>%
  mutate(
    time      = as.numeric(study_time),
    time_30   = pmin(time, 30),
    time_180  = pmin(time, 180)
  )

# --- Mapping ---
bug_map <- tribble(
  ~label,                          ~strata,                  ~abund,             ~bug_color,
  "Ligilactobacillus salivarius",  "Salivarius_strata",      "saliv_abund",      "#39568C",
  "Limosilactobacillus fermentum", "Fermentum_strata",       "ferment_abund",    "#6E9DB5",
  "Campylobacter D jejuni",        "Campylobacter_strata",   "campy_abund",      "#D64C4C",
  "Klebsiella pneumoniae",         "Klebsiella_strata",      "kleb_abund",       "#84BD5A",
  "Faecalibacterium longum",       "Faecalibacterium_strata","faecali_abund",    "#8C6BB1",
  "Prevotella copri",              "Prevotella_strata",      "p_copri_abund",    "#E3AB34",
  "Ligilactobacillus ruminis",     "Ruminis_strata",         "ruminis_abund",    "#C96A3D"
)
absent_col <- "grey65"



# Helper 1: KM panel
km_panel <- function(d, strata_col, bug_label, bug_color) {
  d2 <- d %>%
    filter(!is.na(.data[[strata_col]])) %>%
    mutate(strata = factor(.data[[strata_col]], levels = c("Absent", "Present")))
  
  # Counts per group for legend
  n_tab <- table(d2$strata)
  n_absent  <- if ("Absent"  %in% names(n_tab)) unname(n_tab["Absent"])  else 0
  n_present <- if ("Present" %in% names(n_tab)) unname(n_tab["Present"]) else 0
  
  legend_labs <- c(
    paste0("Absent (n=", n_absent, ")"),
    paste0("Present (n=", n_present, ")")
  )
  
  # Survfit and tidy to data frame
  fit <- survfit(Surv(time, status_180) ~ strata, data = d2)
  surv_df <- broom::tidy(fit) %>%
    mutate(
      group = factor(sub(".*=", "", strata), levels = c("Absent", "Present"))
    )
  
  # Log-rank p-values
  p30  <- survdiff(Surv(pmin(time, 30),  if_else(time <= 30,  status_30,  0)) ~ strata, data = d2) |>
    with(pchisq(chisq, 1, lower.tail = FALSE))
  
  p180 <- survdiff(Surv(pmin(time, 180), if_else(time <= 180, status_180, 0)) ~ strata, data = d2) |>
    with(pchisq(chisq, 1, lower.tail = FALSE))
  
  ggplot(surv_df, aes(x = time, y = estimate, color = group)) +
    geom_step(linewidth = 0.9) +
    geom_vline(xintercept = 30, linetype = "dotted") +
    scale_color_manual(
      values = c("Absent" = absent_col, "Present" = bug_color),
      breaks = c("Absent", "Present"),
      labels = legend_labs,
      drop = FALSE,
      name = NULL
    ) +
    coord_cartesian(xlim = c(0, 180), ylim = c(0, 1)) +
    labs(x = "Days", y = "Survival probability", title = bug_label) +
    annotate(
      "text", x = 178, y = 0.02, hjust = 1, vjust = 0, size = 4,
      label = paste0(
        "Day 30 p=",  scales::pvalue(p30,  accuracy = 0.001),
        "   |   Day 180 p=", scales::pvalue(p180, accuracy = 0.001)
      )
    ) +
    theme_bw(base_size = 15) +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.margin = margin(8, 8, 12, 8)
    )
}

# Helper 2: Logistic prediction for dose plot
predict_glm_curve <- function(d, abund_col, xgrid, covars) {
  
  # Build modeling frame
  ds <- d %>%
    dplyr::select(all_of(c(abund_col, "status_180", covars))) %>%
    drop_na() %>%
    mutate(x = log10(pmax(.data[[abund_col]], 0) + 1e-6))
  
  if (nrow(ds) < 50) return(NULL)
  
  # Make sure factors are factors (site especially)
  if ("site" %in% covars) ds <- ds %>% mutate(site = as.factor(site))
  
  # Fit adjusted logistic model
  fml <- as.formula(paste("status_180 ~ x +", paste(covars, collapse = " + ")))
  fit <- glm(fml, data = ds, family = binomial())
  
  # Predict along xgrid holding covariates at reference values
  ref <- ds %>%
    summarise(across(all_of(covars), ~ {
      if (is.numeric(.x)) median(.x, na.rm = TRUE)
      else if (is.factor(.x)) levels(.x)[which.max(tabulate(.x))]
      else {
        ux <- .x[!is.na(.x)]
        ux[which.max(tabulate(match(ux, unique(ux))))]
      }
    }))
  
  newdat <- bind_cols(tibble(x = xgrid), ref[rep(1, length(xgrid)), , drop = FALSE])
  
  pr <- predict(fit, newdata = newdat, type = "link", se.fit = TRUE)
  
  tibble(
    x    = xgrid,
    prob = plogis(pr$fit),
    lo   = plogis(pr$fit - 1.96 * pr$se.fit),
    hi   = plogis(pr$fit + 1.96 * pr$se.fit),
    p    = broom::tidy(fit) %>% filter(term == "x") %>% pull(p.value) %>% first()
  )
}

cov_minimal_base  <- c("muac","log_age","sex_num","HIV","site", "abx7d",  "kwash_adm", "breast_feeding_adm")
cov_baseline<- cov_minimal_base[cov_minimal_base %in% names(df.surv)]

# Extended covariates (add illness severity if present; safe if some cols missing)
cov_extended_all <- c("muac","log_age","sex_num","HIV","site", "abx7d", "circulat","kwash_adm", "breast_feeding_adm",
                      "hypoxia_adm", "malaria", "impaired_consciousness", "dehydration_adm")

cov_extended <- cov_extended_all[cov_extended_all %in% names(df.surv)]

# Build KM grid
km_plots <- map(1:nrow(bug_map), function(i) {
  b <- bug_map[i,]
  km_panel(data, b$strata, b$label, b$bug_color)
})
km_grid <- plot_grid(plotlist = km_plots, ncol = 3)


# Dose–response overlay 
# Common x-grid across taxa on log10 scale
log_vals <- bug_map$abund[bug_map$abund %in% names(data)] %>%
  map(~ log10(pmax(data[[.x]], 0) + 1e-6)) %>%
  map(~ .x[is.finite(.x)]) %>%
  unlist(use.names = FALSE)

xgrid <- seq(min(log_vals, na.rm = TRUE),
             max(log_vals, na.rm = TRUE),
             length.out = 500)

# Build curves in the same order as bug_map
label_levels <- bug_map$label
dose_cols    <- bug_map %>% select(label, bug_color) %>% deframe()

curves <- map_dfr(1:nrow(bug_map), function(i) {
  b <- bug_map[i,]
  crv <- predict_glm_curve(data, b$abund, xgrid)
  if (is.null(crv)) return(NULL)
  crv$label <- b$label
  crv
}) %>%
  mutate(label = factor(label, levels = label_levels))

curves_baseline <- purrr::map_dfr(1:nrow(bug_map), function(i) {
  b <- bug_map[i,]
  crv <- predict_glm_curve(data, b$abund, xgrid, cov_baseline)
  if (is.null(crv)) return(NULL)
  crv$label <- b$label
  crv$model <- "Baseline-adjusted"
  crv
})

curves_extended <- purrr::map_dfr(1:nrow(bug_map), function(i) {
  b <- bug_map[i,]
  crv <- predict_glm_curve(data, b$abund, xgrid, cov_extended)
  if (is.null(crv)) return(NULL)
  crv$label <- b$label
  crv$model <- "Extended-adjusted"
  crv
})

dose_plot <- ggplot(curves_baseline, aes(x = x, y = prob, color = label, fill = label)) +
  #geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, linewidth = 0) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = dose_cols, breaks = label_levels) +
  scale_fill_manual(values = dose_cols,  breaks = label_levels) +
  coord_cartesian(ylim = c(0, 0.25)) +
  labs(x = "log10(relative abundance)",
       y = "Adjusted probability of death by 180 days") +
  theme_bw(base_size = 15) +
  ggtitle("Adjusted probability of death by relative abundance")+
  theme(
    legend.position = "bottom",
    legend.title    = element_blank(),
    plot.margin     = margin(10, 12, 12, 12),
    axis.title      = element_text(size = 15),
    axis.text       = element_text(size = 15)
  )

# Top-right p-values block (order & colors match lines/legend)
pvals_df <- curves_baseline %>%
  group_by(label) %>%
  summarise(p = first(p), .groups = "drop") %>%
  mutate(label = factor(label, levels = label_levels)) %>%
  arrange(label) %>%
  mutate(txt = sprintf("%s   p=%s", as.character(label), scales::pvalue(p, 0.001)))

xr <- range(curves_baseline$x, na.rm = TRUE)
x_pos <- xr[1] + 0.55 * diff(xr)
# right padding
y_top   <- 0.248                       # start near top
line_gap<- 0.055 / length(label_levels) *2.5

pvals_block <- pvals_df %>%
  mutate(x = x_pos,
         y = y_top - (row_number() - 1) * line_gap)

dose_plot <- dose_plot +
  geom_text(
    data = pvals_block,
    aes(x = x, y = y, label = txt, color = label),
    hjust = 1, vjust = 1, size = 4, show.legend = FALSE
  )
# ---------------------------------------
# Assemble & save

library(patchwork)
library(purrr)

# Shared styling
km_theme <- theme_bw(base_size = 12) +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text    = element_text(size = 12),
    plot.title   = element_text(size = 15, face = "bold", hjust = 0.5),
    plot.margin  = margin(3, 3, 3, 3),
    legend.position = "bottom",
    legend.text = element_text(size = 12)
  )

dose_theme <- theme_bw(base_size = 12) +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text    = element_text(size = 12),
    plot.title   = element_text(size = 15, face = "bold", hjust = 0.5),
    plot.margin  = margin(6, 6, 6, 6),
    legend.position = "none"
  )

km_plots  <- map(km_plots, ~ .x + km_theme)
dose_plot <- dose_plot + dose_theme

# Remove x-axis titles from top row
top_row_theme <- theme(axis.title.x = element_blank())
km_plots[[1]] <- km_plots[[1]] + top_row_theme
km_plots[[2]] <- km_plots[[2]] + top_row_theme
km_plots[[7]] <- km_plots[[7]] + top_row_theme

# Layout:
# p1  p2  p7
# p3  p4  dose
# p5  p6  dose
layout_design <- c(
  area(t = 1, l = 1, b = 1, r = 1),
  area(t = 1, l = 2, b = 1, r = 2),
  area(t = 1, l = 3, b = 1, r = 3),
  area(t = 2, l = 1, b = 2, r = 1),
  area(t = 2, l = 2, b = 2, r = 2),
  area(t = 3, l = 1, b = 3, r = 1),
  area(t = 3, l = 2, b = 3, r = 2),
  area(t = 2, l = 3, b = 3, r = 3)
)

fig3 <- km_plots[[1]] + km_plots[[2]] + km_plots[[7]] +
  km_plots[[3]] + km_plots[[4]] +
  km_plots[[5]] + km_plots[[6]] +
  dose_plot +
  plot_layout(design = layout_design) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag          = element_text(size = 10, face = "bold"),
    plot.tag.position = c(0.01, 0.99),
    panel.spacing     = unit(1, "mm")
  )

fig3
