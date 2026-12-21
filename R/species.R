# Shared by Figures 2, 4 and 5. Retain the original analysis order.
source("R/weights.R")
suppressPackageStartupMessages({
  library(phyloseq); library(microbiome); library(survival)
  library(dplyr); library(tibble)
})

e <- new.env()
load(study_file, envir = e)
physeq_b20 <- e$physeq_b20
samp <- e$samp
rm(e)
# Apply the CLR transform before restricting the columns to the core species.
.raw_b20   <- as(otu_table(physeq_b20), "matrix")
if (taxa_are_rows(physeq_b20)) .raw_b20 <- t(.raw_b20)
.valid_b20 <- rownames(.raw_b20)[rowSums(.raw_b20) > 0]
physeq_b20 <- phyloseq::prune_samples(.valid_b20, physeq_b20)
core_taxa  <- physeq_b20 %>% microbiome::transform("compositional") %>%
  core(detection = .01/100, prevalence = 10/100) %>% taxa_names()
P.clr      <- microbiome::transform(physeq_b20, "clr")
P.core.clr <- phyloseq::prune_taxa(core_taxa, P.clr)
core_genera_clr <- otu_table(P.core.clr) %>% t() %>% as.data.frame() %>%
  rownames_to_column("lane_id") %>%
  rename_with(~gsub(" ", "_", .)) %>% rename_with(~gsub("#", "_", .)) %>%
  rename_with(~gsub("-", "_", .))
cat(sprintf("valid samples %d | core taxa %d\n", length(.valid_b20), length(core_taxa)))
metadata <- samp %>% mutate(
  log_age = log(age_adm), log_muac = log(muac),
  sex_num = if_else(sex == "Male", 1, 0),
  abx7d = med_last7days_antibiotic_adm,
  impaired_consciousness = complaints_altered_consciousness_adm,
  malaria = diag_malaria_adm, site = as.factor(site),
  circulat = case_when(circulat_adm == "Normal" ~ 1L, circulat_adm == "Some" ~ 2L,
                       circulat_adm == "All" ~ 3L, TRUE ~ NA_integer_),
  HIV = factor(case_when(
    tolower(as.character(hiv_stat)) %in% c("pos","positive","1") ~ "HIV infected",
    tolower(as.character(hiv_stat)) %in% c("neg","negative","0") &
      as.character(hivexposed) %in% c("1","TRUE","True","true","Yes","YES","yes") ~ "HIV exposed uninfected",
    tolower(as.character(hiv_stat)) %in% c("neg","negative","0") &
      as.character(hivexposed) %in% c("0","FALSE","False","false","No","NO","no") ~ "HIV unexposed",
    TRUE ~ NA_character_),
    levels = c("HIV unexposed","HIV exposed uninfected","HIV infected")),
  time_30 = pmin(study_time, 30),
  status_30 = if_else(dead == 1 & study_time <= 30, 1L, 0L),
  time_180 = pmin(study_time, 180),
  status_180 = if_else(dead == 1 & study_time <= 180, 1L, 0L),
  weights_180 = stage1(180, group_adm, status_180),
  weights_30 = stage1(30, group_adm, status_30))

stopifnot(!anyDuplicated(metadata$lane_id), !anyDuplicated(core_genera_clr$lane_id))
df.core <- metadata %>% filter(lane_id %in% core_genera_clr$lane_id) %>%
  left_join(core_genera_clr, by = "lane_id")
cat(sprintf("df.core %d x %d | deaths 30d %d | 180d %d\n", nrow(df.core), ncol(df.core),
            sum(df.core$status_30), sum(df.core$status_180)))

cov_minimal  <- c("muac","log_age","sex_num","HIV","site","abx7d","kwash_adm","breast_feeding_adm")
cov_extended <- c(cov_minimal, "circulat","malaria","impaired_consciousness","dehydration_adm")

taxa_cols <- names(core_genera_clr)[-1]
stopifnot(length(taxa_cols) == 105L, nrow(df.core) == 1573L,
          !anyDuplicated(df.core$record_id), sum(df.core$status_180) == 262,
          sum(df.core$status_30) == 162, all(cov_extended %in% names(df.core)))
