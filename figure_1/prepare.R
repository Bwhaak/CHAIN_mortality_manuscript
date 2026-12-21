# Figure 1A-B. Check cohort totals against the aggregate values in the paper.
source("R/paths.R")
suppressPackageStartupMessages({library(dplyr); library(tibble); library(readr)})
out_dir <- output_dir("figure_1")
study <- new.env()
load(study_file, envir = study)
s <- study$samp
stopifnot(nrow(s) == 1585L, !anyDuplicated(s$lane_id), sum(s$ltfu == 1) == 39L,
          sum(s$dead == 1 & s$study_time <= 30) == 164L,
          sum(s$dead == 1 & s$study_time <= 180) == 264L,
          sum(rowSums(study$reads_b20) > 0) == 1573L)
site <- read.csv("source_data/1B_sites.csv")
stopifnot(all(table(factor(s$site, levels = site$site)) == site$admission_metagenomes))

# C-H use the saved projection. The optional reconstruction starts with the original
# coordinates, before the study-specific joins, rarefaction and complete-case filter.
if ("--from-coordinates" %in% commandArgs(trailingOnly = TRUE)) {
  suppressPackageStartupMessages({library(phyloseq); library(microbiome)})
  coordinates <- file.path(input, "taxumap_relab_plot_data.csv")
  samp_imputed <- study$samp_imputed
  physeq_b0 <- study$physeq_b0
  samp_taxumap <- samp_imputed %>%
    filter(ltfu == 0) %>%
    mutate(hosp = if_else(admitted_hosp_adm == 0 | admitted_hosp_adm == 77, 0, 1))%>%
    select(adm_date, lane_id, record_id, sex, delivery_mode, breast_feeding_adm, muac_adm, site,
           age_adm, dead_group, haz_adm, whz_adm, abc, africa, adm_dead, country, med_last7days_antibiotic_adm,
           hosp)


  dominant_tax <- read_csv(coordinates, show_col_types = FALSE) %>%
    dplyr::rename(lane_id = index_column)

  phylum <- dominant_tax %>%
    group_by(dominant_phylum) %>%
    dplyr::count() %>%
    filter(n>15)


  genus <- dominant_tax %>%
    group_by(dominant_genus) %>%
    dplyr::count() %>%
    filter(n>2)

  P.alpha <- phyloseq::rarefy_even_depth(physeq_b0, rngseed = 88)
  P.alpha <- microbiome::aggregate_taxa(P.alpha, level = "Species")
  alpha <- phyloseq::estimate_richness(P.alpha, measures = c("Observed", "InvSimpson", "Shannon", "Chao1"))%>%
    tibble::rownames_to_column("lane_id")%>%
    mutate(lane_id = gsub("X","", lane_id)) %>%
    mutate(lane_id = gsub("\\.", "#", lane_id))%>%
    right_join(samp_taxumap, by = "lane_id")


  taxumap <- dominant_tax %>%
    mutate(phylum = if_else(dominant_phylum %in% phylum$dominant_phylum, dominant_phylum, "Other"),
           genus = if_else(dominant_genus %in% genus$dominant_genus, dominant_genus, "Other")) %>%
    right_join(alpha, by = "lane_id") %>%
    mutate(phylum = gsub("p__","", phylum)) %>%
    mutate(genus = gsub("g__","", genus))%>%
    filter(complete.cases(.))
} else {
  taxumap <- readRDS(file.path(input, "taxumap.RData"))
}
stopifnot(nrow(taxumap) == 1533L, "lane_id" %in% names(taxumap),
          !anyDuplicated(taxumap$lane_id), !anyNA(taxumap$lane_id))
points <- taxumap %>% transmute(taxumap1, taxumap2, phylum = as.character(phylum),
  genus = as.character(genus), Shannon, age_adm, breast_feeding_adm, muac_adm)
stopifnot(all(complete.cases(points)))
write_tsv(points, file.path(out_dir, "fig1_taxumap.tsv"))
# Figure 2C needs the linkage key. This RDS and the point data stay in private storage.
saveRDS(select(taxumap, lane_id, taxumap1, taxumap2), file.path(out_dir, "coordinates.rds"))
