## Figure 4 - plasma proteomics and pathway analyses
## CHAIN mortality manuscript


source(file.path("R", "setup_paths.R"))

# Load packages and data

packages <- c("data.table","knitr", "ggplot2", "tidyverse", "stringr", "ReactomePA",
              "phyloseq", "microbiome","vegan","biomformat", "enrichplot", "org.Hs.eg.db",
              "survival","survminer", "readxl", "rngtools", "foreach",
              "cmprsk", "glmnet","RColorBrewer","cowplot","ggpubr","ggrepel",
              "scales","kableExtra","tableone", "tidyverse", "broom", "msigdbr", "fgsea", "clusterProfiler")
sapply(packages, library, character.only = TRUE)

rm(packages)

source(file.path("R", "functions.R"))

load(file.path(rdata_dir, "final_species_CHAIN_mortality_data_v3.RData"))

# Create relative abundance df
rel_abun = transform_sample_counts(physeq_b20, function(x) x / sum(x) )

# Transform to compositional data and filter out rare taxa (prevalence >1% and within-sample relative abundance of >0.1%)
core_taxa <- physeq_b20 %>%
  microbiome::transform("compositional") %>%
  core(detection = .01/100, prevalence = 10/100) %>%
  taxa_names()

rel_abun <- phyloseq::prune_taxa(core_taxa, rel_abun) 


rel_abun_df <- otu_table(rel_abun) %>% 
  t() %>%
  as.data.frame() %>% 
  rownames_to_column("lane_id") %>%
  rename_with(~gsub(" ", "_", .)) %>%
  rename_with(~gsub("#", "_", .)) %>%
  rename_with(~gsub("-", "_", .))

metadata <- samp %>%
  mutate(
    log_age = log(age_adm + 1),
    log_muac = log(muac + 1),
    dead_30 = if_else(study_time < 31 & dead == 1, "Dead",
                      if_else(ltfu == 1 & study_time < 31, "Lost to follow up", "Not dead")),
    dead_30_num = if_else(dead_30 == "Dead", 1, 0),
    dead_180_num = if_else(study_time < 181 & dead == 1, 1, 0),
    circulat = if_else(circulat_adm == "Normal", 1, if_else(circulat_adm == "Some", 2, 3)),
    site = as.numeric(as.factor(site)),
    HIV = if_else(hiv_stat == "neg", 0, 1),
    malaria = diag_malaria_adm,
    abx7d = med_last7days_antibiotic_adm,
    impaired_consciousness = complaints_altered_consciousness_adm,
  ) %>%
  dplyr::select(lane_id, muac, haz_adm, sex, age_adm, record_id, kwash_adm,
         log_age, log_muac, site, country, africa, HIV, breast_feeding_adm, circulat,
         malaria, impaired_consciousness, hypoxia_adm, diarrhoea_adm, dehydration_adm, abx7d,
         dead_30_num, dead_180_num, adm_dead, ltfu, study_time)


rel_abun_df <- metadata %>% 
  left_join(rel_abun_df, by="lane_id")
rel_abun_df <- rel_abun_df %>%
  filter(rowSums(dplyr::select(., starts_with("s__")) != 0) > 0) 



# Read in plasma dataset
CHAIN_SOMA <- read.csv(file.path(biomarker_dir, "CHAIN_SOMA.csv"))
EED <- read.csv(file.path(biomarker_dir, "EED_Biomarkers_2024_absolute.csv"))

feature_names <- read.csv(file.path(biomarker_dir, "Feature_names_new.csv"))%>%
  mutate(protein_id = AptName)%>%
  dplyr::select(protein_id, Target, TargetFullName)
threshold <- 0.001



CHAIN_SOMA_filtered <- CHAIN_SOMA %>%
  filter(TimePoint == "A0") %>%
  mutate(record_id = as.numeric(record_id)) %>%
  left_join(metadata) %>%
  filter(!is.na(lane_id)) %>%
  left_join(rel_abun_df %>% dplyr::select(lane_id, s__Ligilactobacillus_salivarius, s__Limosilactobacillus_fermentum,
                                   s__Lactobacillus_paragasseri, s__Campylobacter_D_jejuni, 
                                   s__Klebsiella_pneumoniae, s__Escherichia_coli, s__Faecalibacterium_longum,
                                   s__Prevotella_copri), by = "lane_id" ) %>%
  mutate(across(
    starts_with("s__"),
    ~ ifelse(. > threshold, 1, 0),
    .names = "{.col}_status"
  ))


binary_columns <- grep("_status$", names(CHAIN_SOMA_filtered), value = TRUE)

# Identify numerical columns starting with "seq"
numerical_columns <- grep("^seq", names(CHAIN_SOMA_filtered), value = TRUE)
# doing it as a volcano plot

dat <- CHAIN_SOMA_filtered %>%
  #filter(africa == 0) %>%
  mutate(
    sex   = factor(sex),
    site  = factor(site),
    abx7d = factor(abx7d),
    PlateId = factor(PlateId),
  )  %>%
  dplyr::select(record_id, PlateId, age_adm, sex, abx7d, site, lane_id, dead_30_num, dead_180_num, muac, ends_with("_status"), starts_with("seq")) %>%
  filter(complete.cases(.))

#regression/limma model:
library(limma)




# 2. Identify relevant columns
prot_cols <- grep("^seq\\.", names(dat), value = TRUE)
status_vars <- c(
  "s__Ligilactobacillus_salivarius_status",
  "s__Limosilactobacillus_fermentum_status",
  #"s__Lactobacillus_paragasseri_status",
  "s__Campylobacter_D_jejuni_status",
  "s__Klebsiella_pneumoniae_status",
 # "s__Bifidobacterium_kashiwanohense_status",
  #"s__Escherichia_coli_status",
  "s__Faecalibacterium_longum_status",
  "s__Prevotella_copri_status")
  #"dead_180_num"


# 3. Log-transform the proteomics data
dat[prot_cols] <- log2(dat[prot_cols])

# 4. Loop over each status variable
results_list <- list()

for (status_var in status_vars) {
  
  dat_sub <- dat %>%
    dplyr::select(all_of(c("muac","site","age_adm" ,"sex", "abx7d" ,"PlateId" ,status_var, prot_cols ))) %>%
    filter(complete.cases(.)) %>%
    dplyr::rename(status = all_of(status_var))
  
  if (length(unique(dat_sub$status)) < 2) {
    message("Skipping ", status_var, " — not enough variation")
    next
  }
  
  expr_mat <- t(as.matrix(dat_sub[, prot_cols]))
  
  design <- model.matrix(~ muac + log(age_adm) + site + abx7d + PlateId + sex + status, data = dat_sub)
  
  fit <- lmFit(expr_mat, design)
  fit <- eBayes(fit)
  
  res <- topTable(fit, coef = "status", number = Inf, sort.by = "none") %>%
    rownames_to_column(var = "protein_id") %>%
    mutate(predictor = status_var)
  
  results_list[[status_var]] <- res
}

# 5. Combine results across all models
limma_results <- bind_rows(results_list) %>%
  left_join(feature_names)


#volcano plot
fc_thresh <- 0.3
pval_thresh <- 0.05

# Clean and prep data
volcano_df <- limma_results %>%
  mutate(
    log10_pval = -log10(adj.P.Val),
    direction = case_when(
      adj.P.Val < pval_thresh & logFC > fc_thresh  ~ "Up",
      adj.P.Val < pval_thresh & logFC < -fc_thresh ~ "Down",
      TRUE ~ "NS"
    ),
    bug = predictor %>%
      str_replace("s__", "") %>%
      str_replace("_status", "") %>%
      str_replace_all("_", " ")
  ) 
volcano_df$bug <- factor(volcano_df$bug, levels = c( 
                                                     "Ligilactobacillus salivarius", "Limosilactobacillus fermentum", 
                                                    "Faecalibacterium longum", "Prevotella copri",
                                                    "Campylobacter D jejuni", "Klebsiella pneumoniae"))

# Identify top hits per bug for labeling
top_labels <- volcano_df %>%
  filter(direction != "NS") %>% # & bug %like% "Dead 180"
  group_by(bug, direction) %>%
  slice_min(order_by = adj.P.Val, n = 30, with_ties = FALSE) %>%
  ungroup()

# Plot with facets


figure4a <- volcano_df%>%
  ggplot(aes(x = logFC, y = log10_pval, color = direction)) +
  geom_point(alpha = 0.7, size = 1.2) +
  geom_text_repel(
    data = top_labels,
    aes(label = Target),  # fall back to protein_id if Target is missing
    size = 2.5,
   max.overlaps = 100,
    segment.size = 0.2
  ) +
  scale_color_manual(values = c("Down" = "blue", "Up" = "red", "NS" = "gray")) +
  geom_vline(xintercept = c(-fc_thresh, fc_thresh), linetype = "dashed", size = 0.3) +
  geom_hline(yintercept = -log10(pval_thresh), linetype = "dashed", size = 0.3) +
  labs(
    x = "log2 Fold Change",
    y = "-log10 Adjusted p-value",
    title = "A",
    color = "Direction"
  ) +
  facet_wrap(~ bug, scales = "free", ncol = 2) +
  theme_bw(base_size = 10) +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 8),
    strip.background = element_blank(), 
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.margin = margin(8, 8, 12, 8)
    )

figure4a
install.packages("ggtagger")
figure4a_tagged <- tag_facets(
  figure4a,
  open = "",
  close = "",
  fontface = "bold",
  hjust = -0.2,   # adjust horizontal position
  vjust = 1.2,    # adjust vertical position
  size = 4
)


# Pathway analysis

suppressPackageStartupMessages({
  library(msigdbr)
  library(clusterProfiler)
  library(fgsea)
  library(ReactomePA)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(HGNChelper)
})

# ---- 0) Prep: map protein_id -> gene symbols (Target) and ENTREZ IDs ----
gene_map <- read.csv(file.path(biomarker_dir, "Feature_names_new.csv"))%>%
  dplyr::transmute(protein_id = AptName,
                   SYMBOL = as.character(EntrezGeneSymbol),
                   ENTREZID = as.character(EntrezGeneID)) %>%
  dplyr::filter(!is.na(SYMBOL), SYMBOL != "")

# Helper: clean taxon label (for plots/files)
clean_taxon <- function(x) {
  x %>%
    gsub("^s__", "", .) %>%
    gsub("_status$", "", .) %>%
    gsub("_", " ", .)
}

# Attach gene symbols to limma results
limma_annot_path <- limma_results %>%
  dplyr::left_join(gene_map, by = "protein_id") %>%
  dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
  # keep only the taxa you modeled
  dplyr::filter(predictor %in% c(
    "s__Ligilactobacillus_salivarius_status",
    "s__Limosilactobacillus_fermentum_status",
    "s__Campylobacter_D_jejuni_status",
    "s__Klebsiella_pneumoniae_status",
    "s__Faecalibacterium_longum_status",
    "s__Prevotella_copri_status"
  )) %>%
  dplyr::mutate(taxon = clean_taxon(predictor))


# ---- 1) GSEA via fgsea on MSigDB Hallmark and Reactome -------------------


# 1) MSigDB gene sets (ENTREZ already provided by msigdbr — no joins needed)
msig_h <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, entrez_gene)
pathways_h <- split(msig_h$entrez_gene, msig_h$gs_name)

msig_reactome <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>%
  dplyr::select(gs_name, entrez_gene)
pathways_reactome <- split(msig_reactome$entrez_gene, msig_reactome$gs_name)

# 2) Ranking helper: one t-stat per ENTREZ (pick the probe with max |t|)
rank_by_t <- function(ddf) {
  ddf %>%
    mutate(abs_t = abs(t)) %>%
    group_by(ENTREZID) %>%
    slice_max(order_by = abs_t, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    filter(is.finite(t)) %>%
    arrange(desc(t)) %>%
    { setNames(.$t, .$ENTREZID) }
}

# 3) GSEA (Hallmark + Reactome) per taxon with fgseaMultilevel (no nperm)
all_taxa <- unique(limma_annot_path$predictor)

gsea_run <- function(dd, pathways, minSize = 10, maxSize = 500) {
  ranks <- rank_by_t(dd)
  # Ensure ranks are numeric named vector with names that appear in pathways
  # fgsea is fine if many genes are not in the pathway universe
  fgsea(pathways = pathways, stats = ranks, minSize = minSize, maxSize = maxSize) %>%
    as_tibble() %>%
    arrange(padj)
}

gsea_hallmark <- map_dfr(all_taxa, function(tx){
  dd <- filter(limma_annot_path, predictor == tx)
  res <- gsea_run(dd, pathways_h)
  if (nrow(res) == 0) return(tibble())
  mutate(res, taxon = clean_taxon(tx), source = "MSigDB Hallmark")
})

gsea_reactome <- map_dfr(all_taxa, function(tx){
  dd <- filter(limma_annot_path, predictor == tx)
  res <- gsea_run(dd, pathways_reactome)
  if (nrow(res) == 0) return(tibble())
  mutate(res, taxon = clean_taxon(tx), source = "Reactome (MSigDB)")
})


# 5) Compact “top N” tables for the manuscript / supp
hallmark_top <- gsea_hallmark %>%
  arrange(taxon, padj) %>%
  filter(padj < 0.05) 

reactome_gsea_top <- gsea_reactome %>%
  arrange(taxon, padj) %>%
  filter(padj < 0.05) 

#################### Figure 4B

suppressPackageStartupMessages({
  library(dplyr); library(purrr); library(stringr); library(forcats); library(ggplot2)
  library(msigdbr)
})

# --- Reactome gene sets (ENTREZ, as character) ---
msig_reactome <- msigdbr(species = "Homo sapiens",
                         category = "C2", subcategory = "CP:REACTOME") %>%
  dplyr::select(gs_name, entrez_gene) %>%
  mutate(entrez_gene = as.character(entrez_gene)) %>%
  group_by(gs_name) %>%
  summarise(ENTREZID = list(unique(entrez_gene)), .groups = "drop")
pathways_reactome <- setNames(msig_reactome$ENTREZID, msig_reactome$gs_name)

# Helper to prettify names
prettify_path <- function(x) {
  x %>% str_remove("^REACTOME_") %>% str_replace_all("_", " ") %>% str_to_sentence()
}

# Jaccard similarity
jaccard <- function(a, b) {
  a <- unique(a); b <- unique(b)
  if (!length(a) && !length(b)) return(0)
  length(intersect(a, b)) / length(union(a, b))
}

# --- Collapse within one taxon by clustering on Jaccard overlap ------------
collapse_by_jaccard <- function(df_taxon, pathways_list, padj_col = "padj",
                                gene_threshold = 10, jaccard_cut = 0.5) {
  df_taxon <- df_taxon %>% arrange(.data[[padj_col]])
  keep <- df_taxon$pathway
  keep <- keep[keep %in% names(pathways_list)]
  if (!length(keep)) return(df_taxon[0, ])
  
  # prune gene sets to universe present in your ranks for this taxon (optional but safe)
  # Build ranks for this taxon (same as in your GSEA)
  ranks <- limma_annot_path %>%
    filter(taxon == unique(df_taxon$taxon)) %>%
    mutate(abs_t = abs(t)) %>%
    group_by(ENTREZID) %>%
    slice_max(abs_t, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    filter(is.finite(t)) %>%
    arrange(desc(t)) %>%
    { setNames(.$t, as.character(.$ENTREZID)) }
  
  pruned <- lapply(pathways_list[keep], function(g) intersect(as.character(g), names(ranks)))
  sizes  <- vapply(pruned, length, 1L)
  ok     <- names(pruned)[sizes >= gene_threshold]
  if (!length(ok)) return(df_taxon[0, ])
  
  pruned <- pruned[ok]
  df_ok  <- df_taxon %>% filter(pathway %in% names(pruned))
  
  # Jaccard matrix
  n  <- length(pruned)
  M  <- matrix(0, n, n, dimnames = list(names(pruned), names(pruned)))
  for (i in seq_len(n)) for (j in i:n) {
    s <- jaccard(pruned[[i]], pruned[[j]])
    M[i, j] <- s; M[j, i] <- s
  }
  # distance = 1 - Jaccard
  D <- as.dist(1 - M)
  hc <- hclust(D, method = "average")
  cl <- cutree(hc, h = 1 - jaccard_cut)  # merge if Jaccard >= cut
  
  # pick representative with lowest padj in each cluster
  reps <- df_ok %>%
    mutate(cluster = cl[pathway]) %>%
    group_by(cluster) %>%
    slice_min(order_by = .data[[padj_col]], n = 1, with_ties = FALSE) %>%
    ungroup()
  
  reps
}

# --- Apply per taxon, then truncate --------------------
tax_order <- c("Ligilactobacillus salivarius", "Limosilactobacillus fermentum",
               "Faecalibacterium longum", "Prevotella copri",
               "Campylobacter D jejuni", "Klebsiella pneumoniae")

gsea_sig <- gsea_reactome %>%
  filter(padj < 0.05) %>%
  mutate(taxon = factor(taxon, levels = tax_order)) %>%
  arrange(taxon, padj)

# collapse per taxon
collapsed_list <- gsea_sig %>%
  split(.$taxon) %>%
  map(~ collapse_by_jaccard(.x, pathways_reactome,
                            gene_threshold = 10, jaccard_cut = 0.5))
gsea_collapsed <- bind_rows(collapsed_list)

gsea_keep <- gsea_reactome2 %>%
  #filter(pathway %in% collapsed_paths) %>%
  # optional FDR screen to suppress noisy tails
  filter(padj < 0.05)

theme_key <- tibble(
  pathway = unique(gsea_collapsed$pathway),
  theme = case_when(
    str_detect(pathway, "ANTIMICROBIAL_PEPTIDES|DEFENSINS") ~ "Antimicrobial peptides/defensins",
    str_detect(pathway, "NEUTROPHIL") ~ "Neutrophil degranulation",
    str_detect(pathway, "INTERLEUKIN|TLR|IFN|ISG15|ADAPTIVE_IMMUNE|CYTOKINE") ~ "Innate/adaptive immunity",
    str_detect(pathway, "COMPLEMENT") ~ "Complement",
    str_detect(pathway, "ECM|COLLAGEN|ELASTIC|DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX|PROTEOGLYCANS|INTEGRIN|NON_INTEGRIN") ~ "ECM / barrier",
    str_detect(pathway, "IGF") ~ "IGF axis",
    str_detect(pathway, "GLYCOSYLATION|GLYCOSAMINOGLYCAN|N_GLYCAN|GLYCOSPHINGOLIPID") ~ "Glyco / matrix chemistry",
    TRUE ~ "Other"
  )
)

# 3) Order taxa and pathways
taxon_levels <- c("Ligilactobacillus salivarius","Limosilactobacillus fermentum",
                  "Faecalibacterium longum","Prevotella copri",
                  "Campylobacter D jejuni","Klebsiella pneumoniae")

prettify_path <- function(x){
  x %>% gsub("^REACTOME_","",.) %>% gsub("_"," ",.) %>% stringr::str_to_sentence()
}

gsea_keep <- gsea_keep%>%
  left_join(theme_key, by="pathway") %>%
  group_by(pathway) %>% mutate(min_p = min(padj, na.rm=TRUE)) %>% ungroup() %>%
  mutate(pathway_clean = prettify_path(pathway),
         taxon = factor(taxon, levels = taxon_levels))%>%
  arrange(theme, min_p) 

         theme = factor(theme,
                        levels = c("Innate/adaptive immunity","Complement","ECM / barrier","IGF axis",
                                   "RNA / protein synthesis & QC","Signalling","Glyco / matrix chemistry",
                                   "Cell cycle / DNA repair","Stress / death","Metabolism & mitochondria","Other"))
# 4) Plot (Figure 4B)
fig4b_reactome <- gsea_keep %>%
  filter(theme != "Other" & theme != "Signalling" & theme !=  "Cell cycle / DNA repair" & theme != "Stress / death") %>%
  ggplot(aes(x = taxon, y = fct_reorder(pathway_clean, min_p, .desc = TRUE))) +
  geom_point(aes(size = -log10(padj), fill = pmax(pmin(NES, 2.5), -2.5)),
             shape = 21, color = "grey20", stroke = 0) +
  facet_grid(theme ~ ., scales = "free_y", space = "free_y") +
  scale_size(range = c(1.2, 6), name = expression(-log[10]("FDR"))) +
  scale_fill_gradient2(low = "#386cb0", mid = "white", high = "#ef3b2c",
                       midpoint = 0, limits = c(-2.5, 2.5), name = "NES") +
  labs(x = NULL, y = NULL, title = "Figure 4B. Reactome GSEA by taxon (collapsed pathway set)") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    strip.text.y = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 12)
  )

fig4b_reactome


# --------------------
per_taxon_top <- 5   # pathways per taxon
N_total       <- 25  # global cap

top_per_taxon <- gsea_collapsed %>%
  arrange(taxon, padj) %>%
  group_by(taxon) %>%
  slice_head(n = per_taxon_top) %>%
  ungroup()

if (n_distinct(top_per_taxon$pathway) > N_total) {
  keep_paths <- top_per_taxon %>%
    group_by(pathway) %>%
    summarise(min_padj = min(padj, na.rm = TRUE), .groups = "drop") %>%
    arrange(min_padj) %>%
    slice_head(n = N_total) %>%
    pull(pathway)
  top_per_taxon <- top_per_taxon %>% filter(pathway %in% keep_paths)
}

# ---- pretty pathway names --------------------------------------------------
prettify_path <- function(x) {
  x %>%
    str_remove("^REACTOME_") %>%
    str_replace_all("_", " ") %>%
    str_to_sentence()
}

plot_df <- top_per_taxon %>%
  mutate(pathway_label = prettify_path(pathway)) %>%
  # order y by across-taxa significance
  group_by(pathway_label) %>%
  mutate(min_p = min(padj, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(pathway_label = fct_reorder(pathway_label, min_p, .desc = TRUE))

# ---- concise dotplot -------------------------------------------------------
p_fig4b <- ggplot(plot_df, aes(x = taxon, y = pathway_label)) +
  geom_point(aes(size = -log10(padj), fill = NES), shape = 21, color = "grey10", stroke = 0.25) +
  scale_size(range = c(1.2, 5), name = expression(-log[10]("FDR"))) +
  scale_fill_gradient2(low = "#386cb0", mid = "white", high = "#ef3b2c", midpoint = 0, name = "NES") +
  labs(x = NULL, y = NULL, title = "Reactome GSEA (collapsed, concise)") +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 40, hjust = 1),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 11)
  )

# Save
ggsave("figure4B_reactome_gsea_concise.pdf", p_fig4b, width = 6.8, height = 4.8, units = "in")
ggsave("figure4B_reactome_gsea_concise.png", p_fig4b, width = 6.8, height = 4.8, units = "in", dpi = 300)



# -------- Figure 4C
# Expecting: gsea with columns pathway, padj, NES, size, taxon, source, etc.
gsea_react <- gsea_reactome %>%
 # filter(str_detect(source, "Reactome", ignore.case = TRUE)) %>%
  mutate(
    # clean pathway label
    pathway_clean = pathway %>%
      str_replace("^REACTOME_", "") %>%
      str_replace_all("_", " ") %>%
      str_to_sentence()
  )

# -------- Pathway selection--------
# significance screen — pathways significant (padj < 0.01) in ANY taxon
sig_any <- gsea_react %>%
  group_by(pathway) %>%
  summarise(min_padj = min(padj, na.rm = TRUE), .groups = "drop") %>%
  filter(min_padj < 1e-2)

whitelist_raw <- c(
  "REACTOME_DEFENSINS",
  "REACTOME_ANTIMICROBIAL_PEPTIDES",
  "REACTOME_NEUTROPHIL_DEGRANULATION",
  "REACTOME_COMPLEMENT_CASCADE",
  "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION",
  "REACTOME_COLLAGEN_BIOSYNTHESIS_AND_MODIFYING_ENZYMES",
  "REACTOME_ECM_PROTEOGLYCANS",
  "REACTOME_REGULATION_OF_INSULIN_LIKE_GROWTH_FACTOR_IGF_TRANSPORT_AND_UPTAKE_BY_INSULIN_LIKE_GROWTH_FACTOR_BINDING_PROTEINS_IGFBPS",
  "REACTOME_PROCESSING_OF_CAPPED_INTRON_CONTAINING_PRE_MRNA",
  "REACTOME_MRNA_SPLICING",
  "REACTOME_METABOLISM_OF_RNA",
  "REACTOME_TRANSLATION"
)

whitelist <- gsea_react %>%
  filter(pathway %in% whitelist_raw) %>%
  distinct(pathway)

keep_paths <- bind_rows(sig_any %>% dplyr::select(pathway),
                        whitelist %>% dplyr::select(pathway)) %>%
  distinct() %>%
  left_join(gsea_react %>% group_by(pathway) %>% summarise(min_padj = min(padj), .groups="drop"),
            by = "pathway") %>%
  arrange(min_padj) %>%
  slice_head(n = 26) %>%
  pull(pathway)

gsea_keep <- gsea_react %>%
  filter(pathway %in% keep_paths)

# -------- 3) Factor orders (taxa and pathways) --------
taxon_levels <- c("Ligilactobacillus salivarius",
                  "Limosilactobacillus fermentum",
                  "Faecalibacterium longum",
                  "Prevotella copri",
                  "Campylobacter D jejuni",
                  "Klebsiella pneumoniae")

# Order pathways by biological theme (~coarse grouping) then by min FDR
theme_key <- tibble(
  pathway = unique(gsea_keep$pathway),
  theme = case_when(
    str_detect(pathway, "ANTIMICROBIAL_PEPTIDES|NEUTROPHIL_DEGRANULATION|CYTOKINE|TLR|INTERLEUKIN") ~ "Innate immunity",
    str_detect(pathway, "COMPLEMENT") ~ "Complement",
    str_detect(pathway, "ECM|COLLAGEN|ELASTIC|DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX|PROTEOGLYCANS") ~ "ECM / barrier",
    str_detect(pathway, "IGF") ~ "IGF axis",
    str_detect(pathway, "MRNA_SPLICING|PROCESSING_OF_CAPPED_INTRON|METABOLISM_OF_RNA|TRANSLATION|RRNA_PROCESSING|EUKARYOTIC_TRANSLATION") ~ "RNA/protein synthesis",
    TRUE ~ "Other"
  )
)

path_order <- gsea_keep %>%
  group_by(pathway) %>%
  summarise(min_padj = min(padj, na.rm = TRUE), .groups = "drop") %>%
  left_join(theme_key, by = "pathway") %>%
  arrange(factor(theme, levels = c("Innate immunity","Complement","ECM / barrier","IGF axis","RNA/protein synthesis","Other")),
          min_padj) %>%
  pull(pathway)

gsea_keep <- gsea_keep %>%
  mutate(
    taxon = factor(taxon, levels = taxon_levels),
    pathway = factor(pathway, levels = path_order),
    pathway_clean = factor(pathway_clean, levels = gsea_keep %>%
                             distinct(pathway, pathway_clean) %>%
                             arrange(match(pathway, path_order)) %>%
                             pull(pathway_clean))
  ) %>%
  # cap NES for color legibility
  mutate(NES_cap = pmax(pmin(NES, 2.5), -2.5),
         mlog10FDR = -log10(padj))

# -------- 4) Plot --------
fig4b_reactome <- ggplot(gsea_keep,
                         aes(x = taxon, y = pathway_clean)) +
  geom_point(aes(fill = NES_cap, size = mlog10FDR),
             shape = 21, color = "grey20", stroke = 0.1) +
  scale_fill_gradient2(name = "NES",
                       low = "#386cb0", mid = "white", high = "#ef3b2c",
                       midpoint = 0, limits = c(-2.5, 2.5)) +
  scale_size(range = c(1.2, 6), name = expression(-log[10]("FDR"))) +
  labs(x = NULL, y = NULL,
       title = "Reactome GSEA: pathway-level shifts by taxon") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 12)
  )

fig4b_reactome


reactome_keep <- c(
  # Barrier / ECM & collagen
  "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION",
  "REACTOME_ECM_PROTEOGLYCANS",
  "REACTOME_COLLAGEN_BIOSYNTHESIS_AND_MODIFYING_ENZYMES",
  "REACTOME_COLLAGEN_CHAIN_TRIMERIZATION",
  "REACTOME_DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX",
  "REACTOME_ELASTIC_FIBRE_FORMATION",
  # Antimicrobial / innate
  "REACTOME_ANTIMICROBIAL_PEPTIDES",
  "REACTOME_DEFENSINS",
  "REACTOME_NEUTROPHIL_DEGRANULATION",
  # Complement
  "REACTOME_COMPLEMENT_CASCADE",
  # IGF axis / protein processing
  "REACTOME_REGULATION_OF_INSULIN_LIKE_GROWTH_FACTOR_IGF_TRANSPORT_AND_UPTAKE_BY_INSULIN_LIKE_GROWTH_FACTOR_BINDING_PROTEINS_IGFBPS",
  # Glycobiology / digestion (Prevotella/Faecali signatures)
  "REACTOME_O_LINKED_GLYCOSYLATION",
  "REACTOME_O_LINKED_GLYCOSYLATION_OF_MUCINS",
  "REACTOME_GLYCOSAMINOGLYCAN_METABOLISM",
  "REACTOME_DIGESTION",
  "REACTOME_DIGESTION_AND_ABSORPTION"
)

# Pretty labels for the y-axis
reactome_labels <- c(
  REACTOME_SIGNALING_BY_INTERLEUKINS             = "Interleukin signaling",
  REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION     = "ECM organisation",
  REACTOME_ECM_PROTEOGLYCANS                     = "ECM proteoglycans",
  REACTOME_COLLAGEN_BIOSYNTHESIS_AND_MODIFYING_ENZYMES = "Collagen biosynthesis",
  REACTOME_COLLAGEN_CHAIN_TRIMERIZATION          = "Collagen trimerisation",
  REACTOME_DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX = "ECM degradation",
  REACTOME_ELASTIC_FIBRE_FORMATION               = "Elastic fibre formation",
  REACTOME_ANTIMICROBIAL_PEPTIDES                = "Antimicrobial peptides",
  REACTOME_DEFENSINS                             = "Defensins",
  REACTOME_NEUTROPHIL_DEGRANULATION              = "Neutrophil degranulation",
  REACTOME_COMPLEMENT_CASCADE                    = "Complement cascade",
  REACTOME_REGULATION_OF_INSULIN_LIKE_GROWTH_FACTOR_IGF_TRANSPORT_AND_UPTAKE_BY_INSULIN_LIKE_GROWTH_FACTOR_BINDING_PROTEINS_IGFBPS = "IGF transport & IGFBPs",
  REACTOME_O_LINKED_GLYCOSYLATION                = "O-linked glycosylation",
  REACTOME_GLYCOSAMINOGLYCAN_METABOLISM          = "GAG metabolism"
)

# Taxon order consistent with Fig. 4
taxon_levels_path <- c(
  "Ligilactobacillus salivarius",
  "Limosilactobacillus fermentum",
  "Faecalibacterium longum",
  "Prevotella copri",
  "Campylobacter D jejuni",
  "Klebsiella pneumoniae"
)



gsea_sel <- gsea_reactome2 %>%
  filter(pathway %in% reactome_keep) %>%
  mutate(
    pathway = factor(pathway, levels = reactome_keep),
    taxon   = factor(taxon,  levels = taxon_levels_path),
    sig     = padj < 0.05
  )

# If some pathway×taxon combos are missing, fill with NA so the heatmap remains rectangular
gsea_mat <- expand_grid(
  pathway = factor(reactome_keep, levels = reactome_keep),
  taxon   = factor(taxon_levels_path, levels = taxon_levels_path)
) %>%
  left_join(gsea_sel %>% dplyr::select(pathway, taxon, NES, padj, sig), by = c("pathway","taxon"))

# Heatmap of NES; overlay points where FDR<0.05
supp_fig_reactome_gsea <- ggplot(gsea_mat, aes(x = taxon, y = pathway, fill = NES)) +
  geom_tile(color = NA) +
  geom_point(
    data = subset(gsea_mat, sig %in% TRUE),
    aes(x = taxon, y = pathway, size = -log10(padj)),
    shape = 21, stroke = 0.2, fill = "white", color = "black"
  ) +
  scale_fill_gradient2(name = "NES", low = "#386cb0", mid = "white", high = "#ef3b2c", midpoint = 0, na.value = "grey95") +
  scale_size_continuous(name = "-log10(FDR)", range = c(1.5, 5)) +
  scale_y_discrete(labels = reactome_labels[levels(gsea_mat$pathway)]) +
  labs(x = NULL, y = NULL, title = "Reactome GSEA (fgseaMultilevel): taxon-specific NES") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

supp_fig_reactome_gsea

# --- parameters you can tweak ---
TOP_GENES <- 120        # final cap for number of genes (e.g., 80–150 works well)
MIN_FREQ  <- 3          # keep genes that appear in >= this many significant leadingEdge sets


# 1) Rebuild a tidy table of significant leading-edge genes (padj<0.05) in kept pathways
lead_tbl <- gsea_reactome2 %>%
  #mutate(pathway = gs_name) %>%
  dplyr::filter(pathway %in% reactome_keep, padj < 0.05) %>%
  dplyr::select(taxon, pathway, leadingEdge) %>%
  tidyr::unnest_longer(leadingEdge, values_to = "ENTREZID") %>%
  dplyr::mutate(ENTREZID = as.character(ENTREZID),
                taxon = factor(taxon, levels = taxon_levels))

# 2) Count frequency across taxa/pathways
lead_freq <- lead_tbl %>%
  dplyr::distinct(ENTREZID, taxon, pathway) %>%
  dplyr::count(ENTREZID, name = "freq_sets")   # how many (taxon, pathway) combos featured this gene

# 3) Max |t| across taxa (collapse protein duplicates to gene level if needed)
gene_signal <- limma_annot_path %>%
  dplyr::group_by(ENTREZID, TargetFullName) %>%
  dplyr::summarise(max_abs_t = max(abs(t), na.rm = TRUE), .groups = "drop")

# 4) Merge frequency + signal and select genes
keep_genes <- lead_freq %>%
  dplyr::left_join(gene_signal, by = "ENTREZID") %>%
  # add sentinel symbols if needed
  dplyr::left_join(gene_map %>% 
                     dplyr::select(ENTREZID), by = "ENTREZID") %>%
  dplyr::mutate(#is_sentinel = SYMBOL %in% SENTINELS,
                freq_sets   = dplyr::coalesce(freq_sets, 0L),
                max_abs_t   = dplyr::coalesce(max_abs_t, 0)) %>%
  # filter by frequency *or* sentinel
  dplyr::filter(freq_sets >= MIN_FREQ) %>%
  # rank by (frequency, then signal), keep top N
  dplyr::arrange(dplyr::desc(freq_sets), dplyr::desc(max_abs_t)) %>%
  dplyr::slice_head(n = TOP_GENES) %>%
  dplyr::pull(ENTREZID) %>%
  unique()

# 5) Build the reduced gene × taxon matrix (t-stat), same plotting code as before
gene_tax_t_reduced <- limma_annot_path %>%
  dplyr::filter(ENTREZID %in% keep_genes) %>%
  dplyr::mutate(taxon = clean_taxon(predictor)) %>%
  dplyr::group_by(ENTREZID, TargetFullName, taxon) %>%
  dplyr::slice_max(order_by = abs(t), n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(ENTREZID, SYMBOL, taxon, t, TargetFullName)

gene_wide <- gene_tax_t_reduced %>%
  dplyr::mutate(taxon = factor(taxon, levels = taxon_levels)) %>%
  dplyr::select(TargetFullName, taxon, t) %>%
  dplyr::distinct() %>%
  tidyr::pivot_wider(names_from = taxon, values_from = t)

cap_t <- 3
M <- gene_wide %>% tibble::column_to_rownames("TargetFullName") %>% as.matrix()
M[is.na(M)] <- 0
M_cap <- pmax(pmin(M, cap_t), -cap_t)

row_order  <- if (nrow(M_cap) > 1) hclust(dist(M_cap))$order else seq_len(nrow(M_cap))
row_levels <- rownames(M_cap)[row_order]

gene_long <- as.data.frame(M_cap) %>%
  tibble::rownames_to_column("TargetFullName") %>%
  tidyr::pivot_longer(cols = all_of(taxon_levels), names_to = "taxon", values_to = "t_cap") %>%
  dplyr::mutate(taxon = factor(taxon, levels = taxon_levels),
                TargetFullName = factor(TargetFullName, levels = row_levels))

fig_reactome_genes_reduced <- ggplot(gene_long, aes(x = taxon, y = TargetFullName, fill = t_cap)) +
  geom_tile() +
  scale_fill_gradient2(low = "#386cb0", mid = "white", high = "#ef3b2c",
                       limits = c(-cap_t, cap_t), midpoint = 0, name = "t-stat") +
  labs(x = NULL, y = NULL,
       title = paste0("Leading-edge genes (reduced to ~", length(unique(gene_long$TargetFullName)), " genes)")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.ticks.y = element_blank(),
        legend.position = "bottom")

fig_reactome_genes_reduced

# Figure 4C 
suppressPackageStartupMessages({
  library(pheatmap)
})

# 2) Join to limma results and standardize taxon labels
hm_dat <- limma_results %>%
  left_join(module_map) %>%
  mutate(
    taxon = predictor %>%
      str_replace("^s__", "") %>%
      str_replace("_status$", "") %>%
      str_replace_all("_", " ")
  ) %>%
  filter(!str_detect(predictor, "dead"))

# 3) Map detailed modules 
hm_dat <- hm_dat %>%
  mutate(
    facet_group = case_when(
      module %in% c("IGF_Anabolic") ~ "Anabolic (IGF/GH axis, adipokines)",
      module %in% c("IGF_Catabolic") ~ "Catabolic (IGFBP2, GDF15, FGF21, MSTN, IGFBP1/7)",
      module %in% c("Barrier_ProteaseLeakage","Barrier_LeakageMarkers","Barrier_SecretoryProtection") ~
        "Gut barrier (protease leakage, leakage markers, secretory protection)",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(facet_group)) %>%
  mutate(
    # row labels prefer TargetFullName, then gene, then protein_id
    row_label = case_when(
      !is.na(Target) & Target != "" ~ Target,
      !is.na(gene) & gene != "" ~ gene,
      TRUE ~ protein_id
    )
  )

# 4) Fixed taxon order 
taxon_levels <- c("Ligilactobacillus salivarius",
                  "Limosilactobacillus fermentum", "Faecalibacterium longum","Prevotella copri", 
                  "Campylobacter D jejuni","Klebsiella pneumoniae")
hm_dat <- hm_dat %>% mutate(taxon = factor(taxon, levels = taxon_levels))

cap = 0.51

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(pheatmap)
  library(ggplotify)  # as.ggplot() to wrap pheatmap outputs
  library(patchwork)  # layout
})

# Heatmap helper (geom_tile): shared clustering/order
make_heat_tile_top <- function(df_facet, title, cap = 1.0, taxon_levels) {
  if (nrow(df_facet) == 0) return(ggplot() + theme_void() + ggtitle(title))
  
  mat_long <- df_facet %>%
    dplyr::select(row_label, taxon, logFC) %>%
    distinct(row_label, taxon, .keep_all = TRUE)
  
  mat_wide <- mat_long %>%
    tidyr::pivot_wider(names_from = taxon, values_from = logFC) %>%
    dplyr::select(row_label, any_of(taxon_levels))
  
  if (nrow(mat_wide) == 0) return(ggplot() + theme_void() + ggtitle(title))
  
  mat <- mat_wide %>%
    column_to_rownames("row_label") %>%
    as.matrix()
  mat[is.na(mat)] <- 0
  mat_cap <- pmax(pmin(mat, cap), -cap)
  
  row_order  <- if (nrow(mat_cap) > 1) hclust(dist(mat_cap))$order else seq_len(nrow(mat_cap))
  row_levels <- rownames(mat_cap)[row_order]
  
  df_plot <- mat_cap %>%
    as.data.frame() %>%
    rownames_to_column("row_label") %>%
    pivot_longer(cols = all_of(taxon_levels), names_to = "taxon", values_to = "logFC") %>%
    mutate(
      taxon     = factor(taxon, levels = taxon_levels),
      row_label = factor(row_label, levels = row_levels)
    )
  
  ggplot(df_plot, aes(x = taxon, y = row_label, fill = logFC)) +
    geom_tile() +
    scale_fill_gradient2(low = "#386cb0", mid = "white", high = "#ef3b2c",
                         midpoint = 0, limits = c(-cap, cap), name = "log2FC") +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid       = element_blank(),
      #axis.text.y      = element_blank(),
      axis.ticks.y     = element_blank(),
      axis.text.x      = element_blank(),   # hide taxa on top panels
      axis.ticks.x     = element_blank(),
      legend.position  = "none"             # hide legend
    )
}

make_heat_tile_bottom <- function(df_facet, title, cap = 1.0, taxon_levels) {
  if (nrow(df_facet) == 0) return(ggplot() + theme_void() + ggtitle(title))
  
  mat_long <- df_facet %>%
    dplyr::select(row_label, taxon, logFC) %>%
    distinct(row_label, taxon, .keep_all = TRUE)
  
  mat_wide <- mat_long %>%
    tidyr::pivot_wider(names_from = taxon, values_from = logFC) %>%
    dplyr::select(row_label, any_of(taxon_levels))
  
  if (nrow(mat_wide) == 0) return(ggplot() + theme_void() + ggtitle(title))
  
  mat <- mat_wide %>%
    column_to_rownames("row_label") %>%
    as.matrix()
  mat[is.na(mat)] <- 0
  mat_cap <- pmax(pmin(mat, cap), -cap)
  
  row_order  <- if (nrow(mat_cap) > 1) hclust(dist(mat_cap))$order else seq_len(nrow(mat_cap))
  row_levels <- rownames(mat_cap)[row_order]
  
  df_plot <- mat_cap %>%
    as.data.frame() %>%
    rownames_to_column("row_label") %>%
    pivot_longer(cols = all_of(taxon_levels), names_to = "taxon", values_to = "logFC") %>%
    mutate(
      taxon     = factor(taxon, levels = taxon_levels),
      row_label = factor(row_label, levels = row_levels)
    )
  
  ggplot(df_plot, aes(x = taxon, y = row_label, fill = logFC)) +
    geom_tile() +
    scale_fill_gradient2(low = "#386cb0", mid = "white", high = "#ef3b2c",
                         midpoint = 0, limits = c(-cap, cap), name = "log2FC") +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid       = element_blank(),
      #axis.text.y      = element_blank(),
      axis.ticks.y     = element_blank(),
      axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1), # taxa visible
      axis.ticks.x     = element_blank(),
      legend.position  = "bottom"           # legend only here
    )
}

p_anab <- make_heat_tile_top(
  hm_dat %>% filter(facet_group %like% "^Anabolic"),
  "Anabolic (IGF/GH axis, adipokines)", cap, taxon_levels
)
p_catab <- make_heat_tile_top(
  hm_dat %>% filter(facet_group %like% "^Catabolic"),
  "Catabolic (IGFBP2, GDF15, FGF21, MSTN, IGFBP1/7)", cap, taxon_levels
)
p_bar  <- make_heat_tile_bottom(
  hm_dat %>% filter(facet_group %like% "^Gut barrier"),
  "Gut barrier (protease leakage, leakage markers, secretory protection)", cap, taxon_levels
)


p_4C <- (p_catab /p_anab / p_bar) + patchwork::plot_layout(heights = c(0.7,1,2.7))

# Assemble combined figure (unchanged layout)
bottom_row <- figure4b | p_4C
bottom_row <- bottom_row + patchwork::plot_layout(widths = c(1, 2))
final_fig  <- figure4a / bottom_row + patchwork::plot_layout(heights = c(0.8, 1))
final_fig
