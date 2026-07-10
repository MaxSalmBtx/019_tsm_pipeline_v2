get_mrna_ranks <- function(seer) {
	# tar_load(gene_emd_max) ; tar_load(seer_tb); x = gene_emd_max; seer = seer_tb

	library(dplyr)

	## --- Load EMD data ---
	# BUG: due to crew parallelisation issues on Windows, this was too slow to re-run and has to loaded directly from a previous version. Fix by running this offline, loading to BigQuery and accessing directlty
	x = readRDS("gene_emd_max.rds")

	##--- Additional data ---
	indication_mappings <- 
		readr::read_csv("../../input/who/indication_name_mappings.csv", col_names  = FALSE) |>
		dplyr::rename("Indication" = "X2") |>
		dplyr::full_join(seer, by = "Indication")
	to_plot <- 
		x |>
		dplyr::filter(d >= 0) |>
		dplyr::filter(!grepl("Leukemia", primary_disease_or_tissue)) |>
		dplyr::filter(!grepl("Lymphoma", primary_disease_or_tissue)) |>
		dplyr::left_join(indication_mappings, by = c("primary_disease_or_tissue" = "X1")) |>
		dplyr::select(GENEID, primary_disease_or_tissue, Indication, d, emd, `Incidence (ASR)`, Mortality)

	## Ranks derived from the weighted mean EMD, with weights corresponding to indication incidence  
	out_i <- 
		to_plot |>
		dplyr::group_by(GENEID) |>
		tidyr::drop_na(`Incidence (ASR)`, emd) |>
		dplyr::summarise(
			weighted_avg_i = weighted.mean(emd, w = `Incidence (ASR)`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(pc_rn_i = dplyr::percent_rank(weighted_avg_i)) |>
		dplyr::arrange(desc(weighted_avg_i)) 
	out_m <- 
		to_plot |>
		dplyr::group_by(GENEID) |>
		tidyr::drop_na(`Mortality`, emd) |>
		dplyr::summarise(
			weighted_avg_m = weighted.mean(emd, w = `Mortality`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(pc_rn_m = dplyr::percent_rank(weighted_avg_m)) |>
		dplyr::arrange(desc(weighted_avg_m)) 		
	out <- 
		dplyr::full_join(out_i, out_m, by = "GENEID") |>
		dplyr::select(GENEID, pc_rn_i, pc_rn_m) |>
		dplyr::rowwise() |>
		dplyr::mutate(mean_score = mean(c_across(pc_rn_i:pc_rn_m), na.rm = TRUE)) |>
		dplyr::ungroup() |>
		dplyr::select(GENEID, mean_score)
		
	return(out)
	
}

get_safety_exp_ranks <- function(ihc = w_ihc, hpa = w_hpa, gtex = w_gtex, w_mrna = hpa_gtex_plt$weighted_mu) {

	## --- Scaffolding ---
	# tar_load(w_ihc);tar_load(w_hpa);tar_load(w_gtex);tar_load(hpa_gtex_plt);ihc = w_ihc; hpa = w_hpa; gtex = w_gtex; w_mrna = hpa_gtex_plt$weighted_mu

	library(dplyr)

	## Ranks derived from the weighted mean, with weights corresponding to 1/EBRT. Converted to percent ranks (in descending order), so a high value is desired.  
	out <- 
		dplyr::full_join(hpa, gtex, by = "SYMBOL", suffix = c(".hpa", ".gtex")) |>
		dplyr::full_join(ihc, by = "SYMBOL") |>
		dplyr::rename("mu_w.ihc" = "mu_w") |>
		dplyr::full_join(w_mrna, by = c("SYMBOL" = "Gene name")) |>
		dplyr::rename("mu_w.mrna" = "mu_w") |>
		dplyr::mutate(
			hpa = dplyr::percent_rank(dplyr::desc(mu_w.hpa)),
			gtex = dplyr::percent_rank(dplyr::desc(mu_w.gtex)),
			ihc = dplyr::percent_rank(dplyr::desc(mu_w.ihc)),
			mrna = mu_w.mrna 
		) |>
		dplyr::rowwise() |>
		dplyr::mutate(mean_score = mean(c_across(hpa:mrna), na.rm = TRUE)) |>
		dplyr::ungroup() |>
		dplyr::select(SYMBOL, mean_score)
		
	return(out)
}


get_scrna_ranks <- function(x, seer) {
	# tar_load(scrna_meta); x = scrna_meta; seer = seer_tb

	library(dplyr)

	## --- indication matching is tricky and needs a fixed solution here
	key <- 
	c(
	"Head and Neck Squamous Cell Carcinoma", "GDC TCGA Head and Neck Cancer (HNSC)",
	"Esophageal Squamous Cell Carcinoma", "GDC TCGA Esophageal Cancer (ESCA)",
	"Esophageal Adenocarcinoma", "GDC TCGA Esophageal Cancer (ESCA)",
	"Lung Adenocarcinoma", "GDC TCGA Lung Adenocarcinoma (LUAD)",
	"Pancreatic Ductal Adenocarcinoma", "GDC TCGA Pancreatic Cancer (PAAD)",
	"Prostate Cancer", "GDC TCGA Prostate Cancer (PRAD)",
	"Endometrial Carcinoma", "GDC TCGA Endometrioid Cancer (UCEC)",
	"Triple Negative Breast Cancer", "TNBC",
	"Bladder Cancer", "GDC TCGA Bladder Cancer (BLCA)",
	"Lung Squamous Cell Carcinoma", "GDC TCGA Lung Squamous Cell Carcinoma (LUSC)",
	"Gastro-esophageal Adenocarcinoma", "GDC TCGA Stomach Cancer (STAD)",
	"Clear Cell Renal Cell Carcinoma", NA, 
	"Breast Cancer", "GDC TCGA Breast Cancer (BRCA)",
	"Invasive Ductal Carcinoma", "GDC TCGA Breast Cancer (BRCA)",
	"Colorectal Cancer", "GDC TCGA Colon Cancer (COAD)",
	"Pancreatic Cancer", "GDC TCGA Pancreatic Cancer (PAAD)",
	"Multiple Primary Lung Cancer", "GDC TCGA Lung Adenocarcinoma (LUAD)",
	"Hepatocellular Cancer", "GDC TCGA Liver Cancer (LIHC)",
	"Glioblastoma", "GDC TCGA Glioblastoma (GBM)",
	"Invasive Breast Carcinoma", "GDC TCGA Breast Cancer (BRCA)",
	"Cervical Cancer", "GDC TCGA Cervical Cancer (CESC)",
	"Ovarian Carcinoma", "GDC TCGA Ovarian Cancer (OV)",
	"High-grade Serous Ovarian Carcinoma", "GDC TCGA Ovarian Cancer (OV)",
	"Non-small Cell Lung Cancer", "GDC TCGA Lung Adenocarcinoma (LUAD)",
	"Cutaneous Melanoma", "GDC TCGA Melanoma (SKCM)"
	)
	key <- matrix(key, ncol = 2, byrow = TRUE)
	colnames(key) <- c("indication", "indication_seer")
	key <- tibble::as_tibble(key)

	out_i <- 
		x |> 
		dplyr::select(SYMBOL, indication, summary_log2FC) |>		
		dplyr::left_join(key, by = c("indication")) |>
		dplyr::left_join(seer, by = c("indication_seer" = "Indication")) |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			weighted_avg_i = weighted.mean(summary_log2FC, w = `Incidence (ASR)`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(pc_rn_i = dplyr::percent_rank(weighted_avg_i)) |>
		dplyr::arrange(weighted_avg_i)	
	
	out_m <- 
		x |> 
		dplyr::select(SYMBOL, indication, summary_log2FC) |>		
		dplyr::left_join(key, by = c("indication")) |>
		dplyr::left_join(seer, by = c("indication_seer" = "Indication")) |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			weighted_avg_m = weighted.mean(summary_log2FC, w = `Mortality`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(pc_rn_m = dplyr::percent_rank(weighted_avg_m)) |>
		dplyr::arrange(weighted_avg_m)	

	out <- 
		dplyr::full_join(out_i, out_m, by = "SYMBOL") |>
		dplyr::select(SYMBOL, pc_rn_i, pc_rn_m) |>
		dplyr::rowwise() |>
		dplyr::mutate(mean_score = mean(c_across(pc_rn_i:pc_rn_m), na.rm = TRUE)) |>
		dplyr::ungroup() |>
		dplyr::select(SYMBOL, mean_score)
		
	return(out)

}

get_met500_ranks <- function(x, seer) {

	## --- Scaffolding ---
	# tar_load(met500_tb); x = met500_tb; seer = seer_tb
	## --- Dependencies ---
	library(ggplot2)
	library(dplyr)

	met500_ge <- 
		x$ge |>
		tibble::as_tibble(rownames = "sample") # genes
	met500_phenotype <-
		x$clinical_data |>
		janitor::clean_names() |>
		dplyr::mutate(tissue = iconv(tissue, from = "ISO-8859-1", to = "UTF-8")) |>
		dplyr::filter(!grepl("blood", tissue, ignore.case = TRUE)) |>
		dplyr::filter(!grepl("cell line", tissue, ignore.case = TRUE)) |>
		tidyr::drop_na(tissue) |>
		dplyr::rename("sample" = "sample_id")
		
	key_indication <- tolower(c("Lung", "Esophagus", "Stomach", "Colon", "Oral", "Pancreas", "Breast", "Bladder", "Ovary", "Prostate", "Liver", "Uterus", "Soft tissue,Bone"))	

	## WARNING: there are negative values in this, so these are log2(fpkm + 0.001) 
	met500_merged <- 	
		met500_phenotype |>
		dplyr::left_join(met500_ge, by = "sample") |>
		dplyr::mutate(priority = ifelse(tissue %in% key_indication, "Core", "Ancillary")) |>
		dplyr::mutate(priority = factor(priority, levels = c("Core", "Ancillary"))) 
	## --- SEER indication map ---
	annot <- 
		seer |>
		dplyr::mutate(code = stringr::str_extract(Indication, "(?<=\\().*?(?=\\))"))

	
	## --- Median and MAD and sample size ---
	# Ideal is high median, low MAD
	to_plot <-
		met500_merged |>
		tidyr::pivot_longer(contains("ENSG"), names_to = "ENSGID", values_to = "tpm") |>
		dplyr::group_by(cohort, ENSGID) |>
		dplyr::summarise(
			n = dplyr::n(),
			tpm_median = median(tpm),
			tpm_mad = mad(tpm),
			.groups = "drop_last"
		) |>
		#dplyr::mutate(scr = tpm_median * (1 - tpm_mad))|>
		dplyr::ungroup() |>
		dplyr::arrange(desc(tpm_median), tpm_mad) 

	## --- Get ranks ---
	out_i <- 
		to_plot |>
		dplyr::mutate(
			cohort = dplyr::replace_values(cohort, "LUNG" ~ "LUAD", "COLO" ~ "COAD", "HCC" ~ "LIHC", "KDNY" ~ "KIRC") 
		) |>
		dplyr::left_join(annot, by = c("cohort" = "code")) |>
		tidyr::drop_na(`Incidence (ASR)`) |>
		dplyr::group_by(ENSGID) |>
		dplyr::summarise(
			weighted_avg_i = weighted.mean(tpm_median, w = `Incidence (ASR)`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(pc_rn_i = dplyr::percent_rank(weighted_avg_i)) |>
		dplyr::arrange(desc(weighted_avg_i)) 
	out_m <- 
		to_plot |>
		dplyr::mutate(
			cohort = dplyr::replace_values(cohort, "LUNG" ~ "LUAD", "COLO" ~ "COAD", "HCC" ~ "LIHC", "KDNY" ~ "KIRC") 
		) |>
		dplyr::left_join(annot, by = c("cohort" = "code")) |>
		tidyr::drop_na(Mortality) |>
		dplyr::group_by(ENSGID) |>
		dplyr::summarise(
			weighted_avg_m = weighted.mean(tpm_median, w = `Mortality`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(pc_rn_m = dplyr::percent_rank(weighted_avg_m)) |>
		dplyr::arrange(desc(weighted_avg_m)) 

	out <- 
		dplyr::full_join(out_i, out_m, by = "ENSGID") |>
		dplyr::select(ENSGID, pc_rn_i, pc_rn_m) |>
		dplyr::rowwise() |>
		dplyr::mutate(mean_score = mean(c_across(pc_rn_i:pc_rn_m), na.rm = TRUE)) |>
		dplyr::ungroup() |>
		dplyr::select(ENSGID, mean_score)	
	
	return(out)	

}


get_cptac_ranks <- function(x, y, z, seer) {

	# tar_load(cptac_deg); x = cptac_deg; tar_load(cptac_ibaq); y = cptac_ibaq;  z = ensembl_ids; seer = seer_tb

	## --- Dependencies ---
	library(ggplot2)
	library(dplyr)

	## --- Median abundance ---
	ibaq_median <-
		y |>
		dplyr::filter(Tissue == "Tumor") |>
		dplyr::group_by(Cancer, SYMBOL) |>
		tidyr::drop_na(ibaq) |>
		dplyr::summarise(med = median(copy_number, na.rm = TRUE))

	## --- Data pre-processing ---
	to_plot <-
		x |>
		dplyr::left_join(ibaq_median, by = c("Cancer", "SYMBOL")) |>
		dplyr::filter(SYMBOL %in% z$SYMBOL) |>
		dplyr::mutate(log10p = -log10(adj.P.Val)) |>
		dplyr::mutate(Cancer = tolower(Cancer)) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "GDC TCGA Endometrioid Cancer (UCEC)",
					"lscc" ~ "GDC TCGA Lung Squamous Cell Carcinoma (LUSC)",
					"luad" ~ "GDC TCGA Lung Adenocarcinoma (LUAD)",
					"hnscc" ~ "GDC TCGA Head and Neck Cancer (HNSC)",
					"ccrcc" ~ "GDC TCGA Kidney Clear Cell Carcinoma (KIRC)",
					"pda" ~ "GDC TCGA Pancreatic Cancer (PAAD)",
					"coad" ~ "GDC TCGA Colon Cancer (COAD)",
					"ov" ~ "GDC TCGA Ovarian Cancer (OV)",
					"gbm" ~ "GDC TCGA Glioblastoma (GBM)",
					"brca" ~ "GDC TCGA Breast Cancer (BRCA)",
					.default = "Cancer"
				)
		) 
		
	## --- Add incidence data ---
	to_plot <-
		to_plot |>
		dplyr::left_join(seer, by = c("Cancer" = "Indication"))

	## --- Weighted rankings of iBAQ values ---
	out_i <- 
		to_plot |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			weighted_avg_i = weighted.mean(med, w = `Incidence (ASR)`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(pc_rn_i = dplyr::percent_rank(weighted_avg_i)) |>
		dplyr::arrange(desc(weighted_avg_i)) 
	out_m <- 
		to_plot |>
		tidyr::drop_na(Mortality) |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			weighted_avg_m = weighted.mean(med, w = `Mortality`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(pc_rn_m = dplyr::percent_rank(weighted_avg_m)) |>
		dplyr::arrange(desc(weighted_avg_m)) 
	out <- 
		dplyr::full_join(out_i, out_m, by = "SYMBOL") |>
		dplyr::select(SYMBOL, pc_rn_i, pc_rn_m) |>
		dplyr::rowwise() |>
		dplyr::mutate(mean_score = mean(c_across(pc_rn_i:pc_rn_m), na.rm = TRUE)) |>
		dplyr::ungroup() |>
		dplyr::select(SYMBOL, mean_score)		
	return(out)
}

get_ot_pmc_ranks <- function(x, y) {

	# tar_load(ot_pmc_ls); x = ot_pmc_ls; y = ensembl_ids; 

	# Annotate Core Indications of Interest
	key_indication <- c("lung", "esophag", "gastric", "colo", "head", "panc", "breast", "bladder", "ovar", "prostate", "liver", "uterine", "sarcoma")

	out <-
		x |>
		dplyr::bind_rows() |>
		dplyr::rename("GENEID" = "target.id") |>
		dplyr::group_by(GENEID) |>
		dplyr::summarise(mean_score = mean(n, na.rm = TRUE)) |>
		dplyr::mutate(mean_score = dplyr::percent_rank(mean_score)) 
		
	return(out)

}

get_ot_depmap_ranks <- function(x, y) {

	## --- Scaffolding ---
	# tar_load(ot_depmap_ls); x = ot_depmap_ls; y = ensembl_ids

	## --- Data processing ---
	annot <- 
		y |>
		dplyr::select(SYMBOL, ENSGID) |>
		dplyr::distinct()
	
	# to_plot <-
		# x |>
		# dplyr::select(GENEID, cellLineName, geneEffect) |>
		# dplyr::filter(geneEffect < -0.5) |>
		# tidyr::pivot_wider(names_from = GENEID, values_from = geneEffect)

	out <- 
		x |>
		dplyr::group_by(diseaseFromSource, GENEID) |>
		dplyr::summarise(m = median(geneEffect, na.rm = TRUE)) |>
		dplyr::left_join(annot, by = c("GENEID" = "ENSGID")) |>
		dplyr::filter(!grepl("leukemia|lymphoma", diseaseFromSource, ignore.case = TRUE)) |>
		dplyr::select(!GENEID) |>
		dplyr::ungroup() |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(mean_score = mean(m, na.rm = TRUE), .groups = "drop_last") |>
		dplyr::mutate(mean_score = dplyr::percent_rank(dplyr::desc(mean_score)))		
		
	return(out)	
}



get_tumour_ihc_ranks <- function(x, y) {

	# tar_load(hpa_overview_ls); x = hpa_overview_ls; y = ensembl_ids

	## --- Dependencies ---
	library(dplyr)

	## --- Prepare data: Weighted mean (IHC) score ---
	annot <- 
		y |>
		dplyr::select(ENSGID, SYMBOL) |>
		dplyr::distinct()
	out <-
		x$pathology |>
		dplyr::filter(ensembl %in% annot$ENSGID) |>
		tidyr::pivot_longer(cols = high:not_detected, names_to = "level", values_to  = "intensity") |>
		dplyr::mutate(level = factor(level, levels = c("not_detected", "low", "medium", "high"))) |>
		dplyr::mutate(level = as.numeric(level)) |>
		dplyr::filter(cancer != "lymphoma") |>
		dplyr::filter(cancer != "carcinoid") |>
		dplyr::group_by(ensembl) |>
		dplyr::mutate(prop = intensity / sum(intensity)) |>
		dplyr::summarise(
			mean_score = weighted.mean(x = level, w = prop, na.rm = TRUE)
		) |>
		dplyr::mutate(mean_score = dplyr::percent_rank(mean_score)) |>
		dplyr::rename("ENSGID" = "ensembl") |>
		dplyr::left_join(annot, by = "ENSGID") |>
		dplyr::ungroup() |>
		dplyr::select(!ENSGID) |>
		dplyr::arrange(desc(mean_score))

	return(out)
	
}



aggregator <- function(x) {

	# ## --- Scaffolding ---
	# tar_load(mrna_ranks);
	# tar_load(healthy_exp_ranks);
	# tar_load(tau_gene);
	# tar_load(scna_rank);
	# tar_load(scrna_ranks);
	# tar_load(met500_ranks);
	# tar_load(cptac_ranks);
	# tar_load(ot_pmc_ranks);
	# tar_load(ot_depmap_ranks);
	# x = list(
		# mrna_deg = mrna_ranks,
		# scrna_deg = scrna_ranks,
		# met500 = met500_ranks,
		# cptac = cptac_ranks,
		# hpa_ihc = tumour_ihc_ranks,
		# healthy_exp = healthy_exp_ranks,
		# taus = tau_gene,
		# scnas = scna_rank,
		# ot_pmc = ot_pmc_ranks,
		# ot_depmap = ot_depmap_ranks
	# )
	
	library(dplyr)
	
	## --- Collate scores ---
	tmp <- 
		x$scna |>
		dplyr::select(SYMBOL, GENEID, mean_score) |>
		dplyr::rename("scna" = "mean_score") |>
		dplyr::left_join(x$taus[, c("gene_name", "tau_gtex", "tau_tcga_target")], by = c("SYMBOL" = "gene_name")) |>
		dplyr::mutate(tau_inv_tumor = 1 - tau_tcga_target, .keep = "unused") |>
		dplyr::left_join(x$healthy_exp, by = "SYMBOL") |>
		dplyr::rename("healthy_exp" = "mean_score") |>
		dplyr::left_join(x$mrna_deg, by = "GENEID") |>
		dplyr::rename("mrna_deg" = "mean_score") |>
		dplyr::left_join(x$met500, by = c("GENEID" = "ENSGID")) |>
		dplyr::rename("met500" = "mean_score") |>
		dplyr::left_join(x$ot_pmc[, c("GENEID", "mean_score")], by = "GENEID") |>
		dplyr::rename("pubmed" = "mean_score") |>
		dplyr::left_join(x$ot_depmap, by = "SYMBOL") |>
		dplyr::rename("depmap" = "mean_score") |>
		dplyr::left_join(x$hpa_ihc, by = "SYMBOL") |>
		dplyr::rename("hpa_ihc" = "mean_score") |>		
		dplyr::left_join(x$cptac, by = "SYMBOL") |>
		dplyr::rename("cptac" = "mean_score") |>		
		dplyr::left_join(x$scrna_deg, by = "SYMBOL") |>
		dplyr::rename("scrna_deg" = "mean_score") 
		
	## --- Overview: sum the scores	---
	# Sum penalises missing data... switching to median led to VDAC1 at top?
	# Omit scRNA-seq from this step, as missing too much data
	# TODO: rank aggregation
	out <-
		tmp |>
		dplyr::rowwise() |>
		dplyr::mutate(total_score = sum(c_across(scna:cptac), na.rm = TRUE)) |>
		dplyr::ungroup() |>
		dplyr::arrange(desc(total_score)) |>
		dplyr::rename(
			"Efficacy: mRNA DEG" = "mrna_deg",
			"Efficacy: scRNA-deg" = "scrna_deg",
			"Efficacy: metastasis mRNA" = "met500",
			"Efficacy: tumour protein abundance" = "cptac",
			"Efficacy: literature (tumour)" = "pubmed", 
			"Efficacy: cancer dependency" = "depmap",
			"Safety: tissue specificity" = "tau_gtex", 
			"Safety: healthy target abundance" = "healthy_exp", 
			"Opportunity: amplicon prevalence" = "scna",
			"Opportunity: IHC prevalence" = "hpa_ihc",
			"Opportunity: tumor specificity" = "tau_inv_tumor"
		) 

	return(out)

}

get_aggregate_rank_plt <- function(x, annotation) {

	# tar_load(aggregate_rank_ls); x = aggregate_rank_ls; annotation = consort_plt$data$SYMBOL
	
	library(ComplexHeatmap)
	
	## --- Extract matrix ---
	tmp <- 
		x |>
		dplyr::select(-GENEID, -total_score) |>
		dplyr::ungroup() 
	m <- 
		tmp |>
		dplyr::select(-SYMBOL) |>
		as.matrix()
	rownames(m) <- tmp$SYMBOL
	m <- t(m)
	
	## --- Re-order ---
	# KISS: Reorder genes by total ranking
	# m <- m[, match(colnames(m), x$SYMBOL)]		
	
	## --- Colours ---
	BTX_COL <- get_btx_palette()
	tealrose_heatmap <- 
		as.character(paletteer::paletteer_c(palette = "grDevices::TealRose", direction = -1, n = 100))
	breaks_1 <- quantile(m, c(1:100/100), na.rm = TRUE) # histogram-weighted, like boxplot	
	tealrose_heatmap <- 
		circlize::colorRamp2(breaks = breaks_1, colors = tealrose_heatmap)	
	
	## --- Bottom target annotation ---
	pval_col <- x$total_score[match(colnames(m), x$SYMBOL)]
	bottom_ha <- 
		ComplexHeatmap::HeatmapAnnotation(
			summed_rank = anno_barplot(pval_col)
		)			
	
	## --- Top target annotation ---
	lbl_idx <- which(colnames(m) %in% annotation)
	top_ha <- 
		ComplexHeatmap::HeatmapAnnotation(
			lbls = 
				anno_mark(
					at = lbl_idx, 
					labels = colnames(m)[lbl_idx],
					labels_gp = gpar(fontsize = 18, hjust = 1),
					labels_rot = 45
				)	
		)	
	
	# Select targets to label 
	idx <- colnames(m) %in% annotation
	backup <- colnames(m)
	colnames(m)[idx] <- ""

	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = tealrose_heatmap,
			#row_km = 6, 
			#column_km = 6, 
			name = "Rank",
			heatmap_legend_param = list(
				title = "Rank",  
				direction = "horizontal"
			),			
			na_col = "black",
			top_annotation = top_ha, 
			bottom_annotation = bottom_ha,
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 18),
			row_names_max_width = unit(20, "cm"), 	
			cluster_columns = FALSE, 			
			column_names_rot = 45,
			column_names_gp = gpar(fontsize = 18, hjust = 1),
			rect_gp = gpar(col = "white", lwd = 1),
			show_row_names = TRUE,
			show_column_dend = FALSE
		)
	
	out_tb <- 
		x |>
		dplyr::filter(SYMBOL %in% annotation) |>
		dplyr::select(SYMBOL, GENEID, total_score)
		
	return(list(a_plt = a_plt, a_tb = out_tb))
	

}


get_ternary_plot <- function(x, annotation) {

	# tar_load(aggregate_rank_ls); x = aggregate_rank_ls; annotation = consort_plt$data$SYMBOL

	library(EnsDb.Hsapiens.v86)
	library(ensembldb) 
	library(ggtern) 
	library(rPref)
	library(dplyr)
	
	## --- Genomic location ---
	gene_coords <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = annotation, 
			keytype = "SYMBOL", 
			columns = c("GENEID", "SYMBOL", "TXBIOTYPE", "SEQNAME", "GENESEQSTART", "GENESEQEND")
		) |>
		dplyr::filter(grepl("ENSG", GENEID)) |>
		dplyr::filter(TXBIOTYPE == "protein_coding") |>
		dplyr::distinct() |>
		dplyr::rename(
			"hgnc_symbol" = "SYMBOL",
			"ensembl_gene_id" = "GENEID",
			"chromosome_name" = "SEQNAME",
			"start_position" = "GENESEQSTART",
			"end_position" = "GENESEQEND"
		) |>
		dplyr::select(!TXBIOTYPE) |>
		dplyr::mutate(chromosome_name = as.numeric(chromosome_name))
	if(!all(gene_coords$hgnc_symbol %in% annotation)){stop("Missing SYMBOLS")}

	## --- axis scores ---
	to_plot <- 	
		x |>
		dplyr::rowwise() |>
		dplyr::mutate(
			sum_eff = sum(c_across(contains("Efficacy")), na.rm = TRUE),
			sum_saf = sum(c_across(contains("Safety")), na.rm = TRUE),
			sum_opp = sum(c_across(contains("Opportunity")), na.rm = TRUE),
			med_eff = median(c_across(contains("Efficacy")), na.rm = TRUE),
			med_saf = median(c_across(contains("Safety")), na.rm = TRUE),
			med_opp = median(c_across(contains("Opportunity")), na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::left_join(gene_coords, by = c("SYMBOL" = "hgnc_symbol")) |>
		dplyr::filter(chromosome_name %in% c(7, 8, 1))

	## --- plots ---
	# A ternary plot is a triangular graph used to display the relative proportions of three variables that sum to a constant (usually 100% or 1.0). It allows you to visualize how three components interact within a single data point.
	# May work better with medians?
	a_ternary_plt <-
		to_plot |>
		ggtern(aes(x = med_eff, y = med_saf, z = med_opp, label = SYMBOL)) + 
		theme_rgbw() + 
		geom_point() + 
		ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		labs(x = "Efficacy", y = "Safety", z = "Opportunity")

	## --- PCA ---
	# Biplot more informative than the heatmap...
	pca_res <- 
		to_plot |>
		dplyr::select(SYMBOL, contains(c("Opportunity", "Safety", "Efficacy"))) |>
		dplyr::select(!`Efficacy: scRNA-deg`) |>
		dplyr::select(!`Opportunity: IHC prevalence`) |>
		tibble::column_to_rownames("SYMBOL") |>
		tidyr::drop_na() |> # fix later
		prcomp(scale = FALSE)
	library(factoextra)
	fviz_pca_ind(pca_res,
				 col.ind = "cos2", # Color by the quality of representation
				 select.ind = list(cos2 = 40),
				 gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
				 repel = TRUE     # Avoid text overlapping
				 )
	fviz_pca_biplot(pca_res, repel = TRUE)
				 
	# ## PCA plot, using TMAs for centroids			 
	# to_plot <- 
		# as.data.frame(pca_res$x[, 1:20]) |>
		# tibble::rownames_to_column() |>
		# dplyr::left_join(mappings, by = c("rowname" = "grp")) |>
		# dplyr::mutate(is_normal = snomedCode1 == "M-00100") 

	# a_plot <- 
		# to_plot |>
		# ggplot(aes(x = PC1, y = PC2, fill = is_normal, color = is_normal, label = tissueDescription2)) +
		# geom_point(alpha = 0.5, shape = 21) +
		# ggrepel::geom_text_repel(max.overlaps = 5)
	## --- Label the pareto front ---
	sky <- rPref::psel(to_plot, high(sum_eff) * high(sum_saf))
	# ggplot(to_plot, aes(x = sum_eff, y = sum_saf)) + geom_point(shape = 21) + geom_point(data = sky, size = 3) +  geom_step(data = sky, direction = "vh")
	
	a_plt <- 
		to_plot |>
		dplyr::mutate(chromosome_name = stringr::str_c("Chromosome", chromosome_name, sep = " ")) |>
		dplyr::mutate(pareto_optimal = SYMBOL %in% sky$SYMBOL) |>
		ggplot(aes(x = sum_eff, y = sum_saf, color = sum_opp, fill = sum_opp, label = SYMBOL, shape = pareto_optimal)) + 
		geom_point(alpha = 0.75) + 
		paletteer::scale_color_paletteer_c("grDevices::Mako") +
		paletteer::scale_fill_paletteer_c("grDevices::Mako") +
		ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		facet_wrap(vars(chromosome_name)) +
		labs(x = "Efficacy (sum weighted scores)", y = "Safety (sum weighted scores)", fill = "Opportunity (sum weighted scores)", color = "Opportunity (sum weighted scores)")

	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(a_plt)
}