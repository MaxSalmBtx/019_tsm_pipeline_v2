gene_selector <- function(p, h, ci) {
	## --- Merge requests ---
	ensgid_filter <- 
		dplyr::bind_rows(p, h) 
	## Filter to remove pre-clinical targets from precedent
	# By definition, anything in Ph.2 and above has a safety profile in humans
	ci_filter <- 
		ci |>
		dplyr::filter(phase %in% c("Preclinical", "Early Phase I", "1")) |>
		dplyr::pull(SYMBOL)
		
	##	Filter the input SYMBOL | ENSGID table(keeping anything in h)	
	ensgid_filter <- 
		ensgid_filter |>
		dplyr::mutate(remove_me = SYMBOL %in% ci_filter & !(SYMBOL %in% h$SYMBOL)) |>
		dplyr::filter(!remove_me) |>
		dplyr::select(!remove_me) |>
		dplyr::filter(grepl("ENSG", GENEID)) |>
		dplyr::distinct()
	return(ensgid_filter)
}


plot_hpa_quant <- function(lcms, tau, ebrt, ci, precedent, highlight) {

	## --- Scaffolding ---
	# tar_load(hpa_quant_f); lcms = hpa_quant_f; tar_load(ebrt_tb); ebrt = ebrt_tb; tar_load(tau_gene); tau = tau_gene; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids

	# --- 1. Load libraries ---
	library(ComplexHeatmap)

	## Prepare data -----------------------------------------------------------
	ensgid_filter <- gene_selector(p = precedent, h = highlight, ci = ci)
	
	## --- Gather data ---
	# N.B. This filter constrains the range of input data
	to_plot <-
		readr::read_tsv(lcms, comment = "#") |>
		dplyr::filter(`Gene ID` %in% ensgid_filter$GENEID | `Gene Name` %in% ensgid_filter$SYMBOL) |>
		dplyr::rename("SYMBOL" = "Gene Name") |>
		dplyr::select(!`Gene ID`) 

	## Add in missing genes
	missing_genes <- 
		setdiff(
			unique(ensgid_filter$SYMBOL),
			unique(to_plot$SYMBOL)
		)

	rows_to_add <- tibble::tibble(`SYMBOL` = missing_genes)
	to_plot <-
		dplyr::bind_rows(to_plot, rows_to_add)

	## --- Extract matrix ---
	m <- 
		to_plot |>
		dplyr::ungroup() |>
		dplyr::select(-`SYMBOL`) |>
		as.matrix() |> 
		log10() 
	rownames(m) <- to_plot$`SYMBOL`

	# Reorder matrix (ranking) -----------------------------------------------
	# Reorder genes by total staining intensity
	m <- m[order(rowSums(m, na.rm = TRUE)), ]
	# Reorder tissues by EBRT
	wahl_data <- 
		ebrt |>
		dplyr::mutate(EBRT_bicycle = ifelse(is.na(EBRT_bicycle), EBRT_limits_gy, EBRT_bicycle)) |>
		tidyr::separate_longer_delim(HPA, delim = "|")
	idx <- match(colnames(m), tolower(wahl_data$HPA))
	EBRT_limits_gy <-  wahl_data$EBRT_bicycle[idx]
	m <- m[, order(EBRT_limits_gy)]

	## --- Colours ------------------------------------------------------------
	BTX_COL <- get_btx_palette()
	tealrose_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::TealRose", direction = 1, n = 100))
	breaks_1 <- quantile(m, c(1:100/100), na.rm = TRUE)	
	tealrose_heatmap <- circlize::colorRamp2(breaks = breaks_1, colors = tealrose_heatmap)

	idx <- match(colnames(m), tolower(wahl_data$HPA))
	EBRT_limits_gy <-  wahl_data$EBRT_bicycle[idx]
	lbl_idx <- c(1:length(EBRT_limits_gy))
	column_ha <- 
		ComplexHeatmap::HeatmapAnnotation(
			EBRT_limits_gy = EBRT_limits_gy, 
			annotation_legend_param = list(EBRT_limits_gy = list(title = "External Beam Radiotherapy Limits (Gy)", direction = "horizontal")),
			col = 
				list(
					EBRT_limits_gy = circlize::colorRamp2(range(na.omit(EBRT_limits_gy)), c("#1C0D51FF", "#F1F1F3FF"))
				)
		)

	## --- Add row (target) annotations ---
	# Tau/mRNA rank/control?
	controls <- 
		rownames(m) %in% highlight$SYMBOL
	ravenclaw <- 
		as.character(paletteer::paletteer_c(palette = "harrypotter::ravenclaw2", direction = -1, n = 300))		
	breaks <- seq(0, round(1), length.out = length(ravenclaw))
	ravenclaw <- circlize::colorRamp2(breaks = breaks, colors = ravenclaw)		
	tau_mrna <- tau$tau_gtex[match(rownames(m), tau$gene_name)]
	row_ha <- 	
		ComplexHeatmap::rowAnnotation(
				controls = controls, 
				tau_mrna = tau_mrna,
				annotation_legend_param = 
					list(
						controls = list(title = "Target category", direction = "horizontal", nrow = 2),
						tau_mrna = list(title = "Tau", direction = "horizontal", nrow = 2)
					),					
				col = list(
					controls = c("TRUE" = BTX_COL$blue_d_out, "FALSE" = BTX_COL$gray_in),
					tau_mrna = ravenclaw
					)
			)

	## --- Heatmap ---	
	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = tealrose_heatmap,			
			cluster_columns = FALSE, 
			cluster_rows = FALSE,
			heatmap_legend_param = list(
				title = "Protein abundance (LC-MS/MS + iBAQ, parts per billion, log10 scale)",  
				direction = "horizontal"
			),
			na_col = "white",
			bottom_annotation = column_ha,
			right_annotation = row_ha,				
			row_gap = unit(5, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 12),
			column_names_rot = 45,
			column_names_gp = gpar(fontsize = 18, hjust = 1),
			rect_gp = gpar(col = "white", lwd = 1),			
			show_row_dend = FALSE,
			show_column_dend = FALSE,
			show_row_names = TRUE,
			show_column_names = TRUE
		)

	return(a_plt)	

}

get_hpa_weighted <- function(x, ebrt) {

	## --- Scaffolding ---
	# tar_load(hpa_quant_f); x = hpa_quant_f; tar_load(ebrt_tb); ebrt = ebrt_tb;

	## --- Dependencies ---
	library(ComplexHeatmap)

	## --- Gather data ---
	to_plot <-
		readr::read_tsv(x, comment = "#") |>
		dplyr::rename("ENSGID" = "Gene ID") |>
		dplyr::rename("SYMBOL" = "Gene Name") |>
		dplyr::select(!SYMBOL) |>
		tidyr::pivot_longer(cols = !ENSGID, names_to = "Sample", values_to = "abundance")
	## --- Sanity check ---
	#to_plot |> dplyr::group_by(SYMBOL) |> skimr::skim() 
	
	## --- Add EBRT ---
	wahl_data <- 
		ebrt |>
		dplyr::mutate(EBRT_bicycle = ifelse(is.na(EBRT_bicycle), EBRT_limits_gy, EBRT_bicycle)) |>
		tidyr::separate_longer_delim(HPAQ, delim = "|") |>
		dplyr::select(EBRT_bicycle, HPAQ) |>
		dplyr::distinct()
	to_plot <- 
		to_plot |>
		dplyr::left_join(wahl_data, by = c("Sample" = "HPAQ")) 
	## --- Remove two tissue: artery and testis (requested by TSM) ---
	to_plot <-
		to_plot |>
		dplyr::filter(!grepl("Artery|Testis", Sample, ignore.case = TRUE)) 
	
	## --- Get weighted mean of 1/EBRT ---
	top_ebrt <- max(to_plot$EBRT_bicycle, na.rm = TRUE)
	# Ranked by 1/EBRT; All unknowns get the best-case scenario
	to_plot <- 
		to_plot |>
		tidyr::replace_na(list(EBRT_bicycle = top_ebrt)) |>
		dplyr::mutate(w = 1/EBRT_bicycle) |>
		dplyr::group_by(ENSGID) |>
		dplyr::summarise(
			mu_w = weighted.mean(x = abundance, w = w, na.rm = TRUE)
		) |>
		dplyr::arrange(mu_w)
	
	return(to_plot)

}

plot_gtex_quant <- function(lcms, tau, ebrt, ci, precedent, highlight) {

	## --- Scaffolding ---
	# tar_load(gtex_quant_f); lcms = gtex_quant_f; tar_load(ebrt_tb); ebrt = ebrt_tb; tar_load(tau_gene); tau = tau_gene; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids


	## Prepare data -----------------------------------------------------------
	ensgid_filter <- gene_selector(p = precedent, h = highlight, ci = ci)

	# --- 1. Load libraries ---
	library(ComplexHeatmap)
	library(dplyr)

	## Prepare data -----------------------------------------------------------
	out <- 
		readxl::read_excel(lcms, sheet = "F protein normalized abundance", skip = 2)
	meta <-
		readxl::read_excel(lcms, sheet = "A experimental design")

	# Reorder/annotate data
	annot <- 
		meta |>
		dplyr::select(`GTEx ID`, `Sample`) |>
		dplyr::distinct(.keep_all = TRUE)

	to_plot <- 
		out |>
		dplyr::filter(gene.id %in% ensgid_filter$GENEID) |>
		dplyr::select(!gene.id.full) |>
		dplyr::mutate(across(where(is.character), ~na_if(., "NA"))) |>
		dplyr::mutate_at(vars(contains("GTEX-")), ~ (as.numeric(.))) |>
		tidyr::pivot_longer(!gene.id, names_to = "GTEx ID", values_to = "abundance") |>
		dplyr::filter(!grepl("reference", `GTEx ID`)) |>
		tidyr::separate(col = `GTEx ID`, into = c("GTEx ID", "replicate_id"), sep = "\\.\\.\\.") |>
		dplyr::left_join(annot, by = "GTEx ID") |>
		dplyr::rename("ENSGID" = "gene.id") |>
		# dplyr::relocate("SYMBOL") |>
		# dplyr::relocate("Sample", .after = "SYMBOL") |>
		dplyr::filter(!is.na(abundance)) |>
		# mean within individuals
		dplyr::group_by(`GTEx ID`, ENSGID) |>
		dplyr::summarise(abundance = mean(abundance, na.rm = TRUE)) |>
		dplyr::left_join(annot, by = "GTEx ID") |>
		# median across tissues
		dplyr::group_by(ENSGID, Sample) |>
		dplyr::summarise(abundance = median(abundance, na.rm = TRUE)) |>
		dplyr::left_join(ensgid_filter, by = c("ENSGID" = "GENEID")) |>
		dplyr::select(SYMBOL, Sample, abundance) |>
		tidyr::pivot_wider(names_from = Sample, values_from = abundance, values_fn = max) |>
		dplyr::ungroup() |>
		dplyr::select(!ENSGID) 

	## Add in missing genes
	missing_genes <- 
		setdiff(
			unique(ensgid_filter$SYMBOL),
			unique(to_plot$SYMBOL)
		)
	rows_to_add <- tibble::tibble(`SYMBOL` = missing_genes)
	to_plot <-
		dplyr::bind_rows(to_plot, rows_to_add)

	## --- Extract matrix ---
	m <- 
		to_plot |>
		dplyr::ungroup() |>
		dplyr::select(!SYMBOL) |>
		#dplyr::mutate(across(contains("GTEX"), as.numeric)) |>
		as.matrix() |>
		log2()
	rownames(m) <- to_plot$`SYMBOL`

	# Dealing with excessive missing data for samples?
	# idx <- apply(X = m, function(x) sum(is.na(x)), MARGIN = 2) / nrow(m)
	# m <- m[, idx <= 0.95]
	# missing_genes <- 
		# setdiff(unique(target_annot$SYMBOL), colnames(m))	
	
	# Reorder genes by total staining intensity
	m <- m[order(rowSums(m, na.rm = TRUE)), ]
	# Reorder tissues by EBRT
	wahl_data <- 
		ebrt |>
		dplyr::mutate(EBRT_bicycle = ifelse(is.na(EBRT_bicycle), EBRT_limits_gy, EBRT_bicycle)) |>
		tidyr::separate_longer_delim(GTEX, delim = "|")
	idx <- match(colnames(m), wahl_data$GTEX)
	EBRT_limits_gy <-  wahl_data$EBRT_bicycle[idx]
	m <- m[, order(EBRT_limits_gy)]

	## --- colours ---
	BTX_COL <- get_btx_palette()	
	tealrose_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::TealRose", direction = 1, n = 100))
	breaks_1 <- quantile(m, c(1:100/100), na.rm = TRUE)	
	tealrose_heatmap <- circlize::colorRamp2(breaks = breaks_1, colors = tealrose_heatmap)

	## --- Indication annotation ---
	idx <- match(colnames(m), wahl_data$GTEX)
	EBRT_limits_gy <- wahl_data$EBRT_bicycle[idx]

	col_ha <- 
		ComplexHeatmap::HeatmapAnnotation(
			EBRT_limits_gy = EBRT_limits_gy,
			annotation_legend_param = 
				list(
					EBRT_limits_gy = list(title = "External Beam Radiotherapy Limits (Gy)", direction = "horizontal")
				),	
			col = list(
				EBRT_limits_gy = circlize::colorRamp2(range(na.omit(EBRT_limits_gy)), c("#1C0D51FF", "#F1F1F3FF"))
				)
		)

	## --- Add row (target) annotations ---
	# Tau/mRNA rank/control?
	controls <- 
		rownames(m) %in% highlight$SYMBOL
	ravenclaw <- 
		as.character(paletteer::paletteer_c(palette = "harrypotter::ravenclaw2", direction = -1, n = 300))		
	breaks <- seq(0, round(1), length.out = length(ravenclaw))
	ravenclaw <- circlize::colorRamp2(breaks = breaks, colors = ravenclaw)		
	tau_mrna <- tau$tau_gtex[match(rownames(m), tau$gene_name)]
	row_ha <- 	
		ComplexHeatmap::rowAnnotation(
				controls = controls, 
				tau_mrna = tau_mrna,
				annotation_legend_param = 
					list(
						controls = list(title = "Target category", direction = "horizontal", nrow = 2),
						tau_mrna = list(title = "Tau", direction = "horizontal", nrow = 2)
					),					
				col = list(
					controls = c("TRUE" = BTX_COL$blue_d_out, "FALSE" = BTX_COL$gray_in),
					tau_mrna = ravenclaw
					)
			)

	## Heatmap ----------------------------------------------------------------
	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = tealrose_heatmap,			
			cluster_rows = FALSE,
			cluster_columns = FALSE,
			heatmap_legend_param = list(
				title = "Median protein abundance (LC-MS/MS + iBAQ, log2 scale)",  
				direction = "horizontal"
			),
			na_col = "white",
			#column_split = tissue_ids,
			# cluster_column_slices = TRUE, 
			bottom_annotation = col_ha,
			right_annotation = row_ha,			
			row_gap = unit(0.5, "mm"),
			column_gap = unit(0.5, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 12),
			column_names_rot = 45,
			column_names_gp = gpar(fontsize = 18, hjust = 1),
			#rect_gp = gpar(col = "white", lwd = 1),			
			show_row_dend = FALSE,
			show_column_dend = FALSE,
			show_row_names = TRUE,
			show_column_names = TRUE
		)

	return(a_plt = a_plt)	

}

#' Calculate Weighted Protein Abundance from GTEx Data
#'
#' @description
#' This function processes a GTEx protein quantification dataset to calculate a
#' single, weighted abundance score for each gene. The score is a weighted mean
#' of protein abundance across various tissues, where the weights are derived from
#' External Beam Radiotherapy (EBRT) tolerance values. The final score prioritizes
#' genes that are abundant in tissues with low EBRT values.
#'
#' @details
#' The function follows a multi-step process:
#' 1.  **Data Ingestion**: Reads protein abundance data and experimental metadata
#'     from two separate sheets within a specified Excel file (`x`).
#' 2.  **Data Transformation**:
#'     *   Filters the abundance data to retain only the genes specified in `y`.
#'     *   Converts the data from a wide format (one column per sample) to a long,
#'       tidy format.
#'     *   Cleans and aggregates the data by first averaging technical replicates
#'       and then taking the median across biological replicates to get a single
#'       abundance value per gene per tissue (`Sample`).
#' 3.  **EBRT Integration**:
#'     *   Processes the `ebrt` data to create a clean mapping between tissue names
#'       and their corresponding EBRT values.
#'     *   Joins these EBRT values onto the main abundance table.
#' 4.  **Data Filtering**: Explicitly removes "Artery" and "Testis" tissues from
#'     the analysis, as requested.
#' 5.  **Weighted Mean Calculation**:
#'     *   For each gene, it calculates a weighted mean of its abundance across
#'       all included tissues.
#'     *   The weight for each tissue is the **inverse** of its EBRT value
#'       (`weight = 1 / EBRT_bicycle`). This gives higher importance to abundance
#'       in tissues that are more sensitive to radiation (i.e., have lower
#'       EBRT tolerance values).
#'     *   Tissues without a specified EBRT value are assigned the maximum known
#'       EBRT value, effectively giving them the lowest weight.
#'
#' @param x A file path to an Excel file containing GTEx protein quantification data.
#'   This file must contain two sheets: "F protein normalized abundance" (for the
#'   data) and "A experimental design" (for the metadata).
#' @param y A data frame or tibble (`ensembl_ids`) used for gene annotation. It
#'   must contain a column `ENSGID` (Ensembl Gene IDs) and a column `SYMBOL`
#'   (Gene Symbols).
#' @param ebrt A data frame or tibble (`ebrt_tb`) that maps tissue names to their
#'   EBRT values. It must contain the columns `GTEX` (tissue names, which may be
#'   pipe-separated) and `EBRT_bicycle` (the numerical EBRT value).
#'
#' @return A tibble with two columns: `SYMBOL` (the gene symbol) and `mu_w` (the
#'   calculated weighted mean abundance). The table is sorted in ascending order by `mu_w`.
#'
#' @examples
#' \dontrun{
#' # Assuming you have the following data objects loaded:
#' # gtex_protein_file: Path to the GTEx protein quantification Excel file.
#' # ensembl_ids: A data frame mapping Ensembl IDs to gene symbols.
#' # ebrt_data: A data frame with tissue-to-EBRT mappings.
#'
#' weighted_abundance_scores <- get_gtex_weighted(
#'   x = gtex_protein_file,
#'   y = ensembl_ids,
#'   ebrt = ebrt_data
#' )
#'
#' # View the genes with the lowest weighted abundance scores
#' head(weighted_abundance_scores)
#' }
#' @export
get_gtex_weighted <- function(x, ebrt) {

	## --- Scaffolding ---
	# tar_load(gtex_quant_f); x = gtex_quant_f; tar_load(ebrt_tb); ebrt = ebrt_tb

	## --- Dependencies ---
	library(dplyr)

	## --- Prepare data ---
	out <- 
		readxl::read_excel(x, sheet = "F protein normalized abundance", skip = 2)
	meta <-
		readxl::read_excel(x, sheet = "A experimental design")
	## --- Reorder/annotate data ---
	annot <- 
		meta |>
		dplyr::select(`GTEx ID`, `Sample`) |>
		dplyr::distinct(.keep_all = TRUE)
	to_plot <- 
		out |>
		#dplyr::filter(gene.id %in% y$GENEID) |>
		dplyr::select(!gene.id.full) |>
		dplyr::mutate(across(where(is.character), ~na_if(., "NA"))) |>
		dplyr::mutate_at(vars(contains("GTEX-")), ~ (as.numeric(.))) |>
		tidyr::pivot_longer(!gene.id, names_to = "GTEx ID", values_to = "abundance") |>
		dplyr::filter(!grepl("reference", `GTEx ID`)) |>
		tidyr::separate(col = `GTEx ID`, into = c("GTEx ID", "replicate_id"), sep = "\\.\\.\\.") |>
		dplyr::left_join(annot, by = "GTEx ID") |>
		dplyr::rename("ENSGID" = "gene.id") |>
		dplyr::filter(!is.na(abundance)) |>
		dplyr::group_by(`GTEx ID`, ENSGID) |>
		dplyr::summarise(abundance = mean(abundance, na.rm = TRUE)) |>
		dplyr::left_join(annot, by = "GTEx ID") |>
		dplyr::group_by(ENSGID, Sample) |>
		dplyr::summarise(abundance = median(abundance, na.rm = TRUE)) |>
		dplyr::select(ENSGID, Sample, abundance) 
	## --- Add EBRT ---
	wahl_data <- 
		ebrt |>
		dplyr::mutate(EBRT_bicycle = ifelse(is.na(EBRT_bicycle), EBRT_limits_gy, EBRT_bicycle)) |>
		tidyr::separate_longer_delim(GTEX, delim = "|") |>
		dplyr::select(EBRT_bicycle, GTEX)
	to_plot <- 
		to_plot |>
		dplyr::left_join(wahl_data, by = c("Sample" = "GTEX")) 
	## --- Remove two tissue: artery and testis (requested by TSM) ---
	to_plot <-
		to_plot |>
		dplyr::filter(!grepl("Artery|Testis", Sample)) 
	
	## --- Get weighted mean of 1/EBRT ---
	top_ebrt <- max(to_plot$EBRT_bicycle, na.rm = TRUE)
	# Ranked by 1/EBRT; All unknowns get the best-case scenario
	to_plot <- 
		to_plot |>
		tidyr::replace_na(list(EBRT_bicycle = top_ebrt)) |>
		dplyr::mutate(w = 1/EBRT_bicycle) |>
		dplyr::group_by(ENSGID) |>
		dplyr::summarise(
			mu_w = weighted.mean(x = abundance, w = w, na.rm = TRUE)
		) |>
		dplyr::arrange(mu_w)
		
	return(to_plot)
}




get_ihc_weighted <- function(x, ebrt) {

	## --- Scaffolding ---
	# tar_load(normal_ihc_data); x = normal_ihc_data; tar_load(ebrt_tb); ebrt = ebrt_tb

	## --- Dependencies ---
	library(dplyr)

	## --- Prepare data ---
	to_plot <-
		x |>
			dplyr::filter(Tissue != "N/A") |>
			dplyr::mutate(Level = factor(Level, levels = c("Not detected", "Low", "Medium", "High"))) |>
			dplyr::group_by(`Gene`, Level) |> 
			dplyr::count(`Tissue`) |> 
			dplyr::select(-n) |>
			dplyr::ungroup() |>
			dplyr::group_by(`Gene`, `Tissue`) |>
			dplyr::slice_max(n = 1, order_by = Level) |>
			dplyr::mutate(Level = as.numeric(Level)) |>
			dplyr::rename("GENEID" = "Gene")

	# Gather weights ----------------------------------------------------------
	wahl_data <- 
		ebrt |>
		dplyr::mutate(EBRT_bicycle = ifelse(is.na(EBRT_bicycle), EBRT_limits_gy, EBRT_bicycle)) |>
		tidyr::separate_longer_delim(HPA, delim = "|") |>
		dplyr::select(EBRT_bicycle, HPA)
	to_plot <- 
		to_plot |>
		dplyr::left_join(wahl_data, by = c("Tissue" = "HPA")) 
	## --- Remove two tissue: artery and testis (requested by TSM) ---
	to_plot <-
		to_plot |>
		dplyr::filter(!grepl("Artery|Testis", Tissue, ignore.case = TRUE)) 
	
	## --- Get weighted mean of 1/EBRT ---
	top_ebrt <- max(to_plot$EBRT_bicycle, na.rm = TRUE)
	# Ranked by 1/EBRT; All unknowns get the best-case scenario
	to_plot <- 
		to_plot |>
		tidyr::replace_na(list(EBRT_bicycle = top_ebrt)) |>
		dplyr::mutate(w = 1/EBRT_bicycle) |>
		dplyr::group_by(GENEID) |>
		dplyr::summarise(
			mu_w = weighted.mean(x = Level, w = w, na.rm = TRUE)
		) |>
		dplyr::arrange(mu_w)
	
	return(to_plot)

}



plot_healthy_prot_ranks <- function(ihc, hpa, gtex, w_mrna, ci, precedent, highlight) {

	## --- Scaffolding ---
	# tar_load(w_ihc); ihc = w_ihc; tar_load(w_hpa); hpa = w_hpa; tar_load(w_gtex); gtex = w_gtex; tar_load(hpa_gtex_plt); w_mrna = hpa_gtex_plt$weighted_mu; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids

	## --- Dependencies ---
	library(ggplot2)
	library(scales)
	library(EnsDb.Hsapiens.v86)
	## --- Prepare data ---
	to_plot <- 
		dplyr::full_join(gtex, hpa, by = "ENSGID", suffix = c(".gtex", ".hpa")) |>
		dplyr::full_join(ihc, by = c("ENSGID" = "GENEID")) |>
		tidyr::replace_na(list(mu_w.gtex = 1, mu_w.hpa = 1, mu_w.mrna = 1)) 
	tmp <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = to_plot$ENSGID, 
			keytype = "GENEID", 
			columns = c("SYMBOL", "GENEID")
		) |>
		dplyr::distinct()	
	to_plot <-
		to_plot |>
		dplyr::left_join(tmp, by = c("ENSGID" = "GENEID")) |>
		dplyr::full_join(w_mrna, by = c("SYMBOL" = "Gene name"), suffix = c(".ihc", ".mrna")) 
		
	precedented_targets <- 
		to_plot |>
		dplyr::filter(ENSGID %in% precedent$GENEID) |>
		dplyr::left_join(ci[, c("SYMBOL", "phase")], by = "SYMBOL") |>
		dplyr::mutate(lbl = ifelse(phase %in% c("3", "4"), SYMBOL, "")) |>
		tidyr::drop_na()
		
	focus_grp <-
		to_plot |>
		dplyr::filter(ENSGID %in% highlight$GENEID) |>
		dplyr::mutate(lbl = SYMBOL)
	
	## --- Plot data ---
	msg <- glue::glue("Data: GTEx (32 tissues, 14 individuals); HPA (29 tissues, single sample).")
	btx_cols <- get_btx_palette()
	a_plt <-
		to_plot |>
		ggplot(aes(x = mu_w.gtex, y = mu_w.hpa)) +
		geom_vline(xintercept = 5, lty = 2, btx_cols$gray_in) +
		geom_hline(yintercept = 5, lty = 2, btx_cols$gray_in) +
		ggpubr::stat_cor(
			method = "spearman", 
			cor.coef.name = "rho") +
		scale_x_continuous(
			trans = 'log10',
            breaks = scales::trans_breaks('log10', function(x) 10^x),
            labels = scales::trans_format('log10', math_format(10^.x))) +
		scale_y_continuous(
			trans = 'log10',
            breaks = scales::trans_breaks('log10', function(x) 10^x),
            labels = scales::trans_format('log10', math_format(10^.x))) +
		## Global landscape
		geom_density_2d(color = btx_cols$gray_in) + 
		## Precedented landmarks
		geom_point(data = precedented_targets, aes(x = mu_w.gtex, y = mu_w.hpa, fill = phase, col = phase), shape = 21, alpha = 0.75, size = 2.0) +
		ggrepel::geom_text_repel(data = precedented_targets, aes(label = lbl), size = 3.5, max.overlaps = Inf) +
		## Query targets
		geom_point(data = focus_grp, aes(x = mu_w.gtex, y = mu_w.hpa), fill = "#4527A0FF", color = "#4527A0FF", shape = 23, alpha = 0.75, size = 3.0) +
		ggrepel::geom_text_repel(data = focus_grp, aes(label = lbl), size = 3.5, max.overlaps = Inf) +
		## Aesthetics
		paletteer::scale_color_paletteer_d("ggsci::teal_material") +
		paletteer::scale_fill_paletteer_d("ggsci::teal_material") +
		labs(
			x = "GTEx protein expression (weighted mean)", 
			y = "HPA protein expression (weighted mean)", 
			caption = stringr::str_wrap(msg, 80))

	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(a_plt)

}





#' Calculate the Weighted Tau (τ_w2) Specificity Metric
#'
#' This function calculates the "Weighted Average of Deviations" (τ_w2) tissue
#' specificity score for each gene in a long-format expression dataset.
#'
#' @param expression_data A data frame or tibble in long format with columns for
#'   gene identifiers, tissue names, and expression values.
#' @param gene_col The unquoted name of the column containing gene identifiers.
#' @param tissue_col The unquoted name of the column containing tissue names.
#' @param expression_col The unquoted name of the column containing expression values.
#' @param weights_df A data frame or tibble containing two columns: one for tissue
#'   names and one for their corresponding weights. The tissue names must match
#'   those in `expression_data`.
#' @param weights_tissue_col The unquoted name of the tissue column in `weights_df`.
#' @param weights_value_col The unquoted name of the weight value column in `weights_df`.
#'
#' @return A tibble with two columns: the gene identifier column and `tau_w2`,
#'   containing the calculated weighted Tau score for each gene.
#'
#' @examples
#' # 1. Create sample expression data
#' sample_expression <- tibble(
#'   gene = rep(c("GeneA", "GeneB", "GeneC"), each = 4),
#'   tissue = rep(c("Liver", "Brain", "Heart", "Lung"), 3),
#'   tpm = c(
#'     100, 5, 10, 2,    # GeneA: Liver specific
#'     50, 50, 50, 50,   # GeneB: Housekeeping
#'     1, 100, 1, 100    # GeneC: Brain and Lung specific
#'   )
#' )
#'
#' # 2. Create a weighting scheme
#' # Let's heavily penalize any expression in Heart (a critical off-target tissue)
#' # and reward expression in Liver (our target tissue).
#' tissue_weights <- tibble(
#'   tissue_name = c("Liver", "Brain", "Heart", "Lung"),
#'   weight = c(0.6, 0.1, 0.2, 0.1) # Weights must sum to 1
#' )
#'
#' # 3. Calculate the τ_w2 scores
#' weighted_tau_scores <- calculate_tau_w2(
#'   expression_data = sample_expression,
#'   gene_col = gene,
#'   tissue_col = tissue,
#'   expression_col = tpm,
#'   weights_df = tissue_weights,
#'   weights_tissue_col = tissue_name,
#'   weights_value_col = weight
#' )
#'
#' # 4. Print the results
#' print(weighted_tau_scores)
#'
calculate_tau_w2 <- function(expression_data,
                             gene_col,
                             tissue_col,
                             expression_col,
                             weights_df,
                             weights_tissue_col,
                             weights_value_col) {

  # --- 1. Input Validation ---
  
  # Check if weights sum to 1 (allowing for floating point tolerance)
  if (!near(sum(weights_df %>% pull({{ weights_value_col }})), 1)) {
    stop("The sum of the weights in `weights_df` must be equal to 1.")
  }
  
  # --- 2. Data Preparation ---
  
  # Rename weight columns for a clean join
  weights_prepared <- weights_df %>%
    rename(
      "{{ tissue_col }}" := {{ weights_tissue_col }},
      .weight_val = {{ weights_value_col }}
    )
  
  # Join the expression data with the weights
  data_with_weights <- expression_data %>%
    left_join(weights_prepared, by = as.character(substitute(tissue_col)))
  
  # Check if any tissues were left without a weight
  if (any(is.na(data_with_weights$.weight_val))) {
    stop("One or more tissues in `expression_data` do not have a corresponding weight in `weights_df`.")
  }
  
  # --- 3. Calculation using dplyr ---
  
  result <- data_with_weights %>%
    # Group data by each gene to perform calculations per gene
    group_by({{ gene_col }}) %>%
    
    # Use a single summarize step for efficiency
    summarise(
      # Calculate the weighted sum of normalized expression values
      # This is the Σ(wᵢ * x̂ᵢ) part of the simplified formula
      weighted_sum_of_normalized_expr = {
        # Get the expression values and weights for the current gene group
        current_expr <- {{ expression_col }}
        current_weights <- .weight_val
        
        # Find the maximum expression for the current gene
        max_expr <- max(current_expr, na.rm = TRUE)
        
        # Handle the case where max expression is 0 to avoid division by zero
        if (max_expr == 0) {
          0 # If all expression is 0, the sum is 0
        } else {
          # Normalize expression: x̂ᵢ = xᵢ / x_max
          normalized_expr <- current_expr / max_expr
          # Calculate the weighted sum: Σ(wᵢ * x̂ᵢ)
          sum(current_weights * normalized_expr, na.rm = TRUE)
        }
      },
      # The .groups = "drop" argument removes the grouping after summarising
      .groups = "drop"
    ) %>%
    
    # Calculate the final τ_w2 score using the simplified formula: 1 - Σ(wᵢ * x̂ᵢ)
    mutate(
      tau_w2 = 1 - weighted_sum_of_normalized_expr
    ) %>%
    
    # Select only the gene and the final score columns
    select({{ gene_col }}, tau_w2)
    
  return(result)
}

