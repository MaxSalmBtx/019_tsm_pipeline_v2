#' Generate Plasma Membrane and Extracellular Compartment Heatmaps
#'
#' @description
#' This function takes a character vector of gene symbols and generates a set of
#' complex heatmaps to visualize the confidence of protein localization to various
#' subcellular compartments. It integrates data from multiple sources, including
#' the COMPARTMENTS database, the Human Protein Atlas (HPA), and surfaceome
#' prediction datasets (SURFY and CSPA).
#'
#' The function produces two primary heatmaps:
#' 1. A heatmap focused specifically on plasma membrane and cell surface-related compartments.
#' 2. A heatmap for all other subcellular compartments.
#'
#' It also returns a table ranking the input genes based on their predicted
#' surface localization scores.
#'
#' @param gene_ids A character vector of official HUGO gene symbols for which to
#'   generate the heatmaps.
#'
#' @return A list containing three elements:
#'   \item{`pm`}{A `Heatmap` object from the `ComplexHeatmap` package, displaying
#'   confidence scores for localization to plasma membrane-related compartments.
#'   This heatmap includes top annotations from HPA, CSPA, and SURFY.}
#'   \item{`ranking_tb`}{A `tibble` ranking the input genes based on a combination
#'   of the "Plasma membrane" compartment confidence score and the SURFY machine
#'   learning score.}
#'   \item{`ec`}{A `Heatmap` object displaying confidence scores for localization
#'   to other (non-plasma membrane) subcellular compartments.}
#'
#' @import ComplexHeatmap, dplyr, AnnotationDbi, org.Hs.eg.db, EnsDb.Hsapiens.v86, readr, tidyr, readxl, circlize, tibble
#' @export
#'
#' @examples
#' \dontrun{
#'   # Example with a small set of gene symbols
#'   my_genes <- c("EGFR", "CD44", "MET", "GAPDH", "ACTB")
#'   heatmap_data <- plot_pm_hm(gene_ids = my_genes)
#'
#'   # To draw the plasma membrane heatmap
#'   draw(heatmap_data$pm)
#'
#'   # To view the ranking table
#'   print(heatmap_data$ranking_tb)
#' }
plot_pm_hm <- function(ci, precedent, highlight, uniprot, gesp, dc) {

	## --- Scaffolding ---
	# tar_load(gesp_score); gesp = gesp_score; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids; tar_load(params); dc = params$data_commons; tar_load(all_uniprot); uniprot = all_uniprot

	## --- Dependencies ---
	library(ComplexHeatmap)
	library(dplyr)
	library(AnnotationDbi)
	library(org.Hs.eg.db)	
	library(EnsDb.Hsapiens.v86)

	## Prepare data -----------------------------------------------------------
	ensgid_filter <- gene_selector(p = precedent, h = highlight, ci = ci)
	
	## --- Add in COMPARTMENTS data ---
	enspids <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = ensgid_filter$GENEID, 
			keytype = "GENEID", 
			columns = c("PROTEINID", "GENEID")
		) |>
		dplyr::distinct() |>
		tidyr::drop_na()	
			
	compartments_tb <-
		file.path(dc, "compartments/human_compartment_knowledge_full.tsv") |>
		readr::read_tsv(col_names = FALSE) |>
		dplyr::filter(X1 %in% enspids$PROTEINID) 
	colnames(compartments_tb) <- c("ENSPID", "SYMBOL", "GO", "name", "source", "evidence", "confidence")	

	## --- Add in HPA membranome ---
	hpa_location <-
		readr::read_tsv(file.path(dc, "compartments/protein_class_predicted_hpa.tsv")) |>
		dplyr::mutate(pm = grepl("plasma membrane", `Subcellular location`, ignore.case = TRUE)) |>
		dplyr::select(Gene, pm) |>
		dplyr::rename("SYMBOL" = "Gene")

	## --- Add in Weferes et al ---
	# A comprehensive benchmark of sequence-based subcellular localization predictors for human proteins | Nature Methods https://www.nature.com/articles/s41592-026-03142-6#data-availability
	# Overkill at this point
	
	## --- Add in PUPS ---
	# PUPS, offer a more faithful representation, modeling protein localization as a distribution over cellular compartments rather than a set of discrete labels.

	## --- Add in UniTmp ---
	## Check with benchmark above


	# Add predicted surfaceome annotations
	# surfy <-
		# surfaceome::surfy_gene |>
		# dplyr::select(`Ensembl gene`, `GENE`, `UniProt gene`, `UniProt name`, `UniProt accession`,  `UniProt subcellular`, `Surfaceome Label`, `Surfaceome Label Source`, `MachineLearning score`, `CSPA category`)
	# cspa <-
		# surfaceome::cspa_gene |>
		# dplyr::select(`GENE`, `ENTREZ gene symbol`, `ENTREZ_gene_ID`, `UniProt Cell surface`, `CSPA category`) # not necessary, found in the above
	filepath <- file.path(dc, "compartments/pnas.1808790115.sd01.xls")
	sheet_names <- c("11.3_SURFYscores_all", "11.7_Surfaceome")
	surfaceome_ls <- 
		lapply(X = sheet_names, FUN = function(x) readxl::read_excel(filepath, sheet = x, skip = 1)) 
	surfy <-	
		surfaceome_ls[[1]] |>
		dplyr::select(`UniProt gene`, `UniProt name`, `UniProt accession`,  `Surfaceome Label`, `Surfaceome Label Source`, `MachineLearning score`, `CSPA category`)

	## --- Add GESP ---
	# The Cancer Surfaceome Atlas integrates genomic, functional and drug response data to identify actionable targets - https://pmc.ncbi.nlm.nih.gov/articles/PMC9940627/#S1
	gesp_annot <-
		gesp |> 
		dplyr::filter(`ENSEMBL Gene ID` %in% ensgid_filter$GENEID) |>
		dplyr::select(`HGNC Symbol`, `ENSEMBL Gene ID`, `Core GESP Score`, `Final GESP Score`) |>
		dplyr::mutate(`Final GESP Score` = as.numeric(`Final GESP Score`))

	## --- Add in UniProt GO annotations for subcellular location ---
	# TODO

	## --- Add in UniProt annotations ---
	lambda <- function(a_string, dictionary = c("plasma membrane", "Cell membrane", "Cell junction", "Secreted", "Membrane")) {
		tmp <- 
			stringr::str_extract_all(
				string = tolower(a_string), 
				pattern = paste(tolower(dictionary), collapse = "|"), 
				simplify = TRUE
			) |>
			sort() |>
			unique() |>
			stringr::str_c(collapse = "|")
		return(tmp)
	}

	uniprot_annot <- 
		uniprot |>
		dplyr::rowwise() |>
		dplyr::mutate(ext = lambda(a_string = `Subcellular.location..CC.`)) |>
		dplyr::select(SYMBOL, Transmembrane_count, total_ecd_length, ext) |>
		distinct() |>
		#tidyr::drop_na() |>
		tidyr::separate_rows(ext, sep = "\\|") |>
		dplyr::filter(ext != "") |>
		dplyr::mutate(present = TRUE) |>
		tidyr::pivot_wider(id_cols = SYMBOL:total_ecd_length, names_from = ext, values_from = present, values_fill = FALSE)

	## --- Gather data ---
	to_plot <-
		compartments_tb |>
		dplyr::select(SYMBOL, name, confidence) |>
		dplyr::distinct() |>
		tidyr::drop_na(confidence) |>
		dplyr::group_by(SYMBOL, name) |>
		dplyr::slice_max(n = 1, order_by = confidence) |> 
		tidyr::pivot_wider(names_from = name, values_from = confidence)
	
	## --- Extract matrix ---
	m <- 
		to_plot |>
		dplyr::ungroup() |>
		dplyr::select(any_of(unique(compartments_tb$name))) |>
		as.matrix()
	rownames(m) <- to_plot$SYMBOL 	
	m <- t(m)
	
	# Remove mostly NA subcellular locations  (except plasma membrane)
	idx <- apply(X = m, FUN = function(x) sum(is.na(x))/length(x) <= 0.75, MARGIN = 1)
	idx2 <- grepl("plasma", rownames(m), ignore.case = TRUE)
	m <- m[idx | idx2, ]
	m[is.na(m)] <- 0
	
	## Subset matrices
	idx <- grepl("plasma|^cell ", rownames(m), ignore.case = TRUE)
	m_pm <- m[idx, ]
	m_ec <- m[!idx, ]
	## BTX palette
	BTX_COL <- get_btx_palette()

	## Top target annotation
	grps_gesp <- gesp_annot$`Final GESP Score`[match(colnames(m), gesp_annot$`HGNC Symbol`)]
	grps_hpa <- hpa_location$pm[match(colnames(m), hpa_location$SYMBOL)]
	grps_surfy <- surfy$`MachineLearning score`[match(colnames(m), surfy$`UniProt gene`)]
	grps_cspa <- surfy$`CSPA category`[match(colnames(m), surfy$`UniProt gene`)]

	top_annotations <- 
		ComplexHeatmap::HeatmapAnnotation(
			GESP = grps_gesp,
			HPA = grps_hpa, 
			CSPA = grps_cspa,
			SURFY = grps_surfy,
			annotation_name_side = "left",
			gp = gpar(col = BTX_COL$gray_out),
			annotation_legend_param = 
				list(
					GESP = list(title = "Cancer Surfaceome Atlas annotation (Final GESP score)", direction = "horizontal", nrow = 1),
					HPA = list(title = "Human Protein Atlas annotation", direction = "horizontal", nrow = 1),
					CSPA = list(title = "Mass-spectrometry derived Cell Surface Protein Atlas (CSPA)", direction = "horizontal", nrow = 1),
					SURFY = list(title = "In silico derived surfaceome (SURFY score)", direction = "horizontal", nrow = 1)
				),
			col = list(
				GESP = circlize::colorRamp2(
					c(0, 8, 16, 25), 
					rev(as.character(paletteer::paletteer_d("rcartocolor::TealRose"))[1:4])
				),
				HPA = c("TRUE" = BTX_COL$pink_in, "FALSE" = BTX_COL$gray_in),
				SURFY = circlize::colorRamp2(c(0, 0.5, 1), c("#743700FF", "#F1F1F3FF", "#1C0D51FF"))
			)
		)

	## --- Bottom row annotation (UniProt) ---
	uniprot_sub <- 
		uniprot_annot |> 
		dplyr::filter(SYMBOL %in% colnames(m)) |>
		dplyr::mutate(total_ecd_length = ifelse(total_ecd_length == 0, NA, total_ecd_length))
	idx <- match(colnames(m), uniprot_sub$SYMBOL)
	
	bottom_annotations <- 
		ComplexHeatmap::HeatmapAnnotation(
			transmembrane_count = uniprot_sub$Transmembrane_count[idx],
			total_ecd_length = uniprot_sub$total_ecd_length[idx],
			cell_membrane = uniprot_sub$`cell membrane`[idx],
			cell_junction = uniprot_sub$`cell junction`[idx],
			secreted = uniprot_sub$`secreted`[idx],
			annotation_name_side = "left",
			gp = gpar(col = BTX_COL$gray_out),
			annotation_legend_param = 
				list(
					transmembrane_count = list(title = "Transmembrane count", direction = "horizontal", nrow = 1),
					total_ecd_length = list(title = "Total ECD length", direction = "horizontal", nrow = 1),
					cell_membrane = list(title = "UniProt: plasma membrane", direction = "horizontal", nrow = 1),
					cell_junction = list(title = "UniProt: cell junction", direction = "horizontal", nrow = 1),
					secreted = list(title = "UniProt: secreted", direction = "horizontal", nrow = 1)
				),
			col = list(
				cell_membrane = c("TRUE" = BTX_COL$pink_in, "FALSE" = BTX_COL$gray_in),
				cell_junction = c("TRUE" = BTX_COL$pink_in, "FALSE" = BTX_COL$gray_in),
				secreted = c("TRUE" = BTX_COL$pink_in, "FALSE" = BTX_COL$gray_in),
				transmembrane_count = circlize::colorRamp2(
					breaks = range(uniprot_sub$Transmembrane_count, na.rm = TRUE),
					colors = c(BTX_COL$blue_l_in, BTX_COL$blue_l_out)
				),
				total_ecd_length = circlize::colorRamp2(
					breaks = range(uniprot_sub$total_ecd_length, na.rm = TRUE),
					colors = c(BTX_COL$green_in, BTX_COL$green_out)
				)
			)
		)

	# Select targets to label (avoid overplotting)
	# idx <- grepl("positive_control|portfolio", grps_col2) 
	# colnames(m_pm)[!idx] <- ""

	# Seperate out plasma membrane annotations
	pm_plt <-
		ComplexHeatmap::Heatmap(
			m_pm, 
			col = circlize::colorRamp2(c(0, 3, 5), c(BTX_COL$gray_in, "#EEE8C8FF", "#009593FF")),
			# clustering_distance_rows = "kendall", # too slow, no point
			column_order = order(colSums(m_pm)),
			name = "Confidence",
			heatmap_legend_param = list(
				title = "Confidence", at = c(0, 3, 5), 
				labels = c("0", "3", "5"), direction = "horizontal"
			),
			na_col = "black",
			top_annotation = top_annotations, 
			bottom_annotation = bottom_annotations,
			row_gap = unit(5, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 18),
			row_names_max_width = unit(20, "cm"), 			
			column_names_rot = 45,
			column_names_gp = gpar(fontsize = 18, hjust = 1),
			show_row_names = TRUE,
			show_column_names = TRUE
		)

	ec_plt <-
		ComplexHeatmap::Heatmap(
			m_ec, 
			col = circlize::colorRamp2(c(0, 3, 5), c("#D35C79FF", "#EEE8C8FF", "#009593FF")),
			# clustering_distance_rows = "spearman",
			# clustering_distance_columns = "spearman",
			column_split = 3,
			name = "Confidence (0-5)",
			na_col = "black",
			# bottom_annotation = column_ha, 
			# row_split =  grepl("plasma|^cell ", rownames(m), ignore.case = TRUE),
			row_gap = unit(5, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 12),
			column_names_gp = gpar(fontsize = 8),
			show_row_names = TRUE,
			show_column_names = TRUE
		)

	# Extract matrix for ranking (later): SURFY + plasma membrane compartments score
	ranking_tb <-
		tibble::tibble(
			SYMBOL = colnames(m),
			compartments = m["Plasma membrane", ],
			surfy = surfy$`MachineLearning score`[match(colnames(m), surfy$`UniProt gene`)]
		) |>
		dplyr::arrange(desc(surfy))
		
	out <-
		list(
			pm = pm_plt,
			ranking_tb = ranking_tb,
			ec = ec_plt
		)

	return(out)
}





