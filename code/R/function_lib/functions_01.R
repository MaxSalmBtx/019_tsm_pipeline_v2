
get_btx_palette <- function() {
	BTX_COL <-
		list(
			blue_d_in = c(189, 197, 255),
			blue_d_out = c(0, 62, 193),
			blue_l_in = c(179, 223, 255),
			blue_l_out = c(0, 151, 229),
			green_in = c(195, 249, 195),
			green_out = c(0, 169, 0),
			pink_in = c(254, 195, 252),
			pink_out = c(184, 56, 180),
			purple_in = c(212, 178, 255),
			purple_out = c(151, 73, 254),
			gray_in = c(214, 214, 214),
			gray_out = c(0, 0, 0)	
		)
	tmp <- rep(NA, length(BTX_COL))	
	for (i in 1:length(BTX_COL)) {
	  tmp[i] <- 
		rgb(
			red = (BTX_COL[[i]][1]), 
			green = (BTX_COL[[i]][2]), 
			blue = (BTX_COL[[i]][3]),
			maxColorValue = 255
		)
	}
	names(tmp) <- names(BTX_COL)
	BTX_COL <- as.list(tmp)	
	return(BTX_COL)

}

get_palette <- function(annot, max_val = NULL) {
	#paletteer::palettes_d_names |> dplyr::filter(length == length(phase_cols) & type == "sequential") |> View()

	## Target Type --------------------------------------------------------
	BTX_COL <- get_btx_palette()
	color_type <-
		c(
			"amplicon" = BTX_COL$green_out,             
			"portfolio" = BTX_COL$blue_d_in,             
			"positive_control_adc" = BTX_COL$blue_d_out, 
			"positive_control_radio" = BTX_COL$blue_l_out,
			"additional_targets" = BTX_COL$pink_out 
		)
	## Target Phase -------------------------------------------------------
	color_phase <- levels(annot$`Highest Phase of Development`)
	color_phase <- paletteer::paletteer_d("MoMAColors::Ernst", n = length(color_phase))
	names(color_phase) <- levels(annot$`Highest Phase of Development`)
	## Target Level -------------------------------------------------------
	if (!is.null(max_val)) {
		hokusai_heatmap <- as.character(paletteer::paletteer_d("MetBrewer::Hokusai3"))		
		breaks <- seq(0, round(max_val), length.out = length(hokusai_heatmap))
		hokusai_heatmap <- circlize::colorRamp2(breaks = breaks, colors = hokusai_heatmap)		
		
		tealrose_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::TealRose", direction = -1, n = 300))
		breaks_1 <- seq(0, round(max_val), length.out = length(tealrose_heatmap))
		tealrose_heatmap <- circlize::colorRamp2(breaks = breaks_1, colors = tealrose_heatmap)

		# grDevices::Blues 3
		# grDevices::Purples 2
		# grDevices::Purple-Blue
		purple_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::Purples 3", direction = -1, n = 300))		
		breaks <- seq(0, round(max_val), length.out = length(purple_heatmap))
		purple_heatmap <- circlize::colorRamp2(breaks = breaks, colors = purple_heatmap)				
	}else{
		hokusai_heatmap = NULL
		tealrose_heatmap = NULL
		purple_heatmap = NULL
	}
	## Amplicon incidence
	amp_cols <-	circlize::colorRamp2(breaks = c(0, 100), colors = c(BTX_COL$gray_in, BTX_COL$gray_out))

	return(list(color_type = color_type, color_phase = color_phase, hokusai_heatmap = hokusai_heatmap, tealrose_heatmap = tealrose_heatmap, purple_heatmap = purple_heatmap, amp_cols = amp_cols))	
}
	
write_heatmap <- function(x, file_out) {
	svglite::svglite(file_out, width = 32.47, height = 13.1)
	ComplexHeatmap::draw(
		x, 
		heatmap_legend_side = "top", 
		annotation_legend_side = "top"
	)
	invisible(dev.off())
	return(file_out)
}

write_svg <- function(x, file_out, w = 32.47, h = 13.1) {
	svglite::svglite(file_out, width = w, height = h)
	plot(x)
	invisible(dev.off())
	return(file_out)
}

write_xls <- function(x, file_out) {
	readr::write_tsv(x, file_out)
	return(file_out)
}

get_target_list <- function(filepath) {
	out <- 
		readxl::read_excel(filepath) |>
		#dplyr::filter(Status != "3-Reserved (AMP)") |>
		tidyr::separate_rows(ENSGID, sep = ";")
	return(out)
}

get_crick_list <- function(filepath) {
	out <- 
		readxl::read_excel(filepath) |>
		#dplyr::filter(Status != "3-Reserved (AMP)") |>
		tidyr::separate_rows(ENSGID, sep = ";")
	return(out)
}


get_pons_list <- function(filepath) {

	filepath = "../../input/literature/cancers-15-01636-s001/Table S3.xlsx"

	out <- 
		readxl::read_excel(filepath) |>
		dplyr::filter(grepl("Membrane", location, ignore.case = TRUE))

	tmp <- 
		prepare_ensembl_ids(iconv(out$`gene dependency`, "UTF-8", "ASCII", sub = "")) |>
		dplyr::distinct() |>
		dplyr::filter(grepl("ENSG", GENEID))
	out <- 
		out |>
		dplyr::rename("SYMBOL" = "gene dependency") |>
		dplyr::left_join(tmp, by = "SYMBOL")
		
	return(out)
}

merge_tb <- function(x, y, lin, pons, beacon, gb, tissue) {
	# tar_load(bcy_tg_tb); x = bcy_tg_tb; tar_load(crick_tg_tb); y = crick_tg_tb; tar_load(lin_tg_tb); lin = lin_tg_tb; tar_load(pons_tg_tb); pons = pons_tg_tb; tar_load(beacon_tb); beacon = beacon_tb; tar_load(globaldata_tb); gb = globaldata_tb; tar_load(normal_ihc_data); tissue = normal_ihc_data
	
	out <- 
		dplyr::full_join(x, y, by = c("SYMBOL", "ENSGID"), suffix = c(".bcy", ".crick")) |> 
		dplyr::mutate(bcy_only = is.na(`UNIPROTID.crick`)) |>
		dplyr::mutate(crick_only = is.na(`UNIPROTID.bcy`)) |>
		dplyr::mutate(bcy_crick = !is.na(`UNIPROTID.crick`) & !is.na(`UNIPROTID.bcy`))

	## Add Lin et al
	lin_tb <- prepare_ensembl_ids(iconv(lin$Gene, "UTF-8", "ASCII", sub = ""))
	out <- 
		out |>
		dplyr::mutate(lin_et_al = ENSGID %in% lin_tb$GENEID)

	## Add Pons et al
	# To prioritize candidate targets for each chromosome amplification, we integrated druggability and subcellular localization data from CanSAR [25] (RRID:SCR_006794) for the 923 significant gene dependencies identified (corresponding to 770 different genes) (Supplementary Table S3). 
	out <- 
		out |>
		dplyr::mutate(pons_et_al = ENSGID %in% pons$GENEID)	

	## Add Bei et al
	# https://github.com/yeebae1118/PassengerDepMap
	coamp_ls <- readRDS("../../input/literature/PassengerDepMap/data/co-amp.RDS")
	patient_count_ls <- readRDS("../../input/literature/PassengerDepMap/data/patient_count.RDS")
	bei_tb <- 
		prepare_ensembl_ids(names(patient_count_ls)) |>
		dplyr::filter(grepl("ENSG", GENEID))
	out <- 
		out |>
		dplyr::mutate(bei_et_al = ENSGID %in% bei_tb$GENEID)	
	
	## Add Vazquez et al
	# https://www.biorxiv.org/content/10.1101/2025.09.17.675062v1.full#T5
	vazquez2026 <- 
		readr::read_tsv("../../input/literature/vazquez2026.tsv", col_names = FALSE)
	vazquez_tb <- 
		prepare_ensembl_ids(vazquez2026$X1) |>
		dplyr::filter(grepl("ENSG", GENEID))
	out <- 
		out |>
		dplyr::mutate(vazquez_et_al = ENSGID %in% vazquez_tb$GENEID)

	## Add Bosi ADC atlas
	# https://www.ejcancer.com/article/S0959-8049(23)00681-0/fulltext#supplementary-material
	tmp <- c("CDH6", "CD70", "ENPP3", "HAVCR1", "DLL3", "CD38", "NCAM1", "FOLH1", "ALCAM", "SLC39A6", "CLDN6", "GPNMB", "KIT", "CD46", "IGF1R", "B3GALT5", "F3", "FGFR2", "DPEP3", "TNFRSF8", "AXL", "ROR1", "LRRC15", "FAP", "TFRC", "ROR2", "SLITRK6", "TPBG", "FGFR3", "ADAM9", "EGFR", "CEACAM5", "CEACAM6", "FOLR1", "SLC34A2", "CLDN18", "GUCY2C", "FUT2", "MET", "LY75", "ERBB2", "VTCN1", "FN1", "ERBB3", "CD276", "EFNA4", "PTK7", "MUC1", "TACSTD2", "MSLN", "SLC44A4", "ITGB6", "NECTIN4", "LYPD3")
	bosi_tb <- 
		prepare_ensembl_ids(tmp) |>
		dplyr::filter(grepl("ENSG", GENEID))
	out <- 
		out |>
		dplyr::mutate(bosi_adcs = ENSGID %in% bosi_tb$GENEID)	

	## Add Fang ADC atlas
	# https://www.researchsquare.com/article/rs-2884661/v1
	
	file_path <- "../../input/literature/Supplementary Tables.xlsx"
	sheet_names <- readxl::excel_sheets(file_path)
	fang_ls <- 
		lapply(sheet_names, function(sheet) {
			readxl::read_excel(file_path, sheet = sheet, skip = 1)
		})
	names(fang_ls) <- sheet_names
	
	clinical_trial_targets <- unique(fang_ls$`S2 table`$Target)
	clinical_trial_targets <- get_official_hugo(clinical_trial_targets)
	fang_tb <- na.omit(unique(unlist(fang_ls$`S4 table`)))
	fang_tb <- get_official_hugo(fang_tb)
	tmp <- na.omit(unique(c(clinical_trial_targets$SYMBOL, fang_tb$SYMBOL)))
	fang_tb <- 
		prepare_ensembl_ids(tmp) |>
		dplyr::filter(grepl("ENSG", GENEID))
	out <- 
		out |>
		dplyr::mutate(fang_adcs = ENSGID %in% fang_tb$GENEID)
	
	## Add Kathad ADC atlas
	# https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0308604#sec017
	tmp <- 
		readxl::read_excel("../../input/literature/journal.pone.0308604.s004.xls") |>
		dplyr::select(`Gene name`) |>
		dplyr::distinct()
	kathad_tb <- 
		prepare_ensembl_ids(tmp$`Gene name`) |>
		dplyr::filter(grepl("ENSG", GENEID))
	out <- 
		out |>
		dplyr::mutate(kathad_adcs = ENSGID %in% kathad_tb$GENEID)			
	
	## Add Li ADC atlas
	# https://pmc.ncbi.nlm.nih.gov/articles/PMC9688665/#cancers-14-05674-t002
	tmp <- 
		readr::read_tsv("../../input/literature/Li2022.txt", col_names = TRUE)
	li_tb <- 
		prepare_ensembl_ids(unique(unlist(strsplit(tmp[[2]], ", ")))) |>
		dplyr::filter(grepl("ENSG", GENEID))
	out <- 
		out |>
		dplyr::mutate(li_adcs = ENSGID %in% li_tb$GENEID)		

	## Add Beacon clinical data
	beacon_tb <- 
		beacon |>
		dplyr::select(`HGNC Gene Symbol`, `Highest Phase of Development`) |>
		dplyr::mutate(phase_highest = factor(`Highest Phase of Development`, levels = c("Early Phase I", "1", "1/2", "2", "2/3", "3", "4"))) |>
		dplyr::group_by(`HGNC Gene Symbol`) |>
		dplyr::slice_max(order_by = phase_highest) |>
		dplyr::distinct() |>
		dplyr::ungroup()
		
	out <- 
		out |>
		dplyr::left_join(beacon_tb, by = c("SYMBOL" = "HGNC Gene Symbol"))

	## Add GlobalData clinical data
	out <- 
		out |>
		dplyr::mutate(globaldata = ENSGID %in% gb$`HGNC Symbol`)		

	## Add TISSUE database data; if just using HPA, then use directly, as can verify
	# tmp <- 
		# get_enspid(out$ENSGID) |>
		# tidyr::drop_na()
	# tissue$e |>
	# dplyr::filter(X5 == "HPA") |>
	# dplyr::filter(X1 %in% tmp$PROTEINID)
	
	## Add HPA database for kidney and bone marrow (ignoring Ab reliability for now)
	tmp <- 
		tissue |>
		dplyr::filter(`Tissue` %in% c("Bone marrow", "Kidney")) |>
		dplyr::mutate(Level = factor(Level, levels = c("Not detected", "Low", "Medium", "High"))) |>
		dplyr::select(Gene, Tissue, Level) |>
		dplyr::group_by(Gene, Tissue) |> 
		dplyr::slice_max(n = 1, order_by = Level, with_ties = FALSE) |>
		tidyr::pivot_wider(names_from = Tissue, values_from = Level)	
	out <- 
		out |>
		dplyr::left_join(tmp, by = c("ENSGID" = "Gene"))

	return(out)
}
 

get_official_hugo <- function(x) {
	library(dplyr)
	library(AnnotationDbi)
	library(org.Hs.eg.db)	
	mapped_symbols <- 
		mapIds(
			org.Hs.eg.db,
			keys = x,
			column = "SYMBOL",
			keytype = "ALIAS",
			multiVals = "first"
		)
	results_df <- 
		tibble::tibble(
			alias = names(mapped_symbols),
			SYMBOL = mapped_symbols
		)	
	return(results_df)
}


get_all_synonyms <- function(hgnc) {

	## --- Scaffolding ---
	# hgnc = c("SLC22A18", "SLC67A1")
	# get_all_synonyms(hgnc = c("SLC22A18", "SLC67A1"))

	## --- Dependencies ---
	library(dplyr)
	library(AnnotationDbi)
	library(org.Hs.eg.db)
	library(biomaRt)
	library(HGNChelper)
	library(rentrez)
	library(UniProt.ws)

	logger::log_info("Querying org.Hs.eg.db for aliases...\n")
	synonyms_1 <- 
		AnnotationDbi::select(
			org.Hs.eg.db,
			keys = hgnc,
			column = c("SYMBOL", "ALIAS"),
			keytype = "SYMBOL"
		)
	
	logger::log_info("Querying biomaRt for aliases...\n")
	ensembl <- 
		biomaRt::useEnsembl(
			biomart = "genes", 
			dataset = "hsapiens_gene_ensembl"
		)
	synonyms_2 <- 
		biomaRt::getBM(
			attributes = c("hgnc_symbol", "external_synonym"),
			filters = "hgnc_symbol",
			values = hgnc,
			mart = ensembl
		) |>
		dplyr::rename(
			"SYMBOL" = "hgnc_symbol",
			"ALIAS" = "external_synonym"
			) 
		
	logger::log_info("Querying HGNChelper for aliases...\n")

	hgnc_data <- HGNChelper::getCurrentHumanMap()
	synonyms_3 <- 
		hgnc_data |> 
		dplyr::rename(
			"SYMBOL" = "Approved.Symbol",
			"ALIAS" = "Symbol"
			) |>
		dplyr::select(!chromosome) |>
		dplyr::filter(SYMBOL %in% hgnc)
		
	logger::log_info("Querying entrez for aliases...\n")
	synonyms_4 <- vector("list", length(hgnc))
	names(synonyms_4) <- hgnc
	for(id in hgnc) {
		tryCatch({
			a_search <- rentrez::entrez_search(db = "gene", term = paste0(id, "[Gene Name] AND Homo sapiens[Organism]"))
		if (length(a_search$ids) > 0) {
			a_summary <- 
				rentrez::entrez_summary(db = "gene", id = a_search$ids)
			ncbi_aliases <- unlist(strsplit(a_summary$otheraliases, ", "))
			synonyms_4[[id]] <-
				tibble::tibble(
					SYMBOL = id,
					ALIAS = ncbi_aliases
				)
		}
		}, error = function(e) {
			warning(paste("Could not retrieve NCBI data for", id))
		})
	}
	synonyms_4 <- 
		dplyr::bind_rows(synonyms_4)

	logger::log_info("Querying uniprot for aliases...\n")
	up <- UniProt.ws(taxId = 9606)
	uniprot_data <-
		UniProt.ws::select(
			up,
			keys = hgnc,
			keytype = "Gene_Name", # syonym search
			columns = c("gene_names", "gene_synonym", "organism_name", "organism_id")
		) |>
		dplyr::filter(`Organism..ID.` == "9606")
	synonyms_5 <-
		tibble::tibble(
			SYMBOL = uniprot_data$From,
			ALIAS = uniprot_data$`Gene.Names..synonym.`
		) |>
		tidyr::drop_na() |>
		tidyr::separate_rows(ALIAS, sep = " ", convert = FALSE) |>
		dplyr::distinct() 
	
	## --- Merge results ---
	results_df <- 
		synonyms_1 |>
		dplyr::bind_rows(synonyms_2) |>
		dplyr::bind_rows(synonyms_3) |>
		dplyr::bind_rows(synonyms_4) |>
		dplyr::bind_rows(synonyms_5) |>
		dplyr::distinct()
	
	## Quality control
	if(!all(hgnc %in% results_df$SYMBOL)){
		stop("HGNC symbol not mapped to synonym.")
	}
	
	## Where any of the entries a synonym (not a canonical symbol)?
	results_df <- 
		results_df |>
		dplyr::mutate(
			hgnc_approved = results_df$SYMBOL %in% hgnc_data$`Approved.Symbol`
		)
	
	return(results_df)
}


synonym2symbol <- function(x) {
	## --- Scaffolding ---
	# x = c("PVRL4", "EphA2", "5T4")

	## --- Dependencies ---
	library(dplyr)
	library(AnnotationDbi)
	library(org.Hs.eg.db)
	library(biomaRt)
	library(HGNChelper)
	library(rentrez)
	library(UniProt.ws)
	library(purrr)	

	logger::log_info("Querying org.Hs.eg.db for aliases...\n")
	synonyms_1 <- 
		AnnotationDbi::select(
			org.Hs.eg.db,
			keys = x,
			column = c("SYMBOL", "ALIAS"),
			keytype = "ALIAS"
		)
	
	logger::log_info("Querying biomaRt for aliases...\n")
	ensembl <- 
		biomaRt::useEnsembl(
			biomart = "genes", 
			dataset = "hsapiens_gene_ensembl"
		)
	synonyms_2 <- 
		biomaRt::getBM(
			attributes = c("hgnc_symbol", "external_synonym"),
			filters = "external_synonym",
			values = x,
			mart = ensembl
		) |>
		dplyr::rename(
			"SYMBOL" = "hgnc_symbol",
			"ALIAS" = "external_synonym"
			) 
		
	logger::log_info("Querying HGNChelper for aliases...\n")
	hgnc_data <- HGNChelper::getCurrentHumanMap()
	synonyms_3 <- 
		hgnc_data |> 
		dplyr::rename(
			"SYMBOL" = "Approved.Symbol",
			"ALIAS" = "Symbol"
			) |>
		dplyr::select(!chromosome) |>
		dplyr::filter(ALIAS %in% x)
		
	logger::log_info("Querying entrez for aliases...\n")
	synonyms_4 <- vector("list", length(x))
	names(synonyms_4) <- x
	for(id in x) {
		tryCatch({
			a_search <- rentrez::entrez_search(db = "gene", term = paste0(id, "[Gene Name] AND Homo sapiens[Organism]"))
		if (length(a_search$ids) > 0) {
			a_summary <- 
				rentrez::entrez_summary(db = "gene", id = a_search$ids)
			ncbi_aliases <- unlist(strsplit(a_summary$otheraliases, ", "))
			synonyms_4[[id]] <-
				tibble::tibble(
					SYMBOL = id,
					ALIAS = ncbi_aliases
				)
		}
		}, error = function(e) {
			warning(paste("Could not retrieve NCBI data for", id))
		})
	}
	synonyms_4 <- 
		dplyr::bind_rows(synonyms_4)

	logger::log_info("Querying uniprot for aliases...\n")
	up <- UniProt.ws(taxId = 9606)
	uniprot_data <-
		UniProt.ws::select(
			up,
			keys = x,
			keytype = "Gene_Name", # syonym search
			columns = c("gene_names", "gene_synonym", "organism_name", "organism_id")
		) |>
		dplyr::filter(`Organism..ID.` == "9606")
	synonyms_5 <-
		tibble::tibble(
			SYMBOL = uniprot_data$From,
			ALIAS = uniprot_data$`Gene.Names..synonym.`
		) |>
		tidyr::drop_na() |>
		tidyr::separate_rows(ALIAS, sep = " ", convert = FALSE) |>
		dplyr::distinct() 
	
	## --- Merge results ---
	results_df <- 
		synonyms_1 |>
		dplyr::bind_rows(synonyms_2) |>
		dplyr::bind_rows(synonyms_3) |>
		dplyr::bind_rows(synonyms_4) |>
		dplyr::bind_rows(synonyms_5) |>
		dplyr::distinct() |>
		dplyr::mutate(SYMBOL = toupper(SYMBOL))
	
	## Where any of the entries a synonym (not a canonical symbol)?
	results_df <- 
		results_df |>
		dplyr::mutate(
			hgnc_approved = results_df$SYMBOL %in% hgnc_data$`Approved.Symbol`
		)
	
	return(results_df)

} 


get_enspid <- function(x) {
	library(dplyr)
	library(AnnotationDbi)
	library(org.Hs.eg.db)	
	library(EnsDb.Hsapiens.v86)
	output <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = x, 
			keytype = "GENEID", 
			columns = c("PROTEINID", "GENEID")
		) |>
		dplyr::distinct()
	return(output)
}

get_ensembl_ids <- function(x) {

	# Convert from gene.symbol to ensembl.gene
	logger::log_warn("Old version of ENSEMBL being used by get_ensembl_ids(); update to biomart when back online")
	library(EnsDb.Hsapiens.v86)
	output <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = x, 
			keytype = "SYMBOL", 
			columns = c("SYMBOL", "GENEID")
		) |>
		dplyr::distinct() |>
		dplyr::filter(grepl("ENSG", GENEID))

	# Test outupt
	if(all(x %in% output$SYMBOL)) {
		return(output)
	}else{
		logger::log_warn("Missing ensembl ID.")
		return(output)
	}
}	


get_uniprotid <- function(x) {
	library(EnsDb.Hsapiens.v86)
	output <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = x, 
			keytype = "GENEID", 
			columns = c("SYMBOL", "GENEID", "UNIPROTID")
		) |>
		dplyr::distinct()

	# Test outupt
	if(all(x %in% output$SYMBOL)) {
		return(output)
	}else{
		logger::log_warn("Missing ensembl ID.")
		return(output)
	}

}

merge_targets <- function(x, y) {

	# tar_load(current_targets); x = current_targets; tar_load(references_ensgid); y = references_ensgid
	out <- 
		dplyr::full_join(x, y, by = c("SYMBOL", "ENSGID" = "GENEID")) |>
		dplyr::select(SYMBOL, ENSGID) |>
		dplyr::distinct(.keep_all = TRUE)
	return(out)

}


get_xls <- function(filepath, required_col = "Target gene", ...) {
	#' Read All Sheets from an Excel Workbook
	#'
	#' This function takes the file path of an Excel workbook and reads all sheets
	#' into a named list of tibbles (data frames).
	#'
	#' @param filepath A string specifying the path to the Excel file. The
	#'   function will stop if the file does not exist.
	#' @param required_col A string specifying a column name that must be present
	#'   in every sheet. If `NULL`, no column validation is performed.
	#'   Defaults to `"Target gene"`.
	#' @param ... Additional arguments to be passed to `readxl::read_excel()`.
	#'   This allows for customization of the reading process (e.g., `col_names`, `skip`).
	#'
	#' @return A tibble of HUGO gene symbols 
	#'
	#' @examples
	#' \dontrun{
	#'   # Create a dummy excel file for testing
	#'   library(writexl)
	#'   dummy_data1 <- data.frame(ID = 1:5, Value = rnorm(5))
	#'   dummy_data2 <- data.frame(Gene = c("BRCA1", "TP53"), FoldChange = c(1.5, -2.1))
	#'   sheets_to_write <- list("DataSet1" = dummy_data1, "GeneExpression" = dummy_data2)
	#'   write_xlsx(sheets_to_write, "dummy_workbook.xlsx")
	#'
	#'   # Use the function to read the workbook
	#'   all_sheets <- read_all_excel_sheets("dummy_workbook.xlsx")
	#'
	#'   # Access a specific sheet
	#'   print(all_sheets$DataSet1)
	#' }

	# --- Input Validation ---
	# 1. Check if the filepath is a single, non-missing string.
	# 2. Check if the file actually exists at the given path.
	assertions::assert_string(filepath)
	assertions::assert_file_exists(filepath)

	# --- Reading the Workbook ---
	sheet_names <- readxl::excel_sheets(filepath)
	all_targets <- 
		lapply(X = sheet_names, FUN = function(x) readxl::read_excel(filepath, sheet = x)) 
		
	# --- Column Validation ---
	if (!is.null(required_col)) {
		test <- 
			lapply(
				X = all_targets, 
				FUN = function(x) required_col %in% colnames(x)
			)
		if( !all(unlist(test)) ) {
        logger::log_error(
          glue::glue(
            "Validation Error: The required column {required_col} was not found in all sheets.") 
          )
		}
	}
		
	all_targets <- 
		lapply(X = all_targets, FUN = function(x){dplyr::select(x, all_of("Target gene"))}) |>
		dplyr::bind_rows() |>
		dplyr::select(`Target gene`) |>
		dplyr::distinct()

	# Return the HUGO gene symbols
	logger::log_info(glue::glue("Loaded {nrow(all_targets)} targets"))
	return(all_targets)

}

get_beacon <- function(filepath) {
	# Dataset: ADC, Bispecific
	# Filters: Cancer, >=Ph.1
	tmp <- 
		readxl::read_excel(
			filepath,
			sheet = "Treatments"
		) |>
		tidyr::separate_rows(`Drug Targets`, sep = "; ") |>
		dplyr::filter(`Drug Targets` != "Undisclosed")

	## Use Gemini to convert `Drug Targets` into HGNC Symbols
	# tmp |>
	# dplyr::select(`Drug Targets` ) |>
	# dplyr::distinct() |>
	# readr::write_tsv("tmp.tsv")
	gemini_guess <-
		readr::read_tsv("../../input/Treatments-27-Mar-2026-key.tsv") |>
		tidyr::separate_rows(`HGNC Gene Symbol`, sep = ", ") |>
		dplyr::filter(`HGNC Gene Symbol` != "Not Applicable") |>
		dplyr::filter(`HGNC Gene Symbol` != "etc")
	out <- 
		tmp |>
		dplyr::left_join(gemini_guess, by = c("Drug Targets" = "Drug Target"))
		return(out)
}




gene2ensgid <- function(gene_symbols, use_biomart = TRUE) {

	## --- Notes ---
	# EnsDb.Hsapiens.v86 is ensembldb object created under Ensembl Homo sapiens Release 86. As such, many gene names are now out-of-date. https://www.biostars.org/p/9596381/

	## --- Scaffolding ---
	# gene_symbols = c("TP53", "SLC22A18", "SLC67A1")

	## --- Tests ---
	# tmp = gene2ensgid(gene_symbols = "SLC22A18", use_biomart = FALSE) # 2 results
	# gene2ensgid(gene_symbols = "SLC67A1", use_biomart = FALSE) # 0 results (bad)

	## --- Dependencies ---
	library(biomaRt)
	library(dplyr)
	library(tibble)

	if (use_biomart) {
		## --- This method relies on a live server (slow) ---
		# But will disambiguate synonyms correctly
		ensembl_mart <- 
			biomaRt::useMart(
				biomart = "ensembl",
				dataset = "hsapiens_gene_ensembl"
			)	
		biomart_results <- 
			biomaRt::getBM(
				attributes = c("ensembl_gene_id", "hgnc_symbol", "external_gene_name"),
				filters = "external_gene_name", # This filter is powerful because Ensembl maps official symbols, previous symbols, and synonyms to it.
				values = gene_symbols,
				mart = ensembl_mart
			)	# N.B. output does not respect input order, nor return synonyms
		original_symbols_tbl <- 
			tibble::tibble(original_symbol = unique(gene_symbols))
		processed_results <- 
			tibble::as_tibble(biomart_results) |>
			dplyr::rename(
				original_symbol = external_gene_name,
				SYMBOL = hgnc_symbol,
				ENSGID = ensembl_gene_id
			) |>
			dplyr::distinct(original_symbol, SYMBOL, ENSGID) |>
			dplyr::mutate(across(everything(), as.character))

		return(processed_results)
			
	}else{
		## --- Connect to the latest Ensembl database for human genes.
		# This branch does not disambiguate synonyms correctly
		library(AnnotationHub)
		ah <- AnnotationHub()
		ensdb_query <- query(ah, pattern = c("EnsDb", "Homo sapiens"))
		# From the query results, select the latest version by default
		# The hub is typically sorted with the newest versions having the highest AH IDs
		ah_id <- names(tail(ensdb_query, 1))
		## --- Load the database from the hub. The first time this is run, it will download and cache the database. Subsequent runs will be fast.
		edb <- ah[[ah_id]]	
		
		# edb <- EnsDb.Hsapiens.v86 # Old ensembl version

		#= --- Perform the query using ensembldb::select()
		# We query by 'GENENAME', which includes official symbols and synonyms (INCORRECT).
		# We ask for the official symbol ('SYMBOL') and the Ensembl gene ID ('GENEID').
		ensembldb_results <- 
			ensembldb::select(
				edb,
				keys = gene_symbols,
				keytype = "GENENAME",
				columns = c("SYMBOL", "GENEID", "GENENAME")
			) |>
			dplyr::filter(grepl("ENSG", GENEID))

		# Convert results to a tibble and rename for clarity
		processed_results <- 
			tibble::as_tibble(ensembldb_results) |>
			dplyr::rename(
					original_symbol = GENENAME,
					ENSGID = GENEID
				) |>
			dplyr::distinct(original_symbol, SYMBOL, ENSGID) |>
			dplyr::mutate(across(everything(), as.character))

		return(processed_results)
	}
}




add_btx_logo <- function(p, l = "./IMG/2k B.png") {
	# Only for ggplot output
	p <-
		stylehaven::add_logo(
			p, 
			image = l, 
			position = "right", 
			height = 0.025
		)
	p
	# Add horizontal line on top
	# It goes from x = 0 (left) to x = 1 (right) on the very top of the chart (y = 1)
	# You can think of 'gp' and 'gpar' as 'graphical parameters'.
	# There we indicate the line color and width
	# grid.lines(
	  # x = c(0, 1),
	  # y = 1,
	  # gp = gpar(col = BTX_COL$blue_d_out, lwd = 4)
	# )

	# # Add rectangle on top-left
	# # lwd = 0 means the rectangle does not have an outer line
	# # 'just' gives the horizontal and vertical justification
	# grid.rect(
	  # x = 0,
	  # y = 1,
	  # width = 0.05,
	  # height = 0.01,
	  # just = c("left", "top"),
	  # gp = gpar(fill = BTX_COL$blue_d_out, lwd = 0)
	# )
	
}
## ---- end

###############################################################################
# Experiments
# boolean_tibble <- as.data.frame(lapply(boolean_tibble, as.integer))

# upset(boolean_tibble, sets = c("Action", "Comedy", "Drama", "SciFi", "Thriller"))



write_tsm_xls <- function(x, y) {

	# tar_load(consort_plt); x = consort_plt$data; y = merge_tg_tb
	
	## --- Dependencies ---
	library(writexl)
	
	## Targets we are interested in	
	writexl::write_xlsx(x, path = "../../output/crick_ll_list_keep.xlsx",  col_names = TRUE)
	
	## Targets we are not interested in (and were not on the reserve list)
	y |>
	dplyr::filter(!bcy_only & !bcy_crick) |> 
	dplyr::filter(!(SYMBOL %in% x$SYMBOL)) |>	
	writexl::write_xlsx(path = "../../output/crick_ll_list_return.xlsx",  col_names = TRUE)

} 

write_xls <- function(x, file_out) {

	## --- Dependencies ---
	library(writexl)
	
	writexl::write_xlsx(x, path = file_out,  col_names = TRUE)

	return(file_out)
}




#' Generate a named list of bolded R expressions for plot labels.
#'
#' @param names_vec A character vector of names to be turned into labels.
#' @return A named list where each element is an expression of the form
#'   `expression(bold(NAME))`.
#'
#' @examples
#' my_genes <- c("CLDN4", "EPHA2", "MMP14")
#' generate_bold_labels(my_genes)
generate_bold_labels <- function(names_vec) {
 
	library(purrr)
	library(rlang)
	# Use purrr::map to apply a function to each name in the vector.
	# The rlang::expr() and `!!` (bang-bang) operator are used for
	# metaprogramming to safely create the expression.
	labels <- map(names_vec, ~ expr(bold(!!..1)))
	# Set the names of the list to be the original names
	names(labels) <- names_vec
	return(labels)
}
