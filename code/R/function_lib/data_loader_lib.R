
get_surfy <- function(filepath) {
	# filepath <- "../../input/compartments/pnas.1808790115.sd01.xls"
	sheet_names <- c("11.3_SURFYscores_all", "11.7_Surfaceome")
	surfaceome_ls <- 
		lapply(X = sheet_names, FUN = function(x) readxl::read_excel(filepath, sheet = x, skip = 1)) 
	surfy <-	
		surfaceome_ls[[1]] |>
		dplyr::select(`UniProt gene`, `UniProt name`, `UniProt accession`,  `Surfaceome Label`, `Surfaceome Label Source`, `MachineLearning score`, `CSPA category`)
	return(surfy)
}

get_hpa_location <- function(filepath) {
	hpa_location <-
		readr::read_tsv(filepath) |>
		dplyr::mutate(pm = grepl("plasma membrane", `Subcellular location`, ignore.case = TRUE)) |>
		dplyr::select(Gene, pm) |>
		dplyr::rename("SYMBOL" = "Gene")
	return(hpa_location)
}

get_compartments <- function(filepath) {	
	compartments_k <- readr::read_tsv(filepath, col_names = FALSE)
	colnames(compartments_k) <- 
		c(
		"ensembl_id",
		"gene_name",
		"GO",
		"location",
		"source",
		"evidence",
		"confidence"
		)			
	compartments_k <-
		compartments_k |>
		dplyr::distinct(.keep_all = TRUE) |>
		dplyr::rename("SYMBOL" = "gene_name") |>
		dplyr::group_by(location) |>
		dplyr::arrange(desc(confidence)) 
	logger::log_info("Complete: get_compartments")	
	return(compartments_k)
}

get_globocan_data <- function(dc) {
	globocan_incidence <- readr::read_csv(file.path(dc, "who/dataset-inc-both-sexes-in-2022-continents.csv"))
	globocan_mortality <- readr::read_csv(file.path(dc, "who/dataset-mort-both-sexes-in-2022-continents.csv"))

	out <-
		dplyr::full_join(
			globocan_incidence, 
			globocan_mortality, 
			by = c("Cancer code", "Label", "ICD Code")
		) |>
		dplyr::rename(incidence = `Number...6.x`) |>
		dplyr::rename(mortality = `Number...6.y`) |>
		dplyr::select(Label, incidence, mortality, TCGA, `Cancer code`, `ICD Code`)
	return(out)
}

#' Filter and clean Beacon target data
#'
#' This function takes a tibble of Beacon target data and performs
#' several cleaning and filtering operations:
#' 1. Applies manual patches for known data issues.
#' 2. For each gene (ENSGID), it selects the record with the highest clinical phase.
#' 3. Excludes specified primary names.
#' 4. Returns a distinct, sorted tibble with selected columns.
#'
#' @param data A tibble containing Beacon target data, including columns
#'   like primaryName, SYMBOL, ENSGID, and phase.
#' @param exclude_names A character vector of `primaryName` values to remove.
#'
#' @return A cleaned and filtered tibble.
#'
#' @import dplyr
#' @import tidyr
#'
beacon_filter <- function(
	x,
    exclude_names = c("Polatuzumab vedotin")
) {

	## Scaffolding
	# tar_load(full_beacon_target_tb); x = full_beacon_target_tb

	## Filter and process the data
	filtered_data <-
		x |>
		dplyr::group_by(ENSGID) |>
		# If multiple drugs share the max phase for a gene, one is kept.
		# Add with_ties = FALSE if you only want one.
		dplyr::slice_max(phase, with_ties = FALSE) |>
		dplyr::ungroup() |>
		# Filter out excluded drugs
		dplyr::filter(!primaryName %in% exclude_names) |>
		# Arrange the final output for presentation
		dplyr::arrange(desc(phase), SYMBOL) |>
		# Select and keep only unique rows.
		# If slice_max and ungroup are working correctly, this may be redundant,
		# but it's good for ensuring final uniqueness.
		dplyr::select(SYMBOL, ENSGID, phase, primaryName) |>
		dplyr::distinct() 

	## Manual patches
	filtered_data <- 
		tibble::add_row(
			filtered_data,
			SYMBOL = "FOLH1",
			ENSGID = "ENSG00000086205",
			phase = factor("4", levels = levels(filtered_data$phase)),
			primaryName = "177Lu-PSMA-617"
		)
	## Remove NAs
	filtered_data <-
		filtered_data |>
		tidyr::drop_na()
		
	## QC:
	if(!all(c("NECTIN4", "FOLH1") %in% filtered_data$SYMBOL)){stop("Missing core targets")}
		
	return(filtered_data)
}



get_tissues <- function(dc) {

	## TISSUES is a database of protein expression evidence for tissues and cell types, using evidence collected by integrating experimental datasets, by manual literature curation, or by automated textmining. Tissue and cell type terms were mapped to the BRENDA Tissue Ontology. Data from disparate sources were standardized by assigning confidence scores for all protein-tissue/cell type associations.
	# TISSUES - Downloads https://tissues.jensenlab.org/Downloads
	# The files contain all links in the TISSUES database. All files start with the following four columns: gene identifier, gene name, tissue identifier, and tissue name. The knowledge files further contain the source database, the evidence type, and the confidence score. The experiments files instead contain the source dataset, the expression score, and the confidence score. Finally, the textmining files contain the z-score, the confidence score, and a URL to a viewer of the underlying abstracts.

	filepath <- 
		file.path(dc, "tissue_specificity/TISSUES/human_tissue_knowledge_full.tsv")
	tissue_k_db <- 
		readr::read_tsv(filepath, col_names = FALSE) |>
		dplyr::filter(grepl("kidney|marrow", X4, ignore.case = TRUE)) |>
		dplyr::filter(!grepl("cancer", X4, ignore.case = TRUE))
	filepath <- 
		file.path(dc, "tissue_specificity/TISSUES/human_tissue_experiments_full.tsv")
	tissue_e_db <- 
		readr::read_tsv(filepath, col_names = FALSE) |>
		dplyr::filter(grepl("kidney|marrow", X4, ignore.case = TRUE)) |>
		dplyr::filter(!grepl("cancer", X4, ignore.case = TRUE))

	## How to filter...
	out <- list(k = tissue_k_db, e = tissue_e_db)
	
}



get_globaldata <- function(dc) {
	# Data dumps for "antibody drug conjugate" & "radioligand"

	f1 <- 
		file.path(dc, "beacon/30032026_AdvancedDrugsSearchData.xlsx")
	adc <- 
		readxl::read_excel(f1, skip = 16) |>
		tidyr::separate_rows(`Target`, sep = "; ") 
	f2 <- 
		file.path(dc, "beacon/30032026_AdvancedDrugsSearchData (1).xlsx")	
	rlt <- readxl::read_excel(f2, skip = 16) |>
		tidyr::separate_rows(`Target`, sep = "; ")
	
	target_set <- 
		unique(c(adc$Target, rlt$Target))
	## Use Gemini to convert `Drug Targets` into HGNC Symbols
	# writeLines(target_set, "tmp.tsv")
	
	tmp <- 
		dplyr::bind_rows(adc, rlt) |>
		dplyr::select(`Target`, `Highest Development Stage`) |>
		dplyr::distinct() |>
		dplyr::filter(!(`Highest Development Stage` %in% c("Preclinical", "Discovery", "Inactive", "Discontinued")))

	f3 <- 
		file.path(dc, "beacon/30032026_AdvancedDrugsSearchData-key.csv")
	gemini_guess <-
		readr::read_csv(f3) |>
		dplyr::left_join(tmp, c("Input Target" = "Target")) |>
		tidyr::drop_na(`Highest Development Stage`)
		
	return(gemini_guess)
	
}


#' Download and load Human Protein Atlas data.
#'
#' This function downloads a data file from the Human Protein Atlas (HPA)
#' and loads it into an R data frame. For details, see:
#' https://www.proteinatlas.org/about/download
#'
#' @param url_str (string) The name of the file to download from the HPA.
#'   Defaults to "rna_cancer_sample.tsv.gz".
#' @param target_ids (data.frame) Output of get_ensembl_id()
#'
#' @return A data frame containing the loaded data, or NULL if the download
#'   or loading fails.
#'
#' @examples
#' \dontrun{
#'   hpa_data <- hpa_download("rna_cancer_sample.tsv.gz")
#'   if (!is.null(hpa_data)) {
#'     print(head(hpa_data))
#'   }
#' }
#'
#' @export

# Check input arguments
hpa_download <- function(url_str, dc = "../../../000_data_commons/input/"){

	checkmate::assertCharacter(
		url_str, 
		len = 1, 
		any.missing = FALSE, 
		null.ok = FALSE
	)	
		
	# Define paths
	url_id <- 
		stringr::str_glue("https://www.proteinatlas.org/download/tsv/{url_str}")
	dest_id <- 
		stringr::str_glue(dc, "hpa/{url_str}")
	
	# Download file if it doesn't exist
	if(file.exists(dest_id)) {
		logger::log_info("Download exists:", dest_id)
	}else{
		tryCatch({
		  download.file(url_id, destfile = dest_id)
		  logger::log_info("Downloaded data to:", dest_id)
		}, error = function(e) {
		  logger::log_error("Failed to download data:", e$message)
		  return(NULL) # Return NULL if download fails
		})		
	}
	
	# Load files
	# TODO filter to genes of interest on the fly to save memory 
	# TODO Save to rds and remove zip file, and check for rds
	tryCatch({
		input_hpa <- readr::read_tsv(dest_id)
	}, error = function(e) {
		logger::log_error("Failed to read data:", e$message)
		return(NULL) # Return NULL if reading fails
	})
	
	# Test output
	if (!exists("input_hpa") || is.null(input_hpa)) {
		logger::log_warn("No data to return.")
		return(NULL)
	}else{
		return(input_hpa)
	}
}


hpa_xml <- function(x, dc) {

	## --- Scaffolding ---
	# x = "ENSG00000166828"

	## --- Dependencies ---
	library(xml2)
	library(tidyverse)

	## --- Check input arguments ---
	checkmate::assertCharacter(
		x, 
		len = 1, 
		any.missing = FALSE, 
		null.ok = FALSE
	)	
		
	# Define paths
	url_id <- 
		stringr::str_glue("https://www.proteinatlas.org/{x}.xml")
	dest_id <- 
		stringr::str_glue(dc, "hpa/{x}.xml")
	
	# Download file if it doesn't exist
	if(file.exists(dest_id)) {
		logger::log_info("Download exists:", dest_id)
	}else{
		tryCatch({
		  download.file(url_id, destfile = dest_id)
		  logger::log_info("Downloaded data to:", dest_id)
		}, error = function(e) {
		  logger::log_error("Failed to download data:", e$message)
		  return(NULL) # Return NULL if download fails
		})		
	}
	
	## --- Load file ---
	tryCatch({
		xml_data <- xml2::read_xml(dest_id)
	}, error = function(e) {
		logger::log_error("Failed to read data:", e$message)
		return(NULL) # Return NULL if reading fails
	})
	
	# ## --- Find all rnaExpression nodes ---
	# rna_expression_nodes <- xml2::xml_find_all(xml_data, ".//rnaExpression")

	# ## --- Find all rnaExpression nodes ---
	# rna_expression_nodes <- xml_find_all(xml_data, ".//rnaExpression")

	# ## --- Use purrr to map over the nodes and extract the data into a list of tibbles
	# list_of_tibbles <- map(rna_expression_nodes, ~{
	  # # Get the assayType for this section
	  # assay_type <- xml_attr(.x, "assayType")
	  
	  # # Find all data nodes within the current rnaExpression node
	  # data_nodes <- xml_find_all(.x, ".//data")
	  
	  # # Process each data node
	  # map_df(data_nodes, ~{
		# # Extract tissue name
		# tissue <- xml_text(xml_find_first(.x, ".//tissue"))
		
		# # Extract all level nodes
		# level_nodes <- xml_find_all(.x, ".//level")
		
		# # Create a tibble for each data node
		# tibble(
		  # assayType = assay_type,
		  # tissue = tissue,
		  # level_type = xml_attr(level_nodes, "type"),
		  # unit = xml_attr(level_nodes, "unitRNA"),
		  # value = as.numeric(xml_attr(level_nodes, "expRNA"))
		# )
	  # })
	# })

	# rna_tb <- dplyr::bind_rows(list_of_tibbles)

	# Find rnaExpression nodes that contain an rnaSpecificity section
	rna_specificity_nodes <- 
		xml_find_all(xml_data, ".//rnaExpression[rnaSpecificity]")

	# Extract rnaSpecificity data
	specificity_tb <- map_df(rna_specificity_nodes, ~{
		# Get the assayType for context
		assay_type <- xml_attr(.x, "assayType")

		# Find the rnaSpecificity node
		spec_node <- xml_find_first(.x, ".//rnaSpecificity")

		# Find the tissue node within it (if it exists)
		tissue_node <- xml_find_first(spec_node, ".//tissue")

		# Extract information into a tibble
		tibble(
		assayType = assay_type,
		specificity = xml_attr(spec_node, "specificity"),
		description = xml_attr(spec_node, "description"),
		tissue = if (length(tissue_node) > 0) xml_text(tissue_node) else NA_character_,
		organ = if (length(tissue_node) > 0) xml_attr(tissue_node, "organ") else NA_character_
		)
	})

	# Display the rnaSpecificity tibble
	specificity_tb <-
		specificity_tb |>
		dplyr::mutate(ENSGID = x)
	return(specificity_tb)
}


download_linkedomics <- function(dc) {

	## LinkedOmicsKB: These sample IDs match the CPTAC-iBAQ identifiers
	## Reference: Liao, Yuxing, et al. Cell Systems (2023).
	## DOI: https://doi.org/10.1016/j.cels.2023.07.007

	base_url <- "https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized"
	cohorts <- 
		c("BRCA", "COAD", "HNSCC", "LSCC", "LUAD", "OV", "PDAC", "UCEC", "CCRCC", "GBM")
	suffixes <- 
		c(
		"_WES_CNV_gene_ratio_log2.txt", 
		"_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
		)
	## --- Define paths	---
	library(httr)
	options(timeout = 1000) # Increase the Timeout Period
	lambda <- function(z) {
		remote_size <- NA
		try({
			# Send a HEAD request to get headers without the body
			response <- HEAD(z, timeout(10)) 
			# Check if the request was successful and content-length is available
			if (http_status(response)$category == "Success" && !is.null(response$headers$`content-length`)) {
				remote_size <- as.numeric(response$headers$`content-length`)
			}
		}, silent = TRUE) # silent = TRUE suppresses httr error messages here
	}
  
	comb_tb <- 
		tidyr::crossing(base_url, cohorts, suffixes) |>
		# dplyr::slice_head(n = 6) |> # Remove in production
		dplyr::rowwise() |>
		dplyr::mutate(suffixes = stringr::str_c(cohorts, suffixes, sep = "")) |>
		dplyr::mutate(url_id = file.path(base_url, cohorts, suffixes)) |>
		dplyr::mutate(dest_id = file.path(dc, "linkedomics", suffixes)) |>
		dplyr::mutate(exist = file.exists(dest_id)) |>
		dplyr::mutate(remote = lambda(url_id)) |>
		dplyr::mutate(locals = file.info(dest_id)$size) |>
		dplyr::mutate(size_test = remote == locals) |>
		dplyr::ungroup() 

	get_me <- 
		comb_tb |>
		dplyr::filter(!exist | !size_test) 
	if (nrow(get_me) > 0) {
		safe_download <- 
			purrr::possibly(
				download.file, 
				otherwise = NULL, 
				quiet = FALSE
			)
		download_ls <- 
			purrr::map2(
				.x = get_me$url_id,
				.y = get_me$dest_id,
				.f = ~ safe_download(
					url = .x, 
					destfile = .y, 
					method = "libcurl", 
					mode = "wb"
				)
			)	
	}	

	## --- Update checks ---
	comb_tb <- 
		comb_tb |>
		dplyr::rowwise() |>
		dplyr::mutate(exist = file.exists(dest_id)) |>
		dplyr::mutate(locals = file.info(dest_id)$size) |>
		dplyr::mutate(size_test = remote == locals) |>
		dplyr::ungroup() 	

	if( !all(comb_tb$size_test) ){stop("Linkeomics data retrival issue.")}

	return(comb_tb)

}

get_linkedomics_tb <- function(x, ensgid) {

	# tar_load(linkedomics_data); x = linkedomics_data; ensgid = all_ensgids
	
	library(readr)
	library(purrr)
	library(tidyr)
	library(dplyr)
	
	# Gene x sample
	lambda <- function(y) {
		# y <- x$dest_id[3]
		lbl = unlist(strsplit(basename(y), "_"))[2]
		tmp <- 
			readr::read_tsv(y, col_types = cols()) |>
			dplyr::mutate(idx = tools::file_path_sans_ext(idx)) |>
			dplyr::filter(idx %in% ensgid$GENEID) |>
			dplyr::rename("GENEID" = "idx") |>
			tidyr::pivot_longer(!GENEID, names_to = "sample_id", values_to = lbl)	
		return(tmp)
	}
	safe_fn <- 
		purrr::possibly(
			lambda, 
			otherwise = NULL, 
			quiet = FALSE
		)
	
	cohorts <- unique(x$cohorts)
	out_ls <- vector("list", length(cohorts))
	names(out_ls) <- cohorts
	for (cohort in cohorts) {
		got_me <- purrr::map(x$dest_id[x$cohorts == cohort], safe_fn)	
		out_ls[[cohort]] <- 
			purrr::reduce(
				.x = got_me,
				.f = dplyr::full_join,
				by = c("GENEID", "sample_id")
			)		
	}	
		
	out <- 
		out_ls |>
		dplyr::bind_rows(.id = "cohort")
	
}


#' Download and Merge HPA and GTEx Expression Data
#'
#' @description
#' This function downloads, processes, and merges tissue-specific gene expression data
#' from the Human Protein Atlas (HPA) and the Genotype-Tissue Expression (GTEx)
#' project. It retrieves RNA-seq data (nTPM values) from both sources, as well as
#' Immunohistochemistry (IHC) protein expression data from HPA.
#'
#' @details
#' The function performs the following steps:
#' 1.  Downloads four specific datasets from HPA: GTEx RNA-seq, HPA RNA-seq,
#'     HPA normal tissue IHC, and GTEx tissue details. This relies on an
#'     internal helper function, `hpa_download()`.
#' 2.  For both RNA-seq datasets (HPA and GTEx), it calculates the percentile
#'     rank of the nTPM values within each tissue type (`dplyr::percent_rank`).
#' 3.  Filters all datasets to retain only the genes specified in the input `x`.
#' 4.  Merges the processed GTEx RNA-seq, HPA RNA-seq, and HPA IHC data into a
#'     single tibble.
#' 5.  Joins the merged data with detailed tissue-to-organ mapping information.
#' 6.  Cleans the final dataset by replacing `NA` values in key columns and
#'     arranging the results by protein expression level.
#'
#' @param x A data frame or tibble containing a column named `GENEID`. This
#'   column should hold the Ensembl gene identifiers for which expression
#'   data is required.
#'
#' @return A single, merged tibble (`rna_tissue_merged`) containing combined
#'   RNA and protein expression data for the specified genes across various tissues.
#'   The tibble includes:
#'   \itemize{
#'     \item Gene identifiers (`Gene`, `Gene name`).
#'     \item Tissue and organ information (`Tissue`, `Organ`).
#'     \item Percentile-ranked nTPM values from GTEx (`nTPM.gtex`) and HPA (`nTPM.hpa`).
#'     \item Protein expression levels from HPA IHC data (`Level`), as an ordered factor.
#'     \item Missing nTPM values are replaced with `-10`.
#'   }
#'
#' @examples
#' \dontrun{
#' # Assuming you have a data frame of gene IDs, for example:
#' my_genes <- data.frame(
#'   GENEID = c("ENSG00000121410", "ENSG00000171721")
#' )
#'
#' # You would call the function like this:
#' expression_data <- hpa_gtex_download(my_genes)
#'
#' # View the first few rows of the merged data
#' head(expression_data)
#' }
#' @export
hpa_gtex_download <- function(x) {

	# tar_load(all_ensgids); x = all_ensgids

	library(dplyr)

	files <-
		c(
			"normal_ihc_data.tsv.zip",
			"rna_tissue_hpa.tsv.zip",
			"rna_tissue_gtex.tsv.zip",
			"rna_tissue_detail_gtex_tissues.tsv.zip"
		)
	normal_ls <-
		lapply(
			X = files,
			FUN = hpa_download
		)
	names(normal_ls) <- gsub(".tsv.zip", "", files)


	# normal_ls$rna_tissue_gtex |> dplyr::filter(Tissue == "lung") |> dplyr::mutate(test = dplyr::percent_rank(nTPM)) |> View()

	tmp_gtex <-		
		normal_ls$rna_tissue_gtex |>
		dplyr::group_by(Tissue) |>
		dplyr::mutate(nTPM = dplyr::percent_rank(nTPM)) |>
		dplyr::filter(Gene %in% x$GENEID) |>
		dplyr::ungroup()
	tmp_hpa <-
		normal_ls$rna_tissue_hpa |>
		dplyr::group_by(Tissue) |>
		dplyr::mutate(nTPM = dplyr::percent_rank(nTPM)) |>
		dplyr::filter(Gene %in% x$GENEID) |>
		dplyr::ungroup()
	tmp_ihc <-
		normal_ls$normal_ihc_data |>
			dplyr::filter(Gene %in% x$GENEID) |>
			dplyr::mutate(Tissue = tolower(Tissue)) |>
			dplyr::mutate(Level = factor(Level, levels = c("Not detected", "Low", "Medium", "High")))

	rna_tissue_merged <-
		dplyr::full_join(tmp_gtex, tmp_hpa, by = c("Gene", "Gene name", "Tissue"), suffix = c(".gtex", ".hpa")) |>
			dplyr::select(Gene, `Gene name`, `Tissue`, contains("nTPM"), contains("Scaled")) |>
		dplyr::full_join(tmp_ihc, by = c("Gene", "Gene name", "Tissue")) |>
		dplyr::left_join(normal_ls$rna_tissue_detail_gtex_tissues, by = "Tissue", relationship =
	  "many-to-many") |>
		tidyr::replace_na(list(Organ = "NA")) |>
		tidyr::replace_na(list(`nTPM.gtex` = -10)) |>
		tidyr::replace_na(list(`nTPM.hpa` = -10)) |>
		dplyr::arrange(Level)

	return(rna_tissue_merged)

}


get_hpa_annotations <- function(x) {

	# x = all_ensgids
	
	get_me <-
		x |>
		dplyr::filter(grepl("ENSG", GENEID)) |>
		dplyr::distinct() |>
		dplyr::pull(GENEID)
	
	hpa_metadata_ls <-
		lapply(
			FUN = get_hpa_data,
			X = get_me
		)
	names(hpa_metadata_ls) <- get_me
	hpa_metadata_ls <-
		Filter(Negate(is.null), hpa_metadata_ls)
}


get_hpa_data <- function(x, dc = "../../../000_data_commons/input/") {

	#' @title Retrieve Human Protein Atlas (HPA) Data by Ensembl Gene ID
	#'
	#' @description This function retrieves a slice of data from the Human Protein
	#'   Atlas (HPA) for a given Ensembl gene ID. It downloads the data from the
	#'   HPA website and reads it into a data frame. If the data has already been
	#'   downloaded, it loads the existing file.
	#'
	#' @param x A character string representing the Ensembl gene ID for
	#'   which to retrieve data (e.g., "ENSG00000143217"). Must be a valid
	#'   Ensembl ID.
	#'
	#' @return A data.frame containing the HPA data for the specified Ensembl ID.
	#'   Returns `NULL` if the download fails.
	#'
	#' @import stringr
	#' @import readr
	#' @import checkmate
	#' @import logger
	#'
	#' @export
	#'
	#' @examples
	#' \dontrun{
	#' # Example usage:
	#' hpa_data <- get_hpa_data(x = "ENSG00000143217")
	#' print(head(hpa_data))

	# Argument checks using checkmate
	checkmate::assertCharacter(
		x, 
		len = 1, 
		any.missing = FALSE, 
		null.ok = FALSE
	)
	
	# Define paths
	url_id <- stringr::str_glue("https://www.proteinatlas.org/{x}.tsv")
	dest_id <- gsub("https://www.proteinatlas.org/", dc, url_id)
	
	# Download file if it doesn't exist
	if(file.exists(dest_id)) {
		logger::log_info("HPA download exists:", dest_id)
		# Load file
		tryCatch({
			input_hpa <- readr::read_tsv(dest_id)
		}, error = function(e) {
			logger::log_error("Failed to read HPA data:", e$message)
			return(NULL) # Return NULL if reading fails
		})
	}else{
		check_file_size <- download_size(url_id)
		logger::log_info(stringr::str_glue("File Size: {check_file_size}"))	
		if(length(check_file_size) != 0) {
			tryCatch({
			  download.file(url_id, destfile = dest_id)
			  logger::log_info("Downloaded HPA data to:", dest_id)
			}, error = function(e) {
			  logger::log_error("Failed to download HPA data:", e$message)
			  return(NULL) # Return NULL if download fails
			})
			# Load file
			tryCatch({
				input_hpa <- readr::read_tsv(dest_id)
			}, error = function(e) {
				logger::log_error("Failed to read HPA data:", e$message)
				return(NULL) # Return NULL if reading fails
			})			
		}else{
			return(NULL)
		} # File has no size: return NULL
	} # File did not exist
	
	# Test output
	if (!exists("input_hpa") || is.null(input_hpa)) {
		logger::log_warn("No HPA data to return.")
		return(NULL)
	}else{
		return(input_hpa)	
	}
}


download_size <- function(url){
	#' @title Get Download Size of a URL
	#' @description This function performs an HTTP HEAD request to a given URL
	#'   and extracts the 'Content-Length' header, returning the expected
	#'   download size in bytes. This allows checking file size without
	#'   downloading the full content, which can save bandwidth and time.
	#' @param url A character string specifying the URL of the resource.
	#'   Must be a non-empty string of length 1.
	#' @return A numeric value representing the content length in bytes.
	#'   Returns `NA` if the 'Content-Length' header is not found in the
	#'   HTTP response (e.g., for dynamic web pages, or if the server
	#'   does not provide this header), or if the URL does not exist.
	#' @importFrom httr HEAD
	#' @importFrom checkmate assert_string
	#' @examples
	#' \dontrun{ # These examples require network access and will not be run by default
	#' # Example with a known small file (R logo)
	#' download_size("https://www.r-project.org/R-logo.png")
	#'
	#' # Example with a URL that often does not have a content-length header (Google homepage)
	#' download_size("https://www.google.com")
	#'
	#' # Example with a non-existent URL (should return NA)
	#' download_size("https://www.example.com/nonexistent_file_xyz.txt")
	#'
	#' # Example of invalid input (will throw an error due to checkmate)
	#' try(download_size(123))
	#' try(download_size(""))
	#' }
	
	# Input validation using checkmate for robustness
	# Ensures 'url' is a single, non-empty character string.
	checkmate::assert_string(url)

	# Perform an HTTP HEAD request to get only the headers
	res <- httr::HEAD(url)

	# Extract URL status code
	return(as.numeric(res$status_code))
}
	
check_hpa_size <- function(x, limit = NA) {
	#' @title Check Human Protein Atlas (HPA) File Size
	#' @description This function constructs a URL for a specified Human Protein Atlas
	#'   (HPA) download file and retrieves its size in gigabytes (GB) using an HTTP HEAD request.
	#'   It can optionally check if the retrieved size exceeds a specified limit, issuing
	#'   a warning if it does.
	#' @param x A character string representing the filename or identifier of the
	#'   HPA file to check (e.g., "proteinatlas.tsv", "normal_tissue.tsv").
	#'   Must be a non-empty string.
	#' @param limit A numeric value specifying a size threshold in gigabytes (GB).
	#'   If the retrieved file size exceeds this limit, a warning message will be issued.
	#'   Defaults to `NA`, meaning no limit check is performed. Must be a non-negative number.
	#' @return A numeric value representing the file size in gigabytes (GB).
	#'   Returns `NA` if the file cannot be found, the URL is invalid, or the
	#'   'Content-Length' header is not provided by the server.
	#' @importFrom stringr str_glue
	#' @importFrom checkmate assert_string assert_number
	#' @examples
	#' \dontrun{ # These examples require network access and will not be run by default
	#' # Example: Check the size of the proteinatlas.tsv file
	#' # Note: The actual size may vary over time.
	#' size_atlas <- check_hpa_size("proteinatlas.tsv")
	#' print(size_atlas)
	#'
	#' # Example: Check a smaller file, with a warning if it's over 0.1 GB
	#' size_normal_tissue <- check_hpa_size("normal_tissue.tsv", limit = 0.1)
	#' print(size_normal_tissue)
	#'
	#' # Example: File that might exceed a small limit (e.g., to trigger a warning)
	#' # Suppose 'proteinatlas.tsv' is ~0.4 GB and we set a limit of 0.2 GB
	#' # size_atlas_limited <- check_hpa_size("proteinatlas.tsv", limit = 0.2)
	#' # print(size_atlas_limited) # This would issue a warning if size > 0.2
	#'
	#' # Example with a non-existent file (should return NA)
	#' check_hpa_size("non_existent_hpa_file.tsv")
	#'
	#' # Example of invalid input (will throw an error due to checkmate)
	#' try(check_hpa_size(123))
	#' try(check_hpa_size(""))
	#' try(check_hpa_size("proteinatlas.tsv", limit = -5))
	#' }

	# Input validation using checkmate
	checkmate::assert_string(x)
	checkmate::assert_number(limit, lower = 0, finite = TRUE, na.ok = TRUE)

	# Define URL for the HPA download file
	url_id <- stringr::str_glue("https://www.proteinatlas.org/download/tsv/{x}")

	# Get download size in bytes using the helper function
	size_bytes <- download_size(url_id)

	# Convert size to gigabytes
	size_gb <- size_bytes / (1024^3)

	# Conditional return logic
	if (is.na(limit)) {
		# If no limit is set, always return filename
		return(x)
	}else{
		# If a limit is set
		if (is.na(size_gb)) {
			# If size cannot be determined, return NULL
			return(NULL)
		}else if(size_gb < limit) {
			# If size is below the limit, return the original filename
			return(x)
		} else { # size_gb >= limit
		# If size is at or above the limit, issue a warning and return NULL
		logger::log_warn(
			"The file is at or exceeds the specified size limit.")
		return(NULL)
		}
	}
}	





extract_adc_rlt_targets <- function(x, dc, payloads = c("177-Lutetium", "225-Actinium", "212-Lead", "Exatecan and Analogue", "MMAE", "Vedotin", "DXd/DX8951 (MAAA-1181a)", "SN-38", "Camptothecin Derivatives", "DM4", "DM1", "MMAF", "Auristatin", "Irinotecan (CPT-11) and Analogues")) {

	# tar_load(beacon_api); x = beacon_api; payloads = c("177-Lutetium", "225-Actinium", "212-Lead", "Exatecan and Analogue", "MMAE", "Vedotin", "DXd/DX8951 (MAAA-1181a)", "SN-38", "Camptothecin Derivatives", "DM4", "DM1", "MMAF", "Auristatin", "Irinotecan (CPT-11) and Analogues")
	library(dplyr)
	library(tidyr)
	library(ggplot2)
	library(purrr)	
	
	## TODO: cluster modalities by payload/MoA
	# Prompt: You are a biotech executive, compiling a table for a business development audience, focusing on competitive intelligence. I will give you a list of Therapeutic classes. Please annotate these by theme, payload and mechanism-of-action. Please generate a CSV table I can download. Here is the input list
	# x |> 
	# dplyr::select(targets) |>
	# tidyr::unnest(targets) |>
	# dplyr::distinct() |>
	# dplyr::pull(target.name) |>
	# writeLines("tmp.txt")

	f1 <- file.path(dc, "beacon/beacon_modality_names.csv")	
	modality_dict <- readr::read_csv(f1) # TODO: Manual review needed!

	## --- Date Drug was first referenced + furthest stage of development ---
	drugs <-
		x[, 
		c(
			"primaryName", 
			"diseaseIndications",             
			"therapeuticClasses",             
			"targets",
			"payloads",
			"statuses",
			"totalNumberOfTrials",
			"highestPhaseOfDevelopment.name",
			"firstReferenced"
		)] |>
		tidyr::unnest(therapeuticClasses, keep_empty = TRUE) |>
		tidyr::unnest(statuses, keep_empty = TRUE, names_sep = "_") |>
		tidyr::unnest(targets, keep_empty = TRUE) |>
		tidyr::unnest(payloads, keep_empty = TRUE, names_sep = "_") |>
		dplyr::mutate(active = !grepl("Not Active", statuses_name)) |>
		dplyr::left_join(modality_dict, by = c("name" = "Therapeutic class")) |>
		dplyr::mutate(phase = factor(highestPhaseOfDevelopment.name, level = c("U (Unknown)", "Preclinical", "Early Phase I", "1", "1/2", "2", "2/3", "3", "4"))) |>
		dplyr::mutate(drug_class = ifelse(grepl("Vaccine", name), "Vaccine", name)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Antibody", name), "Antibody", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Drug Conjugate", name), "Drug conjugate", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("CAR|Cells|CTLs|Cell Therapy|Monocytes|cells", name), "Cell therapy", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Radio", name), "Radioligand", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Oligo|RNAi|shRNA|siRNA|gRNA", name), "Oligonucleotide", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Fusion|Recombinant", name), "Recombinant Protein", drug_class)) |>
		dplyr::mutate(target.name = forcats::fct_infreq(target.name)) |>
		dplyr::arrange(target.name) |>
		dplyr::filter(!target.name %in% c("Not applicable", "Undisclosed")) |>
		dplyr::filter(payloads_name %in% payloads) 

	## --- Use target.synonyms col to disambiguate ---
	lookup <- 
		tribble(
			~from, ~to,
			"Activated matriptase", "ST14",
			"oxMIF", "MIF",
			"CD175s", "CD175",
			"PTPµ", "PTPRM"
		)
	to_get <- 
		drugs |>
		dplyr::select(target.name, target.synonyms) |>
		tidyr::unnest(target.synonyms) |>
		dplyr::distinct() |>
		dplyr::mutate(
			target.synonyms = recode_values(target.synonyms, from = lookup$from, to = lookup$to, default = target.synonyms))

	## Manual annotation via Gemini call
	# to_get |> dplyr::pull(target.name) |> unique() |> as.character() |> writeLines("tmp1.txt")
	# to_get |> dplyr::pull(target.synonyms) |> unique() |> as.character() |> writeLines("tmp2.txt")
	f2 <- file.path(dc, "beacon/gene_disambiguation.tsv")	
	gemini_output <- readr::read_tsv(f2)

	## Synonym lookup (fault-tolerant) - N.B.: This is almost impossible. The Beacon encoding is a complete mess.
	# safe_fun <- purrr::possibly(synonym2symbol, otherwise = NULL)
	# tmp <- grep(" ", unique(to_get$target.name), value = TRUE, invert = TRUE)
	# output <- purrr::map(tmp, safe_fun)
	# tmp2 <- grep(" ", unique(to_get$target.synonyms), value = TRUE, invert = TRUE)
	# output2 <- purrr::map(tmp2, safe_fun)

	# ## Remove empties	
	# output <- 
		# output |>
		# map(function(d) {
			# # Ensure the data frame is not NULL or empty before mutating
			# if (!is.null(d) && nrow(d) > 0) {
				# dplyr::mutate(d, across(everything(), as.character))
			# } else {
				# NULL
			# }
		# }) |>
		# dplyr::bind_rows()
	# output2 <- 
		# output2 |>
		# map(function(d) {
			# # Ensure the data frame is not NULL or empty before mutating
			# if (!is.null(d) && nrow(d) > 0) {
				# dplyr::mutate(d, across(everything(), as.character))
			# } else {
				# NULL
			# }
		# }) |>
		# dplyr::bind_rows()

	# ## Get ENSGIDs
	# tmp_ensgid <- 
		# prepare_ensembl_ids(output$SYMBOL) |>
		# dplyr::filter(grepl("ENSG", GENEID))
	# output <-
		# dplyr::left_join(output, tmp_ensgid, by = "SYMBOL")
	# tmp_ensgid <- 
		# prepare_ensembl_ids(output2$SYMBOL) |>
		# dplyr::filter(grepl("ENSG", GENEID))
	# output2 <-
		# dplyr::left_join(output2, tmp_ensgid, by = "SYMBOL")

	# to_add <-
		# dplyr::bind_rows(output, output2) |>
		# dplyr::select(ALIAS, SYMBOL, GENEID) |>
		# dplyr::distinct() |>
		# tidyr::drop_na()

	## Append to original table
	to_get2 <-
		to_get |>
		dplyr::left_join(gemini_output, by = c("target.name" = "original_query")) |>
		dplyr::left_join(gemini_output, by = c("target.synonyms" = "original_query")) |>
		dplyr::mutate(SYMBOL = ifelse(is.na(HGNC_symbol.x), HGNC_symbol.y, HGNC_symbol.x)) |>
		dplyr::mutate(ENSGID = ifelse(is.na(ENSEMBL_ID.x), ENSEMBL_ID.y, ENSEMBL_ID.x)) |>
		dplyr::select(target.name, SYMBOL, ENSGID) |>
		tidyr::drop_na(SYMBOL) |>
		dplyr::distinct()
	out <-
		drugs |>
		dplyr::left_join(to_get2, by = "target.name")

	return(out)

}


get_biomart <- function(hgnc) {

	## --- Scaffolding ---
	# hgnc = c("FOLH1", "NECTIN4")

	## --- Dependencies ---
	library(dplyr)
	library(AnnotationDbi)
	library(org.Hs.eg.db)
	library(biomaRt)
	library(HGNChelper)
	library(rentrez)
	library(UniProt.ws)

	## Quality control
	hgnc_data <- HGNChelper::getCurrentHumanMap()
	hgnc_approved = all(hgnc %in% hgnc_data$`Approved.Symbol`)
	if(!hgnc_approved){
		stop("Unofficial non-HGNC symbol in input.")
	}

	logger::log_info("Querying biomaRt...\n")
	ensembl <- 
		biomaRt::useEnsembl(
			biomart = "genes", 
			dataset = "hsapiens_gene_ensembl"
		)
	# listAttributes(ensembl)	
	results_df <- 
		biomaRt::getBM(
			attributes = c("hgnc_symbol", "external_synonym", "ensembl_gene_id", "ensembl_peptide_id", "uniprotswissprot", "uniprot_gn_id"),
			filters = "hgnc_symbol",
			values = hgnc,
			mart = ensembl
		) |>
		dplyr::rename(
			"SYMBOL" = "hgnc_symbol",
			"ALIAS" = "external_synonym"
			) 

	return(results_df)
}

#' Calculate Total Extracellular Domain (ECD) Length
#'
#' This function parses a character string describing topological domains, such as
#' those found in UniProt feature annotations. It identifies all domains marked
#' as "Extracellular", calculates their individual lengths based on the provided
#' start and end positions, and returns the sum of these lengths.
#'
#' The function relies on the Tidyverse suite of packages (`stringr`, `tidyr`,
#' `dplyr`, `tibble`) to perform the string splitting, parsing, and summarization.
#' It is designed to handle strings containing multiple "TOPO_DOM" entries.
#'
#' @param s A character string containing one or more topological domain
#'   annotations. Each annotation is expected to start with "TOPO_DOM" followed
#'   by a numeric range (e.g., "30..667"), a "/note" tag (e.g., "Extracellular"),
#'   and an "/evidence" tag.
#'
#' @return A single numeric value representing the total length of all domains
#'   annotated as "Extracellular". If no such domains are found, it returns 0.
#'
#' @examples
#' # Example string with one extracellular and one cytoplasmic domain
#' domain_string <- "TOPO_DOM 30..667; /note=Extracellular; /evidence=ECO:0000255; TOPO_DOM 689..836; /note=Cytoplasmic; /evidence=ECO:0000255"
#'
#' # The expected result is (667 - 30) = 637
#' get_ecd(domain_string)
#'
#' # Example with no extracellular domains
#' domain_string_no_ecd <- "TOPO_DOM 1..20; /note=Cytoplasmic; /evidence=ECO:0000255"
#' get_ecd(domain_string_no_ecd)
#'
#' @importFrom stringr str_split
#' @importFrom tibble tibble
#' @importFrom tidyr extract separate_wider_delim
#' @importFrom dplyr filter mutate summarise pull
#'
get_ecd <- function(s) {
	# s <- "TOPO_DOM 1..7; /note=Cytoplasmic; /evidence=ECO:0000255; TOPO_DOM 29..81; /note=Extracellular; /evidence=ECO:0000255; TOPO_DOM 103..117; /note=Cytoplasmic; /evidence=ECO:0000255; TOPO_DOM 139..160; /note=Extracellular; /evidence=ECO:0000255; TOPO_DOM 182..209; /note=Cytoplasmic; /evidence=ECO:0000255"

	library(stringr)

	# 1. Split the string by "TOPO_DOM" and create an initial tibble
	#    - str_split returns a list, so we unlist it.
	#    - We filter out the first empty element that results from the split.
	initial_tibble <- 
		tibble::tibble(
			raw_data = unlist(str_split(s, "TOPO_DOM"))
		) |>
		dplyr::filter(raw_data != "")

	# 2. Use tidyr::extract to parse the data into columns
	#    - We drop the now-unused second capture group from the TOPO_DOM part.
	final_tibble <- 
		initial_tibble |>
		tidyr::extract(
			raw_data,
			into = c("TOPO_DOM", "note", "evidence"),
			regex = "(\\d+\\.\\.\\d+|\\d+);\\s*/note=([^;]+);\\s*/evidence=([^;]+)",
			remove = FALSE # Keep the raw_data column for inspection if needed
	)

	# 3. Get ECDs
	out <- 
		final_tibble |>
		# Filter for topological domains that are described as "Extracellular"
		dplyr::filter(note == "Extracellular") |>
		# Filter out single AA domains
		dplyr::filter(grepl("\\.\\.", TOPO_DOM)) |>
		# Calculate the length of each individual domain
		tidyr::separate_wider_delim(TOPO_DOM, delim = "..", names = c("begin", "end")) |>
		dplyr::mutate(ln= as.numeric(end) - as.numeric(begin)) |>
		# Sum the lengths of all extracellular domains
		dplyr::summarise(
			total_ecd_length = sum(ln, na.rm = TRUE),
			.groups = 'drop'
		) |>
		dplyr::pull(total_ecd_length)

	return(out)
}

get_disordered <- function(s) {
	# s <- "REGION 776..836; /note=Disordered; /evidence=ECO:0000256|SAM:MobiDB-lite"

	library(stringr)

	# 1. Split the string by "REGION" and create an initial tibble
	#    - str_split returns a list, so we unlist it.
	#    - We filter out the first empty element that results from the split.
	initial_tibble <- 
		tibble::tibble(
			raw_data = unlist(str_split(s, "REGION"))
		) |>
		dplyr::filter(raw_data != "")

	# 2. Use tidyr::extract to parse the data into columns
	#    - We drop the now-unused second capture group from the REGION part.
	final_tibble <- 
		initial_tibble |>
		tidyr::extract(
			raw_data,
			into = c("REGION", "note", "evidence"),
			regex = "(\\d+\\.\\.\\d+|\\d+);\\s*/note=([^;]+);\\s*/evidence=([^;]+)",
			remove = FALSE # Keep the raw_data column for inspection if needed
	)

	# 3. Get ECDs
	out <- 
		final_tibble |>
		# Filter for domains that are described as "Disordered"
		dplyr::filter(note == "Disordered") |>
		# Filter out single AA domains
		dplyr::filter(grepl("\\.\\.", REGION)) |>
		# Calculate the length of each individual domain
		tidyr::separate_wider_delim(REGION, delim = "..", names = c("begin", "end")) |>
		dplyr::mutate(ln= as.numeric(end) - as.numeric(begin)) |>
		# Sum the lengths of all extracellular domains
		dplyr::summarise(
			total_ecd_length = sum(ln, na.rm = TRUE),
			.groups = 'drop'
		) |>
		dplyr::pull(total_ecd_length)

	return(out)
}




get_glyc_count <- function(s) {
	# s = "CARBOHYD 39; /note=N-linked (GlcNAc...) asparagine; /evidence=ECO:0000255; CARBOHYD 122; /note=N-linked (GlcNAc...) asparagine; /evidence=ECO:0000255; CARBOHYD 180; /note=N-linked (GlcNAc...) asparagine; /evidence=ECO:0000255; CARBOHYD 205; /note=N-linked (GlcNAc...) asparagine; /evidence=ECO:0000255; CARBOHYD 270; /note=N-linked (GlcNAc...) asparagine; /evidence=ECO:0000255; CARBOHYD 310; /note=N-linked (GlcNAc...) asparagine; /evidence=ECO:0000255; CARBOHYD 386; /note=N-linked (GlcNAc...) asparagine; /evidence=ECO:0000255"

	# 1. Split the string and create an initial tibble
	#    - str_split returns a list, so we unlist it.
	#    - We filter out the first empty element that results from the split.
	initial_tibble <- 
		tibble::tibble(
			raw_data = unlist(str_split(s, "CARBOHYD"))
		) |>
		dplyr::filter(raw_data != "")
	return(nrow(initial_tibble))
}

get_uniprot <- function(x) {

	# tar_load(all_ensgids); x = all_ensgids

	library(UniProt.ws)
	library(UniProtExtractR)

	uniprotids <- 
		get_uniprotid(unique(x$GENEID)) |>
		tidyr::drop_na()

	## UniProt data (all the data you could need, >250 entries)
	up <- UniProt.ws(taxId = 9606)
	uniprot_data <-
		UniProt.ws::select(
			up,
			keys = unique(uniprotids$UNIPROTID),
			keytype = "UniProtKB",
			columns = columns(up)
		)
	new_uniport_query <-
		uniprot_data |>
			dplyr::select(any_of(c("", "Entry", "Entry.Name", "Alternative.sequence", "Reviewed", "Keywords", "Transmembrane", "Gene.Names", "Tissue.specificity", "X3D","Domain..FT.", "Gene.Ontology..cellular.component.", "Topological.domain", "Region","Glycosylation", "Features", "Subcellular.location..CC."))) |>
			dplyr::filter(grepl("Reference proteome", Keywords)) |> # https://www.uniprot.org/help/reference_proteome 
			dplyr::filter(!grepl("unreviewed", Reviewed)) # filter out "Computationally mapped potential isoform sequences"
			
	uniprot_extract <-
		UniProtExtractR::uniprotextract(
			new_uniport_query,
			map.up=NULL,
			write.local=FALSE
		) |> # includes transmembrane count/location
		dplyr::mutate(in_kidney = grepl("kidney|renal", Tissue.specificity, ignore.case = TRUE)) |> # ECD length missing? 
		dplyr::mutate(is_single_pass = grepl("Single-pass type I membrane protein|Single-pass membrane protein", `Subcellular.location..CC.`)) |>
		dplyr::mutate(is_multi_pass = grepl("Multi-pass membrane protein", `Subcellular.location..CC.`)) |>
		dplyr::mutate(is_multi_pass = grepl("Multi-pass membrane protein", `Subcellular.location..CC.`)) |>
		dplyr::mutate(is_plasma_membrane = grepl("plasma membrane", `Gene.Ontology..cellular.component.`))
		
	## --- Calculate the cumulative ECD length ---
	uniprot_extract <- 
		uniprot_extract |>
		dplyr::rowwise() |>
		dplyr::mutate(total_ecd_length = get_ecd(s = `Topological.domain`)) |>
		dplyr::mutate(total_disordered_length = get_disordered(s = `Region`)) |>
		# dplyr::mutate(glycosylation_sites = get_glyc_count(s = `Glycosylation`)) |>
		dplyr::mutate(glycosylation_sites = stringr::str_count(`Glycosylation`, "CARBOHYD")) |>
		dplyr::mutate(annotated_domain_count = stringr::str_count(`Domain..FT.`, "DOMAIN")) |>
		dplyr::ungroup()
	
	logger::log_info("Complete: get_uniprot")

	tmp <-
		uniprot_extract |>
		dplyr::distinct()	
	to_add <- 
		uniprotids |>
		dplyr::distinct() |>
		dplyr::left_join(tmp, by = c("UNIPROTID" = "Entry")) |>
		#dplyr::select(SYMBOL, Transmembrane_count) |> # modify if more info needed
		dplyr::select(!GENEID) |>
		tidyr::drop_na(`Entry.Name`) |>
		dplyr::distinct() 
		# dplyr::group_by(SYMBOL) |>
		# dplyr::slice_max(order_by = Transmembrane_count)
	out <- 
		x |>
		dplyr::left_join(
			to_add, 
			by = c("SYMBOL"), 
			relationship = "many-to-many"
		) # to accomodate DDR1/TOR2A
		
	## Final deduplication
	out <-
		out |>
		dplyr::distinct()
	
	return(out)
}


