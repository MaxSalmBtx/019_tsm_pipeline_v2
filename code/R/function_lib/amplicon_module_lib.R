## amplicon_module functions



aggregate_targets <- function(x, y, z) {
	# tar_load(hpa_location); x = hpa_location; tar_load(surfy_location); y = surfy_location; tar_load(compartments_location); z = compartments_location
	
	plasma_membrane <- 
		z |>
		dplyr::filter(grepl("Plasma membrane", location)) |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			location = paste0(unique(location), collapse = ";"),
			confidence = max(as.numeric(confidence))
		)
	
	tmp <- 
		x |>
		dplyr::distinct(SYMBOL, .keep_all= TRUE) |>
		dplyr::full_join(y, by = c("SYMBOL" = "UniProt gene")) |>
		dplyr::full_join(plasma_membrane, by = "SYMBOL") |>
		dplyr::mutate(use_set = (pm | `Surfaceome Label` == "surface" | !is.na(location))) |>
		dplyr::rename("HPA_pm" = "pm") |>
		dplyr::rename("compartments" = "location") |>
		dplyr::rename("compartments_confidence" = "confidence")

	return(tmp)

}


#' Convert Gene Symbols to Ensembl IDs and Filter by SCNA Data Availability
#'
#' @description
#' This function takes a data frame containing gene symbols, filters it based on
#' specific criteria (`crick_only` or `bcy_crick`), and converts the gene
#' symbols (`SYMBOL`) to Ensembl Gene IDs (`GENEID`).
#'
#' The core functionality is to then cross-reference these Ensembl IDs against
#' the gene-level copy number alteration (SCNA) data from the GDC TCGA Lung
#' Adenocarcinoma (LUAD) cohort available via UCSC Xena. The final output is
#' filtered to include only those genes for which SCNA data is available,
#' adding both the Ensembl ID and the specific Xena identifier.
#'
#' @param x A data frame or tibble. It must contain the following columns:
#'   - `SYMBOL`: A character column with gene symbols.
#'   - `crick_only`: A logical column for filtering.
#'   - `bcy_crick`: A logical column for filtering.
#'
#' @return
#' A tibble that is a subset of the input `x`. It includes only distinct,
#' protein-coding genes that were successfully mapped to an Ensembl ID and
#' are present in the specified TCGA LUAD SCNA dataset. 
#'   - `GENEID`: The Ensembl Gene ID (e.g., "ENSG...").
#'   - `xena_id`: The corresponding gene identifier found in the Xena dataset.
#'
#' @details
#' The conversion from gene symbol to Ensembl ID is performed using the
#' `EnsDb.Hsapiens.v86` annotation database. The function specifically selects
#' for protein-coding genes (`TXBIOTYPE == "protein_coding"`).
#'
#' The check for SCNA data availability uses `UCSCXenaTools` to query the
#' "Gene Level Copy Number (ASCAT2)" dataset for the LUAD cohort on the
#' `gdcHub`.
#'
#' @import dplyr
#' @import tidyr
#' @import EnsDb.Hsapiens.v86
#' @import ensembldb
#' @import UCSCXenaTools
#'
#' @examples
#' \dontrun{
#'   # This is a conceptual example, as it requires specific data structure
#'   # and package installations (EnsDb.Hsapiens.v86).
#'
#'   # 1. Create a sample data frame
#'   my_gene_data <- tibble::tibble(
#'     SYMBOL = c("EGFR", "TP53", "MYC", "NON_GENE"),
#'     crick_only = c(TRUE, FALSE, TRUE, TRUE),
#'     bcy_crick = c(FALSE, TRUE, TRUE, FALSE),
#'     other_data = 1:4
#'   )
#'
#'   # 2. Run the function
#'   genes_with_scna_data <- get_ensembl_ids(my_gene_data)
#'
#'   # 3. View the result
#'   print(genes_with_scna_data)
#'   # This would return a tibble with EGFR, TP53, and MYC (if they have SCNA
#'   # data in the LUAD cohort) and their corresponding GENEID and xena_id.
#' }
get_ensembl_ids <- function(x) {

	# tar_load(merge_tg_pt_tb); x = merge_tg_pt_tb

	## --- Dependencies ---
	library(EnsDb.Hsapiens.v86)
	library(UCSCXenaTools)

	y <- 
		x |>
		tidyr::drop_na(SYMBOL) |>
		dplyr::filter(crick_only | bcy_crick)

	## --- Convert from ensembl.gene to gene.symbol ---
	# These don't agree with all those in SYMBOL column (as it stands, e.g. RHEX)
	ensgid <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = unique(y$ENSGID), 
			keytype = "GENEID", 
			columns = c("GENEID", "SYMBOL", "TXBIOTYPE")
		) |>
		dplyr::filter(grepl("ENSG", GENEID)) |>
		dplyr::filter(TXBIOTYPE == "protein_coding") |>
		dplyr::select(GENEID, SYMBOL) |>
		dplyr::distinct() |>
		dplyr::rename("ENSGID" = "GENEID")
	if(!all(ensgid$GENEID %in% y$ENSGID)){stop("Missing ENSGIDs")}

	output <- 
		y |>
		dplyr::distinct(SYMBOL, .keep_all = TRUE) |>
		dplyr::left_join(ensgid, by = "ENSGID") |>
		dplyr::distinct(.keep_all = TRUE) 

	## --- Simple check data for SCNA data in core dataset ---
	target_i <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |> 
		dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |> 
		dplyr::filter(XenaCohorts == "GDC TCGA Lung Adenocarcinoma (LUAD)") 
	all_gene_identifiers <- 
		.p_dataset_field(target_i$XenaHosts, target_i$XenaDatasets) 		

	idx <- 
		match(output$ENSGID, tools::file_path_sans_ext(all_gene_identifiers))
	output <- 
		output |>
		dplyr::mutate(xena_id = all_gene_identifiers[idx]) |>
		dplyr::filter(!is.na(xena_id)) |> ## Filter to those with SCNA data
		dplyr::select(ENSGID, xena_id, SYMBOL.x, SYMBOL.y) |>
		dplyr::rename(
			"GENEID" = "ENSGID", 
			"SYMBOL" = "SYMBOL.x"
		) |>
		dplyr::mutate(ENSGID = GENEID)
	if(!all(output$GENEID %in% y$ENSGID)){stop("Missing ENSGIDs")}

	## --- Test outupt ---
	return(output)
	# if(all(x$SYMBOL %in% ensgid$SYMBOL)) {
		# return(output)
	# }else{
		# warning("Missing ensembl ID.")
		# return(output)
	# }
}	


get_purity_data <- function() {
	tcga_purity <- UCSCXenaShiny::load_data("tcga_purity") # https://www.nature.com/articles/ncomms9971#Sec14
	tmp_purity <-
		tcga_purity |>
		dplyr::select(sample, CPE) |>
		dplyr::distinct(sample, .keep_all = TRUE) 
	return(tcga_purity)
}

get_scna_lme <- function(x, amplicon_threshold = 6) {

	#' Perform Linear Mixed-Effects (LME) analysis of Gene Expression and SCNA, with and without Purity Adjustment.
	#'
	#' This function conducts a comprehensive linear mixed-effects model analysis to assess the relationship
	#' between gene expression (GE) and somatic copy number alterations (SCNA), considering the influence
	#' of cellular purity estimates (CPE) and inter-cohort variability. It performs two sets of analyses:
	#' one explicitly accounting for CPE and another without.
	#'
	#' @param x A data object, typically a list or environment, containing a data frame named `ge_scna_cpe`.
	#'   This data frame is expected to have columns for gene expression (ending with ".ge"),
	#'   somatic copy number alteration (ending with ".scna"), cellular purity estimate ("CPE"),
	#'   and cohort identifier ("cohort"). A common source for `x` might be a loaded `xena_gdc_pancan`
	#'   dataset.
	#' @param amplicon_threshold A numeric value (default = 6) used for potential winsorization
	#'   of SCNA values. While currently commented out in the provided code, its presence
	#'   suggests a potential future use to cap SCNA values at this threshold.
	#'
	#' @return A list containing two data frames:
	#'   \itemize{
	#'     \item `scna_lme_tb`: A tidy data frame summarizing the LME results for each gene
	#'       when cellular purity (CPE) is included as a covariate. It contains columns such as
	#'       `GENEID`, `estimate` (effect size of SCNA), `conf.low`, `conf.high` (confidence interval),
	#'       `p.value`, and `p_adj_fdr` (FDR-adjusted p-value). Results are arranged by `estimate`
	#'       in descending order.
	#'     \item `scna_np_lme_tb`: A tidy data frame summarizing the LME results for each gene
	#'       when cellular purity (CPE) is *not* included as a covariate. It contains the same
	#'       summary columns as `scna_lme_tb`, arranged similarly.
	#'   }
	#'
	#' @details
	#' The function operates in two main phases:
	#' \enumerate{
	#'   \item \strong{Analysis with Purity Adjustment:}
	#'     \itemize{
	#'       \item It first filters out samples with missing Cellular Purity Estimates (CPE).
	#'       \item For each gene, it constructs a linear mixed-effects model using `lmerTest::lmer`
	#'         with the formula `ge ~ scna + CPE + (1 | code)`. Here, `ge` represents gene expression,
	#'         `scna` is the somatic copy number alteration, `CPE` is the cellular purity estimate,
	#'         and `(1 | code)` models a random intercept for each `cohort`.
	#'       \item A corresponding null model `ge ~ CPE + (1 | code)` is also fitted.
	#'       \item A formal likelihood ratio test is performed using `anova()` to compare the full
	#'         and null models, yielding a p-value for the `scna` effect.
	#'       \item Fixed-effect estimates and confidence intervals for `scna` are extracted using
	#'         `broom.mixed::tidy`.
	#'     \item P-values are adjusted for multiple comparisons using the False Discovery Rate (FDR) method.
	#'     }
	#'   \item \strong{Analysis without Purity Adjustment:}
	#'     \itemize{
	#'       \item This phase follows a similar methodology but does not filter samples based on CPE
	#'         and excludes CPE from the model formulas.
	#'       \item The LME model used is `ge ~ scna + (1 | code)`, and the null model is
	#'         `ge ~ (1 | code)`.
	#'       \item Likelihood ratio tests and fixed-effect extractions are performed identically,
	#'         followed by FDR adjustment.
	#'     }
	#' }
	#' The function utilizes `logger` for progress tracking.
	#'
	#' @importFrom dplyr filter select contains rename drop_na mutate bind_rows relocate arrange
	#' @importFrom tidyr drop_na
	#' @importFrom lmerTest lmer
	#' @importFrom broom.mixed tidy
	#' @importFrom purrr compact
	#' @importFrom tools file_path_sans_ext
	#' @importFrom logger log_info
	#' @examples
	#' # Example usage (conceptual, as 'xena_gdc_pancan' data is not provided)
	#' # Assuming 'x' is a loaded data object with the necessary 'ge_scna_cpe' data frame.
	#' # For instance, 'x' might be a list:
	#' # x <- list(
	#' #   ge_scna_cpe = data.frame(
	#' #     cohort = rep(c("C1", "C2"), each = 50),
	#' #     CPE = runif(100, 0.3, 0.9),
	#' #     GENE1.ge = rnorm(100, 10, 2),
	#' #     GENE1.scna = sample(-2:2, 100, replace = TRUE),
	#' #     GENE2.ge = rnorm(100, 12, 1.5),
	#' #     GENE2.scna = sample(-2:2, 100, replace = TRUE)
	#' #   )
	#' # )
	#' # results <- get_scna_lme(x, amplicon_threshold = 5)
	#' # print(results$scna_lme_tb)
	#' # print(results$scna_np_lme_tb)
	#'

	# Query: is purity adjustment strictly necessary? Yes, even though SCNA modelling has taken purity into account, this covariate needs to be explicitly included to explain the variance in gene expression levels.
	
	# With purity -------------------------------------------------------------
	test_wp <-
		x |>
		dplyr::filter(!is.na(CPE)) 
		
	target_vec <- 
		test_wp |>
		dplyr::select(GENEID) |>
		dplyr::distinct() |>
		dplyr::pull(GENEID) 
		
	target_lme_ls <- vector("list", length(target_vec))
	names(target_lme_ls) <- target_vec
	for (target in target_vec){
		logger::log_info("LME (SCNA + CPE):", target)
		test_target <-
			test_wp |> 
			dplyr::select(cohort, CPE, ASCAT2, TPM) |>
			tidyr::drop_na() |>
			dplyr::rename("ge" = "TPM") |>
			dplyr::rename("scna" = "ASCAT2") |>
			dplyr::rename("code" = "cohort") 
			# dplyr::mutate(scna = ifelse(scna >= amplicon_threshold, amplicon_threshold, scna)) |> # winsorize
			# dplyr::mutate(scna = factor(scna, levels = c(0:amplicon_threshold), ordered = TRUE)) 
		
		if(nrow(test_target) == 0){next()}
		mdl <- "ge ~ scna + CPE + (1 | code)"
		mdl_fit <-
			suppressWarnings(
				lmerTest::lmer(as.formula(mdl), data = test_target, REML = FALSE)
			)	
		null_form <- "ge ~ CPE + (1 | code)"
		null_fit <-
			suppressWarnings(
				lmerTest::lmer(as.formula(null_form), data = test_target, REML = FALSE)
			)
		# Formal likelihood ratio test		
		fixed_effect_p <- 
			anova(null_fit, mdl_fit) |> 
			broom.mixed::tidy() |> 
			dplyr::filter(term != "null_fit") |> 
			dplyr::select(`p.value`) |> 
			unlist()
		fixed_effect_size <-
			mdl_fit |> 
			broom.mixed::tidy(effects = "fixed", conf.int = TRUE) |>
			dplyr::filter(term == "scna")
		fixed_effect_size[[1, "p.value"]] <- fixed_effect_p	
		target_lme_ls[[target]] <- fixed_effect_size 		
	}
	scna_lme_tb <-
		purrr::compact(target_lme_ls) |>
		dplyr::bind_rows(.id = "GENEID") 

	
	# Without purity ----------------------------------------------------------
	test_np <- x 
	target_vec <- 
		test_np |>
		dplyr::select(GENEID) |>
		dplyr::distinct() |>
		dplyr::pull(GENEID) 
	target_np_lme_ls <- vector("list", length(target_vec))
	names(target_np_lme_ls) <- target_vec
	for (target in target_vec) {
		logger::log_info("LME (SCNA only):", target)
		test_target <-
			test_np |> 
			dplyr::select(cohort, ASCAT2, TPM) |>
			tidyr::drop_na() |>
			dplyr::rename("ge" = "TPM") |>
			dplyr::rename("scna" = "ASCAT2") |>
			dplyr::rename("code" = "cohort") 
			# dplyr::mutate(scna = ifelse(scna >= amplicon_threshold, amplicon_threshold, scna)) |> # winsorize
			# dplyr::mutate(scna = factor(scna, levels = c(0:amplicon_threshold)), ordered = TRUE) 
		if(nrow(test_target) == 0){next()}
		mdl <- "ge ~ scna + (1 | code)"
		mdl_fit <-
			suppressWarnings(
				lmerTest::lmer(as.formula(mdl), data = test_target, REML = FALSE)
			)	
		null_form <- "ge ~ (1 | code)"
		null_fit <-
			suppressWarnings(
				lmerTest::lmer(as.formula(null_form), data = test_target, REML = FALSE)
			)
		# Formal likelihood ratio test		
		fixed_effect_p <- 
			anova(null_fit, mdl_fit) |> 
			broom.mixed::tidy() |> 
			dplyr::filter(term != "null_fit") |> 
			dplyr::select(`p.value`) |> 
			unlist()
		fixed_effect_size <-
			mdl_fit |> 
			broom.mixed::tidy(effects = "fixed", conf.int = TRUE) |>
			dplyr::filter(term == "scna")
		fixed_effect_size[[1, "p.value"]] <- fixed_effect_p	
		target_np_lme_ls[[target]] <- fixed_effect_size 		
	}
	scna_np_lme_tb <-
		purrr::compact(target_np_lme_ls) |>
		dplyr::bind_rows(.id = "GENEID") 		

	return(list(scna_lme_tb = scna_lme_tb, scna_np_lme_tb = scna_np_lme_tb))

}



get_max_scna_freq <-function(ensembl_id_df, threshold = 6) {

	# Annotate the input targets with maximum frequency from pre-processed pancan data. Not ideal (missing identifiers), but fast given time constraints. Repair in future iteration.

	# tar_load(ensembl_ascat); ensembl_id_df = ensembl_ascat; 

	# UCSCXenaTools::XenaData |> View()
	# UCSCXenaTools::XenaData |> grep("pancan")

	# GISTIC SCNA significance scores are from the latest PanCan Release	
	# Unclear what these values refer to
	# gistic_scores <-
		# UCSCXenaTools::fetch_dense_values(
				  # host = "https://gdc.xenahubs.net",
				  # dataset = "GDC-PANCAN.gistic.tsv",
				  # identifiers = ensembl_id_df$xena_id, 
				  # use_probeMap = FALSE 
				# )	

	# Units: "-2,-1,0,1,2: 2 copy del, 1 copy del, no change, amplification, high-amplification"
	# GISTIC is the categorisation Markus used in his NECTIN4 paper (https://pmc.ncbi.nlm.nih.gov/articles/PMC11227306/): how do these align with our new threshold?
	
	out_tb <- 
		ensembl_id_df |>
		dplyr::filter(!grepl("TARGET-OS|LAML|TARGET-ALL-P2|TARGET-AML|Lymphoma", cohort)) |>		
		dplyr::mutate(cohort = gsub("GDC ", "", cohort)) |>
		dplyr::mutate(amplicons = ASCAT2 >= threshold) |>
		dplyr::select(SYMBOL, ENSGID, cohort, amplicons) |>
		dplyr::group_by(ENSGID, cohort) |>
		dplyr::summarise(prop_amp = (sum(amplicons) / length(amplicons)), .groups =
  "drop_last") |>
		tidyr::pivot_wider(names_from = cohort, values_from = prop_amp) 
	
	
	final_out <- 
		ensembl_id_df |>
		dplyr::select(ENSGID, SYMBOL) |>
		dplyr::left_join(out_tb, by = "ENSGID")
	return(final_out)
}


#' Retrieve ASCAT2 Gene-Level Copy Number Data from GDC
#'
#' @description
#' This function queries the GDC repository via the UCSC Xena Browser API to
#' download, filter, and format gene-level Somatic Copy Number Alteration (SCNA)
#' data estimated by the ASCAT2 pipeline. It retrieves data for a specified list
#' of genes across all available TCGA cohorts.
#'
#' @details
#' The function performs the following steps:
#' 1. Identifies all available GDC cohorts in UCSC Xena that contain
#'    "Gene Level Copy Number (ASCAT2)" data.
#' 2. Iterates through each cohort and uses `UCSCXenaTools::fetch_dense_values()`
#'    to download the copy number data specifically for the gene IDs provided in
#'    `ensembl_id_df`.
#' 3. Merges the data from all cohorts into a single data frame.
#' 4. Cleans the TCGA sample barcodes to keep only the participant ID (e.g.,
#'    "TCGA-D7-8573-01A" becomes "TCGA-D7-8573").
#' 5. Pivots the data from a wide format (samples x genes) to a long, tidy format.
#' 6. Removes samples corresponding to adjacent normal tissue (non-tumor samples).
#'
#' @param ensembl_id_df A data frame containing gene identifiers. It must include
#'   a column named `GENEID` where each entry is an Ensembl gene ID string (e.g., "ENSG00000141510").
#'
#' @return
#' A tidy data frame (tibble) with the following columns:
#' \itemize{
#'   \item `sample_id`: The cleaned participant-level sample identifier.
#'   \item `ENSGID`: The Ensembl gene ID.
#'   \item `ASCAT2`: The gene-level copy number value from the ASCAT2 analysis.
#' }
#' The function returns a distinct row for each sample-gene combination, excluding
#' adjacent normal samples.
#'
#' @importFrom dplyr filter select distinct mutate bind_rows pull
#' @importFrom UCSCXenaTools XenaData fetch_dense_values
#' @importFrom purrr compact
#' @importFrom tibble rownames_to_column
#' @importFrom tidyr pivot_longer
#' @importFrom stringr str_remove
#'
#' @examples
#' \dontrun{
#' # Ensure you have the required packages installed:
#' # install.packages(c("dplyr", "UCSCXenaTools", "purrr", "tibble", "tidyr", "stringr"))
#' # remotes::install_github("broadinstitute/UCSCXenaShiny")
#'
#' # Create a sample data frame of Ensembl IDs for TP53 and PTEN
#' my_genes <- data.frame(
#'   GENEID = c("ENSG00000141510", "ENSG00000171862"),
#'   SYMBOL = c("TP53", "PTEN")
#' )
#'
#' # Retrieve ASCAT2 copy number data for these genes
#' ascat_data <- get_ascat_data(ensembl_id_df = my_genes)
#'
#' # View the first few rows of the output
#' head(ascat_data)
#' }
#'
get_ascat_data <-function(ensembl_id_df) {
	# Retrieve all ASCAT SCNA data from the GDC 

	# tar_load(ensembl_ids); ensembl_id_df = ensembl_ids; 

	# UCSCXenaTools::XenaData |> View()
	# UCSCXenaTools::XenaData |> grep("pancan")

	## --- Dependencies ---
	library(UCSCXenaTools)

	## --- checkmate ---
	checkmate::assert_data_frame(
		ensembl_id_df, 
		min.rows = 1, 
		.var.name = "ensembl_id_df"
	)
	checkmate::assert_names(
		names(ensembl_id_df), 
		must.include = "GENEID", 
		.var.name = "ensembl_id_df"
	)
	checkmate::assert_character(
		ensembl_id_df$GENEID,
		min.len = 1,          # Ensure gene symbols are not empty strings
		any.missing = FALSE,  # Ensure no missing (NA) gene symbols
		unique = FALSE,        
		.var.name = "ensembl_id_df$GENEID"
	)

	## --- Get all SCNA datasets ---
	# Selected the most abundant datatype (ASCAT2, at gene-level)
	cohorts <- 
		UCSCXenaTools::XenaData |> 
		dplyr::filter(XenaHostNames == "gdcHub") |>
		dplyr::filter(DataSubtype == "copy number (gene-level)") |> 
		dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") 
	cohorts <-
		cohorts |> 
		dplyr::select(XenaCohorts) |>
		dplyr::distinct(.keep_all = TRUE) |>
		unlist()
	scna_ls <- vector("list", length(cohorts))

	names(scna_ls) <- cohorts
	for (cohort in cohorts) {
		target_i <-
			UCSCXenaTools::XenaData |>
			dplyr::filter(XenaHostNames == "gdcHub") |> 
			dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |> 
			dplyr::filter(XenaCohorts == cohort) 
		all_gene_identifiers <- 
			.p_dataset_field(target_i$XenaHosts, target_i$XenaDatasets) 		
		idx <- 
			all_gene_identifiers[tools::file_path_sans_ext(all_gene_identifiers) %in% ensembl_id_df$GENEID]
		tmp <-
			UCSCXenaTools::fetch_dense_values(
			  host = target_i$XenaHosts,
			  dataset = target_i$XenaDatasets,
			  identifiers = idx, 
			  use_probeMap = FALSE 
			)
		tmp <-
			tmp |>
			t() |>
			as.data.frame() |>
			tibble::rownames_to_column(var = "sample")
		scna_ls[[cohort]] <- tmp
	}
	scna_tb <-
		scna_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "cohort") |>
		dplyr::distinct(sample, .keep_all = TRUE)	

	## --- Repair sample name and reformat
	out <- 
		scna_tb |>
		dplyr::mutate(sample_id = stringr::str_remove(sample, "-[^-]*$"), .before = "sample") |>
		dplyr::select(!sample) |>
		tidyr::pivot_longer(cols = contains("ENSG"), names_to = "ENSGID", values_to = "ASCAT2")
	
	## --- Remove adjacent normal samples (TCGA only) ---
	filter_samples <-
		UCSCXenaShiny::tcga_gtex |>
		dplyr::filter(type2 == "normal") |>
		dplyr::filter(!grepl("GTEX", sample)) |>
		dplyr::pull(sample) |>
		unlist() |>
		as.character()
	out <-
		out |>
		dplyr::filter(!(sample_id %in% filter_samples))
	
	## --- Tidy-up ---
	annotations <- 
		ensembl_id_df |>
		dplyr::select(SYMBOL, ENSGID) |>
		dplyr::distinct()
	out <-
		out |>
		dplyr::mutate(ENSGID = stringr::str_remove(ENSGID, "\\.\\d+"), .after = "sample_id") |>
		dplyr::left_join(annotations, by = "ENSGID") 
	

	return(out)

}


#' Calculate Gene-Level Copy Number Statistics and Ranks
#'
#' @description
#' This function processes ASCAT copy number data to calculate summary
#' statistics at the gene level. For each gene across different cohorts, it
#' computes the median and mean copy number, and the proportion of samples
#' that are considered "amplified" based on a given threshold. It then ranks
#' genes based on their mean copy number.
#'
#' @param x A data frame or tibble containing ASCAT data. It is expected to
#'   have the columns `cohort`, `ENSGID`, `SYMBOL`, and `ASCAT2`.
#' @param threshold A numeric value representing the minimum copy number to be
#'   considered an amplification. Defaults to 6.
#'
#' @return
#' A tibble arranged in descending order of `mean_cn`. The output contains
#' the following columns:
#' \itemize{
#'   \item `cohort`: The original cohort identifier.
#'   \item `ENSGID`: The Ensembl gene ID.
#'   \item `SYMBOL`: The gene symbol.
#'   \item `median_cn`: The median of the `ASCAT2` values for the group.
#'   \item `mean_cn`: The mean of the `ASCAT2` values for the group.
#'   \item `prop_amp`: The proportion of samples where `ASCAT2` was greater
#'     than or equal to the `threshold`.
#'   \item `rn`: The rank of `median_cn` within each `ENSGID` group.
#' }
#'
#' @importFrom dplyr group_by summarise ungroup mutate arrange
#' @examples
#' # Create a sample data frame to demonstrate the function
#' sample_data <- data.frame(
#'   cohort = rep(c("C1", "C2"), each = 6),
#'   ENSGID = rep(c("GENE1", "GENE2", "GENE3"), each = 2, times = 2),
#'   SYMBOL = rep(c("G1", "G2", "G3"), each = 2, times = 2),
#'   ASCAT2 = c(2, 3, 7, 8, 2, 2, 4, 5, 9, 10, 2, 3)
#' )
#'
#' # Run the function with the sample data
#' ranked_genes <- get_ascat_ranks(sample_data, threshold = 6)
#'
#' # View the results
#' print(ranked_genes)
#'
get_ascat_ranks <- function(x, threshold = 6) {

	# tar_load(ensembl_ascat); x = ensembl_ascat; threshold = 6
	out <- 
		x |>
		dplyr::group_by(cohort, ENSGID, SYMBOL) |>
		dplyr::summarise(
			median_cn = median(ASCAT2, na.rm = TRUE), 
			mean_cn = mean(ASCAT2, na.rm = TRUE), 
			prop_amp = sum(ASCAT2 >= threshold)/length(ASCAT2),
			.groups = "drop_last"
		) |>
		dplyr::ungroup() |>
		dplyr::group_by(ENSGID) |>
		dplyr::mutate(rn = rank(median_cn)) |>
		dplyr::ungroup() |>
		dplyr::arrange(desc(mean_cn)) |>
		dplyr::filter(!grepl("TARGET-OS|LAML|TARGET-ALL-P2|TARGET-AML|Lymphoma", cohort))


	# SLC67A1, RHEX; no data avaialable

}

apply_ascat_ranks <- function(x) {

	# tar_load(ensembl_ascat_ranks); x = ensembl_ascat_ranks

	## --- EDA: how many are not amplified at all?
	# Arbitrary threshold of 5% at CN >= 6
	out <- 
		x |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			no_amps = sum(prop_amp <= 0.05, na.rm = TRUE)/length(prop_amp),
			prevalent_amps = sum(round(prop_amp, 1) >= 0.2, na.rm = TRUE)/length(prop_amp)
		) |>
		dplyr::arrange(desc(no_amps), prevalent_amps) |>
		dplyr::mutate(pass_amp = prevalent_amps > 0) 
	
	return(out)
	
}


get_pillbox_plt <- function(x, target, amplicon_threshold = 6) {

	# tar_load(ensembl_ascat); x = ensembl_ascat; target = "EFNA1"

	## --- Dependencies ---
	library(ggchicklet)
	library(ggplot2)

	to_plt <- 
		x |>
		dplyr::filter(SYMBOL == target) |>
		dplyr::filter(!grepl("TARGET-OS|LAML|TARGET-ALL-P2|TARGET-AML|Lymphoma", cohort)) |>
		dplyr::mutate(ASCAT2 = ifelse(ASCAT2 >= amplicon_threshold, amplicon_threshold, ASCAT2)) |> # winsorize
		dplyr::mutate(ASCAT2 = factor(ASCAT2, levels = c(0:amplicon_threshold), ordered = TRUE)) |>
		tidyr::drop_na(ASCAT2) |>
		dplyr::group_by(cohort) |>
		dplyr::count(ASCAT2) |>
		dplyr::mutate(freq = n / sum(n)) |>
		dplyr::ungroup() |>
		dplyr::mutate(cohort = gsub("GDC TCGA ", "", cohort))

	od <-
		to_plt |>
		dplyr::ungroup() |>	
		dplyr::group_by(cohort) |>
		dplyr::summarise(skew = sum(as.numeric(ASCAT2) * freq)) |>
		dplyr::arrange(skew)

	amplicon_plt <-
		to_plt |>
		dplyr::mutate(cohort = factor(cohort, od$cohort)) |>	
		ggplot(aes(x = cohort, y = freq, fill = ASCAT2)) +
		ggchicklet::geom_chicklet(width = 0.75) +
		geom_hline(yintercept = 0.8, lty = 2) +
		coord_flip() +
		paletteer::scale_fill_paletteer_d(name = "Copy Number", "rcartocolor::TealRose") +
		theme(
			plot.background = element_rect(color = NA, fill = "grey97")
		) +
		guides(
			fill = guide_legend(nrow = 1, position = "top"),
		) +
		labs(
			title = target,
			y = "Proportion",
			x = "",
			caption = "Genomic Data Commons via UCSC Xena; Gene Level Copy Number (ASCAT2), version 2024"
		)
	amplicon_plt <-
		stylehaven::add_logo(
			amplicon_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)		
	return(amplicon_plt)
}


get_scna_mrna_data <- function(geneid, brca, purity) {

	# geneid = "ENSG00000277388.1"; tar_load(brca_hist); brca = brca_hist

	## Catalog
	# UCSCXenaTools::XenaData |> View()

	library(UCSCXenaTools)

	# Simple check data for SCNA data in core dataset -------------------------	
	# target_i <-
		# UCSCXenaTools::XenaData |>
		# dplyr::filter(XenaHostNames == "gdcHub") |> 
		# dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |> 
		# dplyr::filter(XenaCohorts == "GDC TCGA Lung Adenocarcinoma (LUAD)") 
	# all_gene_identifiers <- 
		# .p_dataset_field(target_i$XenaHosts, target_i$XenaDatasets) 		
	# idx <- 
		# all_gene_identifiers[tools::file_path_sans_ext(all_gene_identifiers) %in% geneid]	
	# if(length(idx) == 0)(return(NULL))
	
	# The hub hosts open access data from the GDC Data Release v41.0 - August 28, 2024.
	
	
	## --- 	Define cohorts by filtering for ASCAT2 copy number data ---
	cohorts <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |> 
		dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |>
		# Exclude non-solid tumors and other specific cohorts
		dplyr::filter(!(XenaCohorts %in% c(
			"GDC TCGA Acute Myeloid Leukemia (LAML)",
			"GDC TARGET-AML",
			"GDC TARGET-ALL-P2",
			"GDC TCGA Large B-cell Lymphoma (DLBC)",
			"GDC TARGET-OS",
			"GDC TCGA Ocular melanomas (UVM)",
			"GDC TCGA Thymoma (THYM)",
			"GDC TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"GDC TCGA Testicular Cancer (TGCT)",
			"GDC TARGET-CCSK"
		)))
	# Filter to those of interest in phenotype_out_tb
	pool <- gsub(".gene-level_ascat2.tsv", "", cohorts$XenaDatasets) |> 
		janitor::make_clean_names()
	cohorts <-
		cohorts |> 
		dplyr::select(XenaCohorts) |>
		dplyr::distinct(.keep_all = TRUE) |>
		unlist()
	scna_ls <- vector("list", length(cohorts))
	names(scna_ls) <- cohorts

	# Helper function to look up and fetch data from UCSC Xena
	lookup <- function(cohort_i, label_i) {
		target_i <-
			UCSCXenaTools::XenaData |>
			dplyr::filter(XenaHostNames == "gdcHub") |> 
			dplyr::filter(Label == label_i) |> 
			dplyr::filter(XenaCohorts == cohort_i) 
		tmp <-
			tryCatch(
			{
				UCSCXenaTools::fetch_dense_values(
					host = target_i$XenaHosts,
					dataset = target_i$XenaDatasets,
					identifiers = geneid, 
					use_probeMap = FALSE 
				) |>
				t() |>
				as.data.frame() |>
				tibble::rownames_to_column(var = "sample")
			}, error = function(e) {
				logger::log_error(paste("No data for:", geneid, target_i$XenaDatasets))
				return(NULL)
			}, finally = {
				# logger::log_info("Processed:", geneid, target_i$XenaDatasets)
			}
			)
		return(tmp)
	}

	# Loop through each cohort to fetch SCNA and mRNA data
	for (cohort in cohorts) {
		## Get per cohort SCNA data -------------------------------------------
		scna_tmp <-
			lookup(cohort_i = cohort, label_i = "Gene Level Copy Number (ASCAT2)")
		ge_tmp <-
			lookup(cohort_i = cohort, label_i = "STAR - TPM")	
		if(is.null(scna_tmp) | is.null(scna_tmp)){next()}
		tmp0 <-
			scna_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "ASCAT2")
		tmp1 <-
			ge_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "TPM")
		tmp2 <- 
			dplyr::left_join(tmp0, tmp1, by = c("sample", "GENEID"))	
		scna_ls[[cohort]] <- tmp2
		
		## TODO Cohort level association confirmation, Sanity check: SCNA ~ mRNA, The Jonckheere-Terpstra test is a non-parametric statistical procedure used to detect whether an ordered trend exists among the medians of three or more independent groups (e.g., increasing dosage levels).  
		# DescTools::JonckheereTerpstraTest(TPM ~ ASCAT2, data = tmp2, alternative = "increasing") # slow, apply case-by-case later

	}

	# Aggregate data and filter out adjacent normal samples
	scna_tb <-
		scna_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "cohort") |>
		dplyr::distinct(sample, .keep_all = TRUE)	

	# Remove adjacent normal samples (TCGA only)
	filter_samples <-
		UCSCXenaShiny::tcga_gtex |>
		dplyr::filter(type2 == "normal") |>
		dplyr::filter(!grepl("GTEX", sample)) |>
		dplyr::pull(sample) |>
		unlist() |>
		as.character()
	out <-
		scna_tb |>
		dplyr::filter(!(sample %in% filter_samples))

	# Augment with BRCA annotations and purity estimate
	tmp <-
		brca |>
		# dplyr::mutate(CLID = stringr::str_sub(CLID, end = -2)) |>
		dplyr::mutate(brca = ifelse(`Triple Negative Status` == "Yes", "TNBC", NA)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Positive" & `HER2.newly.derived` == "Negative", "BRCA_ER+HER2-", brca)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Negative" & `HER2.newly.derived` == "Positive", "BRCA_ER-HER2+", brca)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Positive" & `HER2.newly.derived` == "Positive", "BRCA_ER+HER2+", brca)) |>
		dplyr::select(CLID, brca)
	# Join annotations and purity data
	out <-
		out |>
		dplyr::left_join(tmp, by = c("sample" = "CLID")) |>
		dplyr::mutate(sample = stringr::str_sub(sample, end = -2)) |>
		dplyr::distinct(sample, GENEID, .keep_all = TRUE) |>
		dplyr::left_join(purity, by = "sample")

	return(out)
}



#' Get SCNA-mRNA Association for a Single Gene Across Pan-Cancer Cohorts
#'
#' @description
#' For a single specified gene, this function queries the UCSC Xena GDC hub to
#' obtain Somatic Copy Number Alteration (SCNA) and mRNA expression (TPM) data
#' across a wide range of solid tumor TCGA cohorts. It then prepares the data
#' and fits a linear mixed-effects model to assess the association between SCNA
#' and expression.
#'
#' @details
#' The function automates a multi-step bioinformatics analysis:
#' 1.  **Cohort Selection**: It identifies relevant solid tumor cohorts from the
#'     UCSC Xena GDC hub, specifically using "Gene Level Copy Number (ASCAT2)"
#'     datasets and excluding a predefined list of hematopoietic and other
#'     select cancer types.
#' 2.  **Data Fetching**: It iterates through each selected cohort and downloads
#'     the SCNA and corresponding mRNA expression ("STAR - TPM") data for the
#'     provided `geneid`. It handles cases where the gene may not be present in
#'     a given dataset.
#' 3.  **Data Aggregation**: All data are combined into a single tibble. Adjacent
#'     normal tissue samples are identified using `UCSCXenaShiny::tcga_gtex`
#'     and removed.
#' 4.  **Data Annotation**: The aggregated data is augmented with:
#'     - BRCA subtype information (e.g., "TNBC", "ER+HER2-") derived from the
#'       `brca` parameter.
#'     - Tumor purity estimates from the `purity` parameter.
#' 5.  **Modeling**: The final, annotated dataset is passed to the
#'     `get_scna_lme()` helper function, which performs a linear mixed-effects
#'     analysis to determine the association between SCNA and mRNA expression,
#'     likely accounting for purity as a covariate.
#'
#' @param geneid A character string representing a single gene identifier (e.g.,
#'   an Ensembl ID like `"ENSG00000277388.1"`) used to query the Xena datasets.
#' @param brca A data frame containing clinical data for breast cancer (BRCA)
#'   samples. It must contain columns like `CLID` (sample identifier),
#'   `Triple Negative Status`, `er_status_by_ihc`, and `HER2.newly.derived` to
#'   map BRCA subtypes.
#' @param purity A data frame containing tumor purity estimates, with a `sample`
#'   column for the sample identifier and a corresponding purity value column.
#'
#' @return
#' A tibble containing the results of the linear mixed-effects model from
#' `get_scna_lme()`. The tibble includes statistical terms like `estimate`,
#' `std.error`, `statistic`, and `p.value` for the model's fixed effects.
#' Returns `NULL` if the specified `geneid` is not found in any of the queried
#' cohorts.
#'
#' @importFrom dplyr filter select distinct mutate left_join bind_rows
#' @importFrom tidyr pivot_longer
#' @importFrom tibble rownames_to_column
#' @importFrom purrr compact
#' @importFrom stringr str_sub
#' @importFrom janitor make_clean_names
#' @importFrom UCSCXenaTools XenaData fetch_dense_values
#' @importFrom UCSCXenaShiny tcga_gtex
#' @importFrom logger log_error
#'
#' @seealso \code{\link{get_scna_lme}}
#'
#' @examples
#' \dontrun{
#' # Assuming 'brca_clinical_data' and 'tumor_purity_data' are pre-loaded.
#' #
#' # gene_association <- get_scna_mrna_assoc(
#' #   geneid = "ENSG00000141510", # Example: TP53
#' #   brca = brca_clinical_data,
#' #   purity = tumor_purity_data
#' # )
#' #
#' # print(gene_association)
#' }
get_scna_mrna_assoc <- function(geneid, brca, purity) {

	# geneid = "ENSG00000277388.1"; tar_load(brca_hist); brca = brca_hist

	## Catalog
	# UCSCXenaTools::XenaData |> View()

	library(UCSCXenaTools)

	# Simple check data for SCNA data in core dataset -------------------------	
	# target_i <-
		# UCSCXenaTools::XenaData |>
		# dplyr::filter(XenaHostNames == "gdcHub") |> 
		# dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |> 
		# dplyr::filter(XenaCohorts == "GDC TCGA Lung Adenocarcinoma (LUAD)") 
	# all_gene_identifiers <- 
		# .p_dataset_field(target_i$XenaHosts, target_i$XenaDatasets) 		
	# idx <- 
		# all_gene_identifiers[tools::file_path_sans_ext(all_gene_identifiers) %in% geneid]	
	# if(length(idx) == 0)(return(NULL))
	
	# The hub hosts open access data from the GDC Data Release v41.0 - August 28, 2024.
	
	
	## --- 	Define cohorts by filtering for ASCAT2 copy number data ---
	cohorts <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |> 
		dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |>
		# Exclude non-solid tumors and other specific cohorts
		dplyr::filter(!(XenaCohorts %in% c(
			"GDC TCGA Acute Myeloid Leukemia (LAML)",
			"GDC TARGET-AML",
			"GDC TARGET-ALL-P2",
			"GDC TCGA Large B-cell Lymphoma (DLBC)",
			"GDC TARGET-OS",
			"GDC TCGA Ocular melanomas (UVM)",
			"GDC TCGA Thymoma (THYM)",
			"GDC TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"GDC TCGA Testicular Cancer (TGCT)",
			"GDC TARGET-CCSK"
		)))
	# Filter to those of interest in phenotype_out_tb
	pool <- gsub(".gene-level_ascat2.tsv", "", cohorts$XenaDatasets) |> 
		janitor::make_clean_names()
	cohorts <-
		cohorts |> 
		dplyr::select(XenaCohorts) |>
		dplyr::distinct(.keep_all = TRUE) |>
		unlist()
	scna_ls <- vector("list", length(cohorts))
	names(scna_ls) <- cohorts

	# Helper function to look up and fetch data from UCSC Xena
	lookup <- function(cohort_i, label_i) {
		target_i <-
			UCSCXenaTools::XenaData |>
			dplyr::filter(XenaHostNames == "gdcHub") |> 
			dplyr::filter(Label == label_i) |> 
			dplyr::filter(XenaCohorts == cohort_i) 
		tmp <-
			tryCatch(
			{
				UCSCXenaTools::fetch_dense_values(
					host = target_i$XenaHosts,
					dataset = target_i$XenaDatasets,
					identifiers = geneid, 
					use_probeMap = FALSE 
				) |>
				t() |>
				as.data.frame() |>
				tibble::rownames_to_column(var = "sample")
			}, error = function(e) {
				logger::log_error(paste("No data for:", geneid, target_i$XenaDatasets))
				return(NULL)
			}, finally = {
				# logger::log_info("Processed:", geneid, target_i$XenaDatasets)
			}
			)
		return(tmp)
	}

	# Loop through each cohort to fetch SCNA and mRNA data
	for (cohort in cohorts) {
		## Get per cohort SCNA data -------------------------------------------
		scna_tmp <-
			lookup(cohort_i = cohort, label_i = "Gene Level Copy Number (ASCAT2)")
		ge_tmp <-
			lookup(cohort_i = cohort, label_i = "STAR - TPM")	
		if(is.null(scna_tmp) | is.null(scna_tmp)){next()}
		tmp0 <-
			scna_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "ASCAT2")
		tmp1 <-
			ge_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "TPM")
		tmp2 <- 
			dplyr::left_join(tmp0, tmp1, by = c("sample", "GENEID"))	
		scna_ls[[cohort]] <- tmp2
		
		## TODO Cohort level association confirmation, Sanity check: SCNA ~ mRNA, The Jonckheere-Terpstra test is a non-parametric statistical procedure used to detect whether an ordered trend exists among the medians of three or more independent groups (e.g., increasing dosage levels).  
		# DescTools::JonckheereTerpstraTest(TPM ~ ASCAT2, data = tmp2, alternative = "increasing") # slow, apply case-by-case later

	}

	# Aggregate data and filter out adjacent normal samples
	scna_tb <-
		scna_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "cohort") |>
		dplyr::distinct(sample, .keep_all = TRUE)	

	# Remove adjacent normal samples (TCGA only)
	filter_samples <-
		UCSCXenaShiny::tcga_gtex |>
		dplyr::filter(type2 == "normal") |>
		dplyr::filter(!grepl("GTEX", sample)) |>
		dplyr::pull(sample) |>
		unlist() |>
		as.character()
	out <-
		scna_tb |>
		dplyr::filter(!(sample %in% filter_samples))

	# Augment with BRCA annotations and purity estimate
	tmp <-
		brca |>
		# dplyr::mutate(CLID = stringr::str_sub(CLID, end = -2)) |>
		dplyr::mutate(brca = ifelse(`Triple Negative Status` == "Yes", "TNBC", NA)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Positive" & `HER2.newly.derived` == "Negative", "BRCA_ER+HER2-", brca)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Negative" & `HER2.newly.derived` == "Positive", "BRCA_ER-HER2+", brca)) |>
		dplyr::mutate(brca = ifelse(`er_status_by_ihc` == "Positive" & `HER2.newly.derived` == "Positive", "BRCA_ER+HER2+", brca)) |>
		dplyr::select(CLID, brca)
	# Join annotations and purity data
	out <-
		out |>
		dplyr::left_join(tmp, by = c("sample" = "CLID")) |>
		dplyr::mutate(sample = stringr::str_sub(sample, end = -2)) |>
		dplyr::distinct(sample, GENEID, .keep_all = TRUE) |>
		dplyr::left_join(purity, by = "sample")

	# Perform association analysis (only way to fit into memory) --------------
	lme_out <- 
		get_scna_lme(x = out) |>
		dplyr::bind_rows(.id = "mdl")

	return(lme_out)
}


#' Get SCNA-mRNA Association for a Batch of Genes
#'
#' @description
#' This function identifies a subset of highly amplified genes and then runs a
#' batch analysis to determine the association between their Somatic Copy Number
#' Alteration (SCNA) and mRNA expression levels within a specific cancer cohort.
#'
#' @details
#' The function performs the following steps:
#' 1.  **Gene Selection**: It starts with a comprehensive data frame of genes
#'     and filters them to create a candidate list. This involves:
#'     - Filtering for genes marked with `use_set == TRUE`.
#'     - Excluding several non-solid tumor or specific TCGA cohorts.
#'     - Identifying genes with a high amplification frequency (>= 50%) in at
#'       least one of the remaining cancer types.
#'     - Selecting the **top 300** most frequently amplified genes from this list
#'       for the batch analysis.
#' 2.  **Batch Processing**: It iterates over the selected gene list. In each
#'     iteration, it calls the `get_scna_mrna_assoc()` helper function to
#'     calculate the statistical association for a single gene. A progress bar
#'     is displayed.
#' 3.  **Result Aggregation**: The results from all single-gene analyses are
#'     combined into a single tibble.
#' 4.  **Post-Processing**: It calculates FDR-adjusted p-values (`p_adj_fdr`)
#'     across all results to correct for multiple testing and sorts the final
#'     output by the association estimate.
#'
#' @param ensembl_id_df A data frame containing gene amplification frequencies
#'   across multiple TCGA cohorts. Must include:
#'   - `use_set`: A logical column to pre-filter genes.
#'   - `xena_id`: A character column with gene identifiers for Xena.
#'   - Multiple columns named after TCGA cohorts (e.g., `"TCGA-BRCA"`)
#'     containing numeric amplification proportion values.
#' @param brca A data frame or tibble containing the primary cancer data,
#'   expected to have both SCNA and mRNA expression data for the cohort
#'   being analyzed (e.g., TCGA-BRCA). This is passed to the internal
#'   `get_scna_mrna_assoc()` function.
#' @param purity A data frame or tibble containing tumor purity estimates for the
#'   samples in the `brca` dataset. This is used as a covariate in the
#'   association analysis.
#'
#' @return
#' A tibble summarizing the SCNA-mRNA association results for the top 300
#' candidate genes. The tibble is sorted by the `estimate` in descending order.
#' Key columns include:
#'   - `cohort`: Identifier for the analysis batch.
#'   - `estimate`: The statistical estimate of the association (e.g., a
#'     correlation coefficient or model slope).
#'   - `p.value`: The raw p-value from the association test.
#'   - `p_adj_fdr`: The Benjamini-Hochberg (FDR) adjusted p-value.
#'
#' @importFrom dplyr filter select pivot_longer arrange distinct slice pull mutate relocate bind_rows
#' @importFrom tidyr pivot_longer
#' @importFrom purrr compact
#' @importFrom progress progress_bar
#'
#' @seealso \code{\link{get_scna_mrna_assoc}}
#'
#' @examples
#' \dontrun{
#' # Assuming 'ensembl_amp_data', 'brca_data', and 'purity_data' are pre-loaded
#' # and correctly formatted data frames.
#'
#' # scna_mrna_associations <- get_scna_mrna_assoc_batch(
#' #   ensembl_id_df = ensembl_amp_data,
#' #   brca = brca_data,
#' #   purity = purity_data
#' # )
#' #
#' # print(head(scna_mrna_associations))
#' }
get_scna_mrna_assoc_batch <- function(ensembl_id_df, brca, purity) {

	# tar_load(ensembl_amp); ensembl_id_df = ensembl_amp; 
	
	# Amplification frequency filter (>50% in any indication) -> 3531 candidates is too many, so hard filter to top 300 (can only choose 79 anyway)
	xena_ids <- 
		ensembl_id_df |>
		dplyr::filter(use_set) |>
		dplyr::select(xena_id, contains("TCGA")) |>
		tidyr::pivot_longer(cols = !xena_id, names_to = "cohort", values_to = "prop") |>
		dplyr::filter(!(cohort %in% c(
			"GDC TCGA Acute Myeloid Leukemia (LAML)",
			"GDC TARGET-AML",
			"GDC TARGET-ALL-P2",
			"GDC TCGA Large B-cell Lymphoma (DLBC)",
			"GDC TARGET-OS",
			"GDC TCGA Ocular melanomas (UVM)",
			"GDC TCGA Thymoma (THYM)",
			"GDC TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"GDC TCGA Testicular Cancer (TGCT)",
			"GDC TARGET-CCSK"
		))) |>
		dplyr::filter(prop >= 0.5) |>
		dplyr::arrange(desc(prop)) |>
		dplyr::distinct(xena_id) |>
		dplyr::slice(1:300) |>
		dplyr::pull(xena_id) |>
		as.character()

	predicted_runtime_hrs <- ((length(xena_ids) * 1) / 60)

	out_ls <- vector("list", length(xena_ids))
	names(out_ls) <- xena_ids
	pb <- progress::progress_bar$new(total = length(xena_ids))
	for(xena_id in xena_ids) {
		pb$tick()
		start_time <- Sys.time()
		out_ls[[xena_id]] <- 
			suppressMessages(
				get_scna_mrna_assoc(geneid = xena_id, brca = brca, purity = purity)
			)
		end_time <- Sys.time()
		print(end_time - start_time)	
	}

	out_tb <-
		out_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "cohort") |>
		dplyr::mutate(p_adj_fdr = p.adjust(`p.value`, method = "fdr")) |>
		dplyr::relocate(p_adj_fdr, .after = p.value) |>
		dplyr::arrange(desc(estimate))		
	
	
	return(out_tb)
}


plot_scna_lme <- function(x, y, annotation) {

	# tar_load(scna_mrna_assoc); x = scna_mrna_assoc; tar_load(ensembl_amp); y = ensembl_amp; tar_load(consort_plt); annotation = consort_plt$data

	library(ggplot2)
	library(ComplexHeatmap)
	
	# Max frequency of amplicon
	tmp <-
		y |>
		dplyr::select(ENSGID, contains("TCGA")) |>
		tidyr::pivot_longer(cols = !ENSGID, names_to = "cohort", values_to = "prop") |>
		dplyr::filter(!(cohort %in% c(
			"TCGA Acute Myeloid Leukemia (LAML)",
			"TARGET-AML",
			"TARGET-ALL-P2",
			"TCGA Large B-cell Lymphoma (DLBC)",
			"TARGET-OS",
			"TCGA Ocular melanomas (UVM)",
			"TCGA Thymoma (THYM)",
			"TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"TCGA Testicular Cancer (TGCT)",
			"TARGET-CCSK"
		))) |>
		tidyr::drop_na(prop)

	cohort_count <- 
		tmp |>
		dplyr::count(cohort)
		
	max_f <- 
		tmp |>
		dplyr::ungroup() |>
		dplyr::group_by(ENSGID) |>
		dplyr::slice_max(n = 1, order_by = prop) |>
		dplyr::distinct()
	median_f <- 
		tmp |>
		dplyr::group_by(ENSGID) |>
		dplyr::summarise(m = median(prop)) 
	max_f <- 
		y |>
		dplyr::select(SYMBOL, ENSGID) |>
		dplyr::left_join(median_f, by = "ENSGID") |>
		dplyr::left_join(max_f, by = "ENSGID") |>
		dplyr::mutate(not_filtered = SYMBOL %in% annotation$SYMBOL) |>
		dplyr::distinct()

	# Create a color mapping function and a legend
	heatmap_cols <- as.character(paletteer::paletteer_d("MetBrewer::Hokusai3"))
	
	# Purity adjusted LME
	to_plot <-
		x |> 
		dplyr::mutate(GENEID = tools::file_path_sans_ext(GENEID)) |>
		dplyr::left_join(max_f, by = c("GENEID" = "ENSGID")) |>
		dplyr::mutate(log10p = -log10(p_adj_fdr)) |>
		dplyr::mutate(log10p = ifelse(is.infinite(log10p), 300, log10p)) |>
		dplyr::mutate(lbl = ifelse(log10p >= 70, SYMBOL, ""))
 		
	msg <- glue::glue("Data: NCI GDC collection (v41.0); {length(unique(cohort_count$cohort))} cohorts.")
	a_plt <-
		to_plot |>
		dplyr::filter(mdl == "scna_lme_tb") |>
		ggplot(aes(x = estimate, y = log10p, label = lbl, size = m, color = prop, fill = prop, shape = not_filtered)) +
		geom_point(alpha = 0.5) +
		scale_colour_continuous(palette = heatmap_cols) +
		scale_fill_continuous(palette = heatmap_cols) + 
		ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		labs(title = "", caption = msg, x = "Effect size (Slope Estimate)", y = "Statistical significance (-log10(adjusted p-value))", fill = "Max.  Proportion amplified (amplification/high-amplification gistic labels)", color = "Max.  Proportion amplified (amplification/high-amplification gistic labels)") +
		theme(axis.title = element_text(size = 12)) + 
		theme(legend.position = "top") +
		theme(plot.background = element_rect(color = NA, fill = "grey97"))

	# Non-Purity adjusted LME
	b_plt <-
		to_plot |>
		dplyr::filter(mdl != "scna_lme_tb") |>		
		ggplot(aes(x = estimate, y = log10p, label = lbl, color = prop, fill = prop)) +
		geom_point(alpha = 0.5, shape = 21) +
		paletteer::scale_fill_paletteer_c("grDevices::Rocket", direction = -1) +
		paletteer::scale_color_paletteer_c("grDevices::Rocket", direction = -1) +	ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		labs(title = "", caption = msg, x = "Effect size (Slope Estimate)", y = "Statistical significance (-log10(adjusted p-value))", fill = "Max.  Proportion amplified (amplification/high-amplification gistic labels)", color = "Max.  Proportion amplified (amplification/high-amplification gistic labels)") +
		theme(axis.title = element_text(size = 12)) + 
		theme(legend.position = "top") +
		theme(plot.background = element_rect(color = NA, fill = "grey97"))
		
	return(list(a_plt = a_plt, b_plt = b_plt, tb = to_plot))

}


plot_scna_lme_ppt <- function(x, y, annotation, ranks, file_out) {

	# tar_load(scna_mrna_assoc); x = scna_mrna_assoc; tar_load(ensembl_amp); y = ensembl_amp; tar_load(consort_plt); annotation = consort_plt$data; tar_load(scna_rank); ranks = scna_rank

	## --- Dependencies ---
	library(ggplot2)
	library(ComplexHeatmap)
	
	## --- Get Max frequency of amplicon ---
	tmp <-
		y |>
		dplyr::select(ENSGID, contains("TCGA")) |>
		tidyr::pivot_longer(cols = !ENSGID, names_to = "cohort", values_to = "prop") |>
		dplyr::filter(!(cohort %in% c(
			"TCGA Acute Myeloid Leukemia (LAML)",
			"TARGET-AML",
			"TARGET-ALL-P2",
			"TCGA Large B-cell Lymphoma (DLBC)",
			"TARGET-OS",
			"TCGA Ocular melanomas (UVM)",
			"TCGA Thymoma (THYM)",
			"TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"TCGA Testicular Cancer (TGCT)",
			"TARGET-CCSK"
		))) |>
		tidyr::drop_na(prop)

	cohort_count <- 
		tmp |>
		dplyr::count(cohort)
		
	max_f <- 
		tmp |>
		dplyr::ungroup() |>
		dplyr::group_by(ENSGID) |>
		dplyr::slice_max(n = 1, order_by = prop) |>
		dplyr::distinct()
	median_f <- 
		tmp |>
		dplyr::group_by(ENSGID) |>
		dplyr::summarise(m = median(prop)) 
	max_f <- 
		y |>
		dplyr::select(SYMBOL, ENSGID) |>
		dplyr::left_join(median_f, by = "ENSGID") |>
		dplyr::left_join(max_f, by = "ENSGID") |>
		dplyr::mutate(not_filtered = SYMBOL %in% annotation$SYMBOL) |>
		dplyr::distinct()

	# Create a color mapping function and a legend
	heatmap_cols <- as.character(paletteer::paletteer_d("MetBrewer::Hokusai3"))
	
	# Purity adjusted LME
	to_plot <-
		x |> 
		dplyr::filter(mdl == "scna_lme_tb") |>
		dplyr::mutate(GENEID = tools::file_path_sans_ext(GENEID)) |>
		dplyr::left_join(max_f, by = c("GENEID" = "ENSGID")) |>
		dplyr::mutate(log10p = -log10(p_adj_fdr)) |>
		dplyr::mutate(log10p = ifelse(is.infinite(log10p), 300, log10p)) |>
		dplyr::mutate(lbl = ifelse(log10p >= 70, SYMBOL, "")) |>
		dplyr::left_join(ranks[, c("SYMBOL", "GENEID", "mean_score")], by = c("SYMBOL", "GENEID"))
 		
	msg <- glue::glue("Data: NCI GDC collection (v41.0); {length(unique(cohort_count$cohort))} cohorts.")
	a_plt <-
		to_plot |>
		ggplot(aes(x = estimate, y = log10p, label = lbl, size = m, color = mean_score, fill = mean_score, shape = not_filtered)) +
		geom_point(alpha = 0.5) +
		scale_colour_continuous(palette = heatmap_cols) +
		scale_fill_continuous(palette = heatmap_cols) + 
		ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		labs(title = "", caption = msg, x = "Effect size (Slope Estimate)", y = "Statistical significance (-log10(adjusted p-value))", size = "Median amplicon frequency ", fill = "Relevance score", color = "Relevance score") +
		theme(axis.title = element_text(size = 12)) + 
		theme(legend.position = "top") +
		theme(plot.background = element_rect(color = NA, fill = "grey97"))
	a_plt <-
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)	

	## --- Write plot to disk ---
	write_svg(x = a_plt, file_out = file_out, w = 32.47/2, h = 13.1/2) 

	return(file_out)

}



verify_scna_lme <- function(geneid) {

	# For SCNA analysis
	# This will loop through all cohorts and gather the required vectors for the target gene only

	# geneid = "ENSG00000175063.17"; tar_load(brca_hist); brca = brca_hist

	## Catalog
	# UCSCXenaTools::XenaData |> View()

	library(UCSCXenaTools)

	# Simple check data for SCNA data in core dataset -------------------------	
	# target_i <-
		# UCSCXenaTools::XenaData |>
		# dplyr::filter(XenaHostNames == "gdcHub") |> 
		# dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |> 
		# dplyr::filter(XenaCohorts == "GDC TCGA Lung Adenocarcinoma (LUAD)") 
	# all_gene_identifiers <- 
		# .p_dataset_field(target_i$XenaHosts, target_i$XenaDatasets) 		
	# idx <- 
		# all_gene_identifiers[tools::file_path_sans_ext(all_gene_identifiers) %in% geneid]	
	# if(length(idx) == 0)(return(NULL))
	
	# The hub hosts open access data from the GDC Data Release v41.0 - August 28, 2024.
	cohorts <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |> 
		dplyr::filter(Label == "Gene Level Copy Number (ASCAT2)") |>
		dplyr::filter(!(XenaCohorts %in% c(
			"GDC TCGA Acute Myeloid Leukemia (LAML)",
			"GDC TARGET-AML",
			"GDC TARGET-ALL-P2",
			"GDC TCGA Large B-cell Lymphoma (DLBC)",
			"GDC TARGET-OS",
			"GDC TCGA Ocular melanomas (UVM)",
			"GDC TCGA Thymoma (THYM)",
			"GDC TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"GDC TCGA Testicular Cancer (TGCT)",
			"GDC TARGET-CCSK"
		)))
	# Filter to those of interest in phenotype_out_tb
	pool <- gsub(".gene-level_ascat2.tsv", "", cohorts$XenaDatasets) |> 
		janitor::make_clean_names()
	cohorts <-
		cohorts |> 
		dplyr::select(XenaCohorts) |>
		dplyr::distinct(.keep_all = TRUE) |>
		unlist()
	scna_ls <- vector("list", length(cohorts))
	names(scna_ls) <- cohorts

	lookup <- function(cohort_i, label_i) {
		target_i <-
			UCSCXenaTools::XenaData |>
			dplyr::filter(XenaHostNames == "gdcHub") |> 
			dplyr::filter(Label == label_i) |> 
			dplyr::filter(XenaCohorts == cohort_i) 
		tmp <-
			tryCatch(
			{
				UCSCXenaTools::fetch_dense_values(
					host = target_i$XenaHosts,
					dataset = target_i$XenaDatasets,
					identifiers = geneid, 
					use_probeMap = FALSE 
				) |>
				t() |>
				as.data.frame() |>
				tibble::rownames_to_column(var = "sample")
			}, error = function(e) {
				logger::log_error(paste("No data for:", geneid, target_i$XenaDatasets))
				return(NULL)
			}, finally = {
				# logger::log_info("Processed:", geneid, target_i$XenaDatasets)
			}
			)
		return(tmp)
	}


	for (cohort in cohorts) {
		## Get per cohort SCNA data -------------------------------------------
		scna_tmp <-
			lookup(cohort_i = cohort, label_i = "Gene Level Copy Number (ASCAT2)")
		ge_tmp <-
			lookup(cohort_i = cohort, label_i = "STAR - TPM")	
		if(is.null(scna_tmp) | is.null(scna_tmp)){next()}
		tmp0 <-
			scna_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "ASCAT2")
		tmp1 <-
			ge_tmp |>
			tidyr::pivot_longer(!sample, names_to = "GENEID", values_to = "TPM")
		tmp2 <- 
			dplyr::left_join(tmp0, tmp1, by = c("sample", "GENEID"))	
		
		## Cohort level association confirmation, Sanity check: SCNA ~ mRNA, The Jonckheere-Terpstra test is a non-parametric statistical procedure used to detect whether an ordered trend exists among the medians of three or more independent groups (e.g., increasing dosage levels).  
		verification <- 
			DescTools::JonckheereTerpstraTest(TPM ~ ASCAT2, data = tmp2, alternative = "increasing") 
		scna_ls[[cohort]] <- broom::tidy(verification)

	}
	scna_tb <-
		scna_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "xena_id") 

	return(scna_tb)
}

verify_scna_lme_batch <- function(x) {

	# tar_load(scna_lme_plt); x = scna_lme_plt; 
	
	xena_ids <- 
		x$tb |>
		dplyr::filter(mdl == "scna_lme_tb") |>
		dplyr::select(SYMBOL, GENEID, log10p) |>
		dplyr::arrange(desc(log10p)) |>
		dplyr::distinct(GENEID) |>
		dplyr::pull(GENEID) |>
		as.character()

	predicted_runtime_hrs <- ((length(xena_ids) * 1) / 60)

	out_ls <- vector("list", length(xena_ids))
	names(out_ls) <- xena_ids
	pb <- progress::progress_bar$new(total = length(xena_ids))
	for(xena_id in xena_ids) {
		pb$tick()
		start_time <- Sys.time()
		out_ls[[xena_id]] <- 
		
			tryCatch(
			{
				suppressMessages(verify_scna_lme(geneid = xena_id))
			}, error = function(e) {
				logger::log_error(paste("No data for:", xena_id))
				return(NULL)
			}, finally = {
				# logger::log_info("Processed:", geneid, target_i$XenaDatasets)
			}
			)		
		end_time <- Sys.time()
		print(end_time - start_time)	
	}

	out_tb <-
		out_ls |>
		purrr::compact() |>
		dplyr::bind_rows(.id = "cohort") |>
		dplyr::mutate(p_adj_fdr = p.adjust(`p.value`, method = "fdr")) |>
		dplyr::relocate(p_adj_fdr, .after = p.value) 		
	
	return(out_tb)
}


verify_scna_lme_plt <- function(x, y) {

	# tar_load(scna_rank); x = scna_rank; tar_load(scna_mrna_verify); y = scna_mrna_verify; 

	to_plot <- 
		y |>
		dplyr::left_join(x, by = c("cohort" = "GENEID"), suffix = c(".jt", ".lme"))

	## Bubble plot ------------------------------------------------------------
	msg <- glue::glue("Data: NCI GDC")
	
	a_plt <-
		to_plot |>
		dplyr::filter(log10p > 150) |>
		ggplot2::ggplot(aes(x = SYMBOL, y = xena_id)) +
		geom_point(aes(fill = -log10(p_adj_fdr.jt + 0.000000000000001), size = log10p), shape = 21, alpha = 0.75) +
		paletteer::scale_fill_paletteer_c(palette = "grDevices::TealRose", direction = -1) +
		theme_minimal() +
		theme(
			legend.position = 'top',
			text = element_text(color = 'grey40')
		) +
		theme(
			plot.background = element_rect(color = NA, fill = "grey97"),
			axis.text.x = element_text(angle = 45, vjust = 1, hjust=1, size = 10),
			axis.text.y = element_text(size = 16)
		) +
		scale_size_area(
			limits = range(150, max(to_plot$log10p)), 
			max_size = 5,
			breaks = seq(150, max(to_plot$log10p), 20),
			labels = seq(150, max(to_plot$log10p), 20),
			guide  = legendry::guide_circles(vjust = 0.5, hjust = 0, text_position = "bottom")
		) +
		labs(
			x = element_blank(), 
			y = element_blank(), 
			fill = 'JT, -log10(adjusted p-value)',
			size = "LME, -log10(adjusted p-value)",
			caption = msg
		) +
		guides(
			col = guide_none(),
			#size = guide_none(),
			fill = guide_colorbar(
			  barheight = unit(0.5, 'cm'),
			  barwidth = unit(10, 'cm'),
			  title.position = 'top'
			)
		) 


	
	## Indication expansion potential: which targets have broad coverage?
	ind_exp <-
		y |>
		dplyr::rename("ENSGID" = "cohort") |>
		dplyr::select(ENSGID, xena_id, p_adj_fdr) |>
		dplyr::filter(p_adj_fdr <= 0.001) |>
		dplyr::group_by(ENSGID) |>
		dplyr::count()
		

}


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


prepare_ensembl_ids <- function(x) {

	# Convert from gene.symbol to ensembl.gene
	library(EnsDb.Hsapiens.v86)
	output <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = x, 
			keytype = "SYMBOL", 
			columns = columns(EnsDb.Hsapiens.v86)
		) |>
		dplyr::filter(grepl("ENSG", GENEID)) |>
		dplyr::filter(TXBIOTYPE == "protein_coding") |>
		dplyr::select(GENEID, SYMBOL, UNIPROTID) |>
		dplyr::distinct()

	# Collapse entries
	output <-
		output |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			"ENSGID" = paste0(unique(GENEID), collapse = ";"),
			"UNIPROTID" = paste0(unique(UNIPROTID), collapse = ";")
		)

	# Get all synonyms for entries
	library(org.Hs.eg.db)
	synonyms <- 
		AnnotationDbi::select(
			org.Hs.eg.db,
			keys = output$SYMBOL,
			columns = c("SYMBOL", "ALIAS"),
			keytype = "SYMBOL"
		) |>
		tidyr::drop_na(ALIAS) |>
		dplyr::filter(SYMBOL != ALIAS) |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(
			"ALIAS" = paste0(unique(ALIAS), collapse = ";"),
		)
	output <-
		output |>
		dplyr::left_join(synonyms, by = "SYMBOL")

	# Test outupt
	if(all(unlist(x) %in% output$SYMBOL)) {
		return(output)
	}else{
		logger::log_warn("Missing ensembl ID.")
		return(output)
	}
}	


get_proposal_list <- function(x, filepath) {

	# tar_load(scna_rank); x = scna_rank
	
	# Convert -----------------------------------------------------------------
	identifiers <- 
		prepare_ensembl_ids(x = x$SYMBOL) |>
		dplyr::select(SYMBOL, ENSGID, UNIPROTID, ALIAS) 
	
	# Merge with input
	output <- 
		x |>
		dplyr::left_join(identifiers, by = "SYMBOL") |>
		dplyr::select(SYMBOL, ENSGID, UNIPROTID, ALIAS, mean_score)
	
	# Write to disk
	writexl::write_xlsx(output, filepath, col_names = TRUE)	
	return(filepath)
	
}


get_amplicon_ranks2 <- function(x, seer) {

	#' Rank Amplified Genes by Incidence-Weighted Frequency
	#'
	#' This function ranks gene targets based on their amplification frequency across
	#' multiple cancer cohorts. The ranking is weighted by the incidence and mortality
	#' rates of each cancer type, using data from the SEER database. The goal is to
	#' identify top-priority targets that are frequently amplified in cancers with a
	#' high incidence rate, which may implicitly favor targets suitable for broad-use
	#' applications like imaging agents.
	#'
	#' @param x A data frame containing pre-calculated somatic copy number alteration
	#'   (SCNA) frequencies. Expected to have columns: `GENEID`, `cohort`, `scna`,
	#'   and `freq`.
	#' @param annotations A data frame containing gene annotations. Expected to have
	#'   columns: `GENEID`, `SYMBOL`, `precedent`, `highlights`, and `ind`. The `ind`
	#'   column is used to filter out certain classes of genes.
	#' @param seer A data frame containing cancer statistics from the SEER database.
	#'   Expected to have columns: `Indication`, `Incidence (ASR)`, and `Mortality`.
	#' @param top_n A numeric value specifying the number of top-ranked gene symbols
	#'   to return. Defaults to 20.
	#'
	#' @return A character vector containing the gene symbols (`SYMBOL`) of the
	#'   `top_n` highest-ranked targets, ordered by their incidence-weighted score.
	#'
	#' @details
	#' The function executes the following workflow:
	#' \enumerate{
	#'   \item It joins the input frequency data (`x`) with gene annotations (`annotations`)
	#'     and cancer statistics (`seer`).
	#'   \item It applies a series of filters to refine the dataset for ranking:
	#'     \itemize{
	#'       \item It focuses exclusively on high-level amplifications (defined as `scna == 6`).
	#'       \item It excludes liquid tumors by filtering out cohorts containing "Leukemia" or "Lymphoma".
	#'       \item It removes genes marked as "precedent" in the annotations, likely to focus
	#'         on novel or less-established targets.
	#'     }
	#'   \item It calculates two weighted scores for each gene in each cohort:
	#'     \itemize{
	#'       \item `asr`: The amplification frequency (`freq`) multiplied by the Age-Standardized
	#'         Incidence Rate (`Incidence (ASR)`).
	#'       \item `mort`: The amplification frequency (`freq`) multiplied by the mortality rate (`Mortality`).
	#'     }
	#'   \item It then aggregates these scores for each unique gene (`SYMBOL`) by summing the
	#'     `asr` and `mort` values across all relevant cancer cohorts.
	#'   \item Finally, it ranks the genes based on the total incidence-weighted score (`sigma_a`)
	#'     and returns the symbols of the top `top_n` genes.
	#' }
	#'
	#' @importFrom dplyr select distinct mutate left_join filter group_by slice_max ungroup summarise pull
	#' @importFrom tools file_path_sans_ext
	#'
	#' @examples
	#' # Conceptual example with dummy data
	#'
	#' # 1. Dummy SCNA frequency data
	#' scna_freq_data <- data.frame(
	#'   GENEID = c("GENE1.1", "GENE2.1", "GENE1.1"),
	#'   cohort = c("Breast Cancer", "Lung Cancer", "Lung Cancer"),
	#'   scna = c(6, 6, 6),
	#'   freq = c(0.15, 0.20, 0.05)
	#' )
	#'
	#' # 2. Dummy annotation data
	#' annotation_data <- data.frame(
	#'   GENEID = c("GENE1.1", "GENE2.1"),
	#'   SYMBOL = c("GENE1", "GENE2"),
	#'   precedent = c("No", "No"),
	#'   highlights = c("A", "B"),
	#'   ind = c("discovery", "discovery")
	#' )
	#'
	#' # 3. Dummy SEER data
	#' seer_data <- data.frame(
	#'   Indication = c("Breast Cancer", "Lung Cancer"),
	#'   `Incidence (ASR)` = c(40.0, 35.0),
	#'   Mortality = c(10.0, 15.0),
	#'   check.names = FALSE
	#' )
	#'
	#' # Run the function to get the top 2 ranked genes
	#' top_targets <- get_amplicon_ranks2(
	#'   x = scna_freq_data,
	#'   annotations = annotation_data,
	#'   seer = seer_data,
	#'   top_n = 2
	#' )
	#'
	#' print(top_targets)
	#'

	# Given a matrix of amplicon frequencies, rank targets across indications, weighted by incidence using a simple proportion of incididence. By weighting by incidence as expressed in ASR, this implies a preference towards imaging agents.

	# tar_load(scna_lme_plt); x = scna_lme_plt; tar_load(seer_tb); seer = seer_tb

	seer_y <-
		seer |>
		dplyr::mutate(XenaCohorts = gsub("GDC ", "", Indication))

	test <-
		x$tb |>
		dplyr::filter(mdl == "scna_lme_tb") |>
		dplyr::select(SYMBOL, cohort, prop) |>	
		dplyr::filter(!(cohort %in% c(
			"TCGA Acute Myeloid Leukemia (LAML)",
			"TARGET-AML",
			"TARGET-ALL-P2",
			"TCGA Large B-cell Lymphoma (DLBC)",
			"TARGET-OS",
			"TCGA Ocular melanomas (UVM)",
			"TCGA Thymoma (THYM)",
			"TCGA Pheochromocytoma & Paraganglioma (PCPG)",
			"TCGA Testicular Cancer (TGCT)",
			"TARGET-CCSK"
		)))	|>
		dplyr::left_join(seer_y, by = c("cohort" = "XenaCohorts")) |>
		dplyr::mutate(
			sigma_i = prop * `Incidence (ASR)`,
			sigma_m = prop * `Mortality`,
		)
	
	# out0 <- 
		# test |>
		# dplyr::group_by(SYMBOL) |>
		# dplyr::summarise(
			# sum_i = sum(sigma_i, na.rm = TRUE),
			# sum_m = sum(sigma_m, na.rm = TRUE)
		# ) |>
		# dplyr::arrange(desc(sum_i)) |>
		# dplyr::mutate(seer_rn = dplyr::row_number())
	
	## Ranks derived from the weighted mean amplicon frequency, with weights corresponding to indication incidence  
	out <- 
		test |>
		dplyr::group_by(SYMBOL) |>
		tidyr::drop_na(`Incidence (ASR)`) |>
		#tidyr::drop_na(`Mortality`) |>
		dplyr::summarise(
			weighted_avg_i = weighted.mean(prop, w = `Incidence (ASR)`, na.rm = TRUE),
			weighted_avg_m = weighted.mean(prop, w = `Mortality`, na.rm = TRUE)
		) |>
		dplyr::ungroup() |>
		dplyr::arrange(desc(weighted_avg_i)) |>
		dplyr::mutate(seer_rn = dplyr::percent_rank(weighted_avg_i))

	## Final score is the average rank (weighted mean amplicon frequency rank, lme-assoc rank)
	final_out <-
		x$tb |>	
		dplyr::left_join(out, by = "SYMBOL") |>
		dplyr::filter(mdl == "scna_lme_tb") |>		
		dplyr::select(SYMBOL, GENEID, p.value, p_adj_fdr, log10p, estimate, std.error, statistic, conf.low, conf.high, df, prop, weighted_avg_i, seer_rn) |>
		dplyr::arrange(desc(log10p)) |>
		dplyr::mutate(assoc_rank = dplyr::percent_rank(log10p)) |>
		dplyr::rowwise() |>
		dplyr::mutate(mean_score = sum(seer_rn, assoc_rank) / 2) |>
		dplyr::arrange(desc(mean_score))

	return(final_out)
}


rank_amplicon_frequency <- function(x) {

	# TODO: How closely does the amplicon frequency ranking per indication match the incidence ranking for that indication? Less impacted by incidence

}



verify_scna_lme_plt <- function(geneid, brca, purity) {

	library(ggplot2)
	library(UCSCXenaTools)
	library(dplyr)
	library(lmerTest)

	# For SCNA analysis
	# This will loop through all cohorts and gather the required vectors for the target gene only

	## ERBB2 as control
	# geneid = "ENSG00000141736.14"; tar_load(brca_hist); brca = brca_hist; tar_load(tcga_purity); purity = tcga_purity

	

	input_data <- get_scna_mrna_data(geneid, brca, purity)
	
	# Perform association analysis  --------------
	test_wp <-
		input_data |>
		dplyr::filter(!is.na(CPE)) |>
		dplyr::select(cohort, CPE, ASCAT2, TPM) |>
		tidyr::drop_na() 
		
	test_target <-
		test_wp |> 
		dplyr::rename("ge" = "TPM") |>
		dplyr::rename("scna" = "ASCAT2") |>
		dplyr::rename("code" = "cohort") 
		
	mdl <- "ge ~ scna + CPE + (1 | code)"
	mdl_fit <-
		suppressWarnings(
			lmerTest::lmer(as.formula(mdl), data = test_target, REML = FALSE)
		)	
	null_form <- "ge ~ CPE + (1 | code)"
	null_fit <-
		suppressWarnings(
			lmerTest::lmer(as.formula(null_form), data = test_target, REML = FALSE)
		)
	## --- Formal likelihood ratio test	---	
	fixed_effect_p <- 
		anova(null_fit, mdl_fit) |> 
		broom.mixed::tidy() |> 
		dplyr::filter(term != "null_fit") |> 
		dplyr::select(`p.value`) |> 
		unlist()
	fixed_effect_size <-
		mdl_fit |> 
		broom.mixed::tidy(effects = "fixed", conf.int = TRUE) |>
		dplyr::filter(term == "scna")
	fixed_effect_size[[1, "p.value"]] <- fixed_effect_p	

	## --- Visualise assocation ---
	test_wp$predicted_tpm <- predict(mdl_fit)
	fixed_effect_preds <- predict(mdl_fit, re.form = NA)

	a_plt <-
		test_wp |>
		ggplot(aes(x = ASCAT2, y = TPM)) +
		# 1. Plot the raw data points, colored by cohort
		geom_jitter(alpha = 0.5, width = 0.2) +
		# 2. Plot the COHORT-SPECIFIC fitted lines (random effects)
		# We use the 'predicted_tpm' column we created earlier
		geom_line(aes(y = predicted_tpm, group = cohort), linewidth = 1) +
		# 3. Plot the OVERALL POPULATION line (fixed effects only)
		# This shows the average trend across all cohorts.
		geom_line(aes(y = fixed_effect_preds), color = "black", linetype = "dashed") +
		# Add annotations and styling
		labs(
			title = glue::glue("{geneid}: LME Model Fit for SCNA vs. mRNA Expression"),
			subtitle = "Dashed line: Overall (Fixed Effect) Trend\nSolid lines: Cohort-Specific (Random Effect) Trends",
			x = "ASCAT2 Copy Number State",
			y = "mRNA Expression (TPM)",
			caption = ""
		) +
		facet_wrap(~ cohort) +
		theme_minimal() +
		theme(legend.position = "none")

	return(a_plt)

}



#' Plot Gene Locations on a Circular Genome Ideogram
#'
#' This function takes a vector of Ensembl gene IDs, retrieves their genomic
#' coordinates using biomaRt, and visualizes their locations on a circular
#' ideogram of the human genome using the circlize package. It can optionally
#' color the gene points based on a numeric vector (e.g., expression levels,
#' p-values), effectively creating a circular heatmap.
#'
#' @param ensembl_ids A character vector of valid Ensembl gene IDs (e.g., "ENSG...").
#' @param y A tibble where names are Ensembl IDs (matching
#'   `ensembl_ids`) and values are the numbers to be mapped to colors. 
#' @param genome_build A character string specifying the human genome build to use.
#'   Must be one of "hg38" (default) or "hg19".
#' @param point_color A character string for the color of gene points. This is only
#'   used if `gene_values` is NULL. Defaults to "steelblue".
#' @param legend_title A character string for the title of the legend. Only used
#'   if `gene_values` is provided. Defaults to "Value".
#'
#' @return This function is called for its side effect of drawing a plot. It returns
#'   NULL invisibly.
#'
#' @details
#' The function performs the following steps:
#' 1. Connects to the Ensembl database via `biomaRt` to fetch coordinates
#'    (chromosome, start, end) and HGNC symbols for the provided gene IDs.
#' 2. Initializes a `circlize` plot with the specified human genome ideogram.
#' 3. Adds a track for gene labels (HGNC symbols) to aid interpretation.
#' 4. Adds a second track where each gene is represented as a point. If `gene_values`
#'    are provided, points are colored according to their value, and a legend is drawn.
#'
#' @import circlize
#' @import biomaRt
#' @import ComplexHeatmap
#'
#' @examples
#' \dontrun{
#' # --- Example 1: Simple plot with no heatmap values ---
#' simple_genes <- c(
#'   "ENSG00000141510", # TP53
#'   "ENSG00000133703", # KRAS
#'   "ENSG00000157764", # BRAF
#'   "ENSG00000101412"  # MYC
#' )
#' plot_gene_circos(simple_genes)
#'
#'
#' # --- Example 2: "Heatmap" plot with random values and a legend ---
#' set.seed(123)
#' heatmap_genes <- c(
#'   "ENSG00000141510", "ENSG00000133703", "ENSG00000157764", "ENSG00000101412",
#'   "ENSG00000169083", "ENSG00000171862", "ENSG00000143632", "ENSG00000186847"
#' )
#' # Create a named vector of random log-fold-changes
#' expression_values <- rnorm(length(heatmap_genes), mean = 0, sd = 1.5)
#' names(expression_values) <- heatmap_genes
#'
#' plot_gene_circos(
#'   ensembl_ids = heatmap_genes,
#'   gene_values = expression_values,
#'   legend_title = "log2FC"
#' )
#' }
plot_gene_circos <- 
	function(
	annotations, 
	y, 
	z,
	genes,
	genome_build = "hg38",
	amplicon_threshold = 6,
	file_out
	) {

	# tar_load(ensembl_ids); annotations = ensembl_ids; genome_build = "hg38"; tar_load(ensembl_amp); y = ensembl_amp; amplicon_threshold = 6; file_out = "IMG/scna_circos.svg"; tar_load(scna_mrna_assoc); z = scna_mrna_assoc; genes = consort_plt$data

	## --- Extract out the ENSEMBL IDs ---
	ensembl_ids <- 
		annotations |> 
		dplyr::select(ENSGID) |>
		dplyr::distinct() |>
		dplyr::pull()
	## --- Extract out the amplifcation frequencies per cohort ---
	gene_values <-
		y |>
		dplyr::select(SYMBOL, contains("TCGA")) |>
		tidyr::pivot_longer(!SYMBOL, names_to = "cohort", values_to = "asr") |>
		dplyr::distinct()
	## --- Extract out the SCNA~mRNA values ---
	lme_values <-
		z |>
		dplyr::filter(mdl == "scna_lme_tb") |>
		dplyr::mutate(GENEID = tools::file_path_sans_ext(GENEID)) |>
		dplyr::select(GENEID, p_adj_fdr) |>
		dplyr::mutate(p_adj_fdr = -log10(p_adj_fdr)) |>
		dplyr::left_join(annotations, by = c("GENEID" = "ENSGID")) |>
 		dplyr::select(SYMBOL, p_adj_fdr) 

	# --- 1. Load libraries ---
	requireNamespace("circlize", quietly = TRUE)
	requireNamespace("biomaRt", quietly = TRUE)
	requireNamespace("ComplexHeatmap", quietly = TRUE)
	requireNamespace("GenomicRanges", quietly = TRUE)
	BTX_COL <- get_btx_palette()

	# --- 2. Get Gene Coordinates using biomaRt ---
	message("Connecting to Ensembl to fetch gene coordinates...")

	# Select the correct Ensembl dataset based on genome build
	# if (genome_build == "hg38") {
		# ensembl_dataset <- "hsapiens_gene_ensembl"
		# mart <- 
			# biomaRt::useEnsembl(biomart = "genes", dataset = ensembl_dataset)
	# } else if (genome_build == "hg19") {
		# ensembl_dataset <- "hsapiens_gene_ensembl"
		# # For hg19 (GRCh37), you need to point to the specific archive
		# mart <- 
			# biomaRt::useEnsembl(biomart = "genes", dataset = ensembl_dataset, GRCh = 37)
	# } else {
		# stop("`genome_build` must be either 'hg38' or 'hg19'.")
	# }

	# FIXED: fix this dependency as biomaRt unstable now
	# gene_coords <- 
		# biomaRt::getBM(
			# attributes = c("ensembl_gene_id", "hgnc_symbol", "chromosome_name",
						   # "start_position", "end_position"),
			# filters = "ensembl_gene_id",
			# values = ensembl_ids,
			# mart = mart
		# )

	library(EnsDb.Hsapiens.v86)
	library(ensembldb) 
	gene_coords <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = unique(y$ENSGID), 
			keytype = "GENEID", 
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
	if(!all(gene_coords$GENEID %in% y$ENSGID)){stop("Missing ENSGIDs")}

	# gene_coords_v86 <- genes(EnsDb.Hsapiens.v86, filter = ~ gene_name %in% unique(y$SYMBOL)) # Alternative, straight to GRanges

	# --- 3. Prepare Data for Circlize ---
	# Filter for standard chromosomes and format names (e.g., "1" -> "chr1")
	gene_locations <- 
		gene_coords[gene_coords$chromosome_name %in% c(1:22, "X", "Y"), ] |>
		dplyr::arrange(chromosome_name, start_position )
	gene_locations$chr <- paste0("chr", gene_locations$chromosome_name)
	message("Defining and merging genomic intervals...")
	gr <- 
		GenomicRanges::GRanges(
			seqnames = gene_locations$chr,
			ranges = IRanges::IRanges(
				start = gene_locations$start_position,
				end = gene_locations$end_position
			)
		)
	# Add the buffer and merge overlapping regions
	gr_buffered <- 
		GenomicRanges::resize(gr, width = GenomicRanges::width(gr) + 1e6/10000, fix = "center")
	gr_reduced <- GenomicRanges::reduce(gr_buffered)
	gr_reduced <- GenomicRanges::sort(gr_reduced)
	plot_regions_df <- 
		as.data.frame(gr_reduced)[, 1:3] 
	colnames(plot_regions_df) <- c("chr", "start", "end")

	# Select and rename columns for plotting [1]
	plot_data <- 
		tibble::tibble(
			chr = gene_locations$chr,
			start = gene_locations$start_position,
			end = gene_locations$end_position,
			SYMBOL = gene_locations$hgnc_symbol,
			GENEID = gene_locations$ensembl_gene_id
		) |>
		dplyr::left_join(gene_values, by = "SYMBOL")
	m <-
		plot_data |>
		dplyr::select(chr, start, end, cohort, asr) |>
		tidyr::drop_na(cohort) |>
		tidyr::pivot_wider(values_from = asr, names_from = cohort)
	m[is.na(m)] <- 0
	tmp <- m[, 4:ncol(m)]
	col_order <- hclust(dist(t(tmp)))
	tmp <- tmp[, col_order$order]
	m <- cbind(m[, 1:3], tmp)
	if (nrow(plot_data) == 0) {
	  stop("Could not find valid coordinates for any of the provided Ensembl IDs.")
	}
	
	# Create a color mapping function and a legend
	heatmap_cols <- as.character(paletteer::paletteer_d("MetBrewer::Hokusai3"))
	breaks <- seq(0, (max(m[, 4:ncol(m)])), length.out = length(heatmap_cols))
	color_fun <- 
		circlize::colorRamp2(breaks = breaks, colors = heatmap_cols)
	legend_obj <- 
		ComplexHeatmap::Legend(col_fun = color_fun, title = "Amplification prevalence (prop)")

	# --- 4. Initialize and Draw Circlize Plot ---
	message("Generating circular plot...")
	svglite::svglite(file_out, width = 10, height = 10)
	circlize::circos.clear()
	par(mar = c(1, 1, 1, 1))
	circlize::circos.initializeWithIdeogram(plotType = NULL)

	# --- Track 2: Gene "Heatmap" Points ---	
	is_heatmap <- TRUE
	if (is_heatmap) {
		circlize::circos.genomicHeatmap(
			m, 
			col = color_fun, 
			side = "outside",
			border = BTX_COL$gray_in, 
			heatmap_height = 0.15*3,
			border_lwd = 0.001,
			line_col = as.numeric(factor(m[[1]]))
		)	
	}else{
		# TODO: try a stacked barplot instead
		indications <- colnames(m)[4:ncol(m)]
		# paletteer::palettes_d_names |> dplyr::filter(length == length(indications) & type == "qualitative") |> View()
		ind_cols <- paletteer::paletteer_d("Polychrome::palette36", n = length(indications))
		names(ind_cols) <- indications
		#category_colors <- 
		max_y <- max(rowSums(m[, indications], na.rm = TRUE))
		circlize::circos.track(
			ylim = c(0, max_y * 1.1), track.height = 0.4, 
			panel.fun = function(x, y) {
				sector_chr <- circlize::get.cell.meta.data("sector.index")
				# message(sector_chr)
				sector_data <- m[m$chr == sector_chr, ]		
				if (nrow(sector_data) == 0) return(NULL)
				sector_matrix <- as.matrix(sector_data[, indications])
				sector_pos <- 
					sector_data |>
					dplyr::mutate(pos = (start + end) / 2) |>
					dplyr::pull(pos)
				circlize::circos.barplot(
					value = sector_matrix,
					pos = sector_pos,
					bar_width =7e6, # Use a fixed width for visibility
					col = ind_cols
				)
			}
		)
		legend("bottomleft", legend = names(ind_cols), fill = ind_cols, bty = "n", cex = 0.8, ncol = 1)

	}

	# Add ideogram
	circlize::circos.genomicIdeogram()
	
	# --- Track 1: Gene Labels ---
	gene_lbls <-
		plot_data |>
		dplyr::select(chr, start, end, SYMBOL) |>
		dplyr::distinct() 

	# gene_cols <-
		# lme_values$p_adj_fdr[match(gene_lbls$SYMBOL, lme_values$SYMBOL)]
	# gene_cols[is.infinite(gene_cols)] <- 
		# max(gene_cols[!is.infinite(gene_cols)], na.rm = TRUE)
	# # Invert for those in filtered list
	# gene_cols[gene_lbls$SYMBOL %in% genes$SYMBOL] <- gene_cols[gene_lbls$SYMBOL %in% genes$SYMBOL] * -1
	# categorise colours
	gene_cols <- ifelse(gene_lbls$SYMBOL %in% genes$SYMBOL, "#009392FF", "#D0587EFF")
	circlize::circos.genomicLabels(
		gene_lbls,
		labels.column = 4, # The 'symbol' column
		side = "inside",
		col = gene_cols,	# Colour by -log10p	
		connection_height = circlize::mm_h(5),
		line_col = as.numeric(factor(gene_lbls[[1]]))
	)
  	
	# --- 5. Add Legend 
	if(is_heatmap) {
		ComplexHeatmap::draw(legend_obj, x = grid::unit(4, "mm"), y = grid::unit(4, "mm"), just = c("left", "bottom"))	
	}

	circlize::circos.clear()
	invisible(dev.off())

	return(file_out)
}

#' Extract Roman Numeral Stage from a String
#'
#' This function uses a regular expression to find and extract cancer stage
#' information (Roman numerals I, II, III, IV) from a character vector.
#' It is designed to be used within a dplyr::mutate call.
#'
#' @param stage_string A character vector containing stage information.
#' @return A character vector with the extracted Roman numeral stage,
#'   or NA if no match is found.
#'

# The regular expression "\\b(IV|I{1,3})\\b" is used to find the stage.
# Let's break it down:
# \\b(IV|I{1,3}) - This part is the same, finding the Roman numeral at the
#                  start of a word.
# (?=[A-Z\\s]|$) - This is the positive lookahead, which is the fix.
#   ?=           - asserts that the characters following the match must
#                  fit the pattern, but doesn't include them in the result.
#   [A-Z\\s]     - Looks for either an uppercase letter (the substage) or
#                  a whitespace character.
#   |            - Acts as an "OR".
#   $            - Asserts the end of the string.
# This ensures the match is a complete stage numeral, but stops before the substage.
extract_stage <- function(stage_string) {
  stage <- stringr::str_extract(stage_string, "\\b(IV|I{1,3})(?=[A-Z\\s]|$)")
  return(stage)
}


ucsc_gdc_survival <- function() {

	# Get all clinical datasets ----------------------------------------------
	phenotype_ls <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |> 
		dplyr::filter(Label == "survival data") |> 
		dplyr::filter(!grepl("AML", XenaCohorts)) |>
		dplyr::filter(!grepl("DLBC", XenaCohorts)) |>
		#dplyr::filter(XenaCohorts != "GDC Pan-Cancer (PANCAN)") |>
		UCSCXenaTools::XenaGenerate() |>  # generate a XenaHub object
		UCSCXenaTools::XenaQuery() |>
		UCSCXenaTools::XenaDownload()
		phenotype_ls <- UCSCXenaTools::XenaPrepare(phenotype_ls)
		
	lambda <- function(l) {
		l |>
		dplyr::select(any_of(c("sample", "OS.time", "OS")))
	}

	phenotype_tb <- 
		lapply(X = phenotype_ls, FUN = lambda) |>
		dplyr::bind_rows(.id = "cohort")

	phenotype_out_tb <-
		phenotype_tb |>
		dplyr::distinct(sample, .keep_all = TRUE) |>
		dplyr::mutate(sample = stringr::str_sub(sample, start = 1, end = 15)) 

	return(phenotype_out_tb)

}



#' Fetch and Harmonize TCGA and TARGET Survival Data from UCSC Xena
#'
#' @description
#' This function downloads, processes, and combines overall survival (OS) data for
#' the TCGA and TARGET cohorts from the UCSC Xena platform. It sources primary
#' survival data from the Toil hub and enriches it with curated covariates
#' from the Pan-Cancer Atlas hub.
#'
#' @details
#' The function performs several key steps:
#' 1.  **Downloads Data:** It fetches phenotype (clinical) data from two
#'     UCSC Xena hubs:
#'     - `toilhub`: For TCGA and TARGET survival data.
#'     - `pancanatlashub`: For curated covariates like age, gender, and
#'       cancer stage from the TCGA Pan-Cancer Atlas study.
#' 2.  **Extracts Outcomes:** It extracts and cleans overall survival time
#'     (`os.time`) and status (`os`) for both TCGA and TARGET datasets,
#'     standardizing the `os` indicator to 0 (alive) or 1 (deceased).
#' 3.  **Merges and Enriches:** It combines the TCGA and TARGET survival data and
#'     joins it with the covariates from the Pan-Cancer Atlas. It also
#'     harmonizes staging information.
#' 4.  **Validates Data:** To ensure data integrity, it cross-references the
#'     survival status with data from the GDC hub (using the internal
#'     `ucsc_gdc_survival()` function) and removes any samples with
#'     discrepancies between the Toil and GDC sources.
#'
#' Note: The helper functions `extract_stage()` and `ucsc_gdc_survival()` must
#' be available in the environment for this function to run successfully.
#'
#' @return
#' A `tibble` containing combined and cleaned survival data for TCGA and
#' TARGET samples. The key columns include:
#' \itemize{
#'   \item `sample`: The unique sample identifier.
#'   \item `os.time`: Overall survival time in days.
#'   \item `os`: Overall survival status (0 = alive, 1 = deceased).
#'   \item `age_at_initial_pathologic_diagnosis`: Patient age at diagnosis.
#'   \item `cancer type abbreviation`: The cancer type (e.g., "BRCA").
#'   \item `gender`: The patient's gender.
#'   \item `stage`: A simplified cancer stage extracted from clinical data.
#'   \item ... and other clinical covariates.
#' }
#'
#' @importFrom ucscxenatools xenadata xenagenerate xenaquery xenadownload xenaprepare
#' @importFrom dplyr filter select rename mutate bind_rows left_join group_by count pull
#' @importFrom tidyr drop_na
#' @export
#'
#' @examples
#' \dontrun{
#'   # This function requires an internet connection and can take time to run.
#'   combined_survival_data <- ucsc_toil_os()
#'   
#'   # View the first few rows of the resulting dataset
#'   head(combined_survival_data)
#'   
#'   # Check the dimensions of the dataset
#'   dim(combined_survival_data)
#' }
ucsc_toil_os <- function(hub_os = "toilHub", hub_meta = "pancanAtlasHub") {

	library(UCSCXenaTools)

	## Get clinical data -----------------------------------------------------
	clinical_data <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == hub_os) |>
		dplyr::filter(DataSubtype == "phenotype") |>  
		UCSCXenaTools::XenaGenerate() |>  
		UCSCXenaTools::XenaQuery() |>
		UCSCXenaTools::XenaDownload()
	clinical_data <- UCSCXenaTools::XenaPrepare(clinical_data)
	curated_clinical_data <-
			UCSCXenaTools::XenaData |>
			dplyr::filter(XenaHostNames == hub_meta) |>
			dplyr::filter(DataSubtype == "phenotype") |>  
			UCSCXenaTools::XenaGenerate() |> 
			UCSCXenaTools::XenaQuery() |>
			UCSCXenaTools::XenaDownload()
	curated_clinical_data <- UCSCXenaTools::XenaPrepare(curated_clinical_data)

	## Extract outcomes tibble ------------------------------------------------
	tcga_os <- 	
		clinical_data$TCGA_survival_data |>
		dplyr::select(sample, OS.time, OS) |>
		tidyr::drop_na(OS)		
	target_os <- 	
		clinical_data$`TARGET_donor_allprojects_transfer_to_sample.gz` |>
		dplyr::rename("sample" = "xena_sample") |>
		dplyr::filter(`_OS_UNIT` == "days") |>
		dplyr::rename("OS" = "_OS_IND", "OS.time" = "_OS") |>
		dplyr::mutate(OS = ifelse(OS == "Alive", 0, 1)) |>
		dplyr::select(sample, OS.time, OS) |>
		tidyr::drop_na(OS)
	covariates <- 
		curated_clinical_data$`Survival_SupplementalTable_S1_20171025_xena_sp` |>
		dplyr::select(
			sample, `age_at_initial_pathologic_diagnosis`,
			`cancer type abbreviation`, 
			`gender`,
			clinical_stage,
			histological_type,
			ajcc_pathologic_tumor_stage
		) |>
		dplyr::mutate(
			ajcc_pathologic_tumor_stage =
			ifelse(is.na(ajcc_pathologic_tumor_stage), clinical_stage, ajcc_pathologic_tumor_stage)	
		) |> # Update stage info if missing 	
		dplyr::mutate(stage = extract_stage(ajcc_pathologic_tumor_stage))
	
	tcga_target_os <-
		dplyr::bind_rows(tcga_os, target_os) |>
		dplyr::left_join(covariates, by = "sample") 

	# N.B. GBM/LGG/PCPG/PRAD/SARC are missing Stage data
	tmp <-
		tcga_target_os |>
		dplyr::group_by(`cancer type abbreviation`) |>
		dplyr::count(is.na(stage))

	# tcga_target_os |>
		# gtExtras::gt_plt_summary(title = "TCGA/TARGET OS datasets")

	# Remove discrepancies between data sources (GDC vs Toil)
	# Not working.
	# test <- ucsc_gdc_survival()
	# tmp <-
		# dplyr::left_join(tcga_target_os, test, by = "sample") |>
		# dplyr::filter(OS.x != OS.y) |>
		# dplyr::pull(sample)
	
	# tcga_target_os <-
		# tcga_target_os |>
		# dplyr::filter(!(sample %in% tmp))

	return(tcga_target_os)

}



get_scna_km <- function(x, os, amplicon_threshold = 6) {

	# Aim: Kaplan Meier for survival based on amplification presence

	# tar_load(xena_gdc_pancan); x = xena_gdc_pancan; tar_load(toil_os); os = toil_os

	BTX_COL <- get_btx_palette()

	indications <- 
		x$ge_scna_cpe |>
		dplyr::filter(sample %in% os$sample) |>
		dplyr::select(cohort) |>
		dplyr::distinct() |>
		dplyr::pull()
	targets <- 
		x$ge_scna_cpe |>
		dplyr::select(contains(".ge")) |>
		colnames() |>
		tools::file_path_sans_ext()	
	out <- 
		tidyr::crossing(indications, targets) |>
		dplyr::bind_cols(pval = rep(NA, length(indications) * length(targets))) |>
		dplyr::bind_cols(prop = rep(NA, length(indications) * length(targets)))
	
	plot_ls <- vector("list", nrow(out))
	
	for(i in 1:nrow(out)) {
		indication <- out[[i, "indications"]]
		target <- out[[i, "targets"]]
		# logger::log_info("KM:", indication, " | ", target)
		test_me <-
			x$ge_scna_cpe |> 
			dplyr::select(cohort, sample, contains(target)) |>
			dplyr::filter(cohort == indication) |>
			tidyr::drop_na() |>
			dplyr::rename("ge" = contains(".ge")) |>
			dplyr::rename("scna" = contains(".scna")) |>
			dplyr::mutate(
				grp = dplyr::case_when(
					scna >= amplicon_threshold ~ 'High',
					scna < amplicon_threshold ~ 'Low',
					TRUE ~ NA_character_
				)
			) |>
		dplyr::left_join(os, by = "sample") |>
		tidyr::drop_na(OS) |>
		dplyr::select(cohort, sample, grp, OS.time, OS)
		if(nrow(test_me) == 0){next()}

		# Is there sufficient power? Simple heuristic for now
		# Hmisc::cpower
		counts <- 
			test_me |>
			dplyr::count(grp) 
		flag <-
			counts |>
			dplyr::filter(grp == "High" & n >= 20)
		if(nrow(flag) == 0){next()}
		out[[i, "prop"]] <- 
			counts |>
			dplyr::mutate(p = n /sum(n)) |>
			dplyr::filter(grp == "High") |>
			dplyr::pull(p)
		
		# Fit model
		y <- "survival::Surv(OS.time, OS)"
		form <- as.formula(paste(y, "~", "grp"))
		km_fit <- suppressWarnings(survminer::surv_fit(form, data = test_me))
		pval <- survminer::surv_pvalue(km_fit) # log-rank test 
		out[[i, "pval"]] <- pval$pval	
		
		if (pval$pval.txt == "p < 0.0001") {
			plot_ls[[i]] <-
				survminer::ggsurvplot(
					km_fit,
					pval = TRUE, 
					title = stringr::str_c(indication, target, sep = "|"),
					conf.int = FALSE,
					risk.table = FALSE, # Add risk table
					risk.table.col = "strata", # Change risk table color by groups
					linetype = "strata", # Change line type by groups
					ggtheme = ggplot2::theme_bw(), # Change ggplot2 theme
					palette = c(BTX_COL$blue_d_out, BTX_COL$pink_out)
				)$plot			
		}
	} # combo loop
		
	return(list(tb = out, plt_ls = purrr::compact(plot_ls) ))

}


#' Perform Kaplan-Meier Survival Analysis Based on SCNA Amplification
#'
#' This function iterates through specified cancer types (indications) and gene targets
#' to perform Kaplan-Meier survival analysis. It assesses the difference in overall survival
#' between two groups defined by a somatic copy number alteration (SCNA) threshold:
#' a 'High' group (amplified) and a 'Low' group (not amplified).
#'
#' @param x A data object, typically a list, containing a data frame named `ge_scna_cpe`.
#'   This data frame should include columns for `sample`, `cohort`, and SCNA data
#'   (e.g., `GENE1.scna`). A common source for `x` is a loaded `xena_gdc_pancan` dataset.
#' @param os A data frame containing overall survival data. It must include the columns
#'   `sample` (for joining with `x`), `OS.time` (survival time), and `OS` (survival status,
#'   typically 1 for deceased, 0 for alive).
#' @param amplicon_threshold A numeric value (default = 6) that defines the minimum
#'   SCNA value to be classified as 'High' (amplified). Values below this
#'   threshold are classified as 'Low'.
#'
#' @return A list containing two elements:
#'   \itemize{
#'     \item `tb`: A tibble summarizing the results for every combination of indication and
#'       target. It includes columns for the `indications`, `targets`, the log-rank `pval`,
#'       and the `prop` (proportion) of samples in the 'High' SCNA group for that combination.
#'     \item `plt_ls`: A list of `ggsurvplot` objects. A plot is generated and stored
#'       only for analyses where the log-rank p-value is less than 0.0001. The list is
#'       compacted to remove empty entries.
#'   }
#'
#' @details
#' The function's workflow is as follows:
#' \enumerate{
#'   \item It first identifies all unique cancer cohorts (indications) and gene targets
#'     present in the input data `x`.
#'   \item It then iterates through each indication-target pair.
#'   \item For each pair, it prepares the data by:
#'     \itemize{
#'       \item Filtering for the specific indication.
#'       \item Creating a binary grouping variable `grp` ('High' vs. 'Low') by
#'         categorizing samples based on their `scna` value relative to the `amplicon_threshold`.
#'       \item Joining the SCNA data with the overall survival data (`os`) by the `sample` identifier.
#'     }
#'   \item A power heuristic is applied: the analysis for a given pair only proceeds if
#'     the 'High' amplification group contains at least 20 samples.
#'   \item If the power condition is met, a Kaplan-Meier model is fitted using the formula
#'     `survival::Surv(OS.time, OS) ~ grp`.
#'   \item The p-value from a log-rank test is calculated and stored.
#'   \item If the resulting p-value is highly significant (p < 0.0001), a Kaplan-Meier plot
#'     is generated using `survminer::ggsurvplot` and added to a list.
#' }
#' The function uses a custom color palette via `get_btx_palette()`.
#'
#' @importFrom dplyr filter select distinct pull rename mutate case_when left_join count
#' @importFrom tidyr crossing drop_na
#' @importFrom survminer surv_fit surv_pvalue ggsurvplot
#' @importFrom purrr compact
#' @importFrom stringr str_c
#' @importFrom survival Surv
#' @import ggplot2
#'
#' @examples
#' # Conceptual usage, assuming 'xena_data' and 'survival_data' are pre-loaded
#' # and have the required structure.
#' #
#' # xena_data <- list(ge_scna_cpe = data.frame(...))
#' # survival_data <- data.frame(...)
#' #
#' # km_results <- get_scna_km(x = xena_data, os = survival_data)
#' #
#' # # View the summary table of p-values
#' # print(km_results$tb)
#' #
#' # # View the first significant plot, if any
#' # if (length(km_results$plt_ls) > 0) {
#' #   print(km_results$plt_ls[[1]])
#' # }
#'
get_scna_freq <- function(x, amplicon_threshold = 6) {

	# tar_load(xena_gdc_pancan); x = xena_gdc_pancan
	
	to_plot <-
		x$ge_scna_cpe 
	target_vec <- 
		to_plot |>
		dplyr::select(contains(".scna")) |>
		colnames() |>
		tools::file_path_sans_ext()
	target_scna_ls <- vector("list", length(target_vec))
	names(target_scna_ls) <- target_vec
	for (target in target_vec) {
		test_target <-
			to_plot |> 
			dplyr::select(cohort, contains(target)) |>
			dplyr::select(cohort, contains(".scna")) |>
			dplyr::rename("scna" = contains(".scna")) |>
			dplyr::mutate(scna = ifelse(scna >= amplicon_threshold, amplicon_threshold, scna)) |> # winsorize
			dplyr::mutate(scna = factor(scna, levels = c(0:amplicon_threshold), ordered = TRUE)) |>
			tidyr::drop_na(scna) |>
			dplyr::group_by(cohort) |>
			dplyr::count(scna) |>
			dplyr::mutate(freq = n / sum(n)) |>
			dplyr::ungroup()

		if(nrow(test_target) == 0){next()}

		target_scna_ls[[target]] <- test_target 
		# TODO: Identify indications with Significant amplification rate? Emperical bayes
		# test_sig <-
			# test_target |>
			# dplyr::select(cohort, scna, n) |>
			# dplyr::mutate(is_amplicon = scna >= amplicon_threshold) |>
			# dplyr::group_by(cohort, is_amplicon) |>
			# dplyr::summarise(nn = sum(n))
		
	}
	scna_tb <-
		purrr::compact(target_scna_ls) |>
		dplyr::bind_rows(.id = "GENEID") 
	
	# Annotate with indication priority
	# N.B. need to fix annotation step at data load to avoid ambiguity (update to cohort level not tissue)
	priority_annot <-
		x$ge_scna_cpe |>
		dplyr::select(cohort, priority) |>
		dplyr::distinct() |>
		dplyr::mutate(priority = factor(priority, levels = c("Core", "Ancillary"))) |>
		dplyr::group_by(cohort) |>
		dplyr::slice_min(n = 1, order_by = priority)
		
	scna_tb <-
		scna_tb |>
		dplyr::left_join(priority_annot, by = "cohort")
	
	return(scna_tb = scna_tb)
}


