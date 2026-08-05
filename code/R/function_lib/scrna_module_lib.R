
# Load necessary libraries. Targets will ensure these are loaded in the environment.


#' Get Sample IDs from the CancerSCEM browse page
#'
#' @param url The URL of the page to scrape.
#' @return A character vector of Sample IDs.
get_sample_ids <- function(x, output_dir = "../../input/CancerSCEM_DEGs") {

	# tar_load(sample_file); x = sample_file

	## The sample file was manually downloaded from: https://ngdc.cncb.ac.cn/cancerscem/browse

	## --- Dependencies ---
	library(dplyr)
	sample_ids <- readr::read_csv(x)  
	
	## --- Filter to tumour samples ---
	sample_annot <- 
		sample_ids |>
		dplyr::filter(`Sample Type` == "Tumour")			
	sample_ids <- unique(sample_annot$`Sample ID`)

	## Check if you already have it on disk: won't work for downstream processing
	# file_name <- paste0(sample_ids, ".DEGs.for.all.celltypes.tsv")
	# dest_path <- file.path(output_dir, file_name)
	# sample_ids <- sample_ids[!file.exists(dest_path)]
 
	return(sample_ids)
}




#' Test if a URL exists and is accessible.
#'
#' @param url A character string specifying the URL to test.
#'
#' @return A logical value: `TRUE` if the URL responds with a success status
#'   (2xx), `FALSE` otherwise (e.g., 404 Not Found, 500 Server Error, or
#'   a connection failure).
#'
url_exists <- function(url) {
	library(httr2)
	# We use a tryCatch block to gracefully handle fundamental connection
	# errors, such as an invalid hostname or no internet connection.
	tryCatch({
		# 1. Build a request using the HEAD method for efficiency.
		req <- request(url) |>
		  req_method("HEAD") |>
		  # 2. Tell httr2 not to throw an error for non-2xx status codes.
		  # We want to handle the status check ourselves.
		  req_error(is_error = \(resp) FALSE)
		# 3. Perform the request.
		resp <- req_perform(req)
		# 4. Check the response. resp_is_error() returns TRUE for any
		# 4xx or 5xx status code. We return the logical opposite.
		!resp_is_error(resp)

	},
	# If any error occurs during the tryCatch (e.g., DNS lookup fails),
	# the function will return FALSE.
		error = function(e) {
			FALSE
		}
	)
}


get_urls <- function(x) {
	
	# tar_load(sample_ids); x = sample_ids

	base_download_url <- "https://download.cncb.ac.cn/Cancer_SCEM/DEGs/"
	file_urls <- paste0(base_download_url, x)

	base_download_url <- "https://download.cncb.ac.cn/Cancer_SCEM/DEGs/"
	file_name <- paste0(x, ".DEGs.for.all.celltypes.tsv")
	file_url <- paste0(base_download_url, file_name)

	tests <- lapply(X = file_url, FUN = url_exists)

	out <- x[unlist(tests)]
	
	return(out)

}



#' Download a single Differential Expression Gene (DEG) file
#'
#' @param sample_id The sample ID for the file to download.
#' @param output_dir The directory where the file will be saved.
#' @return The path to the downloaded file.
download_deg_file <- function(sample_id, output_dir) {

	## --- Scaffolding ---
	# sample_id = "UCEC-024-03-1A"
 
	## --- Dependencies ---
	library(rvest)
	library(httr)
	library(dplyr)

	base_download_url <- "https://download.cncb.ac.cn/Cancer_SCEM/DEGs/"
	file_name <- paste0(sample_id, ".DEGs.for.all.celltypes.tsv")
	file_url <- paste0(base_download_url, file_name)
  
	# Define the destination path
	dest_path <- file.path(output_dir, file_name)
 
	if (file.exists(dest_path)) {
		# logger::log_info("File exists:", file_name)
		return(dest_path)
	}

	if (!url_exists(file_url)) {
		logger::log_warn("URL does not exist, skipping download: {file_url}")
		return(NA_character_) # CRITICAL: Return NA to signal failure
	}

	# Only download if the file doesn't already exist
	if (!file.exists(dest_path) & url_exists(file_url)) {
		tryCatch({
			download.file(
				file_url, 
				destfile = dest_path, 
				mode = "wb", 
				quiet = TRUE
			)
			logger::log_info("Successfully downloaded:", file_name)
			return(dest_path)
		}, error = function(e) {
			cat("Failed to download:", file_name, "\n")
			logger::log_warn("Failed to download data:", e$message)			
			return(NA_character_) # CRITICAL: Return NA to signal failure
		})
	}else{
		logger::log_info("Download skipped:", file_name)
	}
}




filter_deg_file <- function(x, y) {

	# tar_load(downloaded_file); x = downloaded_file; y = ensembl_ids
	
	lambda <- function(z) {
		out <- 
			z |>
			readr::read_tsv(show_col_types = FALSE) 
		colnames(out) <- c("SYMBOL", "pval", "avg_logFC", "pct1", "pct2", "adj_pval", "cluster")		
		out <- 		
			out |>
			dplyr::filter(grepl("Malignant cells", cluster)) |>
			dplyr::filter(SYMBOL %in% y$SYMBOL) |>
			dplyr::arrange(adj_pval)	
	}

	tmp <- 
		lapply(X = x, FUN = lambda)
	names(tmp) <- 
		stringr::str_extract(basename(x), "[^.]+")

	output_tb <- 
		tmp |>
		dplyr::bind_rows(.id = "sample_id")
 
	return(output_tb)
 
}


#' Perform Gene-Level Meta-Analysis on scRNA-seq Data
#'
#' @description
#' This function takes differential expression results from multiple single-cell
#' RNA-seq samples and performs a gene-level random-effects meta-analysis. It
#' summarizes the log-fold changes for each gene within specified cancer
#' indications, providing a consolidated effect size and significance.
#'
#' @details
#' The workflow consists of several key steps:
#' 1.  **Filtering**: The analysis is restricted to "Tumour" samples based on the
#'     provided sample annotation file.
#' 2.  **Standard Error Calculation**: The standard error (SE) for the log-fold
#'     change is estimated from the p-value and the log-fold change itself,
#'     assuming a Wald test. This is required for the `metafor` model.
#' 3.  **Meta-Analysis**: For each gene present in more than one patient within an
#'     indication, a random-effects model (`rma` function from the `metafor`
#'     package) is fitted to the log-fold changes.
#' 4.  **Results Extraction**: Key results, including the summary log2FC,
#'     p-value, and heterogeneity statistics (I² and QEp), are extracted.
#' 5.  **P-Value Adjustment**: The summary p-values are adjusted for multiple
#'     comparisons using the Benjamini-Hochberg (BH) method.
#' 6.  **Sanity Check**: As a comparison, p-values are also combined using
#'     Fisher's method from the `metap` package.
#'
#' @param x A data frame or tibble containing differential expression results
#'   for each gene from each sample. Must contain the columns `avg_logFC`,
#'   `pval`, `SYMBOL`, and `sample_id`.
#' @param indications A string representing the file path to a CSV file
#'   containing sample annotations. This file must include the columns
#'   `Cancer Type`, `Sample ID`, and `Sample Type`.
#'
#' @return A tibble with one row per gene per indication, containing the
#'   meta-analysis results. Key columns include:
#'   \itemize{
#'     \item `SYMBOL`: The gene symbol.
#'     \item `summary_log2FC`: The summary log2 fold-change from the meta-analysis.
#'     \item `summary_se`: The standard error of the summary log2FC.
#'     \item `summary_p_value`: The p-value associated with the summary log2FC.
#'     \item `heterogeneity_I2`: The I² statistic, representing the percentage of
#'       variation across studies due to heterogeneity.
#'     \item `heterogeneity_p_value`: The p-value for the test of heterogeneity (QEp).
#'     \item `meta_p_adj`: The BH-adjusted summary p-value.
#'     \item `p_fisher`: The combined p-value derived using Fisher's method, for comparison.
#'   }
#'
#' @import tidyverse
#' @import metafor
#' @import metap
#' @import broom
#' @import readr
#'
#' @export
get_scrna_meta_anal <- function(x, indications) {

	# tar_load(deg_filter); x = deg_filter; tar_load(sample_file); indications = sample_file

	## --- Dependencies ---
	library(tidyverse)
	library(metafor)

	## --- Filter to tumour samples ---
	sample_ids <- readr::read_csv(indications)  
	sample_annot <- 
		sample_ids |>
		dplyr::select(`Cancer Type`, `Sample ID`, `Sample Type`) |>
		dplyr::filter(`Sample Type` == "Tumour")

	## --- Sanity check --- 
	# tmp_plt <-
		# x |>
		# dplyr::filter(sample_id %in% sample_annot$`Sample ID`) |>
		# dplyr::filter(SYMBOL == "CLDN4") |>
		# dplyr::left_join(sample_annot, by = c("sample_id" = "Sample ID")) |>
		# ggplot(aes(x = reorder(`Cancer Type`, avg_logFC, FUN = median), y = avg_logFC)) +
		# geom_boxplot(alpha = 0.75) +
		# theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust=1)) 
	
	## --- Calculate Standard Error ---
	# The random-effects model requires the variance or standard error (SE) of the effect size (logFC).
	# we can estimate SE from the logFC and p-value, assuming the p-value was calculated using a Wald test based on a Z score. N.B. qnomrm() takes a probability (an area under the curve) and gives you back the corresponding Z-score (the quantile).
	# A p-value of 0 will cause issues, so we cap it at a very small number.
	de_data_with_se <- 
		x |> 
		dplyr::filter(sample_id %in% sample_annot$`Sample ID`) |>
		dplyr::left_join(sample_annot, by = c("sample_id" = "Sample ID")) |>
		dplyr::rename("log2FoldChange" = "avg_logFC") |>
		dplyr::rename("indication" = "Cancer Type") |>
		dplyr::mutate(
			pvalue = if_else(pval == 0, .Machine$double.eps, pval),
			se = abs(log2FoldChange / qnorm(pval / 2, lower.tail = FALSE))
		) |>
		# The model cannot handle infinite standard error (when logFC or p-value is 0)
		dplyr::filter(is.finite(se) & se > 0)

	## -- Group by Gene and Perform Meta-Analysis ---
	# We group the data by gene/indication and then apply the meta-analysis function `rma()`
	# to the logFC values for each gene.
	# We use a "random-effects" model (method = "REML").
	meta_analysis_results <- 
		de_data_with_se |>
		dplyr::group_by(indication, SYMBOL) |>
		# We only include genes present in more than one patient for a meta-analysis.
		dplyr::filter(n() > 1) |>
		nest() |>
		dplyr::mutate(
			meta_model = map(data, ~ rma(yi = log2FoldChange, sei = se, data = .x, method = "REML"))
		)

	## --- Extract and Summarize Results 
	meta_summary <- 
		meta_analysis_results |>
		dplyr::mutate(
			# Use broom::tidy to cleanly extract model results
			summary = map(meta_model, broom::tidy),
			# Extract heterogeneity stats separately
			heterogeneity = map(meta_model, ~ data.frame(I2 = .x$I2, QEp = .x$QEp))
		) |>
		# Unnest the tidied data frames to expand the results
		tidyr::unnest(c(summary, heterogeneity)) |>
		# Select and rename final columns
		dplyr::select(SYMBOL, estimate, std.error, p.value, I2, QEp) |>
		dplyr::rename(
			summary_log2FC = estimate,
			summary_p_value = p.value,
			summary_se = std.error,
			heterogeneity_I2 = I2,
			heterogeneity_p_value = QEp
		) |>
		dplyr::arrange(summary_p_value) |>
		dplyr::mutate(
			meta_p_adj = p.adjust(summary_p_value, method = "BH")
		)

	## --- Sanity check: Meta-analysis of Wilcoxon p-values ---
	# Fisher Method: Best for asymmetric scenarios where you suspect at least one of your tests has a strong effect, even if others do not. 
	# Results seem heavily inflated...
	meta_analysis_results2 <- 
		de_data_with_se |>
		dplyr::group_by(indication, SYMBOL) |>
		# We only include genes present in more than one patient for a meta-analysis.
		dplyr::filter(n() > 1) |>
		dplyr::summarise(
			p_fisher = metap::sumlog(p = pval, log.p = FALSE)$p
		)

	out <- 
		meta_summary |>
		dplyr::left_join(meta_analysis_results2, by = c("indication", "SYMBOL"))
		
	return(out)

}


get_scrna_meta_forest <- function(x, indications, target, file_out) {

	# tar_load(deg_filter); x = deg_filter; tar_load(sample_file); indications = sample_file; target = "CLDN4"

	## --- Dependencies ---
	library(tidyverse)
	library(metafor)

	## --- Filter to tumour samples ---
	sample_ids <- readr::read_csv(indications)  
	sample_annot <- 
		sample_ids |>
		dplyr::select(`Cancer Type`, `Sample ID`, `Sample Type`) |>
		dplyr::filter(`Sample Type` == "Tumour")

	## --- Calculate Standard Error ---
	# The random-effects model requires the variance or standard error (SE) of the effect size (logFC).
	# we can estimate SE from the logFC and p-value, assuming the p-value was calculated using a Wald test based on a Z score. N.B. qnomrm() takes a probability (an area under the curve) and gives you back the corresponding Z-score (the quantile).
	# A p-value of 0 will cause issues, so we cap it at a very small number.
	de_data_with_se <- 
		x |> 
		dplyr::filter(SYMBOL %in% target) |>
		dplyr::filter(sample_id %in% sample_annot$`Sample ID`) |>
		dplyr::left_join(sample_annot, by = c("sample_id" = "Sample ID")) |>
		dplyr::rename("log2FoldChange" = "avg_logFC") |>
		dplyr::rename("indication" = "Cancer Type") |>
		dplyr::mutate(
			pvalue = if_else(pval == 0, .Machine$double.eps, pval),
			se = abs(log2FoldChange / qnorm(pval / 2, lower.tail = FALSE))
		) |>
		# The model cannot handle infinite standard error (when logFC or p-value is 0)
		dplyr::filter(is.finite(se) & se > 0)

	## -- Group by Gene and Perform Meta-Analysis ---
	# We group the data by gene/indication and then apply the meta-analysis function `rma()`
	# to the logFC values for each gene.
	# We use a random-effects model (method = "REML").
	meta_analysis_results <- 
		de_data_with_se |>
		dplyr::group_by(indication, SYMBOL) |>
		# We only include genes present in more than one patient for a meta-analysis.
		dplyr::filter(n() > 1) |>
		nest() |>
		dplyr::mutate(
			meta_model = map(data, ~ rma(yi = log2FoldChange, sei = se, data = .x, method = "REML"))
		)

	meta_analysis_design <- 
		de_data_with_se |>
		dplyr::count(indication) |>
		dplyr::arrange(desc(n))

	## --- Extract and Summarize Results 
	meta_summary <- 
		meta_analysis_results |>
		dplyr::mutate(
			# Use broom::tidy to cleanly extract model results
			summary = map(meta_model, broom::tidy),
			# Extract heterogeneity stats separately
			heterogeneity = map(meta_model, ~ data.frame(I2 = .x$I2, QEp = .x$QEp))
		) |>
		# Unnest the tidied data frames to expand the results
		tidyr::unnest(c(summary, heterogeneity)) |>
		# Select and rename final columns
		dplyr::select(SYMBOL, estimate, std.error, p.value, I2, QEp) |>
		dplyr::rename(
			summary_log2FC = estimate,
			summary_p_value = p.value,
			summary_se = std.error,
			heterogeneity_I2 = I2,
			heterogeneity_p_value = QEp
		) |>
		dplyr::arrange(summary_p_value) |>
		dplyr::mutate(
			meta_p_adj = p.adjust(summary_p_value, method = "BH")
		)

	
	top_gene_model_to_plot <- 
		meta_summary |>
		dplyr::filter(indication %in% c("Pancreatic Ductal Adenocarcinoma", "Colorectal Cancer", "Lung Squamous Cell Carcinoma")[2]) |>
		# Join back to your original nested meta-analysis results
		dplyr::left_join(meta_analysis_results, by = c("indication", "SYMBOL")) |>
		# Pull the actual model object from the list-column
		dplyr::pull(meta_model) |>
		# The result is a list, so we take the first element
		purrr::pluck(1)

	# The forest() function takes the 'rma' object directly.
	svglite::svglite(file_out, width = 13.1, height = 13.1)
	forest(
		top_gene_model_to_plot,
		slab = top_gene_model_to_plot$data$sample_id, # Use sample_id for study labels
		showweights = TRUE,
		shade = TRUE,
		xlab = "Log2 Fold Change",
		header = c("Patient Sample", "Weight"),
		main = target
	)
	invisible(dev.off())
	
	return(file_out)
}
	



replace_inf_with_max <- function(x) {
	# 1. Find all finite values in the vector, ignoring NAs
	finite_values <- x[is.finite(x)]

	# 2. Check if there are any finite values to begin with.
	# If not, we can't find a maximum, so we return the original vector.
	if (length(finite_values) == 0) {
	warning("Vector contains no finite values. Returning original vector.")
	return(x)
	}

	# 3. Calculate the maximum value from the finite numbers
	max_finite_val <- max(finite_values, na.rm = TRUE)

	# 4. Identify the indices of the positive infinite values
	inf_indices <- which(x == Inf)

	# 5. If there are any infinite values, replace them with the max finite value
	if (length(inf_indices) > 0) {
	x[inf_indices] <- max_finite_val
	}

	# 6. Return the modified vector
	return(x)
}

plot_scrna_meta_anal <- function(x, annotation) {
	# tar_load(scrna_meta); x = scrna_meta; tar_load(params); annotation = params$proposal; 
	
	## --- Dependencies ---
	library(dplyr)
	library(ggplot2)
	library(ggtext)

	## --- Data munging ---
	to_plot <-
		x |>
		dplyr::ungroup() |>
		dplyr::filter(meta_p_adj <= 0.05) |>
		dplyr::mutate(logp = replace_inf_with_max(-log10(meta_p_adj))) 
		
	symbol_order <-
		to_plot |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(n = sum(summary_log2FC)) |>
		dplyr::arrange(n)

	to_plot <-
		to_plot |>
		dplyr::mutate(SYMBOL = factor(SYMBOL, levels = symbol_order$SYMBOL)) 
		
	## --- Create the bubble plot ---
	a_plt <-
		to_plot |>
		ggplot(aes(y = indication, x = SYMBOL, size = summary_log2FC, fill = logp, color = logp)) +
		geom_point(alpha = 0.7) + 
		scale_size(
			name = "Fold change (log2)", 
             range = c(2, 12)
		) +      # Control the min and max bubble size
		paletteer::scale_fill_paletteer_c("grDevices::Mako", direction = -1) + 
		paletteer::scale_color_paletteer_c("grDevices::Mako", direction = -1) +
		labs(
			title = "Tumor cell-specific vs. TME expression",
			caption = "Data: CancerSCEM 2.0",
			x = "",
			y = "",
			color = "Meta p-value (adjusted -log10(p))",
			fill = "Meta p-value (adjusted -log10(p))" 
		) +
		theme_minimal() +
		theme(
			axis.text.x = element_text(angle = 45, hjust = 1, size = 16),
			axis.text.y = element_text(size = 20)
			) +
		scale_x_discrete(
			labels = generate_bold_labels(annotation)
		) 
			
	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)
	return(a_plt) 
	
}

plot_gesp <- function(x = gesp_ith, ensembl_id_df, annotation, target) {

	## --- Scaffolding ---
	# tar_load(gesp_ith); x = gesp_ith; tar_load(params); annotation = params$proposal; tar_load(all_ensgids); ensembl_id_df = all_ensgids; target = "ST14"
	
	## --- Dependencies ---
	library(ggplot2)

	## --- Data munging ---
	to_plot <- 
		x |>
		dplyr::rename("SYMBOL" = "Gene Symbol") |>
		dplyr::filter(`Ensembl ID` %in% ensembl_id_df$GENEID) |>
		tidyr::pivot_longer(contains(":"), names_to = "compartment", values_to = "percentage_cells_positive") |>
		tidyr::separate(col = compartment, into = c("cell_type", "indication"), sep = ":") |>
		dplyr::filter(indication != "Lymphoma") 
	symbol_order <-
		to_plot |>
		dplyr::filter(cell_type == "Tumor") |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(n = sum(percentage_cells_positive)) |>
		dplyr::arrange(n)

	to_plot <-
		to_plot |>
		dplyr::mutate(SYMBOL = factor(SYMBOL, levels = symbol_order$SYMBOL)) 	
	
	## --- Plotting ---
	## Indications
	a_plt <-
		to_plot |>
		dplyr::filter(cell_type == "Tumor") |>
		ggplot(aes(y = indication, x = SYMBOL, size = percentage_cells_positive, fill = percentage_cells_positive, color = percentage_cells_positive)) +
		geom_point(alpha = 0.7) + 
		scale_size(
			name = "Percentage of tumour cells positive for target", 
             range = c(2, 12)
		) +      # Control the min and max bubble size
		paletteer::scale_fill_paletteer_c("grDevices::TealRose", direction = -1) + 
		paletteer::scale_color_paletteer_c("grDevices::TealRose", direction = -1) +
		labs(
			title = "Target intra-tumour heterogeneity",
			caption = "Data: scRNA-seq datasets in The Cancer Surfaceome Atlas",
			x = "",
			y = "",
			color = "Percentage of tumour cells positive for target",
			fill = "Percentage of tumour cells positive for target" 
		) +
		theme_minimal() +
		theme(
			axis.text.x = element_text(angle = 45, hjust = 1)
		) +
		scale_x_discrete(
			labels = generate_bold_labels(annotation)
		) 
	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)
		
	## Focus target
	b_plt <-
		to_plot |>
		dplyr::filter(SYMBOL == target) |>
		ggplot(aes(y = indication, x = cell_type, size = percentage_cells_positive, fill = percentage_cells_positive, color = percentage_cells_positive)) +
		geom_point(alpha = 0.7) + 
		scale_size(
			name = "Percentage of tumour cells positive for target", 
             range = c(2, 12)
		) +      # Control the min and max bubble size
		paletteer::scale_fill_paletteer_c("grDevices::TealRose", direction = -1) + 
		paletteer::scale_color_paletteer_c("grDevices::TealRose", direction = -1) +
		labs(
			title = glue::glue("Target intra-tumour heterogeneity: {target}"),
			caption = "Data: scRNA-seq datasets in The Cancer Surfaceome Atlas",
			x = "",
			y = "",
			color = "Percentage of tumour cells positive for target",
			fill = "Percentage of tumour cells positive for target" 
		) +
		theme_minimal() +
		theme(
			axis.text.x = element_text(angle = 45, hjust = 1),
			legend.position = "none"
		)
	b_plt <- 
		stylehaven::add_logo(
			b_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)
	
	## Beeswarm for annotation set
	library(ggbeeswarm)
	c_plt <-
		to_plot |>
		dplyr::filter(SYMBOL %in% annotation) |>
		ggplot(aes(y = cell_type, x = percentage_cells_positive)) +
		ggbeeswarm::geom_quasirandom(aes(fill = indication, color = indication), orientation = 'y', alpha = 0.75, shape = 21, size = 2) +
		# geom_point(alpha = 0.75) + 
		stat_summary(
			#orientation = "y",
			fun = "median",      # Specify the function to compute
			geom = "point",        # Use a point for the geometry
			shape = 124,            # Shape 95 is a horizontal bar
			size = 4,             # Make the bar thick and visible
			color = "black"          # Use a distinct color
		) +
		facet_wrap(vars(SYMBOL)) +
		paletteer::scale_color_paletteer_d("MoMAColors::Warhol") +
		paletteer::scale_fill_paletteer_d("MoMAColors::Warhol") +
		labs(
			title = glue::glue("Target intra-tumour heterogeneity"),
			caption = "Data: scRNA-seq datasets in The Cancer Surfaceome Atlas",
			x = "Percentage cells positive",
			y = "",
			color = "Cancer type",
			fill = "Cancer type" 
		) +
		scale_y_discrete(
			labels = generate_bold_labels("Tumor")
		) + 
		theme_minimal() +
		theme(
			axis.text.x = element_text(angle = 45, hjust = 1),
			legend.position = "top"
		)
	c_plt <- 
		stylehaven::add_logo(
			c_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(list(a_plt = a_plt, b_plt = b_plt, c_plt = c_plt))

}


##############################################################################
### cellxgene

get_cellxgene <- function(dc) {

	## This is a manual download (for now) due to infrastructure challenges
	## https://cellxgene.cziscience.com/gene-expression
	# TODO: use library(cellxgene.census)


	# tar_load(params); dc = params$data_commons

	input <-
		readr::read_csv(file.path(dc, "cellxgene/CELLxGENE_gene_expression_071426.csv"), comment = "#")

	return(input)
}


plot_cellxgene <- function(x, target) {

	# tar_load(cellxgene_tb); x = cellxgene_tb; target = "CLDN4" 

	## --- Dependencies ---
	library(dplyr)
	library(ggplot2)

	## --- Data munging ---
	tmp <- x$`Number of Cells Expressing Genes`/ x$`Cell Count` 	
	to_plot <-
		x |>
		dplyr::rename("SYMBOL" = "Gene Symbol") |>
		dplyr::mutate(prop = tmp)
		
	symbol_order <-
		to_plot |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(n = sum(prop, na.rm = TRUE)) |>
		dplyr::arrange(n)

	to_plot <-
		to_plot |>
		dplyr::mutate(SYMBOL = factor(SYMBOL, levels = symbol_order$SYMBOL)) 

	# Reorder tissues by max expression level 
	tissue_order <-
		to_plot |>
		dplyr::filter(SYMBOL == target) |>
		dplyr::arrange(prop) 
	to_plot <-
		to_plot |>
		dplyr::mutate(Tissue = factor(Tissue, levels = tissue_order$Tissue)) 		
	## --- Create the bubble plot ---
	a_plt <-
		to_plot |>
		ggplot(aes(y = SYMBOL, x = Tissue, size = prop, fill = `Expression, Scaled`, color = `Expression, Scaled`)) +
		geom_point(alpha = 0.75) + 
		scale_size(
			name = "Proportion of Cells Expressing Gene", 
             range = c(2, 12)
		) +      # Control the min and max bubble size
		paletteer::scale_fill_paletteer_c("grDevices::Mako", direction = -1) + 
		paletteer::scale_color_paletteer_c("grDevices::Mako", direction = -1) +
		labs(
			title = "Single-cell expression in healthy tissues",
			caption = "Data: https://cellxgene.cziscience.com/gene-expression",
			x = "",
			y = "",
			color = "Expression (scaled)",
			fill = "Expression (scaled)" 
		) +
		theme_minimal() +
		theme(
			axis.text.x = element_text(angle = 45, hjust = 1, size = 16),
			axis.text.y = element_text(size = 20)
			) +
		scale_y_discrete(
			labels = 
				c(
					"CLDN4" = expression(bold(CLDN4)), 
					parse = TRUE
				)
		) 
			
	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)
	return(a_plt) 


} 


# Windows is not supported: cellxgene.census
# Waiting for PuTTY installation...

# # Load libraries
# library(cellxgene.census)
# library(tidyverse)
# library(Seurat)

# # Connect to the CELLxGENE Census
# census <- open_soma()

# # 2. Gene and Metadata Query
# # --------------------------

# # Define genes of interest (e.g., T-cell markers)
# genes_of_interest <- c("CD3D", "CD4", "CD8A", "IL2RA", "FOXP3")

# # Get the Gene Expression SOMA object from the census
# human_rna <- census$get("census_data")$get("homo_sapiens")$get("ms")$get("RNA")

# # Query for expression data and cell metadata in a single call
# query <- human_rna$axis_query(
    # "obs",
    # value_filter = paste0(
        # "tissue_general == 'blood' AND ",
        # "is_primary_data == TRUE"
    # )
# )$get(
    # var_names = genes_of_interest,
    # obs_column_names = c("cell_type", "dataset_id", "soma_joinid"),
    # X_name = "normalized"
# )

# # 3. Data Preparation for Plotting
# # --------------------------------

# # Extract the expression matrix and metadata
# expression_matrix <- query$X$get("normalized")$to_sparse()
# metadata <- query$obs$to_data_frame()

# # Convert sparse matrix to a tidy data frame (tibble)
# tidy_expression <- expression_matrix %>%
  # as.matrix() %>%
  # t() %>%
  # as_tibble(rownames = "soma_joinid") %>%
  # mutate(soma_joinid = as.integer(soma_joinid)) %>%
  # pivot_longer(
    # cols = -soma_joinid,
    # names_to = "gene",
    # values_to = "expression"
  # )

# # Join expression data with metadata
# plot_data <- tidy_expression %>%
  # left_join(metadata, by = "soma_joinid")

# # 4. Generate Violin Plot
# # -----------------------

# # Create the violin plot with ggplot2
# violin_plot <- plot_data %>%
  # ggplot(aes(x = gene, y = expression, fill = cell_type)) +
  # geom_violin(scale = "width", trim = TRUE) +
  # facet_wrap(~cell_type, ncol = 3, scales = "free_y") +
  # labs(
    # title = "Gene Expression in Blood T-cell Subtypes",
    # x = "Gene",
    # y = "Log-transformed Scaled Pseudocounts"
  # ) +
  # theme_bw() +
  # theme(
    # axis.text.x = element_text(angle = 45, hjust = 1),
    # strip.background = element_rect(fill = "lightgrey"),
    # legend.position = "none" # Facets make the legend redundant
  # )

# print(violin_plot)


# # 5. Generate Bubble Plot
# # -----------------------

# # To use Seurat's DotPlot, we first create a Seurat object.
# # We need the raw counts for this, so let's quickly query them.
# raw_counts <- human_rna$axis_query(
    # "obs",
    # value_filter = paste0(
        # "soma_joinid %in% c(",
        # paste(metadata$soma_joinid, collapse = ","),
        # ")"
    # )
# )$get(
    # var_names = genes_of_interest,
    # X_name = "raw"
# )$X$get("raw")$to_sparse()

# # Create Seurat object
# # Note: Seurat expects genes as rows and cells as columns
# seurat_obj <- CreateSeuratObject(
    # counts = t(raw_counts),
    # meta.data = metadata %>% column_to_rownames("soma_joinid")
# )
# seurat_obj <- SetIdent(seurat_obj, value = "cell_type")


# # Create the bubble plot
# bubble_plot <- DotPlot(
    # seurat_obj,
    # features = genes_of_interest
# ) +
# labs(
    # title = "Gene Expression Bubble Plot",
    # x = "Gene",
    # y = "Cell Type"
# ) +
# theme(
    # axis.text.x = element_text(angle = 45, hjust = 1)
# )

# print(bubble_plot)

# # Close the census connection when done
# census$close()

