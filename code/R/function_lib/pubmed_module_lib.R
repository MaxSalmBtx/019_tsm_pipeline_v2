get_pmids <- function(x, fun, pause = 3){

	# tar_load(annotation_tb); x = annotation_tb; fun = get_pubmed_imaging
	gene_ids <- x

	# https://www.nlm.nih.gov/dataguide/eutilities/utilities.html#usage-guidelines
	# "In order not to overload the E-utility servers, NCBI recommends that users post no more than three URL requests per second and limit large jobs to either weekends or between 9:00 PM and 5:00 AM Eastern time during weekdays."

	output_ls <- vector("list", length(gene_ids))
	names(output_ls) <- gene_ids
	for(gene in gene_ids) {
		logger::log_info("PubMed search:", gene)
		output_ls[[gene]] <-
			tryCatch(
			#this is the chunk of code we want to run
			{fun(gene)
			#when it throws an error, the following block catches the error
			}, error = function(msg){
				message(paste("PubMed retrieval error for:", gene))
				return(NULL)
			})
		Sys.sleep(pause)
	}
	return(output_ls)
}


get_pubmed_imaging2 <- function(gene = "PSMA") {
	library(RISmed)
	# Define Query Strings (warning, no synonyms!)
	# Future queries (using MeSH): "neoplasms"[mh] AND gene AND (CLDN3 or RVP1 or HRVP1 or C7orf1 or CPE-R2 or CPETR2)
	# Future queries: (EFNA4[Title/Abstract] OR Ephrin-A4[Title/Abstract] OR "Ephrin A4"[Title/Abstract]) AND ("cell surface"[Title/Abstract] OR "surface expression"[Title/Abstract] OR abundance[Title/Abstract] OR "expression level"[Title/Abstract]) AND (therapeutic[Title/Abstract] OR therapy[Title/Abstract] OR targeting[Title/Abstract] OR "drug conjugate"[Title/Abstract] OR "antibody-drug conjugate"[Title/Abstract] OR radioligand[Title/Abstract] OR cancer[Title/Abstract])
	# For Google scholar: (EFNA4 OR "Ephrin-A4" OR "Ephrin A4") AND ("cell surface" OR "surface expression" OR "expression level" OR abundance) AND (therapy OR therapeutic OR targeting OR "drug conjugate" OR "antibody-drug conjugate" OR ADC OR radioligand OR radiotherapy)
	query_set <- 
		c(
			glue::glue("({gene}[Title/Abstract] AND cancer[Title/Abstract]) AND radioligand NOT (Review[Publication Type])"),
			glue::glue("({gene}[Title/Abstract] AND cancer[Title/Abstract]) AND  \"drug conjugate\"[Title/Abstract] NOT (Review[Publication Type])")
		)
	query_ls <- vector("list", length(query_set))
	for (i in 1:length(query_set)) {
		# Submit the Query
		epm_i <- 
			RISmed::EUtilsSummary(
				query = query_set[i], 
				type="esearch",
				db="pubmed",
				retmax = 100
			)
		# Extract Information
		# query_ls[[i]] <- RISmed::QueryCount(epm_i)
		query_ls[[i]] <- sort(as.numeric(RISmed::QueryId(epm_i)))
	}	

	out <- 
		list(
			imaging = setdiff(query_ls[[1]], query_ls[[2]]),
			conjugate = setdiff(query_ls[[2]], query_ls[[1]]),
			both = intersect(query_ls[[2]], query_ls[[1]])
		) |>
		stack() |>
		dplyr::rename("pmid" = "values") |>
		dplyr::rename("query" = "ind") 
	return(out)
}

get_pubmed_internalisation <- function(gene = "CLDN3") {
	library(RISmed)
	# Define Query Strings (warning, no synonyms!)
	query_set <- 
			glue::glue("{gene} AND antibody AND (internal* OR endocytosis OR pinocytosis)")
		# Submit the Query
		epm_i <- 
			RISmed::EUtilsSummary(
				query = query_set, 
				type="esearch",
				db="pubmed",
				retmax = 100
			)
		# Extract Information
		# query_ls[[i]] <- RISmed::QueryCount(epm_i)
		records <- RISmed::EUtilsGet(epm_i)		
		out <- 
			tibble::tibble(
				'SYMBOL' = gene,
				'query' = "internal",
				'title' = RISmed::ArticleTitle(records),
				'abstract'= RISmed::AbstractText(records),
				'pmid' = RISmed::QueryId(epm_i)
			) |>
			dplyr::mutate(check = grepl("internal*", abstract))

	return(out)
}

plot_pmid_imaging <- function(x) {

	# tar_load(pmid_imaging); x = pmid_imaging; 

	# --- 1. Load libraries ---
	library(ggplot2)
	library(viridis)

	# --- Prepare data ---
	x_tb <-
		x |>
		dplyr::bind_rows(.id = "SYMBOL")

	to_plot <- 
		x_tb |>
		dplyr::group_by(SYMBOL) |>
		dplyr::count(query) 

	od <-
		to_plot |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(nn = sum(n)) |>
		dplyr::arrange(desc(nn)) |> 
		dplyr::pull(SYMBOL)

	to_plot <- 
		to_plot |>
		dplyr::mutate(SYMBOL = factor(SYMBOL, levels = od)) |>
		dplyr::mutate(id = as.numeric(SYMBOL)) 

	# --- Prepare aux data ----------------------------------------------------	
	# Get the name and the y position of each label
	label_data <- 
		to_plot |> 
		dplyr::group_by(SYMBOL) |> 
		dplyr::summarize(tot = sum(n)) |>
		dplyr::mutate(id = as.numeric(SYMBOL)) |>
		dplyr::mutate(tot = 200) # override
	number_of_bar <- nrow(label_data)
	angle <- 90 - 360 * (label_data$id - 0.5) / number_of_bar 
	label_data$hjust <- ifelse( angle < -90, 1, 0)
	label_data$angle <- ifelse(angle < -90, angle + 180, angle)

	# prepare a data frame for base lines
	base_data <- 
		to_plot |>  
		dplyr::summarize(start = min(id), end = max(id)) |>
		dplyr::rowwise() |> 
		dplyr::mutate(title = mean(c(start, end)))
	 
	# prepare a data frame for grid (scales)
	grid_data <- base_data
	grid_data$end <- 
		grid_data$end[ c( nrow(grid_data), 1:nrow(grid_data)-1)] + 1
	grid_data$start <- 
		grid_data$start - 1
	grid_data <- grid_data[-1,]

	## --- Colours ---

	empty_calls <- 
		names(x)[unlist(lapply(X = x, FUN = function(x) nrow(x) == 0))]
	msg <- 
		glue::glue("No results for: {stringr::str_c(empty_calls, collapse = ',')}")
	
	guide_lines <- max(to_plot$n)
	guide_lines <- guide_lines * c(0, 0.25, 0.5, 0.75, 1)
	
	a_plot <- 
		to_plot |>
		ggplot() +
		geom_bar(aes(x = as.factor(SYMBOL), y = n, fill = query), stat = "identity", alpha=0.5) +
		geom_point(aes(x = as.factor(SYMBOL)), y = guide_lines[5]) + 
		# Add a val=100/75/50/25 lines
		geom_segment(data = grid_data, aes(x = end, y = guide_lines[1], xend = start, yend = guide_lines[1]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = guide_lines[2], xend = start, yend = guide_lines[2]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = guide_lines[3], xend = start, yend = guide_lines[3]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = guide_lines[4], xend = start, yend = guide_lines[4]), colour = "grey", alpha = 1, linewidth=0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = guide_lines[5], xend = start, yend = guide_lines[5]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		# Add text showing the value of each lines
		ggplot2::annotate("text", x = rep(max(to_plot$id), 5), y = guide_lines, label = guide_lines, color = "grey", size = 3, angle = 0, fontface="bold", hjust=1) +		
		ylim(-10, guide_lines[5]*1.5) +
		#scale_color_manual(name = "Type", values = col_palette$color_type) + 		
		scale_fill_viridis(discrete=TRUE) +	
		theme_minimal() +
		theme(
			legend.position = "top",
			plot.background = element_rect(color = NA, fill = "grey97"),
			axis.text.y = element_blank(),
			axis.title = element_blank(),
			panel.grid = element_blank()
		) +
		labs(subtitle = stringr::str_wrap(msg, 80), caption = "Data: PubMed") +
		coord_polar() 
  
	a_plt <- 
		stylehaven::add_logo(
			a_plot, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)
	
	return(a_plt)	
	
}




plot_pmid_intern <- function(x, annotations, file_out) {

	# tar_load(pmid_internalisation); x = pmid_internalisation; 

	# --- 1. Load libraries ---------------------------------------------------
	library(ggplot2)
	library(viridis)

	# --- Prepare data --------------------------------------------------------	
	target_annot <- 
		annotations |>
		dplyr::filter(!is.na(ind)) |>
		dplyr::select(SYMBOL, ind) |>
		dplyr::distinct()

	x_tb <-
		x |>
		dplyr::bind_rows()

	to_plot <- 
		x_tb |>
		dplyr::group_by(SYMBOL) |>
		dplyr::count(check) 

	od <-
		to_plot |>
		tidyr::pivot_wider(names_from = check, values_from = n) |>
		dplyr::mutate(nn = sum(`TRUE`, `FALSE`, na.rm = TRUE)) |>
		dplyr::arrange(desc(nn)) |> 
		dplyr::pull(SYMBOL)

	to_plot <- 
		to_plot |>
		dplyr::left_join(target_annot, by = "SYMBOL") |>
		dplyr::mutate(SYMBOL = factor(SYMBOL, levels = od)) |>
		dplyr::mutate(id = as.numeric(SYMBOL)) 

	# --- Prepare aux data ----------------------------------------------------	
	# Get the name and the y position of each label
	label_data <- 
		to_plot |> 
		dplyr::group_by(SYMBOL) |> 
		dplyr::summarize(tot = sum(n)) |>
		dplyr::mutate(id = as.numeric(SYMBOL)) |>
		dplyr::mutate(tot = 200) # override
	number_of_bar <- nrow(label_data)
	angle <- 90 - 360 * (label_data$id - 0.5) / number_of_bar 
	label_data$hjust <- ifelse( angle < -90, 1, 0)
	label_data$angle <- ifelse(angle < -90, angle + 180, angle)

	# prepare a data frame for base lines
	base_data <- 
		to_plot |>  
		dplyr::summarize(start = min(id), end = max(id)) |>
		dplyr::rowwise() |> 
		dplyr::mutate(title = mean(c(start, end)))
	 
	# prepare a data frame for grid (scales)
	grid_data <- base_data
	grid_data$end <- 
		grid_data$end[ c( nrow(grid_data), 1:nrow(grid_data)-1)] + 1
	grid_data$start <- 
		grid_data$start - 1
	grid_data <- grid_data[-1,]

	## --- Colours ------------------------------------------------------------
	col_palette <- get_palette(annot = target_annot) 

	empty_calls <- 
		names(x)[unlist(lapply(X = x, FUN = function(x) nrow(x) == 0))]
	msg <- 
		glue::glue("No results for: {stringr::str_c(empty_calls, collapse = ', ')}")
	
	y_guides <- c(0, 25, 50, 75, 100)
	
	a_plot <- 
		to_plot |>
		ggplot() +
		geom_bar(aes(x = as.factor(SYMBOL), y = n, fill = check), stat = "identity", alpha=0.5) +
		geom_point(aes(x = as.factor(SYMBOL), color = ind), y = y_guides[5]) + 
		# Add a val=100/75/50/25 lines
		geom_segment(data = grid_data, aes(x = end, y = y_guides[1], xend = start, yend = y_guides[1]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = y_guides[2], xend = start, yend = y_guides[2]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = y_guides[3], xend = start, yend = y_guides[3]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = y_guides[4], xend = start, yend = y_guides[4]), colour = "grey", alpha = 1, linewidth=0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = y_guides[5], xend = start, yend = y_guides[5]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		# Add text showing the value of each lines
		ggplot2::annotate("text", x = rep(max(to_plot$id), 5), y = y_guides, label = as.character(y_guides), color = "grey", size = 3, angle = 0, fontface="bold", hjust = 1) +		
		ylim(-10, max(y_guides)) +
		scale_color_manual(name = "Type", values = col_palette$color_type) + 		
		scale_fill_viridis(discrete=TRUE) +	
		theme_minimal() +
		theme(
			legend.position = "top",
			plot.background = element_rect(color = NA, fill = "grey97"),
			axis.text.y = element_blank(),
			axis.title = element_blank(),
			panel.grid = element_blank()
		) +
		labs(subtitle = stringr::str_wrap(msg, 80), caption = "Data: PubMed") +
		coord_polar() 
		# Add labels on top of each bar
		# geom_text(data = label_data, aes(x = id, y = tot, label = SYMBOL, hjust = hjust), color="black", fontface = "bold", alpha = 0.6, size = 2, angle = label_data$angle, inherit.aes = FALSE) 
  
	svglite::svglite(file_out, width = 10, height = 10)
	plot(a_plot)
	invisible(dev.off())

	return(tb = x_tb)

}

plot_pmid_hallmarks <- function(annotations, file_out) {

	# tar_load(annotation_tb); annotations = annotation_tb

	# --- 1. Load libraries ---------------------------------------------------
	library(ggplot2)
	library(viridis)

	# --- Prepare data --------------------------------------------------------	
	target_annot <- 
		annotations |>
		dplyr::filter(!is.na(ind)) |>
		dplyr::select(SYMBOL, ind) |>
		dplyr::distinct()
	x <-
		readr::read_tsv("../../input/pubmed/Counts_PubMed_Hallmarks_of_cancer_full.txt")

	# Simple first attempt: of all papers for the target, what proportion mention the Cancer Hallmark? Ordered by volume of papers returned
	to_plot <-
		x |>
		dplyr::mutate(prop = count_target_hallmark / count_only_target) |>
		dplyr::rename("SYMBOL" = "target_name") |>
		dplyr::left_join(target_annot, by = "SYMBOL") 

	od <-
		to_plot |>
		dplyr::group_by(SYMBOL) |>
		dplyr::summarise(n = sum(count_target_hallmark, na.rm = TRUE)) |>
		dplyr::arrange(desc(n)) 
	order_symbols <- od |> dplyr::pull(SYMBOL)

	to_plot <- 
		to_plot |>
		dplyr::left_join(od, by = "SYMBOL") |>
		dplyr::mutate(SYMBOL = factor(SYMBOL, levels = order_symbols)) |>
		dplyr::mutate(id = as.numeric(SYMBOL)) 
		
	# prepare a data frame for base lines
	base_data <- 
		to_plot |>  
		dplyr::group_by(SYMBOL) |>
		dplyr::summarize(start = min(id), end = max(id)) |>
		dplyr::rowwise() |> 
		dplyr::mutate(title = mean(c(start, end)))
	 
	# prepare a data frame for grid (scales)
	grid_data <- base_data
	grid_data$end <- 
		grid_data$end[ c( nrow(grid_data), 1:nrow(grid_data)-1)] + 1
	grid_data$start <- 
		grid_data$start - 1
	grid_data <- grid_data[-1,]
	line_vals <- seq(0, 1, 0.25)

	## --- Colours ------------------------------------------------------------
	col_palette <- get_palette(annot = target_annot) 
		
	a_plot <- 
		to_plot |>
		ggplot() +
		geom_bar(aes(x = as.factor(SYMBOL), y = prop, fill = hallmark), stat = "identity", alpha=0.5) +
		geom_point(aes(x = as.factor(SYMBOL), color = ind, size = n), y = 1) + 
		# Add a val=100/75/50/25 lines
		geom_segment(data = grid_data, aes(x = end, y = line_vals[1], xend = start, yend = line_vals[1]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = line_vals[2], xend = start, yend = line_vals[2]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = line_vals[3], xend = start, yend = line_vals[3]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = line_vals[4], xend = start, yend = line_vals[4]), colour = "grey", alpha = 1, linewidth=0.3, inherit.aes = FALSE) +
		geom_segment(data = grid_data, aes(x = end, y = line_vals[5], xend = start, yend = line_vals[5]), colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE) +
		# Add text showing the value of each lines
		ggplot2::annotate("text", x = rep(max(to_plot$id), 5), y = line_vals, label = line_vals, color = "grey", size = 3, angle = 0, fontface="bold", hjust=1) +		
		ylim(-0.1, 1) +
		scale_fill_viridis(discrete=TRUE) +	
		scale_color_manual(name = "Type", values = col_palette$color_type) + 
		scale_size_area(
			limits = range(to_plot$n), 
			max_size = 15,
			breaks = seq(0, max(to_plot$n), 10000),
			labels = seq(0, max(to_plot$n), 10000),
			guide  = legendry::guide_circles(vjust = 0.5, hjust = 0, text_position = "bottom")
		) +
		theme_minimal() +
		theme(
			#legend.position = "top",
			plot.background = element_rect(color = NA, fill = "grey97"),
			axis.text.y = element_blank(),
			axis.title = element_blank(),
			panel.grid = element_blank()
		) +
		labs(caption = "Data: PubMed") +
		coord_polar() 

	svglite::svglite(file_out, width = 10, height = 10)
	plot(a_plot)
	invisible(dev.off())

	return(tb = to_plot)
}





# First, ensure you have the necessary packages installed.
# If not, run these lines:
# install.packages("httr")
# install.packages("jsonlite")

library(httr)
library(jsonlite)

#' Query the PubTator 3 API for bio-concepts in publications.
#'
#' This function sends a request to the NCBI PubTator 3 API to retrieve
#' annotations (e.g., genes, diseases, chemicals) for a given list of
#' PubMed IDs (PMIDs).
#'
#' @param pmids A numeric or character vector of one or more PubMed IDs.
#' @param concepts A character vector specifying the concepts to retrieve.
#'   Common concepts include "gene", "disease", "chemical", "species",
#'   "mutation", "cellline". If NULL (the default), the API returns a
#'   standard set of annotations.
#' @param format A string specifying the output format. Can be "json",
#'   "biocxml", or "pubtator". Defaults to "json" for easy parsing in R.
#'
#' @return A list of lists, where each top-level element corresponds to a
#'   PMID and contains its text and annotations. If the API call fails,
#'   it returns NULL and prints an error message.
#'
#' @examples
#' # Get annotations for a single paper
#' pmid_single <- 25579713
#' results_single <- get_pubtator_annotations(pmid_single)
#' print(results_single)
#'
#' # Get specific concepts (genes and diseases) for multiple papers
#' pmids_multiple <- c(25579713, 25579714)
#' results_multiple <- get_pubtator_annotations(pmids_multiple, concepts = c("gene", "disease"))
#' print(results_multiple)
#'
#' # You can easily convert the results to a data frame for analysis
#' if (!is.null(results_multiple)) {
#'   annotations_df <- purrr::map_dfr(results_multiple, "passages", .id = "pmid")
#'   print(head(annotations_df))
#' }
get_pubtator_annotations <- function(pmids, concepts = NULL, format = "json") {

  # 1. Input Validation
  if (missing(pmids) || !is.vector(pmids) || length(pmids) == 0) {
    stop("Please provide a vector of at least one PMID.")
  }

  # 2. Construct the API URL
  base_url <- "https://www.ncbi.nlm.nih.gov/research/pubtator-api/publications/export/"
  
  # Collapse PMIDs into a single comma-separated string
  pmids_str <- paste(pmids, collapse = ",")
  
  # Build the full URL path
  full_url <- paste0(base_url, format)
  
  # 3. Prepare Query Parameters
  query_params <- list(pmids = pmids_str)
  
  # Add concepts to the query if they are specified
  if (!is.null(concepts)) {
    query_params$concepts <- paste(concepts, collapse = ",")
  }
  
  # 4. Make the API Call
  message("Querying PubTator 3 API for PMIDs: ", pmids_str)
  response <- tryCatch({
    GET(full_url, query = query_params)
  }, error = function(e) {
    message("An error occurred during the API request: ", e$message)
    return(NULL)
  })
  
  if (is.null(response)) return(NULL)
  
  # 5. Check for HTTP Errors
  if (http_error(response)) {
    message(
      sprintf(
        "PubTator 3 API request failed with status code %d",
        status_code(response)
      )
    )
    # Optionally print content for debugging
    # message("Response content:\n", content(response, "text", encoding = "UTF-8"))
    return(NULL)
  }
  
  # 6. Parse and Return the Content
  message("Successfully retrieved and parsed data.")
  
  # The fromJSON function from the 'jsonlite' package is excellent for this
  content_text <- content(response, "text", encoding = "UTF-8")
  
  # fromJSON will automatically parse the JSON string into R lists and data frames
  results <- fromJSON(content_text, flatten = TRUE)
  
  return(results)
}





