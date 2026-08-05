# opentargets_module


query_function <- function(f, y, ...){
	a_ls <- vector("list", length = length(y))
	names(a_ls) <- y
	for (i in 1:length(y)) {
		tmp <- f(y[[i]], ...)
		if (!is.null(tmp)) {
			a_ls[[i]] <- tmp
		}
	}	 
	a_ls <- Filter(Negate(is.null), a_ls)
	out <- 
		a_ls |>
		dplyr::bind_rows(.id = "GENEID")
	
	# do.call("rbind", a_ls)
} 

get_open_targets_PMC_data <- function(x) {

	## --- Load necessary libraries ---
	library(purrr)
	library(dplyr)
	library(otargen)

	## --- Scaffolding ---
	# tar_load(all_ensgids); x = all_ensgids
	queries <- 
		x |>
		dplyr::pull(GENEID) |>
		unique()	
	europePMCQuery_ls <- 
		vector("list", length = length(queries))

	## --- Create a "safe" version function ---
	safe_europePMCQuery <- 
		purrr::safely(otargen::europePMCQuery)

	## --- Apply the safe function across all queries ---
	api_results <- 
		purrr::map(
			queries, 
			~ safe_europePMCQuery(
				ensemblId = .x,
				efoId = "MONDO_0004992",
				size = 50
			))

	## --- Process the successful results ---
	europePMCQuery_ls <- 
		api_results |>
		purrr::map("result") |>
		purrr::compact() |> # remove all NULL elements
		purrr::map(~ .x |>
			dplyr::group_by(`target.id`, `disease.name`) |>
			dplyr::summarise(n = sum(resourceScore), .groups = 'drop') |>
			dplyr::arrange(desc(n))
		)

	out <- do.call("rbind", europePMCQuery_ls)
		
	return(europePMCQuery_ls)
}


get_pmc_plt <- function(pmc, highlight) {

	## --- Scaffolding ---
	# tar_load(ot_pmc_ls); pmc = ot_pmc_ls; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids	


	## --- Dependencies ---
	library(ggplot2)
	library(ComplexHeatmap)
	library(EnsDb.Hsapiens.v86)
	BTX_COL <- get_btx_palette()

	## --- Annotate Core Indications of Interest ---
	key_indication <- c("lung", "esophag", "gastric", "colo", "head", "panc", "breast", "bladder", "ovar", "prostate", "liver", "uterine", "sarcoma")	

	to_plot <-
		pmc |>
		dplyr::bind_rows() |>
		dplyr::rename("GENEID" = "target.id") |>
		dplyr::mutate(`disease.name` = tolower(`disease.name`)) |>
		dplyr::mutate(key_i = grepl(stringr::str_c(key_indication, collapse = "|"), `disease.name`)) 

	tmp <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = to_plot$GENEID, 
			keytype = "GENEID", 
			columns = c("SYMBOL", "GENEID")
		) |>
		dplyr::distinct()	
		
	to_plot <-
		to_plot |>
		dplyr::left_join(tmp, by = "GENEID") |>
		dplyr::ungroup() 
	
	## Barplot
	# a_plt <-
		# to_plot |>
		# dplyr::filter(key_i) |>
		# #dplyr::filter(SYMBOL %in% c("ST14", "DDR1", "ITGA3", "MMP14", "CEACAM5", "NECTIN4")) |> # BUG!
		# dplyr::filter(SYMBOL %in% highlight$SYMBOL) |> 
		# ggplot(aes(x = `disease.name`, y = n)) +
		# geom_bar(position="dodge", stat="identity", color = BTX_COL$blue_d_out, fill = BTX_COL$blue_d_in, alpha = 0.75) +
		# facet_wrap(vars(SYMBOL), nrow = 1) +
		# coord_flip() +
		# labs(x = "", y = "Target-Indication Confidence (document score summed over indication)", 
			# caption = glue::glue("Data: OpenTargets API, {date()}"))

	## Tile plot
	a_plt <-
		to_plot |>
		dplyr::filter(key_i) |>
		#dplyr::filter(SYMBOL %in% c("ST14", "DDR1", "ITGA3", "MMP14", "CEACAM5", "NECTIN4")) |> # BUG!
		dplyr::filter(SYMBOL %in% highlight$SYMBOL) |> 
		ggplot(aes(x = `disease.name`, y = SYMBOL, fill = n)) +
		geom_tile() +
		labs(x = "", fill = "Target-Indication Confidence (document score summed over indication)", 
			caption = glue::glue("Data: OpenTargets API, {date()}"))


	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(a_plt)

}



get_open_targets_hallmarks_data <- function(x) {
	queries <- 
		x |>
		dplyr::pull(GENEID) |>
		unique()	
	# COSMIC Cancer Gene Census
	hallmarksQuery_ls <- 
		query_function(f = otargen::hallmarksQuery, y = queries)
	return(hallmarksQuery_ls)
}

get_open_targets_depmap_data <- function(x) {
	queries <- 
		x |>
		dplyr::pull(GENEID) |>
		unique()	
	# # https://platform-docs.opentargets.org/target/core-gene-essentiality
	depMapQuery_ls <- 
		query_function(f = otargen::depMapQuery, y = queries) |>
		tidyr::unnest(cols = screens)
	return(depMapQuery_ls)
}


get_open_targets_comp_data <- function(x) {
	queries <- 
		x |>
		dplyr::pull(GENEID) |>
		unique()	
	# https://platform-docs.opentargets.org/target#target-annotation-data-sources
	compGenomicsQuery_ls <- 
		query_function(f = otargen::compGenomicsQuery, y = queries)
	return(compGenomicsQuery_ls)
}

tractabilityQuery <- function(ensgId) {
	#' Retrieve tractability data for a specified gene.
	#'
	#' This function queries the Open Targets GraphQL API to retrieve tractability data
	#'
	#' @param ensgId Character: ENSEMBL ID of the target gene (e.g., ENSG00000141510).
	#'
	#' @return Returns a tibble containing data for the specified gene.
	#' @examples
	#' \dontrun{
	#' result <- tractabilityQuery(ensgId = "ENSG00000162733")
	#' }
	#' @importFrom magrittr %>%
	#' @importFrom tibble as_tibble
	#' @importFrom tidyr unnest
	#' @importFrom dplyr bind_rows
	#' @export
	#'

  if (missing(ensgId) || is.null(ensgId)) {
    stop("Please provide a value for the 'ensgId' argument.")
  }
  
  # Set up to query Open Targets API
  tryCatch({
    cli::cli_progress_step("Connecting to the Open Targets GraphQL API...", spinner = TRUE)
    con <- ghql::GraphqlClient$new("https://api.platform.opentargets.org/api/v4/graphql")
    qry <- ghql::Query$new()
    
    query <- "query ChemicalProbes($ensgId: String!) {
      target(ensemblId: $ensgId) {
        id
		  tractability {
			label
			modality
			value
		  }
      }
    }"
    
    variables <- list(
      ensgId = ensgId
    )
    
    qry$query(name = "getChemicalProbesData", x = query)
    
    cli::cli_progress_step(paste0("Downloading data for ENSEMBL ID: ", ensgId, " ..."), spinner = TRUE)
    
    # Execute the query
    output0 <- con$exec(qry$queries$getChemicalProbesData, variables)
    output1 <- jsonlite::fromJSON(output0, flatten = TRUE)
    
    if (length(output1$data$target$tractability) != 0) {
		final_output <- 
			tibble::as_tibble(output1$data$target$tractability) |>
			dplyr::bind_cols(GENEID = output1$data$target$id)
		return(final_output)
    } else {
		message("No data found for the given parameters.")
		return(NULL)
    }
    
  }, error = function(e) {
    # Handling connection timeout
    if (grepl("Timeout was reached", e$message)) {
      stop("Connection timeout reached while connecting to the Open Targets GraphQL API.")
    } else {
      stop(e) # Handle other types of errors
    }
  })
}


get_open_targets_tract_data <- function(x) {
	queries <- 
		x |>
		dplyr::pull(GENEID) |>
		unique()	
	tractabilityQuery_ls <- 
		query_function(f = tractabilityQuery, y = queries) 
	return(tractabilityQuery_ls)
}



# get_open_targets_drugs_data <- function(x) {
	# API broken
	# queries <- 
		# x |>
		# dplyr::pull(GENEID) |>
		# unique()
	# # https://platform-docs.opentargets.org/drug/clinical-precedence
	# knownDrugsGeneQuery_ls <- 
		# query_function(f = otargen::knownDrugsGeneQuery, y = queries, size = 100) 
	# return(knownDrugsGeneQuery_ls)

# }

query_function <- function(f, y, ...){
	a_ls <- vector("list", length = length(y))
	names(a_ls) <- y
	for (i in 1:length(y)) {
		tmp <- f(y[[i]], ...)
		if (!is.null(tmp)) {
			a_ls[[i]] <- tmp
		}
	}	 
	a_ls <- Filter(Negate(is.null), a_ls)
	out <- 
		a_ls |>
		dplyr::bind_rows(.id = "GENEID")
	
	# do.call("rbind", a_ls)
} 


get_known_drugs <- function(ensgid = "ENSG00000157764") {

	## --- Dependencies ---
	library(ghql)

	## --- Create a client to connect to the Open Targets GraphQL API
	cli <- GraphqlClient$new(
	  url = "https://api.platform.opentargets.org/api/v4/graphql"
	)

	## --- Define the GraphQL query
	# This query finds diseases associated with the target 
	# and then retrieves the approved drugs for those diseases.
	qry <- Query$new()
	qry$query('targetDrugs', '
	  query targetDrugs($ensemblId: String!) {
		target(ensemblId: $ensemblId) {
		  id
		  approvedSymbol
		  associatedDiseases {
			rows {
			  disease {
				id
				name
				knownDrugs {
				  uniqueDrugs
				  rows {
					approvedSymbol
					drugId
					phase
					urls {
					  niceName
					  url
					}
				  }
				}
			  }
			}
		  }
		}
	  }
	')

	# Set the variable for the query (e.g., the Ensembl ID for the BRAF gene)
	variables <- list(ensemblId = ensgid)

	# Execute the query
	results <- 
		cli$exec(qry$queries$targetDrugs, variables)

	# Pre-process the results to handle NULLs before converting to a data frame
	# This is a common step when working with complex, nested JSON from APIs
	processed_results <- 
		jsonlite::fromJSON(results, flatten = TRUE)$data$target$associatedDiseases$rows

	# Further processing to extract and print the relevant drug information
	if (!is.null(processed_results) && nrow(processed_results) > 0) {
	  # This is a simplified example; you would likely want to do more sophisticated parsing
	  # to create a tidy data frame of drugs and their associated diseases.
	  # For now, we will print the structure to show the data is there.
	  print("Successfully retrieved drug data. Here is a sample of the nested structure:")
	  str(processed_results, max.level = 3)
	} else {
	  print("No associated diseases or drug data found for the specified target.")
	}

}


oncotree_api <- function() {

	# Load the libraries
	library(httr2)
	library(dplyr)

	# Define the base URL for the OncoTree API
	base_url <- "https://oncotree.mskcc.org/api"

	# Create and perform the request for all tumor types
	req <- request(base_url) |>
	  req_url_path_append("tumorTypes") # Append the specific endpoint

	# Perform the request and store the response
	resp <- req_perform(req)

	# Check the response status and process the data
	if (resp_status(resp) == 200) {
	  # The API returns a list of records. We can use dplyr::bind_rows
	  # to efficiently convert this list into a single data frame (tibble).
	  all_tumor_types_df <- resp_body_json(resp, simplifyVector = TRUE) |>
		as_tibble()
	  
	  # Display the first few rows and the structure of the resulting data frame
	  # cat("Successfully downloaded and processed all tumor types.\n\n")
	  # cat("First 6 rows of the data frame:\n")
	  # print(head(all_tumor_types_df))
	  
	  # cat("\nData frame structure:\n")
	  # glimpse(all_tumor_types_df)
	  
	  return(all_tumor_types_df)
	  
	} else {
	  # If the request was not successful, print an error message
	  cat("Failed to retrieve data. Status code:", resp_status(resp), "\n")
	  cat("Error body:", resp_body_string(resp), "\n")
	}

}


oncotree_classifier <- function(x) {

	# Function aborted: far too fiddly, and will generate unmanageable errors

	## --- Dependencies ---
	library(dplyr)
	library(stringdist)

	## --- Create a data frame from your list ---
	indications_tb <- 
		tibble::tibble(
			indication = x
		)

	## --- Get all tumor types from OncoTree ---
	oncotree_data <- oncotree_api()

	# Perform a fuzzy join to match your list with OncoTree names
	# 1. Calculate the pairwise distance matrix between the two vectors
	# We'll use the "Optimal String Alignment" (osa) method, which counts the
	# number of edits (insertions, deletions, substitutions, transpositions).
	vector2 <- 
		oncotree_data |>
		dplyr::filter(level >= 2) |>
		dplyr::pull(mainType) |>
		unique()
	dist_matrix <- stringdist::stringdistmatrix(x, vector2, method = "osa")

	# Set row and column names for easier interpretation
	rownames(dist_matrix) <- x
	colnames(dist_matrix) <- vector2
	# 2. For each row in the matrix, find the column index with the minimum distance
	best_match_indices <- apply(dist_matrix, 1, which.min)

	# 3. Get the actual distance value for the best match
	min_distances <- apply(dist_matrix, 1, min)


	# 4. Create a results data frame to display the findings clearly
	results_df <- tibble(
	  Original_Term = x,
	  Best_Match_in_Vector2 = vector2[best_match_indices],
	  Distance = min_distances
	)	

	return(results_df)

}


plot_ot_pmc <- function(pmc, ci, precedent, highlight) {

	# tar_load(ot_pmc_ls); pmc = ot_pmc_ls; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids

	## Prepare data -----------------------------------------------------------
	ensgid_filter <- gene_selector(p = precedent, h = highlight, ci = ci)

	# Annotate Core Indications of Interest
	key_indication <- c("lung", "esophag", "gastric", "colo", "head", "panc", "breast", "bladder", "ovar", "prostate", "liver", "uterine", "sarcoma")	

	## --- Dependencies ---
	library(ggplot2)
	library(ComplexHeatmap)
	library(EnsDb.Hsapiens.v86)
	BTX_COL <- get_btx_palette()

	to_plot <-
		pmc |>
		dplyr::bind_rows() |>
		dplyr::rename("GENEID" = "target.id") |>
		dplyr::mutate(`disease.name` = tolower(`disease.name`)) |>
		dplyr::filter(grepl(stringr::str_c(key_indication, collapse = "|"), `disease.name`)) 

	tmp <- 
		ensembldb::select(
			EnsDb.Hsapiens.v86, 
			keys = to_plot$GENEID, 
			keytype = "GENEID", 
			columns = c("SYMBOL", "GENEID")
		) |>
		dplyr::distinct()	
		
	to_plot <-
		to_plot |>
		dplyr::left_join(tmp, by = "GENEID") |>
		dplyr::filter(SYMBOL %in% ensgid_filter$SYMBOL) |> 
		dplyr::ungroup() |>
		dplyr::select(!GENEID) |>
		tidyr::pivot_wider(names_from = SYMBOL, values_from = n)
		
	## --- Extract matrix ---
	m <- 
		to_plot |>
		dplyr::ungroup() |>
		dplyr::select(-`disease.name`) |>
		as.matrix()
	rownames(m) <- to_plot$`disease.name`
	m[is.na(m)] <- 0
	# Reorder matrix (ranking)
	m <- m[, order(colSums(m))]

	# Remove empty rows (diseases)
	m <- m[rowSums(m) > 0, ]

	# Transform
	m <- log(m + 0.0001)

	## Top target annotation
	lbl_idx <- which(colnames(m) %in% highlight$SYMBOL)
	top_ha <- 
		ComplexHeatmap::HeatmapAnnotation(
			lbls = anno_mark(
				at = lbl_idx, 
				labels = colnames(m)[lbl_idx],
				labels_gp = gpar(fontsize = 18, hjust = 1),
				labels_rot = 45
				)
		)
		
	# Select targets to label (avoid overplotting)
	idx <- colnames(m) %in% highlight$SYMBOL
	colnames(m)[idx] <- ""

	heatmap_cols <- as.character(paletteer::paletteer_d("MetBrewer::Hokusai3"))
	breaks <- seq(0, round(max(m)), length.out = length(heatmap_cols))

	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = circlize::colorRamp2(breaks = breaks, colors = heatmap_cols),
			#row_km = 6, # Cluster rows into 6 groups and add space between them
			#column_km = 6, 		
			cluster_columns = FALSE, 
			heatmap_legend_param = list(
				title = "Target-Indication Confidence (document score summed over indication, natural log scale)",  
				direction = "horizontal"
			),
			na_col = "white",
			top_annotation = top_ha, 
			#bottom_annotation = column_ha, 
			row_gap = unit(1, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 18),
			column_names_rot = 45,
			column_names_gp = gpar(fontsize = 12, hjust = 1),
			rect_gp = gpar(col = "white", lwd = 1),			
			show_row_dend = FALSE,
			show_column_dend = FALSE,
			show_row_names = TRUE,
			show_column_names = TRUE
		)

	# Split into two plots for readability
	# idx <- rev(order(rowSums(m)))[1:20]
	# plt_a <- a_plt[idx, ]
	# idx <- rev(order(rowSums(m)))[21:nrow(m)]	
	# plt_b <- a_plt[idx, ]

	return(list(plt_a = a_plt))
}


plot_ot_tract <- function(x, ci, precedent, highlight) {

	## --- Scaffolding ---
	# tar_load(ot_tract_ls); x = ot_tract_ls; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids

	## --- Dependencies ---
	library(ggplot2)
	library(ComplexHeatmap)


	## Prepare data -----------------------------------------------------------
	ensgid_filter <- 
		gene_selector(p = precedent, h = highlight, ci = ci) |>
		dplyr::distinct()
	
	## --- Colours ---
	BTX_COL <- get_btx_palette()
	cols <- 
		c(
			"antibody" = BTX_COL$blue_d_out,
			"other" = BTX_COL$green_out,
			"protac" = BTX_COL$blue_l_out,
			"small molecule" = BTX_COL$purple_out
		)

	## --- Extract Matrix ---
	to_plot <-
		x |>
		dplyr::mutate(val = stringr::str_c(modality, label, sep = "|")) |>
		dplyr::left_join(ensgid_filter, by = "GENEID") |>
		dplyr::select(SYMBOL, val, value) |>
		tidyr::drop_na(SYMBOL) |>
		# dplyr::mutate(
			# modality = dplyr::case_match(
			  # modality,
			  # "AB" ~ "antibody",
			  # "PR" ~ "protac",
			  # "SM" ~ "small molecule",
			  # "OC" ~ "other",
			  # .default = modality
			# ),
			# .keep = "all"
		# ) |>			
		tidyr::pivot_wider(names_from = val, values_from = value) 
		
	m <- 
		to_plot |>
		dplyr::ungroup() |>
		dplyr::select(-`SYMBOL`) |>
		as.matrix()
	rownames(m) <- to_plot$SYMBOL
	m[is.na(m)] <- 0
	m <- t(m)
	# Reorder matrix (ranking)
	m <- m[, order(colSums(m))]

	## --- Heatmap (split by modality) ---
	## Top target annotation
	lbl_idx <- which(colnames(m) %in% highlight$SYMBOL)
	top_ha <- 
		ComplexHeatmap::HeatmapAnnotation(
			lbls = anno_mark(
				at = lbl_idx, 
				labels = colnames(m)[lbl_idx],
				labels_gp = gpar(fontsize = 18, hjust = 1),
				labels_rot = 45
				)
		)
	# Select targets to label (avoid overplotting)
	idx <- colnames(m) %in% highlight$SYMBOL
	colnames(m)[idx] <- ""
		
	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = circlize::colorRamp2(breaks = c(0, 1), colors = c(BTX_COL$gray_in, BTX_COL$blue_d_out)),	
			cluster_columns = TRUE, 
			cluster_row_slices = TRUE, 
			row_split = gsub("\\|.*", "", rownames(m)), 
			heatmap_legend_param = list(
				title = "TODO",  
				direction = "horizontal"
			),
			na_col = "white",
			top_annotation = top_ha, 
			#bottom_annotation = column_ha, 
			row_gap = unit(1, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 18),
			column_names_rot = 45,
			column_names_gp = gpar(fontsize = 12, hjust = 1),
			rect_gp = gpar(col = "white", lwd = 1),			
			show_row_dend = FALSE,
			show_column_dend = FALSE,
			show_row_names = TRUE,
			show_column_names = TRUE
		)	

	return(a_plt)

}


plot_ot_hall <- function(x, scna_annot, annotations) {
	# tar_load(ot_hall_ls); x = ot_hall_ls; tar_load(annotation_tb); annotations = annotation_tb; tar_load(scna_rank); scna_annot = scna_rank

	annot <- 
		annotations |>
		dplyr::filter(ind == "amplicon") |>
		dplyr::select(GENEID, SYMBOL, precedent, highlights, ind) |>
		dplyr::distinct() 

	# Aborted: only CDH1 to plot
	to_plot <-
		x |>
		dplyr::filter(type == "cancerHallmarks") |>
		dplyr::filter(geneId %in% annot$GENEID) |>
		dplyr::select(label, geneId, impact) |>
		tidyr::drop_na(label) 

	# to_plot <-
		# x |>
		# dplyr::filter(type != "cancerHallmarks") |>
		# dplyr::filter(geneId %in% annot$GENEID) |>
		# dplyr::select(label, geneId, impact) |>
		# tidyr::drop_na(label) 

}


plot_ot_depmap <- function(x, ci, precedent, highlight, use_med = TRUE){

	## --- Scaffolding ---
	# tar_load(ot_depmap_ls); x = ot_depmap_ls; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids; use_med = FALSE

	## Prepare data -----------------------------------------------------------
	ensgid_filter <- gene_selector(p = precedent, h = highlight, ci = ci)

	## --- Dependencies ---
	library(ggplot2)
	library(ComplexHeatmap)
	BTX_COL <- get_btx_palette()
	
	## --- Either plot median or proportion with selected cell lines ---
	if (use_med) {
		to_plot <- 
			x |>
			dplyr::group_by(diseaseFromSource, GENEID) |>
			dplyr::summarise(m = median(geneEffect, na.rm = TRUE)) |>
			dplyr::left_join(ensgid_filter, by = "GENEID") |>
			dplyr::filter(!grepl("leukemia|lymphoma", diseaseFromSource, ignore.case = TRUE)) |>
			tidyr::drop_na(SYMBOL) |>
			dplyr::select(!GENEID) |>
			dplyr::ungroup() |>
			tidyr::pivot_wider(names_from = SYMBOL, values_from = m) 	
		tealrose_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::TealRose", direction = -1, n = 300))
		breaks_1 <- seq(-1, 1, length.out = length(tealrose_heatmap))
		heatmap_colors <- circlize::colorRamp2(breaks = breaks_1, colors = tealrose_heatmap)
	}else{
		# For indications with >=10 samples, what is the proportion of cell lines that are strongly selected against?
		to_plot <- 
			x |>
			dplyr::mutate(strong_selected = geneEffect <= -1) |>
			dplyr::group_by(diseaseFromSource, GENEID) |>
			dplyr::summarise(
				a = sum(strong_selected, na.rm = TRUE), 
				b = n(),
				m = a/b) |>
			dplyr::left_join(ensgid_filter, by = "GENEID") |>
			dplyr::filter(!grepl("leukemia|lymphoma", diseaseFromSource, ignore.case = TRUE)) |>
			dplyr::filter(b >= 10) |>
			dplyr::mutate(m = ifelse(m == 0, NA, m)) |>
			tidyr::drop_na(SYMBOL) |>
			dplyr::select(!GENEID) |>
			dplyr::select(!a) |>
			dplyr::select(!b) |>
			dplyr::ungroup() 
			
		tealrose_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::Inferno", direction = 1, n = 100))
		breaks_1 <- quantile(to_plot$m, c(1:100/100), na.rm = TRUE)	
		heatmap_colors <- circlize::colorRamp2(breaks = breaks_1, colors = tealrose_heatmap)

		to_plot <- 
			to_plot |>
			tidyr::pivot_wider(names_from = SYMBOL, values_from = m) 

	}

	# Extract matrix
	m <- 
		to_plot |>
		dplyr::ungroup() |>
		dplyr::select(-`diseaseFromSource`) |>
		as.matrix()
	rownames(m) <- to_plot$diseaseFromSource

	# Reorder matrix (ranking)
	m <- m[, order(colSums(m, na.rm = TRUE))]
	
	## --- Top target annotation ---
	lbl_idx <- which(colnames(m) %in% highlight$SYMBOL)
	top_ha <- 
		ComplexHeatmap::HeatmapAnnotation(
			lbls = anno_mark(
				at = lbl_idx, 
				labels = colnames(m)[lbl_idx],
				labels_gp = gpar(fontsize = 18, hjust = 1),
				labels_rot = 45
				)
		)
	# Select targets to label (avoid overplotting)
	idx <- colnames(m) %in% highlight$SYMBOL
	colnames(m)[idx] <- ""

	# splt <- colMeans(m, na.rm = TRUE) > -0.5

	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = heatmap_colors,
			cluster_columns = FALSE, 
			# column_split = splt,
			cluster_rows = TRUE, 
			heatmap_legend_param = list(
				title = "Gene Effect(Chronos score)",  
				direction = "horizontal"
			),
			na_col = "white",
			top_annotation = top_ha, 
			row_gap = unit(1, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 12),
			column_names_rot = 45,
			column_names_gp = gpar(fontsize = 8, hjust = 1),
			#rect_gp = gpar(col = "white", lwd = 0.1),			
			show_row_dend = TRUE,
			show_column_dend = FALSE,
			show_row_names = TRUE,
			show_column_names = TRUE
		)


	return(a_plt)


}



