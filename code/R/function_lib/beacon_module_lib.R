
#' Retrieve Data from the Beacon API
#'
#' This function connects to a specified Beacon API endpoint, retrieves all records
#' by handling pagination, and returns the data as a single tibble.
#'
#' @param api The specific API to query (e.g., "benchmarking-pipeline").
#'        See documentation for available options.
#' @param entity_type The type of entity to retrieve (e.g., "trials", "drugs").
#'        See documentation for available options.
#' @param environment The API environment, either "sandbox" or "production".
#'        Defaults to "sandbox".
#' @param page_size The number of records to retrieve per page. Maximum is 250.
#'        Defaults to 250.
#'
#' @return A tibble containing all the retrieved records.
#' @examples
#' \dontrun{
#'   api_key <- "your_api_key_here"
#'   trials_data <- get_beacon_data(
#'     api_key = api_key,
#'     api = "benchmarking-pipeline",
#'     entity_type = "trials",
#'     environment = "sandbox"
#'   )
#'   print(trials_data)
#' }
get_beacon_data <- function(api = c("benchmarking-pipeline", "competitive-landscape")[1],
                            entity_type = "drugs",
                            env = "production",
                            page_size = 250) {

	# api = "benchmarking-pipeline"; entity_type = "trials"; env = "production"; page_size = 250

	## TODO: add checkmate arguments

	## --- Dependencies ---
	library(httr)
	library(jsonlite)
	library(dplyr)	

	## --- Securely retrieve the API key from the environment variable ---
	api_key <- Sys.getenv("BEACON_API_KEY")
	if (api_key == "") {
		stop(
		"Beacon API key not found.\n",
		"Please add BEACON_API_KEY=\"your_key_here\" to your .Renviron file.\n",
		"You can open this file by running usethis::edit_r_environ() and then restarting R."
		)
	}

	## --- Set up API environments and construct the base URL ---
	env_urls <- 
		list(
			sandbox = "https://api.sandbox.beacon-intelligence.io",
			production = "https://api.beacon-intelligence.io"
		)
	base_url <- env_urls[[tolower(env)]]
	if (is.null(base_url)) {
		stop("Invalid environment specified. Choose 'sandbox' or 'production'.")
	}
	# The API version is hardcoded to "v2" as in the Python example
	full_url <- paste(base_url, api, "v2", entity_type, sep = "/")

	## --- Initialize variables for pagination ---
	page_index <- 0
	all_results <- list()

	cat("Starting data retrieval from:", full_url, "\n")

	## --- Loop through pages until no more data is returned ---
	while (TRUE) {
		cat("Fetching page:", page_index, "\n")
		# Make the GET request with query parameters and the API key header
		response <- 
			GET(
				url = full_url,
				query = list(pageSize = page_size, pageIndex = page_index),
				add_headers("Ocp-Apim-Subscription-Key" = api_key),
				accept_json()
			)

		# Check for a successful response
		if (http_status(response)$category != "Success") {
			stop("API request failed with status: ", status_code(response))
		}

		# Parse the JSON content
		content_text <- content(response, "text", encoding = "UTF-8")
    
		# fromJSON will return an empty list or data frame if the JSON array is empty
		page_data <- fromJSON(content_text, flatten = TRUE)

		# Exit the loop if the page returned no data
		if (length(page_data) == 0 || nrow(page_data) == 0) {
		  cat("No more data found. Concluding retrieval.\n")
		  break
		}

		# Add the data from the current page to our list
		all_results[[page_index + 1]] <- page_data

		# Increment the page index for the next iteration
		page_index <- page_index + 1
	}

	## --- Combine all pages into a single tibble and return ---
	if (length(all_results) > 0) {
		# bind_rows intelligently combines the list of data frames
		final_data <- dplyr::bind_rows(all_results)
		cat("Successfully retrieved", nrow(final_data), "records.\n")
		return(final_data)
	} else {
		cat("No records were retrieved.\n")
		# Return an empty tibble if no data was found at all
		return(tibble())
	}
}

	
reverselog_trans <- function(base = exp(1)) {
	library("scales")
	trans <- function(x) -log(x, base)
	inv <- function(x) base^(-x)
	trans_new(paste0("reverselog-", format(base)), trans, inv, 
			  log_breaks(base = base), 
			  domain = c(1e-100, Inf))
}


extract_targets <- function(x, y, z) {

	# tar_load(beacon_api); x = beacon_api; tar_load(beacon_trials_api); y = beacon_trials_api; tar_load(ensembl_ids); z = ensembl_ids

	library(dplyr)
	library(tidyr)
	library(ggplot2)
	
	## TODO: cluster modalities by payload/MoA
	# Prompt: You are a biotech executive, compiling a table for a business development audience, focusing on competitive intelligence. I will give you a list of Therapeutic classes. Please annotate these by theme, payload and mechanism-of-action. Please generate a CSV table I can download. Here is the input list
	# x |> 
	# dplyr::select(targets) |>
	# tidyr::unnest(targets) |>
	# dplyr::distinct() |>
	# dplyr::pull(target.name) |>
	# writeLines("tmp.txt")
	
	modality_dict <- 
		readr::read_csv("../../input/beacon_modality_names.csv") # TODO: Manual review needed!
	
	## --- Offline data dictionary ---
	## TODO: dealing with target synonyms programatically (or with Gemini)
	## Generated by Gemini: You are a computational biologist seeking to annotate a list of proten target names (attached) with their HGNC symbols. Please output a clean TSV, with the original input included in the first column, and the HGNC symbols (wherever possible) in the second column. Please ensure the HGNC symbol is valid and check your output.
	# x |> 
	# dplyr::select(therapeuticClasses) |>
	# tidyr::unnest(therapeuticClasses) |>
	# dplyr::distinct() |>
	# dplyr::pull(name) |>
	# writeLines("tmp.txt")
	
	lookup <- 
		readr::read_csv("../../input/beacon_target_names.csv") |>
		dplyr::rename("beacon_id" = "Original Input") |>
		dplyr::rename("SYMBOL" = "HGNC Symbol") # Loads missing... running into character limits in prompts. TODO: direct calls in chunks via ellmer.
	
	## --- Add target filter ---
	target_filter <- c("NECTIN4", "PSMA", unique(z$SYMBOL))
	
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
		dplyr::left_join(lookup, by = c("target.name" = "beacon_id")) |>
		dplyr::left_join(modality_dict, by = c("name" = "Therapeutic class")) |>
		dplyr::filter(SYMBOL %in% target_filter | target.name %in% target_filter) |>
		dplyr::mutate(active = !grepl("Not Active", statuses_name)) |>
		dplyr::mutate(start_date = as.Date(firstReferenced)) |>
		dplyr::mutate(time_diff = as.numeric(difftime(lubridate::today(), start_date, units = "weeks"))) |>
		dplyr::mutate(time_diff = ifelse(time_diff <= 0, 0.01, time_diff)) |> 
		dplyr::mutate(phase = factor(highestPhaseOfDevelopment.name, level = c("U (Unknown)", "Preclinical", "Early Phase I", "1", "1/2", "2", "2/3", "3", "4"))) |>
		dplyr::mutate(drug_class = ifelse(grepl("Vaccine", name), "Vaccine", name)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Antibody", name), "Antibody", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Drug Conjugate", name), "Drug conjugate", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("CAR|Cells|CTLs|Cell Therapy|Monocytes|cells", name), "Cell therapy", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Radio", name), "Radioligand", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Oligo|RNAi|shRNA|siRNA|gRNA", name), "Oligonucleotide", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Fusion|Recombinant", name), "Recombinant Protein", drug_class)) |>
		dplyr::mutate(lbl = ifelse(primaryName %in% c("Zelenectide pevedotin", "Enfortumab vedotin"), primaryName, "")) |>
		dplyr::mutate(target.name = forcats::fct_infreq(target.name)) |>
		dplyr::arrange(target.name)  		
		
	# sort(unique(drugs$drug_class))
	
	
	## --- Trial density ---		
	trials <- 
		y[, 
		c(
			"startDate", 
			"phases",
			"estimatedEnrollment" ,             
			"drugs"             
		)] |>
		tidyr::unnest(drugs, keep_empty = TRUE) |>
		tidyr::unnest(targets, keep_empty = TRUE, names_sep = "_") |>
		tidyr::unnest(phases, keep_empty = TRUE, names_sep = "_") |>
		tidyr::unnest(targets_target.synonyms, keep_empty = TRUE, names_sep = "_") |>
		dplyr::left_join(lookup, by = c("targets_target.name" = "beacon_id")) |>
		dplyr::filter(SYMBOL %in% target_filter | targets_target.name %in% target_filter) |>
		tidyr::unnest(therapeuticClasses, keep_empty = TRUE, names_sep = "_") |>
		dplyr::mutate(start_date = as.Date(startDate)) |>
		dplyr::mutate(time_diff = as.numeric(difftime(lubridate::today(), start_date, units = "weeks"))) |>
		dplyr::mutate(time_diff = ifelse(time_diff <= 0, 0.01, time_diff)) |>
		dplyr::mutate(phase = factor(phases_name, level = c("U (Unknown)", "Early Phase I", "1", "1/2", "2", "2/3", "3", "4"))) |>
		dplyr::mutate(drug_class = ifelse(grepl("Vaccine", therapeuticClasses_name), "Vaccine", therapeuticClasses_name)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Antibody", therapeuticClasses_name), "Antibody", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Drug Conjugate", therapeuticClasses_name), "Drug conjugate", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("CAR|Cells|CTLs", therapeuticClasses_name), "Cell therapy", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Radio", therapeuticClasses_name), "Radioligand", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Oligo|RNAi|shRNA|siRNA|gRNA", therapeuticClasses_name), "Oligonucleotide", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Fusion|Recombinant", therapeuticClasses_name), "Recombinant Protein", drug_class)) |>
		dplyr::mutate(lbl = ifelse(primaryName == "Enfortumab vedotin", "EV", ""))

	## --- Colours ---
	# paletteer::palettes_d_names |>
	# dplyr::filter(length == length(unique(drugs$Payload))) |>
	# dplyr::filter(type == "qualitative") |> 
	# View()

	## --- Plots (move later) ---	
	library(sysfonts)
	sysfonts::font_add_google("Lato", "lato")
	sysfonts::font_add_google("Open Sans", "opensans")
	showtext::showtext_auto()
	library(ggplot2)
	old_theme <- 
	  ggplot2::theme_set(ggplot2::theme_minimal()) +
	  ggplot2::theme_update(
		# legend.title = element_blank(),
		# legend.justification = c(0, 1), 
		# legend.position = c(.1, 1.075),
		legend.background = element_blank(),
		axis.title= element_text(family = "opensans", size = 10),
		plot.title = element_text(family = "lato", size = 20, margin = margin(b = 10)),
		plot.subtitle = element_text(family = "opensans", size = 10, color = "darkslategrey", margin = margin(b = 25)),
		plot.caption = element_text(family = "opensans", size = 8, margin = margin(t = 10), color = "grey70", hjust = 0)
	  )
	cancer_studies_plt2 <- 
		trials |>
		dplyr::select(startDate, phase, primaryName, targets_target.name, drug_class, lbl) |>
		dplyr::filter(drug_class != "Biological Therapy") |>
		dplyr::distinct(.keep_all = TRUE) |> 
		dplyr::group_by(startDate, phase, primaryName, targets_target.name) |>
		dplyr::slice_head(n = 1) |>
		tidyr::drop_na() |>
		ggplot(aes(x = as.Date(startDate), y = targets_target.name)) +
		geom_line(aes(group = targets_target.name), alpha = .3) +
		geom_point(aes(color = drug_class, fill = drug_class, size = phase, alpha = phase), shape = 3) +
		ggrepel::geom_text_repel(aes(label = lbl), size = 3.5, max.overlaps = Inf,  xlim = c(-Inf, Inf), ylim = c(-Inf, Inf)) +
		scale_x_date(date_labels = "%Y") |>
		theme(
			plot.background = element_rect(color = NA, fill = "grey97")
		) + 			  
		paletteer::scale_color_paletteer_d("MetBrewer::Renoir") +
		paletteer::scale_fill_paletteer_d("MetBrewer::Renoir") +
		guides(
			fill = guide_legend(
			  title = "Modality",
			  theme = theme(legend.title = element_text(hjust = 0))
			),
			colour = guide_legend(
			  title = "Modality",
			  theme = theme(legend.title = element_text(hjust = 0))
			),
			alpha = guide_legend(
			  title = "Phase",
			  theme = theme(legend.title = element_text(hjust = 0))
			),	
			size = guide_legend(
			  title = "Phase",
			  theme = theme(legend.title = element_text(hjust = 0))
			)			
		) +
		labs(x = "Clinical Trial (Start Date)", y = "", 
			caption = glue::glue("Data: Beacon API, {date()}"))
	cancer_studies_plt2 <- 
		stylehaven::add_logo(
			cancer_studies_plt2, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	## --- Pre-clinical plot ---
	preclinical_plt <- 
		drugs |>
		dplyr::filter(active) |>
		dplyr::select(start_date, phase, primaryName, target.name, drug_class, lbl) |>
		dplyr::filter(drug_class != "Biological Therapy") |>
		dplyr::distinct(.keep_all = TRUE) |> 
		# dplyr::group_by(start_date, highestPhaseOfDevelopment.name, primaryName, target.name) |>
		# dplyr::slice_head(n = 1) |>
		tidyr::drop_na() |> 
		dplyr::mutate(pre_clinical = ifelse(phase %in% c("Preclinical", "U (Unknown)"), "yes", "no")) |>
		ggplot(aes(x = start_date, y = target.name)) +
		geom_line(aes(group = target.name), alpha = .3) +
		geom_point(aes(color = drug_class, color = drug_class, fill = drug_class, shape = pre_clinical), size = 3, alpha = 0.75) +
		ggrepel::geom_text_repel(aes(label = lbl), size = 3.5, max.overlaps = Inf,  xlim = c(-Inf, Inf), ylim = c(-Inf, Inf)) +
		scale_x_date(date_labels = "%Y") |>
		scale_shape_manual(
			values = c(
			  "yes" = 24,   
			  "no" = 3
			)
		) +
		theme(
			plot.background = element_rect(color = NA, fill = "grey97")
		) + 			  
		paletteer::scale_color_paletteer_d("khroma::discreterainbow", direction = -1) +
		paletteer::scale_fill_paletteer_d("khroma::discreterainbow", direction = -1) +
		guides(
			fill = guide_legend(
			  title = "Modality",
			  theme = theme(legend.title = element_text(hjust = 0))
			),
			colour = guide_legend(
			  title = "Modality",
			  theme = theme(legend.title = element_text(hjust = 0))
			),
			shape = guide_legend(
			  title = "Is asset pre-clinical?",
			  theme = theme(legend.title = element_text(hjust = 0))
			)			
		) +
		labs(x = "First disclosure of asset (Date)", y = "", 
			caption = glue::glue("Data: Beacon API, {date()}"))
	preclinical_plt <- 
		stylehaven::add_logo(
			preclinical_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(list(trials = trials, drugs = drugs, plt = cancer_studies_plt2, plt_b = preclinical_plt))
}

extract_portfolio <- function(x, y, z = c("NECTIN4", "CEACAM5", "MMP14", "EPHA2", "DDR1", "ITGA3","ST14", "EFNA4", "EPHB3", "CDCP1")) {

	# tar_load(beacon_api); x = beacon_api; tar_load(beacon_trials_api); y = beacon_trials_api; 

	library(dplyr)
	library(tidyr)
	library(ggplot2)
	
	## TODO: cluster modalities by payload/MoA
	# Prompt: You are a biotech executive, compiling a table for a business development audience, focusing on competitive intelligence. I will give you a list of Therapeutic classes. Please annotate these by theme, payload and mechanism-of-action. Please generate a CSV table I can download. Here is the input list
	# x |> 
	# dplyr::select(targets) |>
	# tidyr::unnest(targets) |>
	# dplyr::distinct() |>
	# dplyr::pull(target.name) |>
	# writeLines("tmp.txt")
	
	modality_dict <- 
		readr::read_csv("../../input/beacon_modality_names.csv") # TODO: Manual review needed!
	
	## --- Offline data dictionary ---
	## TODO: dealing with target synonyms programatically (or with Gemini)
	## Generated by Gemini: You are a computational biologist seeking to annotate a list of proten target names (attached) with their HGNC symbols. Please output a clean TSV, with the original input included in the first column, and the HGNC symbols (wherever possible) in the second column. Please ensure the HGNC symbol is valid and check your output.
	# x |> 
	# dplyr::select(therapeuticClasses) |>
	# tidyr::unnest(therapeuticClasses) |>
	# dplyr::distinct() |>
	# dplyr::pull(name) |>
	# writeLines("tmp.txt")
	
	lookup <- 
		readr::read_csv("../../input/beacon_target_names.csv") |>
		dplyr::rename("beacon_id" = "Original Input") |>
		dplyr::rename("SYMBOL" = "HGNC Symbol") # Loads missing... running into character limits in prompts. TODO: direct calls in chunks via ellmer.
	
	## --- Add target filter ---
	target_filter <- c("Integrin α3β1", "Integrin alpha-3", "actM", z)
	
	## --- Date Drug was first referenced + furthest stage of development ---
	# TODO: add sponsor
	tmp <- 	
		x |>
			dplyr::filter(grepl("CytomX ITGA-3 Probody Drug Conjugate", primaryName))	
	
	label_drug_class <- function(a_string) {
		dict <- c("Drug conjugate", "Radioligand", "Antibody", "Cell therapy", "Vaccine", "Oligonucleotide", "Recombinant Protein")
		tmp <- 
			stringr::str_extract(
				string = a_string, 
				pattern = stringr::str_c(dict, sep = "|")
			) |> na.omit()
			
		tmp <- ifelse(length(tmp) == 0, "Other", tmp)
		
		tmp <- factor(tmp, levels = c(dict, "Other"))
		return(tmp)
	}	

			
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
			"firstReferenced",
			"currentDevelopers"
		)] |>
		tidyr::unnest(therapeuticClasses, keep_empty = TRUE) |>
		tidyr::unnest(statuses, keep_empty = TRUE, names_sep = "_") |>
		tidyr::unnest(targets, keep_empty = TRUE) |>
		tidyr::unnest(currentDevelopers, keep_empty = TRUE, names_sep = "_") |>
		dplyr::filter(currentDevelopers_type == "Corporation") |>
		dplyr::left_join(lookup, by = c("target.name" = "beacon_id")) |>
		dplyr::left_join(modality_dict, by = c("name" = "Therapeutic class")) |>
		dplyr::filter(SYMBOL %in% target_filter | target.name %in% target_filter) |>	
		tidyr::separate(col = statuses_name, into = c("clinical_activity", "clinical_stage"), sep = ">") |>
		dplyr::mutate(clinical_stage = gsub(" ", "", clinical_stage)) |>
		dplyr::mutate(clinical_activity = gsub(" ", "", clinical_activity)) |>
		tidyr::replace_na(list(clinical_stage = "Clinical")) |>
		dplyr::mutate(active = clinical_activity %in% c("Active", "Approved")) |>
		dplyr::mutate(start_date = as.Date(firstReferenced)) |>
		dplyr::mutate(time_diff = as.numeric(difftime(lubridate::today(), start_date, units = "weeks"))) |>
		dplyr::mutate(time_diff = ifelse(time_diff <= 0, 0.01, time_diff)) |> 
		dplyr::mutate(phase = factor(highestPhaseOfDevelopment.name, level = c("U (Unknown)", "Preclinical", "Early Phase I", "1", "1/2", "2", "2/3", "3", "4"))) |>
		dplyr::group_by(primaryName) |>
		dplyr::slice_max(order_by = as.numeric(phase), n = 1, with_ties = FALSE) |>
		dplyr::ungroup() |>
		dplyr::mutate(drug_class = ifelse(grepl("Vaccine", name), "Vaccine", name)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Antibody", name), "Antibody", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Drug Conjugate", name), "Drug conjugate", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("CAR|Cells|CTLs|Cell Therapy|Monocytes|cells", name), "Cell therapy", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Radio", name), "Radioligand", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Oligo|RNAi|shRNA|siRNA|gRNA", name), "Oligonucleotide", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Fusion|Recombinant", name), "Recombinant Protein", drug_class)) |>
		dplyr::rowwise() |>
		dplyr::mutate(drug_class_plt = label_drug_class(drug_class)) |>
		dplyr::mutate(lbl = ifelse(primaryName %in% c("Zelenectide pevedotin", "Enfortumab vedotin"), primaryName, "")) |>
		dplyr::ungroup() 
		
	
	## --- Add mising data ---
	drugs <-
		drugs |>
		tibble::add_row(target.name = "EPHB3", active = FALSE, .before = 1) |>
		dplyr::mutate(target.name = forcats::fct_infreq(target.name)) |>
		dplyr::arrange(target.name)  		
	
	
	## --- Trial density ---		
	trials <- 
		y[, 
		c(
			"startDate", 
			"phases",
			"estimatedEnrollment" ,             
			"drugs"             
		)] |>
		tidyr::unnest(drugs, keep_empty = TRUE) |>
		tidyr::unnest(targets, keep_empty = TRUE, names_sep = "_") |>
		tidyr::unnest(phases, keep_empty = TRUE, names_sep = "_") |>
		tidyr::unnest(targets_target.synonyms, keep_empty = TRUE, names_sep = "_") |>
		dplyr::left_join(lookup, by = c("targets_target.name" = "beacon_id")) |>
		dplyr::filter(SYMBOL %in% target_filter | targets_target.name %in% target_filter) |>
		tidyr::unnest(therapeuticClasses, keep_empty = TRUE, names_sep = "_") |>
		dplyr::mutate(start_date = as.Date(startDate)) |>
		dplyr::mutate(time_diff = as.numeric(difftime(lubridate::today(), start_date, units = "weeks"))) |>
		dplyr::mutate(time_diff = ifelse(time_diff <= 0, 0.01, time_diff)) |>
		dplyr::mutate(phase = factor(phases_name, level = c("U (Unknown)", "Early Phase I", "1", "1/2", "2", "2/3", "3", "4"))) |>
		dplyr::mutate(drug_class = ifelse(grepl("Vaccine", therapeuticClasses_name), "Vaccine", therapeuticClasses_name)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Antibody", therapeuticClasses_name), "Antibody", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Drug Conjugate", therapeuticClasses_name), "Drug conjugate", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("CAR|Cells|CTLs", therapeuticClasses_name), "Cell therapy", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Radio", therapeuticClasses_name), "Radioligand", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Oligo|RNAi|shRNA|siRNA|gRNA", therapeuticClasses_name), "Oligonucleotide", drug_class)) |>
		dplyr::mutate(drug_class = ifelse(grepl("Fusion|Recombinant", therapeuticClasses_name), "Recombinant Protein", drug_class)) |>
		dplyr::mutate(lbl = ifelse(primaryName == "Enfortumab vedotin", "EV", ""))

	## --- Colours ---
	# paletteer::palettes_d_names |>
	# dplyr::filter(length == length(unique(drugs$Payload))) |>
	# dplyr::filter(type == "qualitative") |> 
	# View()

	## --- Plots (move later) ---	
	library(sysfonts)
	sysfonts::font_add_google("Lato", "lato")
	sysfonts::font_add_google("Open Sans", "opensans")
	showtext::showtext_auto()
	library(ggplot2)
	old_theme <- 
	  ggplot2::theme_set(ggplot2::theme_minimal()) +
	  ggplot2::theme_update(
		# legend.title = element_blank(),
		# legend.justification = c(0, 1), 
		# legend.position = c(.1, 1.075),
		legend.background = element_blank(),
		axis.title= element_text(family = "opensans", size = 10),
		plot.title = element_text(family = "lato", size = 20, margin = margin(b = 10)),
		plot.subtitle = element_text(family = "opensans", size = 10, color = "darkslategrey", margin = margin(b = 25)),
		plot.caption = element_text(family = "opensans", size = 8, margin = margin(t = 10), color = "grey70", hjust = 0)
	  )
	cancer_studies_plt2 <- 
		trials |>
		dplyr::select(startDate, phase, primaryName, targets_target.name, drug_class, lbl) |>
		dplyr::filter(drug_class != "Biological Therapy") |>
		dplyr::distinct(.keep_all = TRUE) |> 
		dplyr::group_by(startDate, phase, primaryName, targets_target.name) |>
		dplyr::slice_head(n = 1) |>
		tidyr::drop_na() |>
		ggplot(aes(x = as.Date(startDate), y = targets_target.name)) +
		geom_line(aes(group = targets_target.name), alpha = .3) +
		geom_point(aes(color = drug_class, fill = drug_class, size = phase, alpha = phase), shape = 3) +
		ggrepel::geom_text_repel(aes(label = lbl), size = 3.5, max.overlaps = Inf,  xlim = c(-Inf, Inf), ylim = c(-Inf, Inf)) +
		scale_x_date(date_labels = "%Y") |>
		theme(
			plot.background = element_rect(color = NA, fill = "grey97")
		) + 			  
		paletteer::scale_color_paletteer_d("MetBrewer::Renoir") +
		paletteer::scale_fill_paletteer_d("MetBrewer::Renoir") +
		guides(
			fill = guide_legend(
			  title = "Modality",
			  theme = theme(legend.title = element_text(hjust = 0))
			),
			colour = guide_legend(
			  title = "Modality",
			  theme = theme(legend.title = element_text(hjust = 0))
			),
			alpha = guide_legend(
			  title = "Phase",
			  theme = theme(legend.title = element_text(hjust = 0))
			),	
			size = guide_legend(
			  title = "Phase",
			  theme = theme(legend.title = element_text(hjust = 0))
			)			
		) +
		labs(x = "Clinical Trial (Start Date)", y = "", 
			caption = glue::glue("Data: Beacon API, {date()}"))
	cancer_studies_plt2 <- 
		stylehaven::add_logo(
			cancer_studies_plt2, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	## --- Pre-clinical plot ---
	preclinical_plt <- 
		drugs |>
		dplyr::select(start_date, phase, primaryName, target.name, drug_class, drug_class_plt, active, lbl) |> 
		dplyr::mutate(active = ifelse(active, "Clinically Active", "Clinically Inactive")) |>
		# dplyr::filter(drug_class != "Biological Therapy") |>
		dplyr::distinct(.keep_all = TRUE) |> 
		dplyr::group_by(start_date, primaryName, target.name) |>
		dplyr::slice_max(order_by = drug_class_plt, n = 1) |>
		#tidyr::drop_na() |> 
		dplyr::mutate(pre_clinical = ifelse(phase %in% c("Preclinical", "U (Unknown)"), "yes", "no")) |> 
		ggplot(aes(x = start_date, y = target.name)) +
		geom_line(aes(group = target.name), alpha = .3) +
		geom_point(aes(color = drug_class_plt, fill = drug_class_plt, shape = pre_clinical), size = 3, alpha = 0.75) +
		ggrepel::geom_text_repel(aes(label = primaryName), size = 3.5, max.overlaps = 5,  xlim = c(-Inf, Inf), ylim = c(-Inf, Inf)) +
		scale_x_date(date_labels = "%Y") +
		scale_shape_manual(
			values = c(
			  "yes" = 3,   
			  "no" = 21
			)
		) +
		facet_wrap(vars(active), nrow = 2) +
		theme(
			plot.background = element_rect(color = NA, fill = "grey97")
		) + 			  
		paletteer::scale_color_paletteer_d("ggsci::default_nejm", direction = -1) +
		paletteer::scale_fill_paletteer_d("ggsci::default_nejm", direction = -1) +
		guides(
			fill = guide_legend(
			  title = "Modality",
			  theme = theme(legend.title = element_text(hjust = 0))
			),
			colour = guide_legend(
			  title = "Modality",
			  theme = theme(legend.title = element_text(hjust = 0))
			),
			shape = guide_legend(
			  title = "Is asset pre-clinical?",
			  theme = theme(legend.title = element_text(hjust = 0))
			)			
		) +
		labs(x = "First disclosure of asset (Date)", y = "", 
			caption = glue::glue("Data: Beacon API, {date()}"))
	preclinical_plt <- 
		stylehaven::add_logo(
			preclinical_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(list(trials = trials, drugs = drugs, plt = cancer_studies_plt2, plt_b = preclinical_plt))
}


get_modality_tb <- function(x, p) {

	# tar_load(beacon_api); x = beacon_api; tar_load(params); p = params

	# drugs |>
	# dplyr::filter(
# `Mechanism-of-Action` %in% c("Targeted Payload Delivery", "DNA Damage (Radiation)")
	# ) |>
	# dplyr::count(payloads_name) |>
	# dplyr::arrange(desc(n)) |>
	# View()
	
	payload_set <- 
		c(
			"177-Lutetium",
			"212-Lead",
			"225-Actinium",
			"MMAE",
			"MMAF",
			"Vedotin",
			"Maytansine",
			"Camptothecin Derivatives",
			"SN-38",
			"Calicheamicin",
			"DM1",
			"DM4",
			"SN-38",
			"Auristatin",
			"PNU-159682",
			"Exatecan and Analogues",
			"DXd/DX8951 (MAAA-1181a)"
		)

	modality_dict <- 
		readr::read_csv(
			file.path(
				p$data_commons, 
				"beacon/beacon_modality_names.csv"
			)) # TODO: Manual review needed!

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
		tidyr::unnest(payloads, keep_empty = TRUE, names_sep = "_") |>
		tidyr::unnest(diseaseIndications, keep_empty = TRUE, names_sep = "_") |>
		tidyr::unnest(targets, keep_empty = TRUE) |>
		dplyr::left_join(modality_dict, by = c("name" = "Therapeutic class")) |>
		dplyr::mutate(active = !grepl("Not Active", statuses_name)) |>
		dplyr::filter(payloads_name %in% payload_set) |>
		dplyr::filter(`Mechanism-of-Action` %in% c("Targeted Payload Delivery", "DNA Damage (Radiation)")) |>
		dplyr::mutate(phase = factor(highestPhaseOfDevelopment.name, level = c("U (Unknown)", "Preclinical", "Early Phase I", "1", "1/2", "2", "2/3", "3", "4"))) |>
		dplyr::filter(!grepl("Solid Tumor", diseaseIndications)) |>
		dplyr::filter(grepl("oma|tumor|tumour|cancer|metasta|NSCLC", diseaseIndications, ignore.case = TRUE))
	
	## Call to LLM to group diseaseIndications
	# This needs to be batched or you run out of tokens
	# Pain in the ... non-determinism leads to instability
	# library(ellmer)
	# 1. Retrieve the API key from the environment
	# Sys.getenv() safely reads the variable you set in .Renviron
	if (FALSE) {
		gemini_api_key <- Sys.getenv("GEMINI_API_KEY")
		# 2. Best Practice: Check if the key was found
		if (gemini_api_key == "") {
		  stop("Gemini API key not found. Please set the GEMINI_API_KEY environment variable.")
		}
		tmp <- stringr::str_c(
				na.omit(unique(drugs$diseaseIndications)), 
				collapse = "|"
			) 
		msg_prompt <- 
			glue::glue(
			"
			You are a senior computational biologist at a biotech company. You are trying to semantically cluster a large list of cancer indications by the tissue or organ of origin. The output must be structured in JSON format, with the semantic cluster as the key, and the input strings in an array. Your response MUST be a single, valid JSON object and nothing else. Do not wrap the JSON in markdown backticks. You must never alter, shorten, or hallucinate any input or output. Every disease indication in the output must match its corresponding indication exactly as provided in the input. Group items into meaningful, distinct clusters. Avoid creating too many micro-clusters (1 item each) or one giant, generic cluster. Aim for descriptive, professional cluster titles.

			The JSON object must have the following keys for a cluster:
			- semantic_cluster: a string with the semantic clusters title
			- article: an array of the input titles 

			Here is the list of cancer indications, seperated by '|': {tmp}
			"
			)
			
		response_i <- ask_gemini(a_prompt = msg_prompt)
		response_tb <- 
			response_i |> 
			# Convert the top-level list into a tibble with 'user' and 'data' columns
			tibble::enframe(name = "grp", value = "data") |>
			# Unnest the named 'data' list-column into wider columns
			tidyr::unnest_wider(data) |>
			# Unnest the 'skills' list-column into longer rows (one row per skill)
			tidyr::unnest_longer(article)	
	}else{
		## regex is the only reliable way
		# For now, just focus on core indications needed for ST14/DDR1/ITGA3 (time pressure)
		codes_met500 <-
			readr::read_csv(
				file.path(
					p$data_commons, 
					"who/cancer_abbreviations.csv"
				)) 
		the_set <- na.omit(unique(drugs$diseaseIndications))
		
		output <-	
			drugs |>
			dplyr::mutate(key = ifelse(grepl("colon|colorectal", diseaseIndications, ignore.case = TRUE), "found-Colorectal", diseaseIndications)) |>
			dplyr::mutate(key = ifelse(grepl("Non-Small Cell Lung|NSCLC", key, ignore.case = TRUE), "found-NSCLC", key)) |>
			dplyr::mutate(key = ifelse(grepl("Endometrial", key, ignore.case = TRUE), "found-Endometrial", key)) |>
			dplyr::mutate(key = ifelse(grepl("Pancreatic", key, ignore.case = TRUE), "found-Pancreatic", key)) |>
			dplyr::mutate(key = ifelse(grepl("Prostate", key, ignore.case = TRUE), "found-Prostate", key)) |>
			dplyr::mutate(key = ifelse(grepl("Cervical", key, ignore.case = TRUE), "found-Cervical", key)) |>
			dplyr::mutate(key = ifelse(grepl("Head and Neck", key, ignore.case = TRUE), "found-HNSCC", key)) |>
			dplyr::mutate(key = ifelse(grepl("Bladder|urothelial", key, ignore.case = TRUE), "found-Bladder", key)) |>
			dplyr::mutate(key = ifelse(grepl("esophag", key, ignore.case = TRUE), "found-Esophageal", key)) |>
			dplyr::filter(grepl("found-", key)) |>
			dplyr::mutate(key = gsub("found-", "", key)) 
	
		sanity_check <-
			output |>
			dplyr::count(key, diseaseIndications)
	}

	## Weight counts by clinical phase (0 for preclinical)
	test <- 
		output |>
		dplyr::filter(active) |>
		dplyr::filter(phase != "U (Unknown)") |>
		dplyr::filter(phase != "Preclinical") |>
		dplyr::select(key, primaryName, payloads_name, phase) |>
		dplyr::distinct() |>
		dplyr::mutate(phase_n = as.numeric(phase) - 2)
	
	sanity_check <-
		test |>
		dplyr::filter(key == "Prostate" & payloads_name == "177-Lutetium")
	
	## TODO: add softmax option
	out <-	
		test |>
		dplyr::group_by(key, payloads_name) |>
		dplyr::summarise(
			score = sum(as.numeric(phase_n))
		) |>
		tidyr::pivot_wider(names_from = payloads_name, values_from = score)
	return(out)
}



## --- Ask Gemini ---


ask_gemini <- function(a_prompt) {
	library(httr2)
	library(jsonlite)

	# --- 1. Setup Your Request Details ---
	api_url <- 
		paste0(
			"https://generativelanguage.googleapis.com/v1beta/models/",
			"gemini-2.5-flash",
			":generateContent"
		)
	# --- 3. Build and Send the HTTP Request ---
	# Construct the request body, telling the API to use JSON mode.
	req_body <- list(
	  contents = list(
		parts = list(
		  list(text = a_prompt)
		)
	  ),
	  generationConfig = list(
		response_mime_type = "application/json" # This is the key to enabling JSON mode
	  )
	)

	# Create and perform the request with httr2
	resp <- request(api_url) |>
	  req_url_query(key = gemini_api_key) |>
	  req_headers("Content-Type" = "application/json") |>
	  req_body_json(req_body) |>
	  req_perform()
	# The response body is already JSON, so we parse it directly
	response_body <- resp_body_json(resp)
	# The actual content is a string inside the response, so we parse it again
	out <- fromJSON(response_body$candidates[[1]]$content$parts[[1]]$text)

	return(out)

} 

