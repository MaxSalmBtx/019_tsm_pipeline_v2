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
	# s <- "TOPO_DOM 30..667; /note=Extracellular; /evidence=ECO:0000255; TOPO_DOM 689..836; /note=Cytoplasmic; /evidence=ECO:0000255"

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

	# tar_load(merge_tg_tb); x = merge_tg_tb

	library(UniProt.ws)
	library(UniProtExtractR)

	uniprotids <- 
		get_uniprotid(unique(x$ENSGID)) |>
		tidyr::drop_na()

	## UniProt data (all the data you could need, >250 entries)
	up <- UniProt.ws(taxId=9606)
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



#' Create a CONSORT-style Flowchart for Target Filtering
#'
#' @description
#' This function generates a flowchart object using the `flowchart` package to 
#' visualize the sequential filtering of a target list. It starts with an initial 
#' set of targets and applies a series of exclusion criteria, showing the number 
#' of targets remaining at each step. The criteria include publication status, 
#' tissue expression, and clinical trial phase.
#'
#' @param x A data frame containing the target data to be filtered. It is 
#'   expected to have specific columns like `SYMBOL`, `bcy_only`, `crick_only`, 
#'   `lin_et_al`, `pons_et_al`, `phase_highest`, `Transmembrane_count`, 
#'   `Bone marrow`, and `Kidney` which are used in the filtering logic.
#' @param bcy_only A logical flag. If `TRUE`, the flowchart will start by 
#'   isolating the "Bicycle-specific set" of targets. If `FALSE`, it will 
#'   start with the "Crick-specific set".
#' @param amplicons The amplicon prevalence filter (from downstream blocks)
#'
#' @return A `flowchart` object (`a_plot`) that is ready to be printed or 
#'   plotted. This object contains the data and structure for visualizing the 
#'   filtering cascade.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Assuming 'merge_tg_pt_tb' is your loaded dataframe
#' 
#' # Generate the flowchart for the Bicycle-specific set
#' consort_plot_bcy <- get_consort(merge_tg_pt_tb, bcy_only = TRUE)
#' print(consort_plot_bcy)
#'
#' # Generate the flowchart for the Crick-specific set
#' consort_plot_crick <- get_consort(merge_tg_pt_tb, bcy_only = FALSE)
#' plot(consort_plot_crick)
#' }
get_consort <- function(x, bcy_only = FALSE, amplicons) {
	# tar_load(merge_tg_pt_tb); x = merge_tg_pt_tb; tar_load(amplicon_filter); amplicons = amplicon_filter; bcy_only = FALSE

	## --- Dependencies ---
	library(flowchart)
	BTX_COL <- get_btx_palette()	
	
	## --- EDA ---
	# eda <- 
		# x |>
		# dplyr::select(SYMBOL, bcy_only, crick_only, bcy_crick, lin_et_al, pons_et_al, bei_et_al, vazquez_et_al, bosi_adcs, fang_adcs, kathad_adcs, li_adcs, phase_highest, globaldata, Transmembrane_count, `Bone marrow`, Kidney) |>	
		# dplyr::distinct() |>
		# dplyr::filter(!bcy_only & !bcy_crick) |>
		# dplyr::mutate(clinical_stage = !is.na(phase_highest) | globaldata) |>
		# dplyr::mutate(not_bm = is.na(`Bone marrow`) | `Bone marrow` == "Not detected") |>
		# dplyr::mutate(not_kid = is.na(`Kidney`) | `Kidney` == "Not detected") |>
		# dplyr::mutate(no_tox_risk = not_bm & not_kid) |>
		# dplyr::count(no_tox_risk)
	
	## --- Add amplicon filter ---
	x_1 <-
		x |>
		dplyr::left_join(amplicons, by = "SYMBOL")

	## --- Data filter ---
	x_2 <-
		x_1 |>
		dplyr::select(SYMBOL, bcy_only, crick_only, bcy_crick, lin_et_al, pons_et_al, bei_et_al, vazquez_et_al, bosi_adcs, fang_adcs, kathad_adcs, li_adcs, phase_highest, globaldata, Transmembrane_count, `Bone marrow`, Kidney, pass_amp) |>
		dplyr::distinct() |>
		dplyr::mutate(tm_ct = ifelse(Transmembrane_count > 1, "Multi-pass membrane", "Single-pass membrane")) |>
		dplyr::mutate(clinical_stage = !is.na(phase_highest) | globaldata) 

	# x_2 |>
		# dplyr::distinct() |>
		# dplyr::filter(!bcy_only & !bcy_crick) |>
		# skimr::skim() # check all targets are present (e.g. RHEX)

	## Bare minimum filters
	x_2 |>
		dplyr::distinct() |>
		dplyr::filter(!bcy_only & !bcy_crick) |>
		dplyr::select(SYMBOL, clinical_stage, `Bone marrow`) |>
		skimr::skim() # check all targets are present (e.g. RHEX)
	

	## --- Start CONSORT ---
	targets_fc <- 
		x_2 |>
		flowchart::as_fc(label = "BCY + Crick target set")

	if (bcy_only) {
		to_plot <- 
			targets_fc |>
			flowchart::fc_filter(
				filter = bcy_only | bcy_crick, 
				label = "Bicycle-specific set", 
				text_pattern = "{label}\n {n}",
				label_exc = "Crick-specific set",
				text_pattern_exc = "{label}\n {n}",
				show_exc = TRUE
			)	
	}else{
		to_plot <-
			targets_fc |>
			flowchart::fc_filter(
				filter = !bcy_only & !bcy_crick, 
				label = "Crick-specific set", 
				text_pattern = "{label}\n {n}",
				label_exc = "Bicycle-specific set",
				text_pattern_exc = "{label}\n {n}",
				show_exc = TRUE
			) 
	}

	a_plot <- 
		to_plot |>
			# flowchart::fc_filter(
				# filter = !lin_et_al & !pons_et_al & !bei_et_al & !vazquez_et_al, 
				# label = "Undisclosed in 4 linkage lethality papers", 
				# text_pattern = "{label}\n {n}",
				# label_exc = "Disclosed",
				# text_pattern_exc = "{label}\n {n}",				
				# show_exc = TRUE
			# ) |>		
			# flowchart::fc_filter(
				# filter = !bosi_adcs & !fang_adcs & !kathad_adcs & !li_adcs, 
				# label = "Undisclosed in 4 ADC target atlases", 
				# text_pattern = "{label}\n {n}",
				# label_exc = "Disclosed",
				# text_pattern_exc = "{label}\n {n}",				
				# show_exc = TRUE
			# ) |>
			# flowchart::fc_filter(
				# filter = pass_amp, 
				# label = "Amplicon prevalence > 20%", 
				# text_pattern = "{label}\n {n}",
				# label_exc = "Low amplicon prevalence ",
				# text_pattern_exc = "{label}\n {n}",				
				# show_exc = TRUE
			# ) |>
			flowchart::fc_filter(
				filter = is.na(`Bone marrow`) | `Bone marrow` %in% c("Not detected", "Low"), 
				label = "Undetected/Low in Bone marrow (HPA-IHC)", 
				text_pattern = "{label}\n {n}",
				label_exc = "Detected in Bone marrow (Med-High)",
				text_pattern_exc = "{label}\n {n}",				
				show_exc = TRUE
			) |>
			# flowchart::fc_filter(
				# filter = is.na(`Kidney`) | `Kidney` == "Not detected", 
				# label = "Undetected in Kidney (HPA-IHC)", 
				# text_pattern = "{label}\n {n}",
				# label_exc = "Detected in Kidney (Low-High)",
				# text_pattern_exc = "{label}\n {n}",				
				# show_exc = TRUE
			# ) |>
			flowchart::fc_filter(
				filter = !clinical_stage, 
				label = "Not in >=Ph.1 ADC/RLT trial", 
				text_pattern = "{label}\n {n}",
				label_exc = "Clinical-stage",
				text_pattern_exc = "{label}\n {n}",				
				show_exc = TRUE
			) |>			
			flowchart::fc_modify(
				~ . |>
				dplyr::mutate(
					bg_fill = ifelse(id %in% c(2, 4, 6), BTX_COL$blue_d_out, bg_fill),
					bg_fill = ifelse(id %in% c(3, 5, 7), BTX_COL$blue_d_in, bg_fill),
					bg_fill = ifelse(id %in% c(8, 10), BTX_COL$blue_l_out, bg_fill),
					bg_fill = ifelse(id %in% c(9, 11), BTX_COL$blue_l_in, bg_fill),					
					bg_fill = ifelse(id %in% c(12), BTX_COL$pink_out, bg_fill),
					bg_fill = ifelse(id %in% c(13), BTX_COL$pink_in, bg_fill),							
					text_color = ifelse(id %in% c(2, 4, 6, 8, 10, 12), "white", text_color)
				)
			) |>
			# flowchart::fc_split(
				# phase_highest,
				  # text_pattern = "Highest Phase: {label}\n {n} ({perc}%)",
			# ) |>
			flowchart::fc_split(tm_ct) 
			
		## Sanity check (without kidney filter)
		# diffdf::diffdf(a_plot$data, consort_plt$data)
		# setdiff(a_plot$data$SYMBOL, consort_plt$data$SYMBOL)
		# setdiff(consort_plt$data$SYMBOL, a_plot$data$SYMBOL)

		
	return(a_plot)
}


