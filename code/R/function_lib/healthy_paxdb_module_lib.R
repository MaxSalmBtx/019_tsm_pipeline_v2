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
			columns = c("PROTEINID", "GENEID", "SYMBOL")
		) |>
		dplyr::distinct()
	return(output)
}


	
get_paxdb <- function(x, dc) {

	# Homo sapiens data downloaded from https://pax-db.org/download

	## --- Scaffolding ---
	# tar_load(ensembl_ids); x = ensembl_ids

	## --- Dependencies ---

	## --- Prepare data ---
	pids <- get_enspid(x$GENEID) |> tidyr::drop_na()
	fof <- 
		list.files(
			path = file.path(dc, "paxdb/9606/"),
			pattern = ".txt",
			full.names = TRUE
		)
	lambda <- function(f) {
		tmp <- 
			readr::read_tsv(f, skip = 11, col_names = TRUE, show_col_types = FALSE) |>
			dplyr::mutate(PROTEINID = gsub("9606.", "", `#string_external_id`)) |>
			dplyr::filter(PROTEINID %in% pids$PROTEINID) |>
			dplyr::select(PROTEINID, abundance)
		return(tmp)
	}
	inputs <- lapply(X = fof, FUN = lambda)
	names(inputs) <- basename(fof)

	lambda <- function(f) {
		tmp <- grep("^\\s*#", readLines(f), value=TRUE)		
		return(grep("name: H.sapiens", tmp, value = TRUE))
	}
	metadata <- lapply(X = fof, FUN = lambda)	
	metadata <- gsub("#name: H.sapiens - ", "", unlist(metadata))
	metadata <- 
		data.frame(
			src = basename(fof),
			metadata = metadata
		) |>
		tibble::as_tibble()
	
	out <- 
		inputs |>
		dplyr::bind_rows(.id = "src") |>
		dplyr::left_join(metadata, by = "src") |>
		dplyr::left_join(pids, by = "PROTEINID")
		
	return(out)
}


plot_paxdb <- function(x, ebrt, annotation) {

	## --- Scaffolding ---
	# tar_load(paxdb_tb); x = paxdb_tb; tar_load(ebrt_tb); ebrt = ebrt_tb; annotation = consort_plt$data$SYMBOL
	
	## --- Dependencies ---
	library(ggplot2)
	library(ComplexHeatmap)

	## --- Prepare data ---
	to_plot <- 
		x |>
		dplyr::filter(!grepl("Cell line", metadata)) |>
		dplyr::mutate(tissue = stringr::str_extract(metadata, "[^,]*")) |>
		dplyr::mutate(tissue = gsub(" \\(Integrated\\)", "", tissue)) |>
		dplyr::distinct() |>
		dplyr::select(tissue, SYMBOL, abundance) |>
		dplyr::group_by(tissue, SYMBOL) |>
		dplyr::summarise(abundance = median(abundance, na.rm = TRUE)) |>
		dplyr::mutate(abundance = log2(abundance)) |>
		dplyr::filter(tissue != "Milk") |>
		dplyr::filter(tissue != "Urine") |>
		dplyr::filter(tissue != "Whole organism") |>
		dplyr::filter(tissue != "Saliva") |>
		dplyr::filter(tissue != "Serum") |>
		dplyr::filter(tissue != "Earwax") |>
		dplyr::filter(tissue != "Cervical mucus") |>
		dplyr::filter(tissue != "Ascitic fluid") |>
		dplyr::filter(tissue != "Cerebrospinal fluid") |>
		dplyr::filter(tissue != "Hair follicle") |>
		dplyr::mutate(tissue = tolower(tissue)) |>
		dplyr::ungroup() |>
		tidyr::pivot_wider(names_from = tissue, values_from = abundance) |>
		dplyr::rename("salivary gland" = "saliva secreting gland") |>
		dplyr::rename("heart muscle" = "heart")
		
	## --- Extract matrix ---
	m <- 
		to_plot |>
		dplyr::ungroup() |>
		dplyr::select(!SYMBOL) |>
		as.matrix()
	rownames(m) <- to_plot$`SYMBOL`

	## --- Reorder matrix (ranking) ---
	m <- m[order(rowSums(m, na.rm = TRUE)), ]
	# Reorder tissues by EBRT
	wahl_data <- 
		ebrt |>
		dplyr::mutate(EBRT_bicycle = ifelse(is.na(EBRT_bicycle), EBRT_limits_gy, EBRT_bicycle)) |>
		tidyr::separate_longer_delim(HPA, delim = "|")
	idx <- match(colnames(m), tolower(wahl_data$HPA))
	EBRT_limits_gy <-  wahl_data$EBRT_bicycle[idx]
	m <- m[, order(EBRT_limits_gy)]
	
	## --- Colours ---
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

	## --- Heatmap ---
	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = tealrose_heatmap,			
			cluster_columns = FALSE, 
			cluster_rows = FALSE,
			row_split = rownames(m) %in% annotation,			
			heatmap_legend_param = list(
				title = "Median protein abundance (log2 parts per million)",  
				direction = "horizontal"
			),
			na_col = "white",
			bottom_annotation = column_ha,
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

