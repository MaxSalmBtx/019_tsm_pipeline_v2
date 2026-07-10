
get_hpa_overview <- function() {
	library(HPAanalyze) # devtools version
	# Retrieve all genes/data available in HPA
	histology_tb <- 
		HPAanalyze::hpaDownload(downloadList = 'histology')
	return(histology_tb)
}


plot_normal_ihc <- function(ihc, ebrt, tau, ci, precedent, highlight) {

	## --- Scaffolding ---
	# tar_load(normal_ihc_data); ihc = normal_ihc_data; tar_load(ebrt_tb); ebrt = ebrt_tb; tar_load(tau_gene); tau = tau_gene; tar_load(reference_targets_tb); ci = reference_targets_tb; tar_load(reference_ensgids); precedent = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids
	
	## --- Dependencies ---
	library(ggplot2)
	library(ComplexHeatmap)

	## --- Merge requests ---
	ensgid_filter <- gene_selector(p = precedent, h = highlight, ci = ci)
		
	## --- Filter to genes of interest
	tmp_ihc <-
		ihc |>
			dplyr::filter(`Gene` %in% ensgid_filter$GENEID | `Gene name` %in% ensgid_filter$SYMBOL) |>
			dplyr::filter(Tissue != "N/A") |>
			#dplyr::mutate(Tissue = tolower(Tissue)) |>
			dplyr::mutate(Level = factor(Level, levels = c("Not detected", "Low", "Medium", "High"))) |>
			dplyr::group_by(`Gene name`, Level) |> 
			dplyr::count(`Tissue`) |> 
			dplyr::select(-n) |>
			dplyr::ungroup() |>
			dplyr::group_by(`Gene name`, `Tissue`) |>
			dplyr::slice_max(n = 1, order_by = Level) |>
			dplyr::mutate(Level = as.numeric(Level)) |>
			tidyr::pivot_wider(names_from = Tissue, values_from = Level)	
	
	## Add in missing genes
	missing_genes <- 
		ensgid_filter$SYMBOL[!ensgid_filter$SYMBOL %in% tmp_ihc$`Gene name`]
	rows_to_add <- tibble::tibble(`Gene name` = missing_genes)
	tmp_ihc <-
		dplyr::bind_rows(tmp_ihc, rows_to_add)
	
	## Extract matrix ---------------------------------------------------------
	m <- 
		tmp_ihc |>
		dplyr::ungroup() |>
		dplyr::select(-`Gene name`) |>
		as.matrix()
	rownames(m) <- tmp_ihc$`Gene name` 
	# m <- t(m)
	# m[is.na(m)] <- 0
	# Reorder genes by total staining intensity
	m <- m[order(rowSums(m, na.rm = TRUE)), ]
	# Reorder tissues by EBRT
	wahl_data <- 
		ebrt |>
		dplyr::mutate(EBRT_bicycle = ifelse(is.na(EBRT_bicycle), EBRT_limits_gy, EBRT_bicycle)) |>
		tidyr::separate_longer_delim(HPA, delim = "|")
	idx <- match(colnames(m), wahl_data$HPA)
	EBRT_limits_gy <-  wahl_data$EBRT_bicycle[idx]
	m <- m[, order(EBRT_limits_gy)]
	
	## --- Colours ------------------------------------------------------------
	BTX_COL <- get_btx_palette()
	idx <- match(colnames(m), wahl_data$HPA)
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
	
	## --- Add row (target) annotations ---
	# Tau/mRNA rank/control?
	controls <- 
		rownames(m) %in% highlight$SYMBOL
	ravenclaw <- 
		as.character(paletteer::paletteer_c(palette = "harrypotter::ravenclaw2", direction = -1, n = 300))		
	breaks <- seq(0, round(1), length.out = length(ravenclaw))
	ravenclaw <- circlize::colorRamp2(breaks = breaks, colors = ravenclaw)		
	tau_mrna <- tau$tau_gtex[match(rownames(m), tau$gene_name)]
	row_ha <- 	
		ComplexHeatmap::rowAnnotation(
				controls = controls, 
				tau_mrna = tau_mrna,
				annotation_legend_param = 
					list(
						controls = list(title = "Target category", direction = "horizontal", nrow = 2),
						tau_mrna = list(title = "Tau", direction = "horizontal", nrow = 2)
					),					
				col = list(
					controls = c("TRUE" = BTX_COL$blue_d_out, "FALSE" = BTX_COL$gray_in),
					tau_mrna = ravenclaw
					)
			)

	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = circlize::colorRamp2(c(0, 3, 5), c("#009593FF", "#EEE8C8FF", "#D35C79FF")),
			cluster_columns = FALSE, 
			cluster_rows = FALSE, 
			
			name = "Confidence",
			heatmap_legend_param = list(
				title = "IHC level", at = c(0:4), 
				labels = c("NA", "ND", "L", "M", "H"), 
				direction = "horizontal"
			),
			na_col = "white",
			bottom_annotation = column_ha, 
			right_annotation = row_ha,	
			cluster_row_slices = TRUE,
			row_gap = unit(5, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 12),
			column_names_rot = 45,
			# row_names_rot = 45,
			column_names_gp = gpar(fontsize = 18, hjust = 1),
			rect_gp = gpar(col = "white", lwd = 1),			
			show_row_dend = FALSE,
			show_column_dend = FALSE,
			show_row_names = TRUE,
			show_column_names = TRUE
		)

	return(a_plt)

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
