plot_tumour_ihc <- function(ihc, ci, precedent, highlight) {

	## --- Scaffolding ---
	# tar_load(hpa_overview_ls); ihc = hpa_overview_ls; ci = reference_targets_tb; precedent = reference_ensgids; highlight = query_ensgids

	## --- Dependencies ---
	library(dplyr)
	library(ComplexHeatmap)

	## Prepare data -----------------------------------------------------------
	ensgid_filter <- gene_selector(p = precedent, h = highlight, ci = ci)

	## --- Prepare data: Weighted mean (IHC) score ---
	to_plot <-
		ihc$pathology |>
		dplyr::filter(ensembl %in% ensgid_filter$GENEID | gene %in% ensgid_filter$SYMBOL) |>
		tidyr::pivot_longer(cols = high:not_detected, names_to = "level", values_to  = "intensity") |>
		dplyr::mutate(level = factor(level, levels = c("not_detected", "low", "medium", "high"))) |>
		dplyr::mutate(level = as.numeric(level)) |>
		dplyr::group_by(ensembl, cancer) |>
		dplyr::mutate(prop = intensity / sum(intensity)) |>
		dplyr::summarise(
			mu_w = weighted.mean(x = level, w = prop, na.rm = TRUE)
		) |>
		dplyr::rename("ENSGID" = "ensembl") |>
		dplyr::left_join(ensgid_filter, by = c("ENSGID" = "GENEID")) |>
		dplyr::ungroup() |>
		dplyr::select(!ENSGID) |>
		dplyr::filter(cancer != "lymphoma") |>
		dplyr::filter(cancer != "carcinoid") |>
		tidyr::pivot_wider(names_from = cancer, values_from = mu_w, values_fn = max)

	## Add in missing genes
	missing_genes <- 
		setdiff(
			unique(ensgid_filter$SYMBOL),
			unique(to_plot$SYMBOL)
		)
	rows_to_add <- tibble::tibble(`SYMBOL` = missing_genes)
	to_plot <-
		dplyr::bind_rows(to_plot, rows_to_add)

	## --- Extract matrix ---
	m <- 
		to_plot |>
		dplyr::ungroup() |>
		dplyr::select(!SYMBOL) |>
		#dplyr::mutate(across(contains("GTEX"), as.numeric)) |>
		as.matrix() 
	rownames(m) <- to_plot$`SYMBOL`
	m <- t(m)
	
	## --- Reorder genes ---
	m <- m[order(rowSums(m, na.rm = TRUE)), ]
	## --- Reorder tissues ---
	m <- m[, order(colSums(m, na.rm = TRUE))]

	
	## --- colours ---
	tealrose_heatmap <- as.character(paletteer::paletteer_c(palette = "grDevices::TealRose", direction = 1, n = 100))
	breaks_1 <- quantile(m, c(1:100/100), na.rm = TRUE)	
	tealrose_heatmap <- circlize::colorRamp2(breaks = breaks_1, colors = tealrose_heatmap)

	## Heatmap ----------------------------------------------------------------
	a_plt <-
		ComplexHeatmap::Heatmap(
			m, 
			col = tealrose_heatmap,			
			cluster_rows = FALSE,
			cluster_columns = FALSE,
			heatmap_legend_param = list(
				title = "Weighted mean protein abundance (IHC)",  
				direction = "horizontal"
			),
			na_col = "white",
			row_gap = unit(0.5, "mm"),
			column_gap = unit(0.5, "mm"),
			row_title = NULL,
			column_title = NULL,
			row_names_gp = gpar(fontsize = 18),
			column_names_rot = 45,
			column_names_gp = gpar(fontsize = 12, hjust = 1),
			#rect_gp = gpar(col = "white", lwd = 1),			
			show_row_dend = FALSE,
			show_column_dend = FALSE,
			show_row_names = TRUE,
			show_column_names = TRUE
		)

	return(a_plt = a_plt)


}

