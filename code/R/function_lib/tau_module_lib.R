plot_tau <- function(tau, x, ci, highlight) {

	# tar_load(tau_gene); tau = tau_gene; tar_load(reference_ensgids); x = reference_ensgids; tar_load(query_ensgids); highlight = query_ensgids; tar_load(reference_targets_tb); ci = reference_targets_tb

	library(ggplot2)
	
	to_plot <-
		tau |>
		dplyr::mutate(ensembl_id = stringr::str_remove(ensembl_id, "\\.[1-9]+")) |> 
		dplyr::rename("GENEID" = "ensembl_id") |> 
		dplyr::select(GENEID, gene_name, tau_gtex, tau_tcga_target) |>
		tidyr::drop_na(tau_gtex, tau_tcga_target) |>
		dplyr::rename("SYMBOL" = "gene_name") 

	precedented_targets <- 
		to_plot |>
		dplyr::filter(GENEID %in% x$GENEID) |>
		dplyr::rename("ENSGID" = "GENEID") |>		
		dplyr::left_join(ci[, c("SYMBOL", "phase")], by = "SYMBOL") |>
		dplyr::mutate(lbl = ifelse(phase %in% c("3", "4"), SYMBOL, "")) |>
		tidyr::drop_na()
		
	focus_grp <-
		to_plot |>
		dplyr::filter(GENEID %in% highlight$GENEID) |>
		dplyr::arrange(desc(tau_gtex)) |>
		dplyr::mutate(lbl = SYMBOL)

	## --- Colours ---
	# paletteer::palettes_d_names |>
	# dplyr::filter(length >= length(unique(focus_grp$tissue))) |>
	# dplyr::filter(type == "qualitative") |> 
	# View()

	btx_cols <- get_btx_palette()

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

	## --- Generate plot ---
	a_plt <-
		to_plot |>
		## Global landscape
		ggplot(aes(x = tau_gtex, y = tau_tcga_target)) +
		geom_density_2d(color = btx_cols$gray_in) + 
		geom_vline(xintercept = 0.85, lty = 2, btx_cols$gray_in) +
		geom_hline(yintercept = 0.85, lty = 2, btx_cols$gray_in) +
		## Precedented landmarks
		geom_point(data = precedented_targets, aes(x = tau_gtex, y = tau_tcga_target, fill = phase, col = phase), shape = 21, alpha = 0.75, size = 2.0) +
		ggrepel::geom_text_repel(data = precedented_targets, aes(label = lbl), size = 3.5, max.overlaps = Inf) +
		## Query targets
		geom_point(data = focus_grp, aes(x = tau_gtex, y = tau_tcga_target), fill = "#4527A0FF", color = "#4527A0FF", shape = 23, alpha = 0.75, size = 3.0) +
		ggrepel::geom_text_repel(data = focus_grp, aes(label = lbl), size = 3.5, max.overlaps = Inf) +
		## Aesthetics
		paletteer::scale_color_paletteer_d("ggsci::teal_material") +
		paletteer::scale_fill_paletteer_d("ggsci::teal_material") +		
		labs(title = "Tissue Specificity",
		   x = stringr::str_wrap("Healthy tissue specificity (51 tissues; Tau Index)", 80),
		   y = stringr::str_wrap("Tumour tissue specificity (38 indications; Tau Index)", 80),
		   color = "Highest Clinical Phase", 
		   fill = "Highest Clinical Phase", 
		   caption = stringr::str_wrap("Data: TCGA, TARGET, and GTEx datasets, uniformly re-processed by the Toil RNAseq Recompute Compendium, and hosted by UCSC Xena. Annotations from Human Protein Atlas. Clinical stage data from Beacon API; accessed on 01/07/2026.", 80)
		)

	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "right", 
			height = 0.025
		)

	return(a_plt)

}




