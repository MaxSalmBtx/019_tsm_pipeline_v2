plot_blood <- function(x, y, p, annotation) {

	# tar_load(blood_ms_concentration); x = blood_ms_concentration; tar_load(ensembl_ids); annotations = ensembl_ids; tar_load(param_ls); p = param_ls; annotation = c(param_ls$positive_control_radio, consort_plt$data$SYMBOL)

	library(ggplot2)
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
	  
	annot <- 
		y |>
		dplyr::select(GENEID, SYMBOL) |>
		dplyr::distinct() 

	to_plot <-
		x |>
		dplyr::left_join(annot, by = c("ENSG ID" = "GENEID")) |> 
		dplyr::filter(!is.na(`Conc [pg/L]`)) |>
		dplyr::left_join(stack(p), by = c("Gene" = "values")) 
	ticks <-
		to_plot |>
		dplyr::filter(Gene %in% annotation) 
	## BTX palette
	BTX_COL <- get_btx_palette()
	cols <-
		c(
			"amplicon" = BTX_COL$green_out,             
			"portfolio" = BTX_COL$blue_d_in,             
			"positive_control_adc" = BTX_COL$blue_d_out, 
			"positive_control_radio" = BTX_COL$blue_l_out,
			"additional_targets" = BTX_COL$pink_out 
		)

	a_plt <-
		to_plot |>
			ggplot(aes(x = `Conc [pg/L]`)) +
			geom_density(color = BTX_COL$gray_out) +
			scale_x_continuous(
				trans = scales::log10_trans(),
				breaks = scales::trans_breaks("log10", function(x) 10^x),
				labels = scales::trans_format("log10", scales::math_format(10^.x))
			) + 
			geom_point(data = ticks, aes(y = 0, x = `Conc [pg/L]`)) +
			ggrepel::geom_text_repel(data = ticks, aes(y = 0, x = `Conc [pg/L]`, label = SYMBOL), size = 3.5) +
			scale_colour_manual(values = cols) +
			theme(
				legend.position = "none",
				plot.background = element_rect(color = NA, fill = "grey97")
			) +
		labs(title = "Plasma concentration",
			x = "Plasma Concentration (pg/L)",
			y = "Density",
			caption = "Data: The Human Protein Atlas (v24.0)"
		)
	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "right", 
			height = 0.025
		)
	
	logger::log_info("Complete: plot_blood()")	

	return(a_plt)

}

plot_pea_blood <- function(x, annotation) {

	# tar_load(blood_pea_disease_de); x = blood_pea_disease_de; 

	library(ggplot2)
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
	  
	# Select significant gene-disease pairs (cancer only), amplicon genes only
	to_plot <-
		x |>
		dplyr::filter(`Gene` %in% annotation) |>
		dplyr::filter(`p-value adjusted` <= 0.05) |>
		dplyr::arrange(`p-value adjusted`) |>
		dplyr::select(-`ENSG ID`) |>
		dplyr::mutate(log10p = -log10(`p-value adjusted`)) |>
		dplyr::filter(grepl("cancer|oma", Disease, ignore.case = TRUE)) |>
		dplyr::group_by(Gene, Disease) |>
		dplyr::slice_max(n = 1, order_by = log10p) |>
		dplyr::ungroup() |>
		dplyr::arrange(desc(log10p)) |>
		dplyr::mutate(lbl = ifelse(dplyr::row_number() <= 10, Gene, "")) |>
		dplyr::select(Gene, Disease, log10p, lbl) 


	# palettes_d_names |>
	# dplyr::filter(length == length(unique(to_plot$Gene))) |> View()
		
	a_plt <-
		to_plot |>
		ggplot(aes(x = Disease, y = log10p, fill= Gene)) +
		geom_bar(position="dodge", stat="identity") +
		geom_text(data = dplyr::filter(to_plot, lbl != ""), aes(label = lbl)) +
		paletteer::scale_fill_paletteer_d(name = "Target", "ggsci::default_nejm", direction = 1) +
		theme(legend.position = "top") +
		theme(plot.background = element_rect(color = NA, fill = "grey97")) +
		theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
		labs(title = "",
		x = NULL,
		y = "Adjusted p-value (-log10(p))",
		caption = "Data: The Human Protein Atlas (v24.0)")
	a_plt <- 
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "right", 
			height = 0.025
		)
	
	return(a_plt)

}

