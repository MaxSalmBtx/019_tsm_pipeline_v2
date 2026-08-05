
#' Create a Bivariate Tile Plot of HPA and GTEx Gene Expression
#'
#' @description
#' This function generates a specialized tile plot (heatmap) to visualize and compare
#' gene expression levels from two different sources: the Human Protein Atlas (HPA)
#' and the Genotype-Tissue Expression (GTEx) project. It uses a bivariate color
#' scale to represent the expression level from each source simultaneously within a
#' single tile.
#'
#' @details
#' The function performs several key data processing and visualization steps:
#' 1.  **Data Aggregation**: It cleans and prepares the input expression data (`x`),
#'     retaining only distinct gene-tissue pairs and handling missing values.
#' 2.  **Gene Filtering**: It filters the data to include only the genes specified in
#'     the `annotation` vector.
#' 3.  **Tissue Ordering**: It orders the tissues on the x-axis. Tissues are
#'     prioritized and sorted based on their mapping in the External Beam
#'     Radiotherapy (EBRT) data (`ebrt`). Tissues not in the `ebrt` table
#'     are placed at the end.
#' 4.  **Gene Ordering**: It orders the genes on the y-axis based on a calculated
#'     **weighted mean expression score**. The score is the average GTEx nTPM,
#'     weighted by the inverse of the EBRT value for each tissue. This prioritizes
#'     genes that are highly expressed in tissues with low EBRT values.
#' 5.  **Bivariate Classification**: Using the `biscale` package, it classifies each
#'     gene-tissue pair into a 4x4 grid based on its HPA and GTEx nTPM quantile.
#' 6.  **Plot Generation**: It creates a `ggplot2` tile plot where the fill color of
#'     each tile represents its bivariate class (e.g., high HPA / low GTEx).
#' 7.  **Legend and Composition**: A custom bivariate legend is created and overlaid
#'     on the main plot using `cowplot`.
#' 8.  **Branding**: A logo is added to the final plot.
#'
#' @param x A data frame or tibble (`ntpm_tb`) containing merged and processed
#'   expression data. Must include the columns `Gene name`, `Tissue`, `nTPM.gtex`,
#'   and `nTPM.hpa`.
#' @param y A data frame of Ensembl IDs. **Note:** This parameter is included for
#'   legacy or context purposes but is not directly used in the function body.
#' @param annotation A character vector of gene symbols. The plot will be filtered
#'   to display only the genes included in this vector.
#' @param ebrt A data frame or tibble (`ebrt_tb`) that maps tissues (column `HPA`)
#'   to a numerical value (`EBRT_bicycle`), used for ordering tissues and weighting
#'   gene expression scores.
#'
#' @return A list containing two elements:
#'   \item{`plt`}{The final composite `ggplot` object, which includes the main tile
#'   plot, the bivariate legend, and a logo.}
#'   \item{`weighted_mu`}{A tibble containing all genes from the original unfiltered
#'   data, ranked by their calculated weighted mean expression score (`mu_w`).}
#'
#' @examples
#' \dontrun{
#' # Assuming you have the following data objects loaded:
#' # ntpm_tb: Merged HPA/GTEx expression data from hpa_gtex_download()
#' # ensembl_ids: A table of gene IDs
#' # gene_list_to_plot: A vector of gene symbols, e.g., c("ACE2", "TMPRSS2")
#' # ebrt_tb: A table with tissue-to-EBRT mappings
#'
#' results <- get_hpa_gtex_plt(
#'   x = ntpm_tb,
#'   y = ensembl_ids,
#'   annotation = gene_list_to_plot,
#'   ebrt = ebrt_tb
#' )
#'
#' # To display the plot
#' print(results$plt)
#'
#' # To view the ranked list of all genes by weighted expression
#' head(results$weighted_mu)
#' }
#' @export
get_hpa_gtex_plt <- function(x, y, annotation, ebrt, ci) {
	# tar_load(ntpm_tb); x = ntpm_tb; tar_load(all_ensgids); y = all_ensgids; tar_load(query_ensgids); annotation =  query_ensgids; tar_load(ebrt_tb); ebrt = ebrt_tb; ci = reference_targets_tb

	## --- Dependencies ---
	library(biscale)
	library(ggplot2)
	library(dplyr)
	library(cowplot)

	## --- Aggregate data ---
	to_plot <-
		x |>
		dplyr::select(`Gene name`, Tissue, nTPM.gtex, nTPM.hpa) |>
		dplyr::distinct(.keep_all = TRUE) |>
		dplyr::ungroup() |>
		dplyr::mutate(Tissue = as.factor(Tissue)) |>
		# dplyr::group_by(grp) |>
		#dplyr::slice_max(order_by = Level, n = 1) |>
		dplyr::ungroup() |>
		dplyr::mutate(nTPM.gtex = na_if(nTPM.gtex, -10)) |>
		dplyr::mutate(nTPM.hpa = na_if(nTPM.hpa, -10)) |>
		dplyr::mutate(xx = nTPM.gtex) |>
		dplyr::mutate(yy = nTPM.hpa) |>
		tidyr::drop_na() 		

	unfiltered <- to_plot 
	to_plot <-
		to_plot |>
		dplyr::filter(`Gene name` %in% y$SYMBOL) 

	## --- Tissue order ---
	tissues <- as.character(sort(unique(to_plot$Tissue)))
	annot <- 
		ebrt |>
		tidyr::separate_rows(HPA, sep = "\\|") |>
		dplyr::select(HPA, EBRT_bicycle) |>
		dplyr::mutate(HPA = tolower(HPA)) |>
		dplyr::arrange(EBRT_bicycle)
	idx <- match(annot$HPA, tissues)
	lvl1 <- na.omit(tissues[idx])
	lvl2 <- setdiff(tissues, lvl1)
	to_plot <- 
		to_plot |>
		dplyr::mutate(Tissue = factor(Tissue, levels = c(lvl1, lvl2)))
	
	## --- Gene order ---
	# Ranked by 1/EBRT; All unknowns get the best-case scenario
	top_ebrt <- max(annot$EBRT_bicycle, na.rm = TRUE)
	tmp <- 
		to_plot |>
		dplyr::left_join(annot, by = c("Tissue" = "HPA")) |>
		tidyr::replace_na(list(EBRT_bicycle = top_ebrt)) |>
		dplyr::mutate(w = 1/EBRT_bicycle) |>
		dplyr::filter(Tissue != "testis") |>
		dplyr::group_by(`Gene name`) |>
		dplyr::summarise(
			mu_w = weighted.mean(x = nTPM.gtex, w = w, na.rm = TRUE)
		) |>
		dplyr::arrange(desc(mu_w))
	to_plot <- 
		to_plot |>
		dplyr::mutate(`Gene name` = factor(`Gene name`, levels = tmp$`Gene name`))

	full_mu <-
		unfiltered |>
		dplyr::left_join(annot, by = c("Tissue" = "HPA")) |>
		tidyr::replace_na(list(EBRT_bicycle = top_ebrt)) |>
		dplyr::mutate(w = 1/EBRT_bicycle) |>
		dplyr::filter(Tissue != "testis") |>
		dplyr::group_by(`Gene name`) |>
		dplyr::summarise(
			mu_w = weighted.mean(x = nTPM.gtex, w = w, na.rm = TRUE),
			gini_w = acid::weighted.gini(x = nTPM.gtex, w = w)$bcwGini,
			max_e = max(x = nTPM.gtex, na.rm = TRUE)
		) |>
		dplyr::arrange(desc(mu_w))

	## --- Colours ---
	BTX_COL <- get_btx_palette()
	library(sysfonts)
	sysfonts::font_add_google("Lato", "lato")
	sysfonts::font_add_google("Open Sans", "opensans")
	showtext::showtext_auto()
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

	biclass <- 
		to_plot |>
		biscale::bi_class(
			x = xx, 
			y = yy, 
			style = "quantile", # creating equal-sized groups
			dim = 4
		)		

	## --- Convert into a single tile, and use bivariate colour palette
	# a <- ifelse(biclass$`Gene name` %in% annotation$SYMBOL, "blue", "black") # BUG
	clinical_stage <-
		ci |>
		dplyr::filter(phase %in% c("2/3", "3", "4")) |>
		dplyr::pull(SYMBOL)
	
	a_plot <- 
		biclass |>
		dplyr::filter(`Gene name` %in% c(clinical_stage, annotation$SYMBOL)) |>
		ggplot(aes(y = `Tissue`, x = `Gene name`)) +
		geom_tile(aes(fill = bi_class)) +
		bi_scale_fill(pal = "DkBlue2", dim = 4) +
		bi_scale_color(pal = "DkBlue2", dim = 4) +
		# Ensure the tiles are square
		coord_fixed() +
		# Add a clean theme and titles
		theme_minimal() +
		theme(
			legend.position = "none", 
			axis.text.x = element_text(angle = 45, hjust = 1)) +
		labs(
			x = "",
			y = "",
			caption = "Data: Human Protein Atlas"
		) +
		scale_x_discrete(
			labels = 
				c("ST14" = expression(bold(ST14)), 
				"DDR1" = expression(bold(DDR1)),
				"ITGA3" = expression(bold(ITGA3)),
				parse = TRUE)
		) +
		scale_y_discrete(
			labels = 
				c("kidney" = expression(bold(kidney)), 
				"salivary gland" = expression(bold(`salivary gland`)),
				parse=TRUE)
		) 		
		
	## --- Create the bivariate legend object ---
	lgnd <- 
		bi_legend(
			pal = "DkBlue2",
			dim = 4,
			xlab = "Inc. HPA mRNA (nTPM quartile)",
			ylab = "Inc. GTEx mRNA (nTPM quartile)",
			size = 12
		)
	## --- Combine the plot and the legend ---
	if(FALSE) {
		final_plot <- 
			ggdraw() +
			draw_plot(a_plot, 0, 0, 1, 1) +
			draw_plot(lgnd, 0.05, 0.7, 0.25, 0.25) # x, y, width, height	
	}else{
		final_plot <- a_plot
	}

	final_plot <- 
		stylehaven::add_logo(
			final_plot, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(list(plt = final_plot, weighted_mu = full_mu))
}

