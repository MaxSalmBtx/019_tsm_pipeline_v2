get_xena_cptac_pheno <- function() {

	# Warning: this appears to be using a different set of identifiers to the rest of the original data! Fixed by using cbioportal for metadata

	clinical_data <-
		UCSCXenaTools::XenaData |>
		dplyr::filter(XenaHostNames == "gdcHub") |>
		dplyr::filter(DataSubtype == "phenotype") |>  # select clinical dataset
		dplyr::filter(XenaDatasets == "CPTAC-3.clinical.tsv") |>  # select dataset
		UCSCXenaTools::XenaGenerate() |>  # generate a XenaHub object
		UCSCXenaTools::XenaQuery() |>
		UCSCXenaTools::XenaDownload()
	clinical_data <- 
		UCSCXenaTools::XenaPrepare(clinical_data) |>
		janitor::clean_names() 
	return(clinical_data)
}



get_cbioportal_cptac_pheno <- function() {

	# --- Out of date, only 53 studies
	# library(cbioportalR)
	# cbioportalR::set_cbioportal_db(db = "public")
	# cbioportalR::test_cbioportal_db()

	# cbioportalR::available_studies() |> View() # TCGA/HTAN only?
	# available_clinical_attributes(study_id = "acc_tcga") 

	# get_clinical_by_study("acc_tcga")
 
	# --- Useful for specific SYMBOL molecular queries, unclear where clinical info lives
	library(cBioPortalData) # MultiAssayExperiment objects
	library(AnVIL)
	cbio <- cBioPortal()
	
	studies <- getStudies(cbio, buildReport = TRUE) # 527 studies
	study_tb <- 
		studies |>
		dplyr::filter(grepl("cptac", studyId))

	clinical_ls <- vector("list", nrow(study_tb))
	names(clinical_ls) <- study_tb$studyId
	for(n in names(clinical_ls)) {
		clinical_ls[[n]] <- 
			cBioPortalData::clinicalData(cbio, studyId = n)	# "brca_cptac_2020" for ER+ status
	}

	return(clinical_ls)	
}








## Load SCNA data from Xena
get_xena_cptac_scna <- function(ensembl_id) {
	# tar_load(ensgid_tb); ensembl_id = ensgid_tb
	HOST <- "https://gdc.xenahubs.net"
	## Gene expression data
	dataset <- "CPTAC-3.gene-level_ascat-ngs.tsv"
	library(UCSCXenaTools)
	all_gene_identifiers <- .p_dataset_field(HOST, dataset) 
	ensembl_id_toil <-
		grep(paste(unique(ensembl_id$GENEID), collapse = "|"), all_gene_identifiers, value = TRUE)
	scna <-
		UCSCXenaTools::fetch_dense_values(
		  host = HOST,
		  dataset = dataset,
		  identifiers = ensembl_id_toil, 
		  use_probeMap = FALSE # change if using HUGO
		)
	# Transpose each fetched matrix so that samples are rows and genes are columns
	# This makes the data more commonly structured for downstream analysis.	
	scna <- t(scna) 
	# Simplify column names
	colnames(scna) <- 
		tools::file_path_sans_ext(colnames(scna))
	# Clean
	scna <- 
		scna |>
			as.data.frame() |>
			tibble::rownames_to_column(var = "sample")
	# Return fetched gene data
	return(scna)


}

## Load mRNA data from Xena
get_xena_cptac_mrna <- function(ensembl_id) {

	# tar_load(ensgid_tb); ensembl_id = ensgid_tb

	HOST <- "https://gdc.xenahubs.net"
	## Gene expression data
	dataset <- "CPTAC-3.star_tpm.tsv" 
	library(UCSCXenaTools)
	all_gene_identifiers <- .p_dataset_field(HOST, dataset) 
	ensembl_id_toil <-
		grep(paste(unique(ensembl_id$GENEID), collapse = "|"), all_gene_identifiers, value = TRUE)
	transcriptome <-
		UCSCXenaTools::fetch_dense_values(
		  host = HOST,
		  dataset = dataset,
		  identifiers = ensembl_id_toil, 
		  use_probeMap = FALSE # change if using HUGO
		)
	# Transpose each fetched matrix so that samples are rows and genes are columns
	# This makes the data more commonly structured for downstream analysis.	
	transcriptome <- t(transcriptome) 
	# Simplify column names
	colnames(transcriptome) <- 
		tools::file_path_sans_ext(colnames(transcriptome))
	# Clean
	transcriptome <- 
		transcriptome |>
			as.data.frame() |>
			tibble::rownames_to_column(var = "sample")
	# Return fetched gene expression data
	return(transcriptome)
}
## Load iBAQ (raw) from paper
get_cptac_ibaq_raw <- function(dc) {

	# Pan-cancer Proteomics Analysis to Identify Tumor-Enriched and Highly Expressed Cell Surface Antigens as Potential Targets for Cancer Therapeutics https://zenodo.org/records/7991979

	fof <- 
		list.files(
			path = file.path(dc, "cptac/CPTAC-PAN-cancer/iBAQ"),
			pattern = ".RData",
			full.names = TRUE
		)
	ibaq <- 
		miceadds::load.Rdata2(filename = fof[1]) |>
		tibble::rownames_to_column(var = "SYMBOL") |>
		tidyr::pivot_longer(!SYMBOL, names_to = "Tumor", values_to = "ibaq")

	meta <- 
		miceadds::load.Rdata2(filename = fof[2]) |>
		tibble::rownames_to_column(var = "Tumor")

	baq_tb <- 
		ibaq |>
		dplyr::left_join(meta, by = "Tumor") 
		#dplyr::filter(SYMBOL %in% ensembl_id$SYMBOL) # this ibaq column is also in the coynumber file; what differs is the metadata, that flags the normal samples
		
	return(baq_tb)

}

## Load iBAQ (copynumber) from paper
get_cptac_ibaq <- function(ensembl_id, dc) {

	# Pan-cancer Proteomics Analysis to Identify Tumor-Enriched and Highly Expressed Cell Surface Antigens as Potential Targets for Cancer Therapeutics https://zenodo.org/records/7991979

	fof <- 
		list.files(
			path = file.path(dc, "cptac/CPTAC-PAN-cancer/Copy number"),
			pattern = ".RData",
			full.names = TRUE
		)
	lambda <- function(f) {
		tmp <- 
			miceadds::load.Rdata2(filename = f) |>
			tibble::as_tibble() |>
			dplyr::rename("copy_number" = contains("ibaq_copy_number"))
		return(tmp)
	}
	baq_ls <- lapply(X = fof, FUN = lambda)
	names(baq_ls) <- 
		stringr::str_replace(basename(fof), "^[a-z]+_([a-z]+)_.*$", "\\1")
	baq_tb <-
		baq_ls |>
		dplyr::bind_rows(.id = "Cancer") |>
		dplyr::rename("SYMBOL" = "Gene") |>
		dplyr::filter(SYMBOL %in% ensembl_id$SYMBOL) 

	# Add metadata
	fof <- file.path(dc, "cptac/CPTAC-PAN-cancer/iBAQ/CPTAC_PAN_T_N_iBAQ_pheno.RData")
	meta <- 
		miceadds::load.Rdata2(filename = fof) |>
		tibble::rownames_to_column(var = "Tumor") |>
		dplyr::mutate(ind = tolower(ind)) |>
		dplyr::rename("Cancer" = "ind") |>
		dplyr::select(!sample)

	out_tb <- 
		baq_tb |>
		dplyr::left_join(meta, by = c("Cancer", "Tumor"))

	return(out_tb)

}


## Load DEG from paper
get_cptac_deg <- function(dc) {

	# Pan-cancer Proteomics Analysis to Identify Tumor-Enriched and Highly Expressed Cell Surface Antigens as Potential Targets for Cancer Therapeutics https://zenodo.org/records/7991979

	## --- Scaffolding ---
	# tar_load(all_ensgids); ensembl_id = all_ensgids

	## --- List files ---
	fof <- 
		list.files(
			path = file.path(dc, "cptac/CPTAC-PAN-cancer/DEG"),
			pattern = ".csv",
			full.names = TRUE
		)
	lambda <- function(f) {
		return(readr::read_csv(f))
	}
	deg_ls <- lapply(X = fof, FUN = lambda)	
	names(deg_ls) <- 
		stringr::str_replace(basename(fof), "^[a-z]+_([a-z]+)_.*$", "\\1")
	deg_tb <-
		deg_ls |>
		dplyr::bind_rows(.id = "Cancer") |>
		dplyr::rename("SYMBOL" = "ID") 
		# dplyr::filter(SYMBOL %in% ensembl_id$SYMBOL) 

	return(deg_tb)

}


## Plot scatter plot
plot_cptac_tvn <- function(x, annotation) {

	## --- Scaffolding ---
	# tar_load(cptac_ibaq); x = cptac_ibaq; annotation = consort_plt$data

	## --- Dependencies ---
	library(ggplot2)

	## --- Prepare data ---
	to_plot <-
		x |>
		tidyr::drop_na(copy_number) |>
		dplyr::mutate(log10cn = log10(`copy_number` + 1)) |>
		dplyr::group_by(Cancer, Tissue, SYMBOL) |>	
		dplyr::summarise(
			log10cn_m = median(log10cn, na.rm = TRUE)
		) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial Cancer",
					"lscc" ~ "Lung Squamous Cell Carcinoma",
					"luad" ~ "Lung Adenocarcinoma",
					"hnscc" ~ "Head and Neck Cancer",
					"ccrcc" ~ "Renal Cancer",
					"pda" ~ "Pancreatic Cancer",
					"coad" ~ "Colon Cancer",
					"ov" ~ "Ovarian Cancer",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast Cancer",
					.default = "Cancer"
				)
		) |>
		tidyr::pivot_wider(names_from = "Tissue", values_from = "log10cn_m") |>
		tidyr::drop_na() |>
		dplyr::mutate(tn = Tumor/Normal) |>
		dplyr::ungroup() |>
		dplyr::mutate(lbl = ifelse(tn >= 1.1, SYMBOL, "")) |>
		dplyr::mutate(pass_hard_filter = SYMBOL %in% annotation)

		
	msg <- glue::glue("Data: CPTAC, re-processed by Wang et al. Assumes a total protein count per cell of 2x10^9.")	
	a_plt <-
		to_plot |>
		ggplot(aes(x = Normal, y = Tumor, color = tn, fill = tn, label = lbl, shape = pass_hard_filter)) +
		geom_point() +
		geom_abline(slope = 1, intercept = 0) + 
		facet_wrap(vars(Cancer), ncol = 3) +
		theme(
			legend.position = 'top',
			text = element_text(size = 20),
			plot.background = element_rect(color = NA, fill = "grey97")
		) +
		ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		paletteer::scale_color_paletteer_c(name = "T/N ratio", "grDevices::Zissou 1", n.breaks = 3) +
		paletteer::scale_fill_paletteer_c(name = "T/N ratio", "grDevices::Zissou 1", n.breaks = 3) +
		labs(
			y = "Tumour Protein Abundance (log10(copies per cell))", 
			x = "Normal Protein Abundance (log10(copies per cell))",
			color = NULL,
			fill = NULL,
			caption = msg
		) 
		
	return(a_plt)
	
}


plot_cptac_box <- function(x, annotation) {
	### Sanity check for plot_cptac_tvn
	## --- Scaffolding ---
	# tar_load(cptac_ibaq); x = cptac_ibaq; annotation = consort_plt$data

	## --- Dependencies ---
	library(ggplot2)

	## --- Prepare data ---
	to_plot <-
		x |>
		tidyr::drop_na(copy_number) |>
		dplyr::mutate(log10cn = log10(`copy_number` + 1)) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial Cancer",
					"lscc" ~ "Lung Squamous Cell Carcinoma",
					"luad" ~ "Lung Adenocarcinoma",
					"hnscc" ~ "Head and Neck Cancer",
					"ccrcc" ~ "Renal Cancer",
					"pda" ~ "Pancreatic Cancer",
					"coad" ~ "Colon Cancer",
					"ov" ~ "Ovarian Cancer",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast Cancer",
					.default = "Cancer"
				)
		) |>
		dplyr::mutate(sample_id = stringr::str_sub(Tumor, start = 2)) |>
		dplyr::select(Cancer, sample_id, Tissue, SYMBOL, log10cn) |>
		dplyr::group_by(sample_id) |>
		tidyr::pivot_wider(names_from = "Tissue", values_from = "log10cn") |>
		tidyr::drop_na() |>
		dplyr::mutate(tn = Tumor/Normal) |>
		dplyr::ungroup() |>
		dplyr::mutate(lbl = ifelse(tn >= quantile(to_plot$tn, 0.9), SYMBOL, "")) |>
		dplyr::mutate(pass_hard_filter = SYMBOL %in% annotation)

		
	msg <- glue::glue("Data: CPTAC, re-processed by Wang et al. Assumes a total protein count per cell of 2x10^9.")	
	a_plt <-
		to_plot |>
		ggplot(aes(x = SYMBOL, y = tn)) +
		geom_boxplot() +
		facet_wrap(vars(Cancer), ncol = 3) +
		theme(
			legend.position = 'top',
			text = element_text(size = 20),
			plot.background = element_rect(color = NA, fill = "grey97"),
			axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)
		) +	
		labs(
			x = "", 
			y = "Normal Protein Abundance (log10(copies per cell))",
			caption = msg
		) 
		
	return(a_plt)
	
}





## Plot volcano plots for DEGs
plot_volcano <- function(deg, ibaq, ci, precedent, highlight) {

	## --- Scaffolding ---
	# tar_load(cptac_deg); deg = cptac_deg; tar_load(cptac_ibaq); ibaq = cptac_ibaq; tar_load(reference_targets_tb); ci = reference_targets_tb; precedent = reference_ensgids; highlight = query_ensgids


	## --- Dependencies ---
	library(ggplot2)
	library(dplyr)

	## Prepare data -----------------------------------------------------------
	ensgid_filter <- gene_selector(p = precedent, h = highlight, ci = ci)

	## --- Median abundance ---
	ibaq_median <-
		ibaq |>
		dplyr::filter(Tissue == "Tumor") |>
		dplyr::group_by(Cancer, SYMBOL) |>
		tidyr::drop_na(ibaq) |>
		dplyr::summarise(med = median(copy_number, na.rm = TRUE))

	## --- Data pre-processing ---
	to_plot <-
		deg |>
		dplyr::left_join(ibaq_median, by = c("Cancer", "SYMBOL")) |>
		#dplyr::filter(SYMBOL %in% ensgid_filter$SYMBOL) |>
		dplyr::mutate(log10p = -log10(adj.P.Val)) |>
		dplyr::mutate(Cancer = tolower(Cancer)) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial",
					"lscc" ~ "Lung (Squamous)",
					"luad" ~ "Lung (Adenocarcinoma)",
					"hnscc" ~ "Head & Neck",
					"ccrcc" ~ "Renal",
					"pda" ~ "Pancreatic",
					"coad" ~ "Colon",
					"ov" ~ "Ovarian",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast",
					.default = "Cancer"
				)
		) |>
		dplyr::mutate(rn = rank(logFC * log10p * -1)) 

	precedented_targets <- 
		to_plot |>
		dplyr::filter(SYMBOL %in% precedent$SYMBOL) |>
		dplyr::left_join(ci[, c("SYMBOL", "phase")], by = "SYMBOL") |>
		dplyr::mutate(lbl = stringr::str_c(SYMBOL, Cancer, sep = "|")) |>
		dplyr::mutate(lbl = ifelse(phase %in% c("3", "4"), lbl, "")) |>
		tidyr::drop_na()
		
	focus_grp <-
		to_plot |>
		dplyr::filter(SYMBOL %in% highlight$SYMBOL) |>
		dplyr::mutate(lbl = stringr::str_c(SYMBOL, Cancer, sep = "|")) 

	msg <- glue::glue("Data: CPTAC, re-processed by Wang et al.")	
	btx_cols <- get_btx_palette()

	a_plt <- 
		to_plot |>
		ggplot(aes(x = logFC, y = log10p)) +
		geom_vline(xintercept = 0, lty = 2, btx_cols$gray_in) +
		geom_hline(yintercept = -log10(0.05), lty = 2, btx_cols$gray_in) +
		# scale_x_continuous(
			# trans = 'log10',
            # breaks = scales::trans_breaks('log10', function(x) 10^x),
            # labels = scales::trans_format('log10', math_format(10^.x))) +
		# scale_y_continuous(
			# trans = 'log10',
            # breaks = scales::trans_breaks('log10', function(x) 10^x),
            # labels = scales::trans_format('log10', math_format(10^.x))) +
		## Global landscape
		geom_density_2d(color = btx_cols$gray_in) + 
		## Precedented landmarks
		geom_point(data = precedented_targets, aes(x = logFC, y = log10p, fill = phase, col = phase), shape = 21, alpha = 0.75, size = 2.0) +
		#ggrepel::geom_text_repel(data = precedented_targets, aes(label = lbl), size = 3.5, max.overlaps = Inf) +
		## Query targets
		geom_point(data = focus_grp, aes(x = logFC, y = log10p), fill = "#4527A0FF", color = "#4527A0FF", shape = 23, alpha = 0.75, size = 3.0) +
		ggrepel::geom_text_repel(data = focus_grp, aes(label = lbl), size = 3.5, max.overlaps = Inf) +
		## Aesthetics
		paletteer::scale_color_paletteer_d("ggsci::teal_material") +
		paletteer::scale_fill_paletteer_d("ggsci::teal_material") +
		#xlim(0, max(to_plot$logFC)) +
		labs(
			x = "Log Fold Change (Tumor vs Normal)", 
			y = "-log10(adjusted p-value)",
			color = "Phase",
			fill = "Phase",
			# size = "Protein abundance (median iBAQ)",
			caption = msg
		) +
		theme_minimal() +
		theme(
			#legend.title = element_blank(),
			legend.background = element_blank(),
			legend.position = 'top',
			#text=element_text(size = 20),
			plot.background = element_rect(color = NA, fill = "grey97"),
			axis.title= element_text(family = "opensans", size = 10),
			plot.title = element_text(family = "lato", size = 20, margin = margin(b = 10)),
			plot.subtitle = element_text(family = "opensans", size = 10, color = "darkslategrey", margin = margin(b = 25)),
			plot.caption = element_text(family = "opensans", size = 8, margin = margin(t = 10), color = "grey70", hjust = 0)			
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



plot_volcano2 <- function(degs, ibaq, annotation) {

	## --- Scaffolding ---
	# tar_load(cptac_deg); degs = cptac_deg; tar_load(cptac_ibaq); ibaq = cptac_ibaq; tar_load(ensembl_ids); annotation =  consort_plt$data$SYMBOL

	## --- Dependencies ---
	library(ggplot2)
	library(dplyr)

	## --- Prepare data ---
	to_plot_ibaq <-
		ibaq |>
		tidyr::drop_na(copy_number) |>
		dplyr::mutate(log10cn = log10(`copy_number` + 1)) |>
		dplyr::group_by(Cancer, Tissue, SYMBOL) |>	
		dplyr::summarise(
			log10cn_m = median(log10cn, na.rm = TRUE)
		) 
		
	to_plot_deg <-
		degs |>
		dplyr::mutate(log10p = -log10(adj.P.Val)) |>		
		dplyr::mutate(Cancer = tolower(Cancer)) |>
		dplyr::select(Cancer, SYMBOL, logFC, log10p)
		
	to_plot <- 
		dplyr::full_join(to_plot_ibaq, to_plot_deg, by = c("Cancer", "SYMBOL")) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial Cancer",
					"lscc" ~ "Lung Squamous Cell Carcinoma",
					"luad" ~ "Lung Adenocarcinoma",
					"hnscc" ~ "Head and Neck Cancer",
					"ccrcc" ~ "Renal Cancer",
					"pda" ~ "Pancreatic Cancer",
					"coad" ~ "Colon Cancer",
					"ov" ~ "Ovarian Cancer",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast Cancer",
					.default = "Cancer"
				)
		) |>
		dplyr::ungroup() |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial",
					"lscc" ~ "Lung (Squamous)",
					"luad" ~ "Lung (Adenocarcinoma)",
					"hnscc" ~ "Head & Neck",
					"ccrcc" ~ "Renal",
					"pda" ~ "Pancreatic",
					"coad" ~ "Colon",
					"ov" ~ "Ovarian",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast",
					.default = Cancer
				)
		) |>
		dplyr::mutate(pass_hard_filter = SYMBOL %in% annotation) |>
		tidyr::pivot_wider(names_from = "Tissue", values_from = "log10cn_m", values_fn = max) |>
		tidyr::replace_na(list(logFC = 0, log10p = 0)) 

	## --- Plotting ---		
	msg <- glue::glue("Data: CPTAC, re-processed by Wang et al. Assumes a total protein count per cell of 2x10^9.")	
	a_plt <-
		to_plot |>
		dplyr::filter(pass_hard_filter) |>
		dplyr::mutate(
			lbl = ifelse(
				log10p >= quantile(log10p, 0.9) & logFC > 0 | SYMBOL %in% c("LY6K", "MUC3A", "PKP1",  "S100A14", "IGFBP3"), 
				SYMBOL, ""
			)
		) |>		
		ggplot(aes(x = Normal, y = Tumor, color = log10p, fill = log10p, label = lbl, size = abs(logFC))) +
		geom_point(alpha = 0.75) +
		geom_abline(slope = 1, intercept = 0) + 
		facet_wrap(vars(Cancer), ncol = 3) +
		theme_minimal() +
		theme(
			legend.position = 'top',
			text = element_text(size = 20),
			plot.background = element_rect(color = NA, fill = "grey97")
		) +
		ggrepel::geom_text_repel(size = 3.5, max.overlaps = Inf) +
		paletteer::scale_color_paletteer_c(name = "Significance (-log10(adj_p))", "grDevices::Zissou 1", n.breaks = 3) +
		paletteer::scale_fill_paletteer_c(name = "Significance (-log10(adj_p))", "grDevices::Zissou 1", n.breaks = 3) +
		labs(
			y = "Tumour Protein Abundance (median, log10(copies per cell))", 
			x = "Normal Protein Abundance (median, log10(copies per cell))",
			color = NULL,
			fill = NULL,
			caption = msg
		) 

	a_plt <-
		stylehaven::add_logo(
			a_plt, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(a_plt)
}



## Plot density plots for iBAQ copynumber
plot_cptac_ibaq_density <- function(x, gene_filter, is_density = TRUE) {

	# tar_load(cptac_ibaq); x = cptac_ibaq; gene_filter = c("DDR1", "ITGA3", "ST14", "NECTIN4", "ERBB2", "FOLH1", "SSTR2"); is_density = TRUE

	library(ggplot2)

	to_plot <- 
		x |>
		dplyr::filter(SYMBOL %in% gene_filter) |>
		dplyr::filter(grepl("^T", Tumor)) |> # Filter to tumour samples
		dplyr::mutate(log10cn = log10(`copy_number` + 1)) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial Cancer",
					"lscc" ~ "Lung Squamous Cell Carcinoma",
					"luad" ~ "Lung Adenocarcinoma",
					"hnscc" ~ "Head and Neck Cancer",
					"ccrcc" ~ "Renal Cancer",
					"pda" ~ "Pancreatic Cancer",
					"coad" ~ "Colon Cancer",
					"ov" ~ "Ovarian Cancer",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast Cancer",
					.default = "Cancer"
				)
		) 
	msg <- glue::glue("Data: CPTAC, re-processed by Wang et al.")	
	if (is_density) {
		a_density_plot <-
			to_plot |>	
			ggplot(aes(x = log10cn, color = SYMBOL, fill = SYMBOL)) +
			geom_density(linewidth = 1.5, alpha = 0.5) +
			facet_wrap(vars(Cancer), ncol = 3, scales = "free_y") +
			theme(
				legend.position = 'top',
				text=element_text(size = 20),
				plot.background = element_rect(color = NA, fill = "grey97")
			) +
			paletteer::scale_fill_paletteer_d("ggsci::default_nejm", direction = 1) +	
			paletteer::scale_color_paletteer_d("ggsci::default_nejm", direction = 1)	+
			labs(
				x = "Protein Abundance (log10(copy number))", 
				y = "Density",
				color = "Target",
				fill = "Target",
				caption = msg
			) 	
	}else{
		a_density_plot <-
			to_plot |>	
			ggplot(aes(x = log10cn, y = Cancer, color = SYMBOL, fill = SYMBOL)) +
			geom_boxplot(alpha = 0.5) +
			#geom_jitter(size=0.4, alpha=0.9) +
			facet_wrap(vars(Cancer), ncol = 1, scales = "free_y") +
			theme(
				legend.position = 'top',
				text=element_text(size = 20),
				plot.background = element_rect(color = NA, fill = "grey97")
			) +
			paletteer::scale_fill_paletteer_d("ggsci::default_jco", direction = 1) +	
			paletteer::scale_color_paletteer_d("ggsci::default_jco", direction = 1)	+
			labs(
				x = "Protein Abundance (log10(copy number))", 
				y = "Density",
				color = "Target",
				fill = "Target",
				caption = msg
			) +
			theme(strip.text = element_blank())			
	}
	return(a_density_plot)
	

}

## Plot mirrored density plots for iBAQ/copynumber (tumour/normal)
plot_cptac_ibaq_mirror <- function(x, gene_filter) {

	# tar_load(cptac_ibaq); x = cptac_ibaq; gene_filter =  c("EPHA2", "MMP14", "CLDN4", "CEACAM5", "ERRB2", "FAP")

	library(ggplot2)

	merged_tb <-
		x |>
		dplyr::filter(SYMBOL %in% gene_filter) |>
		tidyr::drop_na(copy_number) |>
		dplyr::mutate(log10cn = log10(`copy_number` + 1)) |>
		# dplyr::mutate(Tissue = ifelse(is.na(Tissue) & grepl("^T", Tumor), "Tumor", Tissue)) |>
		# dplyr::mutate(Tissue = ifelse(is.na(Tissue) & grepl("^N", Tumor), "Normal", Tissue)) |>
		dplyr::mutate(data_t = ifelse(Tissue == "Tumor", log10cn, NA)) |>
		dplyr::mutate(data_n = ifelse(Tissue == "Normal", log10cn, NA)) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial Cancer",
					"lscc" ~ "Lung Squamous Cell Carcinoma",
					"luad" ~ "Lung Adenocarcinoma",
					"hnscc" ~ "Head and Neck Cancer",
					"ccrcc" ~ "Renal Cancer",
					"pda" ~ "Pancreatic Cancer",
					"coad" ~ "Colon Cancer",
					"ov" ~ "Ovarian Cancer",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast Cancer",
					.default = "Cancer"
				)
		) 

	tumour_tb <-
		merged_tb |>
		dplyr::filter(Tissue == "Tumor") |>
		tidyr::drop_na(data_t)
	normal_tb <-
		merged_tb |>
		dplyr::filter(Tissue == "Normal") |>
		tidyr::drop_na(data_n)
		
	msg <- glue::glue("Data: CPTAC, re-processed by Wang et al. Assumes a total protein count per cell of 2x10^9.")	
	a_density_plot <-
		merged_tb |>
		dplyr::select(Cancer, Tumor) |>
		ggplot() +
		#geom_vline(xintercept = log10(c(30000, 60000)), lty = 2) +
		geom_density(data = tumour_tb, aes(x = data_t, y = ..density.., color = Cancer, fill = Cancer), linewidth = 1.5, alpha = 0.5) +
		geom_density(data = normal_tb , aes(x = data_n, y = -..density.., color = Cancer, fill = Cancer), linewidth = 1.5, alpha = 0.5) +
		facet_wrap(vars(SYMBOL), ncol = 3, scales = "free_y") +
		theme(
			legend.position = 'top',
			text=element_text(size = 20),
			plot.background = element_rect(color = NA, fill = "grey97")
		) +
		paletteer::scale_fill_paletteer_d("ggsci::nrc_npg", direction = 1) +	
		paletteer::scale_color_paletteer_d("ggsci::nrc_npg", direction = 1)	+
		labs(
			x = "Protein Abundance (log10(copies per cell))", 
			y = "Density",
			color = "",
			fill = "",
			caption = msg
		) 
		
	## QC: Sanity check
	# get_layer_data(plot = a_density_plot, i = 2L)

	a_density_plot <-
		stylehaven::add_logo(
			a_density_plot, 
			image = "./IMG/2k B.png", 
			position = "left", 
			height = 0.025
		)

	return(a_density_plot)
	
}



## Compare values for two targets for iBAQ/copynumber (tumour/normal)
plot_cptac_ibaq_mirror <- function(x, gene_filter) {

	# tar_load(cptac_ibaq); x = cptac_ibaq; gene_filter =  c("ST14", "CEACAM5")

	library(ggplot2)
	library(ggExtra)

	merged_tb <-
		x |>
		dplyr::filter(SYMBOL %in% gene_filter) |>
		tidyr::drop_na(copy_number) |>
		dplyr::mutate(log10cn = log10(`copy_number` + 1)) |>
		# dplyr::mutate(Tissue = ifelse(is.na(Tissue) & grepl("^T", Tumor), "Tumor", Tissue)) |>
		# dplyr::mutate(Tissue = ifelse(is.na(Tissue) & grepl("^N", Tumor), "Normal", Tissue)) |>
		dplyr::mutate(data_t = ifelse(Tissue == "Tumor", log10cn, NA)) |>
		dplyr::mutate(data_n = ifelse(Tissue == "Normal", log10cn, NA)) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial Cancer",
					"lscc" ~ "Lung Squamous Cell Carcinoma",
					"luad" ~ "Lung Adenocarcinoma",
					"hnscc" ~ "Head and Neck Cancer",
					"ccrcc" ~ "Renal Cancer",
					"pda" ~ "Pancreatic Cancer",
					"coad" ~ "Colon Cancer",
					"ov" ~ "Ovarian Cancer",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast Cancer",
					.default = "Cancer"
				)
		) 

	tumour_tb <-
		merged_tb |>
		dplyr::filter(Tissue == "Tumor") |>
		tidyr::drop_na(data_t) |>
		dplyr::mutate(sample_id = str_sub(Tumor, 2))

	normal_tb <-
		merged_tb |>
		dplyr::filter(Tissue == "Normal") |>
		tidyr::drop_na(data_n) |>
		dplyr::mutate(sample_id = str_sub(Tumor, 2))
	
	to_plot <-
		dplyr::left_join(normal_tb, tumour_tb, by = c("Cancer", "sample_id", "SYMBOL"), suffix = c(".n", ".t"))

	msg <- glue::glue("Data: CPTAC, re-processed by Wang et al. Assumes a total protein count per cell of 2x10^9.")	
	
	# General Tumour vs Normal distributions
	eda_1 <-
		to_plot |>
		tidyr::drop_na(log10cn.n, log10cn.t) |>
		ggplot(aes(x = log10cn.n, y = log10cn.t, fill = SYMBOL, color = SYMBOL)) +
		geom_point() +
		theme_minimal() +
		facet_wrap(vars(Cancer)) 
	# ggMarginal(eda_1, type = "boxplot") # Can't use factets

	# Do distributions overlap?
	eda_3 <-
		to_plot |>
		dplyr::select(Cancer, sample_id, SYMBOL, log10cn.t) |>
		tidyr::drop_na(log10cn.t) |>
		ggplot(aes(x = Cancer, y = log10cn.t, fill = SYMBOL, color = SYMBOL)) +
		geom_boxplot() 

	# Do distributions correlate?
	eda_2 <-
		to_plot |>
		dplyr::select(Cancer, sample_id, SYMBOL, log10cn.t) |>
		tidyr::pivot_wider(names_from = SYMBOL, values_from = log10cn.t) |>
		tidyr::drop_na(CEACAM5, ST14) |>
		ggplot(aes(x = CEACAM5, y = ST14, fill = Cancer, color = Cancer)) +
		geom_point() +
		facet_wrap(vars(Cancer)) +
		geom_smooth(method = "lm", se = TRUE) +
		ggpubr::stat_cor(method = "pearson") +
		paletteer::scale_color_paletteer_d("ggsci::nrc_npg") +
		paletteer::scale_fill_paletteer_d("ggsci::nrc_npg") +
		theme(legend.position = "none") +
		labs(x = "CEACAM5 (copy number, log10 scale)", y = "ST14 (copy number, log10 scale)", caption = msg)

	# What proportion of samples have a higher expression level?
	eda_4 <-
		to_plot |>
		dplyr::select(Cancer, sample_id, SYMBOL, log10cn.t) |>
		tidyr::pivot_wider(names_from = SYMBOL, values_from = log10cn.t) |>
		tidyr::drop_na(CEACAM5, ST14) |>
		dplyr::group_by(Cancer) |>
		dplyr::summarise(prop = sum(CEACAM5 > ST14) / n() )

		
	return(eda_2)
	
}


## Test rank differences between targets
plot_cptac_ibaq_wilcoxon <- function(x, gene_filter, is_density = TRUE) {

	# TODO: pairwise wilcoxon tests -> convert results to grouped matrix
	# Put in context of portfolio/competitors ()

	# tar_load(cptac_ibaq); x = cptac_ibaq; gene_filter = c("DDR1", "ITGA3", "ST14", "NECTIN4", "ERBB2", "FOLH1", "SSTR2")

	library(ggplot2)
	to_plot <- 
		x |>
		dplyr::filter(SYMBOL %in% gene_filter) |>
		dplyr::filter(grepl("^T", Tumor)) |> # Filter to tumour samples
		dplyr::mutate(log10cn = log10(`copy_number` + 1)) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial Cancer",
					"lscc" ~ "Lung Squamous Cell Carcinoma",
					"luad" ~ "Lung Adenocarcinoma",
					"hnscc" ~ "Head and Neck Cancer",
					"ccrcc" ~ "Renal Cancer",
					"pda" ~ "Pancreatic Cancer",
					"coad" ~ "Colon Cancer",
					"ov" ~ "Ovarian Cancer",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast Cancer",
					.default = "Cancer"
				)
		) 

	wilcox <- 
		ggpubr::compare_means(
			log10cn ~ SYMBOL, 
			data = to_plot, 
			paired = FALSE, 
			method = "wilcox.test",
			p.adjust.method = "holm",
			#ref.group = ".all.", 
			group.by = "Cancer"
		)
	## Bubble plot
	## Loop through indications
	msg <- glue::glue("Data: CPTAC, re-processed by Wang et al.")	
	targs <- unique(wilcox$Cancer)
	a_plt_ls <- vector("list", length(targs))
	names(a_plt_ls) <- targs
	for(targ in targs) {
		a_plt_ls[[targ]] <-
			wilcox |>
			dplyr::filter(Cancer == targ) |>
			dplyr::filter(p.adj <= 0.05) |>
			ggplot2::ggplot(aes(x = group1, y = group2)) +
			geom_point(aes(size = -log10(p.adj), fill = -log10(p.adj), color = -log10(p.adj)), shape = 21, alpha = 0.75) +
			paletteer::scale_fill_paletteer_c(palette = "grDevices::TealRose", direction = -1) + 		
			paletteer::scale_color_paletteer_c(palette = "grDevices::TealRose", direction = -1) + 		
			theme_minimal() +
			theme(
				legend.position = 'top',
				text = element_text(color = 'grey40')
			) +
			theme(
				plot.background = element_rect(color = NA, fill = "grey97"),
				axis.text.x = element_text(angle = 45, vjust = 1, hjust=1, size = 10),
				axis.text.y = element_text(size = 16)
			) +
			scale_size_area(
				limits = range(0, 80), 
				max_size = 15,
				breaks = seq(0, 80, 20),
				labels = seq(0, 80, 20),
				guide  = legendry::guide_circles(vjust = 0.5, hjust = 0, text_position = "bottom")
			) +
			labs(
				title = glue::glue("{targ}"),
				x = element_blank(), 
				y = element_blank(), 
				fill = 'Wilcoxon Rank Sum Test (-log10(adjusted p-value))',
				size = "-log10(adjusted p-value)",
				caption = msg
			) +
			guides(
				col = guide_none(),
				size = guide_none(),
				fill = guide_colorbar(
				  barheight = unit(0.5, 'cm'),
				  barwidth = unit(10, 'cm'),
				  title.position = 'top'
				)
			) 
		write_svg(
			x = a_plt_ls[[targ]], 
			file_out = glue::glue("../../output/cptac_wilcox_{targ}.svg"), 
			w = 13.1, 
			h = 13.1
		)	
	}

	return(a_plt_ls)


}

plt_amplicon <- function(scna, ibaq, keys, target) {

	# tar_load(link_cptac_scna); scna = link_cptac_scna; tar_load(cptac_ibaq); ibaq = cptac_ibaq; keys = all_ensgids; target = "ERBB2"

	## --- Prepare data ---
	key <- 
		keys |>
		dplyr::filter(grepl("ENSG", GENEID)) |>
		dplyr::filter(SYMBOL == target) |>
		dplyr::pull(GENEID)
	
	ibaq_tmp <-
		ibaq |>
		dplyr::mutate(Tumor = stringr::str_sub(Tumor, start = 2))
	
	to_plot <-
		scna |>
		dplyr::filter(GENEID == key) |>
		dplyr::left_join(keys, by = "GENEID") |>
		dplyr::left_join(ibaq_tmp, by = c("sample_id" = "Tumor", "SYMBOL")) |>	
		dplyr::mutate(log10cn = log10(`copy_number` + 1)) |>
		dplyr::mutate(
			Cancer = 
				dplyr::case_match(
					Cancer,
					"ucec" ~ "Endometrial Cancer",
					"lscc" ~ "Lung Squamous Cell Carcinoma",
					"luad" ~ "Lung Adenocarcinoma",
					"hnscc" ~ "Head and Neck Cancer",
					"ccrcc" ~ "Renal Cancer",
					"pda" ~ "Pancreatic Cancer",
					"coad" ~ "Colon Cancer",
					"ov" ~ "Ovarian Cancer",
					"gbm" ~ "Glioblastoma",
					"brca" ~ "Breast Cancer",
					.default = "Cancer"
				)
		) |>
		tidyr::drop_na(WES, proteomics)


	
	msg <- glue::glue("Data: CPTAC, re-processed by LinkedOmicsKB (Release 1, 05/08/2023). Assumes a total protein count per cell of 2x10^9.")	
	a_plt <-
		to_plot |>
		ggplot(aes(x = WES, y = proteomics, color = RNAseq, fill = RNAseq)) +
		geom_point(shape = 21, alpha = 0.75) +
		geom_smooth(se = TRUE, method = lm) +
		ggpubr::stat_cor() +
		facet_wrap(vars(cohort), ncol = 3, scales = "free_y") +
		paletteer::scale_color_paletteer_c("grDevices::Oslo") +
		paletteer::scale_fill_paletteer_c("grDevices::Oslo") +
		theme(
			legend.position = 'top',
			text = element_text(size = 20),
			plot.background = element_rect(color = NA, fill = "grey97"),
			axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)
		) +	
		labs(
			x = "Somatic Copy Number (log2, tumour vs normal, WES)", 
			y = "Protein Abundance (log2, reference intensity normalized)",
			color = "RNA Abundance (log2, RSEM)",
			fill = "RNA Abundance (log2, RSEM)",
			caption = msg
		) 
		
	return(a_plt)


}