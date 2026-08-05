
data_loader <- 
	list(
		# Additional parameters
		tar_target(params_precedented_f, "params_precedented.json", format = "file"),
		tar_target(params, jsonlite::read_json(params_precedented_f, simplifyVector = TRUE)),
		# Toxicity data
		tar_target(tissue_tb, get_tissues(dc = params$data_commons)),
		tar_target(ebrt_f, file.path(params$data_commons, "tissue_specificity/wahl_et_al.csv"), format = "file"),
		tar_target(ebrt_tb, readr::read_csv(ebrt_f)), 
		tar_target(gesp_f, file.path(params$data_commons, "GESP/43018_2021_282_MOESM2_ESM.xlsx"), format = "file"),
		tar_target(gesp_score, readxl::read_excel(gesp_f, sheet = "Table S2", skip = 2)),
		tar_target(gesp_ith, readxl::read_excel(gesp_f, sheet = "Table S6", skip = 4)),
		# CI data
		tar_target(globaldata_tb, get_globaldata(dc = params$data_commons)),
		tar_target(beacon_api, get_beacon_data(entity_type = "drugs")),
		tar_target(beacon_trials_api, get_beacon_data(entity_type = "trials")),
		tar_target(full_beacon_target_tb, extract_adc_rlt_targets(x = beacon_api, dc = params$data_commons)),
		tar_target(brca_file, file.path(params$data_commons, "brca/1-s2.0-S2666979X21000835-mmc2.xlsx"), format = "file"),
		tar_target(brca_hist, readxl::read_excel(brca_file)),
		tar_target(seer_file, file.path(params$data_commons, "who/cancer_prevalence.xlsx"), format = "file"),
		tar_target(seer_tb, readxl::read_excel(seer_file)),
		tar_target(globocan_data, get_globocan_data(dc = params$data_commons))
	)

data_collation <- 
	list(
		# Filter to Highest phase of development
		tar_target(reference_targets_tb, beacon_filter(x = full_beacon_target_tb)),
		# Get biomart annotations (use get_biomart when backup)
		tar_target(reference_ensgids, get_ensembl_ids(reference_targets_tb$SYMBOL)),
		tar_target(query_ensgids, get_ensembl_ids(params$proposal)),
		tar_target(all_ensgids, dplyr::bind_rows(reference_ensgids, query_ensgids)),
		tar_target(all_uniprot, get_uniprot(x = all_ensgids))
	)

hpa_data <- 
	list(
		tar_target(
			name = hpa_ensgids,
			command = {grep("ENSG", unique(query_ensgids$GENEID), value = TRUE)}
		),
		tar_target(
			name = hpa_rna_specificity,
			command = 
				hpa_xml(
					x = hpa_ensgids,
					dc = params$data_commons
				),
			pattern = map(hpa_ensgids),
			resources = tar_resources(crew = tar_resources_crew(controller = "my_local_controller")),
			error = "null", # continue on error
			iteration = "list" # ensures the results are structured cleanly
		),
		tar_target(hpa_annot, get_hpa_annotations(x = all_ensgids)),
		## IHC data (normal)
		tar_target(normal_ihc_data, hpa_download(url_str = "normal_ihc_data.tsv.zip")),
		## Subcellular location: Subcellular location of proteins based on immunofluorescently stained cells. The tab-separated file includes the following columns: Ensembl gene identifier ("Gene"), name of gene ("Gene name"), gene reliability score ("Reliability"), enhanced locations ("Enhanced"), supported locations ("Supported"), Approved locations ("Approved"), uncertain locations ("Uncertain"), locations with single-cell variation in intensity ("Single-cell variation intensity"), locations with spatial single-cell variation ("Single-cell variation spatial"), locations with observed cell cycle dependency (type can be one or more of biological definition, custom data or correlation) ("Cell cycle dependency"), Gene Ontology Cellular Component term identifier ("GO id"). The data is based on The Human Protein Atlas version 25.1 and Ensembl version 109.
		tar_target(subcellular_location, hpa_download(url_str = "subcellular_location.tsv.zip")),
		tar_target(subcell_image_umap_features, hpa_download(url_str = "subcell_image_umap_features.tsv.zip")),
		## Single cell type proteomics data: Protein intensity summarized per gene in 27 cell types from 14 tissues. The tab-separated file includes Ensembl gene identifier ("Gene"), gene name ("Gene name"), analysed sample ("Cell type") and protein intensity ("Intensity").
		tar_target(dvp_cell_type, hpa_download(url_str = "dvp_cell_type.tsv.zip")),
		## Protein intensity summarized per gene and transcript expression levels summarized per gene in 24 cell types from 14 tissue. The tab-separated file includes Ensembl gene identifier ("Gene"), gene name ("Gene name"), analysed sample ("Cell type"), protein intensity ("Intensity"), matched nCPM ("matched_nCPM").
		tar_target(dvp_cell_type_group_data, hpa_download(url_str = "dvp_cell_type_group_data.tsv.zip")),
		## Single cell type mRNA data: Transcript expression levels summarized per gene in 53 cell types from 36 datasets. The tab-separated file includes Ensembl gene identifier ("Gene"), gene name ("Gene name"), analysed sample ("Cell type") and normalized expresion ("nCPM").
		tar_target(rna_single_cell_type_group, hpa_download(url_str = "rna_single_cell_type_group.tsv.zip")),
		## Transcript expression levels summarized per gene and cluster in 36 datasets. The tab-separated file includes Ensembl gene identifier ("Gene"), gene name ("Gene name"), tissue ("Tissue"), analysed sample ("Cell type"), cluster ("Cluster"), read count ("Read count") and normalized expression ("nCPM").
		tar_target(rna_single_cell_cluster, hpa_download(url_str = "rna_single_cell_cluster.tsv.zip")),
		tar_target(rna_single_cell_clusters, hpa_download(url_str = "rna_single_cell_clusters.tsv.zip"))
				
	)

###############################################################################
## Safety
###############################################################################

###############################################################################
## Safety: Tissue-specificity of gene mRNA expression (tau)

tau_module <- 
	list(
		tar_target(tau_gene_file, file.path(params$data_commons, "tissue_specificity/Tau_tissue_specificity.csv"), format = "file"),
		tar_target(tau_gene, readr::read_csv(tau_gene_file)),
		tar_target(tau_plt, plot_tau(
			tau = tau_gene, 
			ci = reference_targets_tb,
			x = reference_ensgids, 
			highlight = query_ensgids)),
		tar_target(name = tau_svg, command = write_svg(x = tau_plt, file_out = "../../output/safety_tau.svg", w = 16.28/2, h = 13.1/2), format = "file")
	)


###############################################################################
# Safety: mRNA summary statistics [HPA/GTEx]

normal_mrna_hpagtex_module <- 
	list(
		## --- Load data ---
		tar_target(ntpm_tb, hpa_gtex_download(x = all_ensgids)),
		## --- Create plot ---
		tar_target(hpa_gtex_plt, get_hpa_gtex_plt(x = ntpm_tb, y = all_ensgids, ebrt = ebrt_tb, annotation = query_ensgids, ci = reference_targets_tb)),
		tar_target(normal_mrna_hpa_svg, command = write_svg(x = hpa_gtex_plt$plt, file_out = "../../output/safety_mrna_hpa.svg", w = 13.1/2, h = 13.1/2), format = "file")		
	)

###############################################################################
# Safety: mRNA single-cell summary statistics [HPA]

###############################################################################
# Safety: proteomics single-cell summary statistics [DVP HPA]

###############################################################################
## Safety: IHC [HPA]

healthy_ihc_module <- 
	list(
		## --- Create plots ---
		tar_target(normal_ihc_plt, 
			plot_normal_ihc(
				ihc = normal_ihc_data, 
				ebrt = ebrt_tb, 
				tau = tau_gene,
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids
			)),
		tar_target(normal_ihc_svg, write_heatmap(normal_ihc_plt, file_out = "../../output/safety_ihc_hpa.svg"))
	)

###############################################################################
## Safety: LC-MS [HPA]

healthy_lcms_hpa_module <- 
	list(
		## --- Load data ---
		tar_target(hpa_quant_f, 
		file.path(params$data_commons, "hpa/E-PROT-29-query-results.tsv"), format = "file"),
		## --- Create plots ---
		tar_target(hpa_quant_hm, 
			plot_hpa_quant(
				lcms = hpa_quant_f, 
				ebrt = ebrt_tb, 
				tau = tau_gene,
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids				
			)), 
		tar_target(hpa_quant_hm_svg, write_heatmap(hpa_quant_hm, file_out = "../../output/safety_lcms_hpa.svg"), format = "file")	
	)

###############################################################################
## Safety: LC-MS [GTEx]

healthy_lcms_gtex_module <- 
	list(
		## --- Load data ---
		tar_target(gtex_quant_f, file.path(params$data_commons, "gtex/jiang/Table_S1_gene_info_at_protein_level.xlsx"), format = "file"),
		## --- Create plots ---
		tar_target(gtex_quant_plt, 
			plot_gtex_quant(
				lcms = gtex_quant_f, 
				tau = tau_gene, 
				ebrt = ebrt_tb, 
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids
		)),
		tar_target(name = gtex_quant_a_plt, command = write_heatmap(x = gtex_quant_plt, file_out = "../../output/safety_lcms_gtex.svg"), format = "file"),
		# ## --- GTEx vs HPA ---
		tar_target(w_ihc, get_ihc_weighted(x = normal_ihc_data, ebrt = ebrt_tb)), 
		tar_target(w_hpa, get_hpa_weighted(x = hpa_quant_f, ebrt = ebrt_tb)),
		tar_target(w_gtex, get_gtex_weighted(x = gtex_quant_f, ebrt = ebrt_tb)),
		tar_target(lcms_plt, 
			plot_healthy_prot_ranks(
			ihc = w_ihc, 
			hpa = w_hpa, 
			gtex = w_gtex, 
			w_mrna = hpa_gtex_plt$weighted_mu,
			ci = reference_targets_tb,
			precedent = reference_ensgids, 
			highlight = query_ensgids
		)),
		tar_target(name = lcms_plt_svg, command = write_svg(x = lcms_plt, file_out = "../../output/safety_lcms_hpagtex_plt.svg", w = 13.1/2, h = 13.1/2), format = "file")
	)

###############################################################################
## Safety: paxdb

healthy_paxdb_module <- 
	list(
		## --- Load data ---
		tar_target(paxdb_tb, get_paxdb(x = all_ensgids, dc = params$data_commons)),
		## --- Create plots ---
		tar_target(paxdb_plt, 
			plot_paxdb(
				x = paxdb_tb, 
				ebrt = ebrt_tb, 
				annotation = query_ensgids$SYMBOL
			)),
		tar_target(paxdb_plt_svg, write_heatmap(paxdb_plt, file_out = "../../output/safety_paxdb.svg"), format = "file")
	)


###############################################################################
## Safety: scRNA-seq from https://cellxgene.cziscience.com/gene-expression

healthy_scrna <- 
	list(
		tar_target(cellxgene_tb, get_cellxgene(dc = params$data_commons)),
		tar_target(cellxgene_plt, 
			plot_cellxgene(
				x = cellxgene_tb,
				target = params$a_target
			)
		),
		tar_target(cellxgene_svg, command = write_svg(x = cellxgene_plt, file_out = "../../output/safety_scmrna_cellxgene.svg"), format = "file")			
	)




###############################################################################
## Opportunity
###############################################################################

###############################################################################
## Opportunity: Biomarker prevalence (IHC)

tumour_ihc_module <- 
	list(
		## --- Load data ---
		tar_target(hpa_overview_ls, get_hpa_overview()), # identical tables
		## --- Create plots ---
		tar_target(tumour_ihc_plt, 
			plot_tumour_ihc(
				ihc = hpa_overview_ls,  
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids
			)),
		tar_target(tumour_ihc_svg, write_heatmap(tumour_ihc_plt, file_out = "../../output/opportunity_ihc_plt.svg"), format = "file")
	)


###############################################################################
## Opportunity: CPTAC healthy tissues and SCNAs for CLDN4

###############################################################################
## Opportunity: HPA subcellular location


###############################################################################
# Opportunity: Target biology: Shedding

shedding_module <- 
	list(
		## --- Load data ---
		tar_target(blood_ms_concentration, hpa_download(url_str = "blood_ms_concentration.tsv.zip")),
		tar_target(blood_pea_disease_de, hpa_download(url_str = "blood_pea_disease_de.tsv.zip")),
		## --- Create plots ---
		tar_target(blood_plt, plot_blood(x = blood_ms_concentration, y = all_ensgids, p = params)),
		tar_target(tumour_shedding_a, command = write_svg(x = blood_plt, file_out = "../../output/tractability_shedding_a.svg", w = 16, h = 10), format = "file"),
		tar_target(blood_pea_plt, plot_pea_blood(x = blood_pea_disease_de, p = params)),
		tar_target(tumour_shedding_b, command = write_svg(x = blood_pea_plt, file_out = "../../output/tractability_shedding_b.svg", w = 16, h = 10), format = "file")	
	)


###############################################################################
# Opportunity: Target biology: Subcellular location

subcellular_location_module <-
	list(
		## --- Create plots ---
		tar_target(plasma_membrane_hm, 
			plot_pm_hm(
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids,
				gesp = gesp_score,
				uniprot = all_uniprot,
				dc = params$data_commons
				)),
		tar_target(name = normal_plasma_membrane, command = write_heatmap(x = plasma_membrane_hm$pm, file_out = "../../output/opportunity_plasma_membrane.svg"), format = "file")
	)

###############################################################################
# Opportunity: Competitive Intelligence 
beacon_module <- 
	list(
		# tar_target(beacon_ci_drug, get_beacon_data(api = "competitive-landscape", entity_type = "drugs")),
		# tar_target(beacon_ci_trial, get_beacon_data(api = "competitive-landscape", entity_type = "trials")),		
		# ## --- Create plots ---
		# tar_target(trial_plt, extract_targets(x = beacon_api, y = beacon_trials_api, z = ensembl_ids)),
		# tar_target(portfolio_beacon, extract_portfolio(x = beacon_api, y = beacon_trials_api)),
		# tar_target(full_beacon_target_tb, extract_adc_rlt_targets(x = beacon_api)),
		# tar_target(name = portfolio_xls, writexl::write_xlsx(portfolio_beacon$drugs, "../../output/portfolio_beacon.xlsx"), format = "file"),
		# tar_target(name = portfolio_plt, command = write_svg(x = portfolio_beacon$plt_b, file_out = "../../output/ci_portfolio_plt.svg", w = 32.47/2, h = 13.1/2), format = "file"),
		# tar_target(name = ci_trial_plt, command = write_svg(x = trial_plt$plt, file_out = "../../output/ci_trial_plt.svg", w = 32.47/2, h = 13.1/2), format = "file"),	
		# tar_target(name = ci_preclinical_plt, command = write_svg(x = trial_plt$plt_b, file_out = "../../output/ci_preclinical_plt.svg", w = 32.47/2, h = 13.1/2), format = "file"),	
		## --- Create tables ---
		tar_target(modality_tb, get_modality_tb(x = beacon_api, p = params)),
		tar_target(modality_xls, write_xls(x = modality_tb, file_out = "../../output/opportunity_payload_pressure.xlsx"), format = "file")
		
		
		
		
	)

###############################################################################
# Efficacy
###############################################################################

###############################################################################
## Efficacy: Target abundance (LC-MS)
# Bug: ITGB8 in BRCA is the opposite sign of the DEG analysis below, volcano plot: gene missing normal tissue samples?
# Validation: used linkedomics to confirm volcano plot is correct
# Action: Drop plot till you get to bottom of bug
tumour_cptac_module <- 
	list(
		## --- Load data ---
		# tar_target(cptac_ibaq_raw, get_cptac_ibaq_raw(ensembl_id = ensembl_ids)),
		## --- Create plots ---
		# Scatterplot of medians (TvN), facet by indication
		tar_target(cptac_ibaq_plt, plot_cptac_tvn(x = cptac_ibaq, annotation = c(param_ls$positive_control_radio, consort_plt$data$SYMBOL))),
		tar_target(tumour_cptac_svg, command = write_svg(x = cptac_ibaq_plt, file_out = "../../output/tumour_cptac.svg", w = 32.47/1.5, h = 13.1/1.5), format = "file")
	)

###############################################################################
## Efficacy: Target enrichment (CPTAC LC-MS)
# Sanity checked with LinkedOmicsKB
tumour_cptac_deg_module <- 
	list(
		## --- Load data ---
		tar_target(cptac_deg, get_cptac_deg(dc = params$data_commons)),		
		tar_target(cptac_ibaq, get_cptac_ibaq(ensembl_id = all_ensgids, dc = params$data_commons)),
		# tar_target(xena_cptac_pheno, get_xena_cptac_pheno()),
		# tar_target(cbioportal_cptac_pheno, get_cbioportal_cptac_pheno()),
		# tar_target(xena_cptac_scna, get_xena_cptac_scna(ensembl_id = all_ensgids)),
		# tar_target(xena_cptac_mrna, get_xena_cptac_mrna(ensembl_id = all_ensgids)),	
		tar_target(linkedomics_data, download_linkedomics(dc = params$data_commons)), 
		tar_target(link_cptac_scna, get_linkedomics_tb(x = linkedomics_data, ensgid = all_ensgids)), 
		## --- Amplicon analysis ---
		tar_target(cptac_amplicon, plt_amplicon(scna = link_cptac_scna, ibaq = cptac_ibaq, keys = all_ensgids, target = params$a_target)),
		tar_target(cptac_amplicon_svg, command = write_svg(x = cptac_amplicon, file_out = "../../output/opportunity_amplicon.svg", w = 13.1/2, h = 13.1/2), format = "file"),
		
		## --- Create plots ---
		tar_target(cptac_volcano, 
			plot_volcano(
				deg = cptac_deg, 
				ibaq = cptac_ibaq, 
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids
			)),
		tar_target(tumour_cptac_v_svg, command = write_svg(x = cptac_volcano, file_out = "../../output/efficacy_cptac_vol.svg", w = 32.47/2, h = 13.1/2), format = "file"),
		tar_target(cptac_ibaq_plt2, plot_cptac_ibaq_mirror(x = cptac_ibaq, gene_filter = c("EPHA2", "MMP14", "CLDN4", "CEACAM5", "ERRB2", "FAP"))),
		tar_target(tumour_cptac_svg2, command = write_svg(x = cptac_ibaq_plt2, file_out = "../../output/efficacy_cptac2.svg", w = 32.47/1.5, h = 13.1/1.5), format = "file")		
	)

###############################################################################
# Efficacy: Target enrichment: mRNA (external)
tumour_mrna_deg_module <- 
	list(
		## --- Load data ---
		tar_target(exp_gene_tb, ucsc_toil_gene(ensembl_id = ensembl_ids)),
		tar_target(exp_gene_pheno_tb, ucsc_toil_pheno(x = exp_gene_tb, y = brca_hist)),
		## --- Calculate Earth Mover Distance ---
		tar_target(comparison_plan, get_comparison_plan(x = exp_gene_pheno_tb)),
		tar_target(
			name = gene_emd_max_i,
			command = 
				get_emd(
					pair_indices = c(comparison_plan$indications, comparison_plan$targets, comparison_plan$test_tissue),
					x = exp_gene_pheno_tb,
					perms = 1
				),
			pattern = map(comparison_plan),
			resources = tar_resources(crew = tar_resources_crew(controller = "my_local_controller")),
			error = "null", # continue on error
			iteration = "list" # ensures the results are structured cleanly
		),
		tar_target(
			name = gene_emd_max,
			command = dplyr::bind_rows(gene_emd_max_i)
		),
		tar_target(gene_emd_max_heat_static_plt, plot_static_heatmap(x = gene_emd_max, y = ensembl_ids, annotation = c(param_ls$positive_control_radio, consort_plt$data$SYMBOL))),
		tar_target(name = tumour_mrna_emd, command = write_heatmap(x = gene_emd_max_heat_static_plt, file_out = "../../output/tumour_mrna_emd.svg"), format = "file")	
	)



###############################################################################
# Efficacy: Target abundance: mRNA (external)
# Data: https://xenabrowser.net/datapages/?dataset=TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2&host=https%3A%2F%2Ftoil.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443
tumour_mrna_ab_module <- 
	list(
		## --- Load data ---
		tar_target(exp_gene_tb2, ucsc_toil_gene(ensembl_id = all_ensgids)),
		tar_target(exp_gene_pheno_tb2, ucsc_toil_pheno(x = exp_gene_tb2, y = brca_hist)),
		tar_target(ridge_tumour_plt, 
			plot_expression_ridge(
				x = exp_gene_pheno_tb2,
				keys = all_ensgids,
				target = params$a_target,
				plt_tumour = TRUE
			)
		), 
		tar_target(ridge_tumour_svg, write_svg(ridge_tumour_plt, file_out = "../../output/efficacy_tumor_xena_mrna.svg", w = 13.1, h = 13.1)),
		tar_target(ridge_normal_plt, 
			plot_expression_ridge(
				x = exp_gene_pheno_tb2,
				keys = all_ensgids,
				target = params$a_target,
				plt_tumour = FALSE
			)
		), 
		tar_target(ridge_normal_svg, write_svg(ridge_normal_plt, file_out = "../../output/safety_normal_xena_mrna.svg", w = 32.47/2, h = 13.1/2))
		# tar_target(exp_binary, get_binary_exp(x = exp_gene_pheno_tb2)),
		# tar_target(exp_binary_xls, write_binary_exp(x = exp_binary, y = all_ensgids, filters = consort_plt$data, file_out = "../../output/tumor_mrna_hpa.xlsx"), format = "file"),
		# tar_target(exp_binary_plt, plot_binary_exp(x = exp_binary, y = all_ensgids, filters = consort_plt$data)),
		# tar_target(exp_binary_svg, write_svg(exp_binary_plt, file_out = "../../output/tumor_mrna_hpa.svg"))
	)


###############################################################################
# Efficacy: Target enrichment: mRNA (mets)

tumour_mrna_met500_module <- 
	list(
		## --- Load data ---
		tar_target(met500_tb, ucsc_met500_download(annotations = all_ensgids)),
		## --- Create plot ---
		tar_target(met500_plt, 
			plot_met500(
				x = met500_tb, 
				y = all_ensgids, 
				id = params$a_target,
				annotation = params$proposal
			)),
		tar_target(tumour_mrna_met500, command = write_svg(x = met500_plt$a_plt, file_out = "../../output/efficacy_met500_mrna.svg", w = 32.47/2, h = 13.1/2), format = "file"),
		tar_target(tumour_mrna_met500_prop, command = write_svg(x = met500_plt$b_plt, file_out = "../../output/efficacy_met500_prop.svg", w = 13.1/2, h = 13.1/2), format = "file"),
		tar_target(tumour_mrna_met500_bee, command = write_svg(x = met500_plt$c_plt, file_out = "../../output/efficacy_met500_prop_beeswarm.svg", w = 32.47/2, h = 13.1/2), format = "file")
	)

###############################################################################
# Efficacy: scRNA-seq
# scRNA-seq based on CancerSCEM 2.0: an updated data resource of single-cell expression map across various human cancers | https://academic.oup.com/nar/article/53/D1/D1278/7845168
# TODO: Add Cancer Surface Atlas data (GESP)
# The Cancer Surfaceome Atlas integrates genomic, functional and drug response data to identify actionable targets - https://pmc.ncbi.nlm.nih.gov/articles/PMC9940627/#F2

scrna_module <- 
	list(
		## --- Load data ---
		tar_target(sample_file, file.path(params$data_commons, "CancerSCEM_DEGs/CancerSCEM-Browse-Table.csv"), format = "file"),
		tar_target(sample_ids, get_sample_ids(x = sample_file)),
		# Get samples with valid URLs
		tar_target(url_ls, get_urls(sample_ids)),
		# Download all files in parallel
		tar_target(
			downloaded_file,
			command = {
			  download_deg_file(url_ls, output_dir = file.path(params$data_commons, "CancerSCEM_DEGs/"))
			},
			pattern = map(url_ls),
			format = "file"
		),
		## --- Process data ---
		tar_target(deg_filter, filter_deg_file(x = downloaded_file, y = all_ensgids)),
		# Meta p-value by indication and other summaries
		tar_target(scrna_meta, get_scrna_meta_anal(x = deg_filter, indications = sample_file)),
		tar_target(scrna_meta_forest, get_scrna_meta_forest(x = deg_filter,  indications = sample_file, target = params$a_target, file_out = "../../output/opportunity_scrna_forest.svg")),
		## --- Create plots ---
		tar_target(scrna_meta_plt, plot_scrna_meta_anal(x = scrna_meta, annotation = params$proposal)),
		tar_target(scrna_ith_plt, plot_gesp(x = gesp_ith, ensembl_id_df = all_ensgids, annotation = params$proposal, target = params$a_target)),
		tar_target(name = scrna_meta_svg, command = write_svg(x = scrna_meta_plt, file_out = "../../output/opportunity_scrna_deg.svg"), format = "file"),
		tar_target(name = scrna_ith_svg, command = write_svg(x = scrna_ith_plt$a_plt, file_out = "../../output/opportunity_scrna_ith.svg", w = 32.47/2, h = 13.1/2), format = "file"),
		tar_target(name = scrna_ith_svgb, command = write_svg(x = scrna_ith_plt$b_plt, file_out = "../../output/scmrna_ith_cldn4.svg", w = 16.28, h = 13.1), format = "file"),		
		tar_target(name = scrna_ith_svgc, command = write_svg(x = scrna_ith_plt$c_plt, file_out = "../../output/scmrna_tme_panel.svg", w = 32.47/2, h = 13.1/2), format = "file")		
	)


###############################################################################
# Efficacy: Target biology: OpenTargets

opentargets_module <- 
	list(
		tar_target(ot_pmc_ls, get_open_targets_PMC_data(x = all_ensgids)),
		tar_target(ot_hall_ls, get_open_targets_hallmarks_data(x = all_ensgids)),
		tar_target(ot_depmap_ls, get_open_targets_depmap_data(x = all_ensgids)),
		tar_target(ot_comp_ls, get_open_targets_comp_data(x = all_ensgids)),
		tar_target(ot_tract_ls, get_open_targets_tract_data(x = all_ensgids)),
		tar_target(ot_pmc_plt, 
			plot_ot_pmc(
				pmc = ot_pmc_ls, 
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids
			)),
		tar_target(pmc_plt, 
			get_pmc_plt(
				pmc = ot_pmc_ls, 
				highlight = query_ensgids
		)), 	
		tar_target(pmc_svg, command = write_svg(x = pmc_plt, file_out = "../../output/opportunity_pmc.svg"), format = "file"), 
		tar_target(name = tumour_pmc_lit, command = write_heatmap(x = ot_pmc_plt$plt_a, file_out = "../../output/efficacy_pmc_lit.svg"), format = "file"),	
		tar_target(ot_tract_plt, 
			plot_ot_tract(
				x = ot_tract_ls, 
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids
			)),
		tar_target(name = commercial_tractability, command = write_heatmap(x = ot_tract_plt, file_out = "../../output/commercial_tractability.svg"), format = "file"),		
		tar_target(ot_depmap_plt, 
			plot_ot_depmap(
				x = ot_depmap_ls, 
				ci = reference_targets_tb,
				precedent = reference_ensgids, 
				highlight = query_ensgids,
				use_med = FALSE
			)),
		tar_target(name = commercial_depmap, command = write_heatmap(x = ot_depmap_plt, file_out = "../../output/efficacy_depmap.svg"), format = "file")			
	)

###############################################################################
# Rank aggregation  
###############################################################################
ranking_module <- 
	list(
		# Efficacy: high mRNA-deg
		tar_target(mrna_ranks, get_mrna_ranks(seer = seer_tb)),
		# Efficacy: high MET500 
		tar_target(met500_ranks, get_met500_ranks(x = met500_tb, seer = seer_tb)),
		# Efficacy: high LC-MS iBAQ 
		tar_target(cptac_ranks, get_cptac_ranks(x = cptac_deg, y = cptac_ibaq, z = ensembl_ids, seer = seer_tb)),		
		# Efficacy: scRNA-deg
		tar_target(scrna_ranks, get_scrna_ranks(x = scrna_meta, seer = seer_tb)),
		# Efficacy: OT pubmed
		tar_target(ot_pmc_ranks, get_ot_pmc_ranks(x = ot_pmc_ls, y = ensembl_ids)), 	
		# Efficacy: OT depmap
		tar_target(ot_depmap_ranks, get_ot_depmap_ranks(x = ot_depmap_ls, y = ensembl_ids)),		
		# Safety: high tau (done)
		# Safety: low IHC/mrna/LC-MS - TODO: missing PaxDb & healthy CPTAC
		tar_target(healthy_exp_ranks, get_safety_exp_ranks(ihc = w_ihc, hpa = w_hpa, gtex = w_gtex, w_mrna = hpa_gtex_plt$weighted_mu)),
		# Opportunity: low tau in indications (done)
		# Opportunity: amplicon prevalence (done) 
		# Opportunity: IHC prevalence
		tar_target(tumour_ihc_ranks, get_tumour_ihc_ranks(x = hpa_overview_ls, y = ensembl_ids)),
		# Opportunity: beacon/ci (todo)
		# Opportunity: subcellular (todo)
		tar_target(aggregate_rank_ls, aggregator(
			x = list(
				mrna_deg = mrna_ranks,
				scrna_deg = scrna_ranks,
				met500 = met500_ranks,
				cptac = cptac_ranks,
				hpa_ihc = tumour_ihc_ranks,
				healthy_exp = healthy_exp_ranks,
				taus = tau_gene,
				scnas = scna_rank,
				ot_pmc = ot_pmc_ranks,
				ot_depmap = ot_depmap_ranks
			)
		)), 
		tar_target(aggregate_rank_plt, get_aggregate_rank_plt(x = aggregate_rank_ls, annotation = consort_plt$data$SYMBOL)),
		tar_target(aggregate_rank_svg, command = write_heatmap(x = aggregate_rank_plt$a_plt, file_out = "../../output/aggregate_heatmap.svg"), format = "file"),
		tar_target(aggregate_rank_csv, write_xls(x = aggregate_rank_plt$a_tb, file_out = "../../output/aggregate_heatmap.xlsx"), format = "file"), 
		tar_target(aggregate_rank_chr_plt, get_ternary_plot(x = aggregate_rank_ls, annotation = consort_plt$data$SYMBOL)),
		tar_target(aggregate_rank_chr_svg, command = write_svg(x = aggregate_rank_chr_plt, file_out = "../../output/aggregate_scatter.svg",  w = 32.47/2, h = 13.1/2), format = "file")
	)


###############################################################################
# a_module <- 
	# list(
		# ## --- Load data ---
		# ## --- Create plots ---
		# ## --- Create reports
	
	# )
	
###############################################################################


