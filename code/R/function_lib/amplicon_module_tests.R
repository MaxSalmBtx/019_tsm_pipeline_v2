# library(testthat)
# testthat::test_file("amplicon_module_tests.R")

## Literature
# Targeted therapeutic strategies for Nectin-4 in breast cancer: Recent advances and future prospects - https://www.sciencedirect.com/science/article/pii/S0960977624001693
#Abstract 7227: NECTIN4-amplified breast cancer targeted by Zelenectide Pevedotin: Amplification and expression are frequent, concordant, and stable | https://aacrjournals.org/cancerres/article/86/7_Supplement/7227/781330/Abstract-7227-NECTIN4-amplified-breast-cancer
## NECTIN4 Amplification Is Frequent in Solid Tumors and Predicts Enfortumab Vedotin Response in Metastatic Urothelial Cancer | https://ascopubs.org/doi/10.1200/JCO.23.01983#sec-2



# testthat::test_that("get_gtex_weighted calculates weighted abundance correctly", {
  
	# # Create a sample data frame of Ensembl IDs for TP53 and PTEN
	# my_genes <- data.frame(
		# GENEID = c("ENSG00000143217", "ENSG00000141736"),
		# ENSGID = c("ENSG00000143217", "ENSG00000141736"),
		# SYMBOL = c("NECTIN4", "ERBB2")
	# )

	# # Retrieve ASCAT2 copy number data for these genes

	# # 2. EXECUTION: Run the function with the mock data
	# ascat_data <- get_ascat_data(ensembl_id_df = my_genes)
	# ascat_ranks <- get_ascat_ranks(x = ascat_data)
	# ascat_filters <- apply_ascat_ranks(x = ascat_ranks)
  
  # # 3. EXPECTATIONS: Verify the output
  
  # # --- Check structure and content ---
  # testthat::expect_s3_class(result, "tbl_df")
  # testthat::expect_equal(nrow(result), 2)
  # testthat::expect_equal(names(result), c("SYMBOL", "mu_w"))
  # testthat::expect_true(all(c("GENE1", "GENE2") %in% result$SYMBOL))
  
  # # --- Manually calculate the expected weighted mean for GENE1 ---
  # # Abundance in Lung: mean(10, 14) = 12. EBRT = 10, weight = 1/10 = 0.1
  # # Abundance in Liver: 100. EBRT = 20, weight = 1/20 = 0.05
  # # Artery data is filtered out.
  # # Weighted mean for GENE1 = (12 * 0.1 + 100 * 0.05) / (0.1 + 0.05)
  # #                         = (1.2 + 5) / 0.15 = 6.2 / 0.15 = 41.333...
  # expected_mu_w_gene1 <- 41.333333
  
  # # --- Manually calculate for GENE2 ---
  # # Abundance in Lung: mean(20, NA) = 20. EBRT = 10, weight = 0.1
  # # Abundance in Liver: 200. EBRT = 20, weight = 0.05
  # # Weighted mean for GENE2 = (20 * 0.1 + 200 * 0.05) / (0.1 + 0.05)
  # #                         = (2 + 10) / 0.15 = 12 / 0.15 = 80
  # expected_mu_w_gene2 <- 80.0
  
  # # --- Check the calculated values ---
  # gene1_result <- result |> dplyr::filter(SYMBOL == "GENE1")
  # gene2_result <- result |> dplyr::filter(SYMBOL == "GENE2")
  
  # testthat::expect_equal(gene1_result$mu_w, expected_mu_w_gene1, tolerance = 1e-6)
  # testthat::expect_equal(gene2_result$mu_w, expected_mu_w_gene2, tolerance = 1e-6)
  
  # # --- Check sorting ---
  # # The output should be sorted by mu_w in ascending order
  # testthat::expect_equal(result$SYMBOL, c("GENE1", "GENE2"))
# })

