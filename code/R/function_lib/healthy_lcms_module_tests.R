# library(testthat)
# testthat::test_file("healthy_lcms_module_tests.R")


# Because the function reads from an excel file, we must mock that behavior
# by creating a new function that accepts data frames directly.
# This makes the unit tests independent of external files.

get_gtex_weighted_from_data <- function(abundance_df, meta_df, y, ebrt) {
  
  # This inner function is a direct copy of the original,
  # but with readxl::read_excel calls removed.
  
  ## --- Dependencies ---
  library(dplyr)
  
  ## --- Prepare data ---
  out <- abundance_df
  meta <- meta_df
  
  ## --- Reorder/annotate data ---
  annot <- 
    meta |>
    dplyr::select(`GTEx ID`, `Sample`) |>
    dplyr::distinct(.keep_all = TRUE)
  
  to_plot <- 
    out |>
    dplyr::filter(gene.id %in% y$ENSGID) |>
    dplyr::select(!gene.id.full) |>
    dplyr::mutate(across(where(is.character), ~na_if(., "NA"))) |>
    dplyr::mutate_at(vars(contains("GTEX-")), ~ (as.numeric(.))) |>
    tidyr::pivot_longer(!gene.id, names_to = "GTEx ID", values_to = "abundance") |>
    dplyr::filter(!grepl("reference", `GTEx ID`)) |>
    tidyr::separate(col = `GTEx ID`, into = c("GTEx ID", "replicate_id"), sep = "\\.\\.\\.") |>
    dplyr::left_join(annot, by = "GTEx ID") |>
    dplyr::left_join(y, by = c("gene.id" = "ENSGID")) |>
    dplyr::rename("ENSGID" = "gene.id") |>
    dplyr::relocate("SYMBOL") |>
    dplyr::relocate("Sample", .after = "SYMBOL") |>
    dplyr::filter(!is.na(abundance)) |>
    dplyr::group_by(`GTEx ID`, SYMBOL) |>
    dplyr::summarise(abundance = mean(abundance, na.rm = TRUE)) |>
    dplyr::left_join(annot, by = "GTEx ID") |>
    dplyr::group_by(SYMBOL, Sample) |>
    dplyr::summarise(abundance = median(abundance, na.rm = TRUE)) |>
    dplyr::select(SYMBOL, Sample, abundance) 
  
  ## --- Add EBRT ---
  wahl_data <- 
    ebrt |>
    dplyr::mutate(EBRT_bicycle = ifelse(is.na(EBRT_bicycle), EBRT_limits_gy, EBRT_bicycle)) |>
    tidyr::separate_longer_delim(GTEX, delim = "\\|") |>
    dplyr::select(EBRT_bicycle, GTEX)
  
  to_plot <- 
    to_plot |>
    dplyr::left_join(wahl_data, by = c("Sample" = "GTEX")) 
  
  ## --- Remove two tissue: artery and testis (requested by TSM) ---
  to_plot <-
    to_plot |>
    dplyr::filter(!grepl("Artery|Testis", Sample)) 
  
  ## --- Get weighted mean of 1/EBRT ---
  top_ebrt <- max(to_plot$EBRT_bicycle, na.rm = TRUE)
  
  to_plot <- 
    to_plot |>
    tidyr::replace_na(list(EBRT_bicycle = top_ebrt)) |>
    dplyr::mutate(w = 1/EBRT_bicycle) |>
    dplyr::group_by(SYMBOL) |>
    dplyr::summarise(
      mu_w = weighted.mean(x = abundance, w = w, na.rm = TRUE)
    ) |>
    dplyr::arrange(mu_w)
  
  return(to_plot)
}


# testthat::test_that("get_gtex_weighted calculates weighted abundance correctly", {
  
  # # 1. SETUP: Create mock data for all inputs
  
  # # Mock for the "F protein normalized abundance" sheet
  # mock_abundance_df <- tibble::tribble(
    # ~gene.id,       ~gene.id.full, ~`GTEX-SAMP1...1`, ~`GTEX-SAMP1...2`, ~`GTEX-SAMP2...1`, ~`GTEX-SAMP3...1`,
    # "ENSG001", "ENSG001_full",               10,               14,              100,               50,
    # "ENSG002", "ENSG002_full",               20,               NA,              200,               60,
    # "ENSG003", "ENSG003_full",              999,              999,              999,              999  # This gene will be filtered out
  # )
  
  # # Mock for the "A experimental design" sheet
  # mock_meta_df <- tibble::tribble(
    # ~`GTEx ID`,    ~Sample,
    # "GTEX-SAMP1",     "Lung",
    # "GTEX-SAMP2",    "Liver",
    # "GTEX-SAMP3",   "Artery"  # This tissue will be filtered out
  # )
  
  # # Mock for the 'y' (ensembl_ids) parameter
  # mock_ensembl_ids <- tibble::tribble(
    # ~ENSGID,   ~SYMBOL,
    # "ENSG001",   "GENE1",
    # "ENSG002",   "GENE2"
  # )
  
  # # Mock for the 'ebrt' parameter
  # mock_ebrt_tb <- tibble::tribble(
    # ~GTEX, ~EBRT_bicycle,
    # "Lung",            10,
    # "Liver",           20,
    # "Spleen",          NA    # To test NA handling
  # )
  
  # # 2. EXECUTION: Run the function with the mock data
  # result <- get_gtex_weighted_from_data(
    # abundance_df = mock_abundance_df,
    # meta_df = mock_meta_df,
    # y = mock_ensembl_ids,
    # ebrt = mock_ebrt_tb
  # )
  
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

# testthat::test_that("get_gtex_weighted handles NA EBRT values correctly", {
  
  # # SETUP: Use data where a tissue has an NA EBRT value
  # mock_abundance_df <- tibble::tribble(
    # ~gene.id, ~gene.id.full, ~`GTEX-SAMP1...1`, ~`GTEX-SAMP2...1`,
    # "ENSG001", "ENSG001_full",               10,              100,
  # )
  # mock_meta_df <- tibble::tribble(
    # ~`GTEx ID`,    ~Sample,
    # "GTEX-SAMP1",     "Lung",
    # "GTEX-SAMP2",   "Spleen", # This tissue has an NA EBRT
  # )
  # mock_ensembl_ids <- tibble::tribble(~ENSGID, ~SYMBOL, "ENSG001", "GENE1")
  # mock_ebrt_tb <- tibble::tribble(~GTEX, ~EBRT_bicycle, "Lung", 10, "Spleen", NA)
  
  # # EXECUTION
  # result <- get_gtex_weighted_from_data(
    # abundance_df = mock_abundance_df,
    # meta_df = mock_meta_df,
    # y = mock_ensembl_ids,
    # ebrt = mock_ebrt_tb
  # )
  
  # # EXPECTATIONS
  # # The function should find the max non-NA EBRT value, which is 10.
  # # Spleen's NA EBRT will be replaced with 10.
  # # Both Lung and Spleen will have a weight of 1/10 = 0.1.
  # # Weighted mean for GENE1 = (10 * 0.1 + 100 * 0.1) / (0.1 + 0.1)
  # #                         = (1 + 10) / 0.2 = 11 / 0.2 = 55
  # expected_mu_w <- 55.0
  
  # testthat::expect_equal(result$mu_w, expected_mu_w, tolerance = 1e-6)
# })

