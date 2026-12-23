library(tmod)
data(Egambia)
data(tmod)
context("Visualisations")


test_that("ggEvidencePlot works", {
  skip_if_not_installed("vdiffr")

  genesets <- data.frame(
    gene_symbol = paste0("gene", 1:10),
    geneset = c(rep("diseaseA", 3), rep("diseaseB", 3), rep("diseaseC", 4))
  )
  ranked_genes <- paste0("gene", 1:10)

  tmod_db <- makeTmodFromDataFrame(genesets)

  p <- ggEvidencePlot(
    ranked_genes,
    m = c("diseaseA", "diseaseB"),
    mset = tmod_db,
    gene.labels = FALSE
  )

  vdiffr::expect_doppelganger("ggEvidencePlot", p)
})

test_that("ggPanelplot works without tidyr warnings or errors", {
  res_tt <- read.csv("sample_results.csv", stringsAsFactors = FALSE)
  r1 <- tmodCERNOtest(res_tt$GENE_SYMBOL[order(res_tt$adj.P.Val)])
  r2 <- tmodCERNOtest(res_tt$GENE_SYMBOL[order(abs(res_tt$logFC), decreasing = TRUE)])
  res <- list(c1 = r1, c2 = r2)

  expect_no_warning(
    p <- ggPanelplot(res, filter_row_q = 0.05, filter_row_auc = 0.5),
    class = "warning"
  )
  expect_s3_class(p, "ggplot")
  expect_no_warning(b <- ggplot2::ggplot_build(p), class = "warning")
  expect_gt(nrow(b$data[[1]]), 0)

  sg <- tmodDecideTests(res_tt$GENE_SYMBOL, lfc = res_tt$logFC, pval = res_tt$adj.P.Val)
  sgenes <- list(c1 = sg[[1]], c2 = sg[[1]])

  expect_no_warning(
    p_sg <- ggPanelplot(res, sgenes = sgenes, filter_row_q = 0.05, filter_row_auc = 0.5),
    class = "warning"
  )
  expect_s3_class(p_sg, "ggplot")
  expect_no_warning(b_sg <- ggplot2::ggplot_build(p_sg), class = "warning")
  expect_gt(nrow(b_sg$data[[1]]), 0)
})
