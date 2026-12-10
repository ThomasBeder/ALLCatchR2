# ALLCatchR2 1.1.1

## Bug fixes

* Fixed incorrect imputation of classifier genes that are missing from the
  input count matrix (#2, @jasonho1308). The reference values were filled into
  the imputation matrix column-wise instead of row-wise. With more than one
  sample and more than one missing gene, the imputed columns therefore held
  values from other genes, and these values differed between samples. Each
  imputed gene now gets its own reference value in every sample.

  Affects `allcatchr_1.1()`, `allcatchr_lineage()` and `allcatchr_projectTALL()`.
  Single-sample runs and inputs with no missing classifier genes are not
  affected. For multi-sample inputs with missing genes, subtype scores and
  predictions may differ from earlier versions, so we recommend re-running
  these analyses.
