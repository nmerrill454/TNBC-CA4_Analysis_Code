# ---------------------------------------------------------------------------
# 01_molecular_correlates.R
#
# Pearson correlations between drug response (DSS3) and each molecular readout,
# with Benjamini-Hochberg FDR correction.
#
# Produces: the significant correlates shown in Figs. 2-4 and listed in the
# supplementary correlate table.
#
# FDR scope: in the paper, p values are corrected within each compound,
# separately for each molecular platform. Each platform is a separate family of
# tests; a feature's FDR therefore depends on how many features that platform
# measured, not on the total across platforms. The grouping below is explicit
# so that the scope does not change if several platforms are rbind()ed together.
#
# DNA variants: correlations between DSS3 and damaging / ClinVar-annotated
# variant carrier status were computed with this script during revision but are
# NOT reported in the paper. Three exomes (BT-549, MDA-MB-231, MDA-MB-436)
# failed sample-identity QC, and the surviving correlates on the remaining 32
# models did not support a reportable claim. See docs/exome_identity_qc.md.
# The "DNA" platform option is kept here so the analysis can be repeated, not
# because its output appears in the manuscript.
# ---------------------------------------------------------------------------

library(readxl)

## ---- inputs --------------------------------------------------------------
## Molecular readouts: rows = models, columns = features (genes or proteins).
## Drug response:      rows = models (same order), columns = compounds.
## Both are the published supplementary tables.

molecular_file <- "data/molecular_characterization.xlsx"
response_file  <- "data/dss3_readouts.xlsx"
platform       <- "NanoString"   # sheet name: NanoString, RNAseq, RPPA or DNA
fdr_cutoff     <- 0.05

molecular <- read_excel(molecular_file, sheet = platform)
response  <- read_excel(response_file)

## The first column of each file holds the model name; check the two agree.
stopifnot(identical(molecular[[1]], response[[1]]))
features  <- as.matrix(molecular[, -1])
storage.mode(features) <- "numeric"
compounds <- names(response)[-1]

## Drop features that cannot be correlated: all missing, or no variation across
## models (constant RPPA readouts, variants carried by every model or none).
usable <- apply(features, 2, function(x) {
  ok <- is.finite(x)
  sum(ok) >= 3 && stats::sd(x[ok]) > 0
})
if (any(!usable)) {
  message(sprintf("%d of %d %s features dropped (constant or all missing)",
                  sum(!usable), length(usable), platform))
}
features <- features[, usable, drop = FALSE]

## ---- correlations --------------------------------------------------------
correlate_one_drug <- function(drug) {
  dss   <- response[[drug]]
  tests <- apply(features, 2, function(x) cor.test(x = x, y = dss))
  data.frame(
    compound  = drug,
    feature   = colnames(features),
    platform  = platform,
    n         = vapply(tests, function(t) unname(t$parameter) + 2L, numeric(1)),
    r         = vapply(tests, function(t) unname(t$estimate), numeric(1)),
    p         = vapply(tests, function(t) t$p.value, numeric(1)),
    row.names = NULL
  )
}

results <- do.call(rbind, lapply(compounds, correlate_one_drug))

## FDR correction within each compound within each platform, as in the paper.
results$fdr <- ave(results$p, results$compound, results$platform,
                   FUN = function(p) p.adjust(p, method = "fdr"))

significant <- results[!is.na(results$fdr) & results$fdr < fdr_cutoff, ]
significant <- significant[order(significant$compound, significant$fdr), ]

## ---- outputs -------------------------------------------------------------
write.csv(results,     "correlates_all.csv",         row.names = FALSE)
write.csv(significant, "correlates_significant.csv", row.names = FALSE)

cat(sprintf("%d features x %d compounds tested on %s; %d significant at FDR < %.2f\n",
            ncol(features), length(compounds), platform, nrow(significant), fdr_cutoff))
