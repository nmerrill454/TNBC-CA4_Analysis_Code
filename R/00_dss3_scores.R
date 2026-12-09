# ---------------------------------------------------------------------------
# 00_dss3_scores.R
#
# Drug sensitivity scores (DSS3) from the fitted dose-response curves.
#
# Uses the DSS R package (version 1.2; Yadav and Aittokallio, Institute for
# Molecular Medicine Finland):
#   Yadav B, Pemovska T, Szwajda A, et al. Quantitative scoring of differential
#   drug sensitivity for individually optimized anticancer therapies.
#   Sci Rep 2014;4:5193.
#
# The package is not on CRAN; install the archive distributed with that paper:
#   install.packages("DSS_1.2.tar.gz", repos = NULL, type = "source")
#
# Produces: the DSS3 values used throughout the manuscript (supplementary DSS3
# table), which are the input to every other script here.
# ---------------------------------------------------------------------------

library(DSS)

## ---- input ---------------------------------------------------------------
## One row per model-compound pair, from the curve fitting in CDD Vault:
##   EC50 (c), Hill slope (b), maximum response (a), and the minimum and
##   maximum concentrations tested. Concentrations are in nM.

fits <- read.csv("data/dose_response_fits.csv")

## The DSS function expects the five columns in this order:
##   IC50, SLOPE, MAX response, minimum concentration, maximum concentration.
## Minimum response (d) defaults to 0; supply a sixth column if that is not so.
rdata <- as.matrix(fits[, c("EC50", "Hill.Slope", "Max.Response", "Min", "Max")])

## ---- scores --------------------------------------------------------------
## y           activity threshold for percent inhibition (package default 10)
## DSS.type    1, 2 or 3; DSS3 normalizes for the concentration range tested
## concn.scale 1e-9 because concentrations are nanomolar
## log         FALSE because concentrations are not on a log10 scale

scores <- DSS(rdata       = rdata,
              y           = 10,
              DSS.type    = 3,
              concn.scale = 1e-9,
              log         = FALSE)

out <- cbind(fits[, c("Model.Name", "Synonyms")], scores)
write.csv(out, "dss3_scores.csv", row.names = FALSE)

## Reshape to the matrix used by the other scripts (rows = models,
## columns = compounds).
wide <- reshape(out[, c("Model.Name", "Synonyms", "DSS")],
                idvar = "Model.Name", timevar = "Synonyms", direction = "wide")
write.csv(wide, "dss3_matrix.csv", row.names = FALSE)
