# ---------------------------------------------------------------------------
# 02_chemotherapy_average.R
#
# Average response to the cytotoxic chemotherapy agents in the library, the
# correlation of each agent with that average, and the molecular correlates of
# the average response.
#
# Produces: Fig. 3 and the chemotherapy panel of Supplementary Fig. 1.
# ---------------------------------------------------------------------------

library(readxl)

response_file   <- "data/dss3_readouts.xlsx"
molecular_file  <- "data/molecular_characterization.xlsx"
platform        <- "RPPA"
## The cytotoxic chemotherapy agents among the prioritized compounds.
chemo_agents    <- c("Doxorubicin (Adriamycin), Doxorubicin (hydrochloride)",
                     "Daunorubicin HCl", "Mitoxantrone HCl", "Gemcitabine",
                     "SN-38", "Camptothecin", "Topotecan HCl", "Eribulin Mesylate",
                     "Paclitaxel, UM-0000029", "Cabazitaxel", "Vinblastine sulfate",
                     "Vincristine sulfate", "Docetaxel")

response <- read_excel(response_file)
stopifnot(all(chemo_agents %in% names(response)))

## ---- chemotherapy average -----------------------------------------------
chemo <- as.matrix(response[, chemo_agents])
chemo_average <- rowMeans(chemo, na.rm = TRUE)

## Each agent against the average (Supplementary Fig. 1).
per_agent <- data.frame(
  agent = chemo_agents,
  r     = apply(chemo, 2, function(x) cor(x, chemo_average, use = "complete.obs")),
  row.names = NULL
)
per_agent$r_squared <- per_agent$r^2

## ---- molecular correlates of the average --------------------------------
molecular <- read_excel(molecular_file, sheet = platform)
stopifnot(identical(molecular[[1]], response[[1]]))
features <- as.matrix(molecular[, -1])

tests <- apply(features, 2, function(x) cor.test(x = x, y = chemo_average))
correlates <- data.frame(
  feature  = colnames(features),
  platform = platform,
  r        = vapply(tests, function(t) unname(t$estimate), numeric(1)),
  p        = vapply(tests, function(t) t$p.value, numeric(1)),
  row.names = NULL
)
correlates$fdr <- p.adjust(correlates$p, method = "fdr")

write.csv(per_agent,  "chemotherapy_agent_vs_average.csv", row.names = FALSE)
write.csv(correlates, "chemotherapy_average_correlates.csv", row.names = FALSE)
