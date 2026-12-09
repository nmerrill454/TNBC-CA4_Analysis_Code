# Input gene sets for the two enrichment analyses

The CA4 response analysis reports two enrichment results that are easy to
confuse because they were run on different input sets. They are not two views of
the same list, and their outputs should not be compared term by term.

| Analysis | Tool | Input set |
|---|---|---|
| GO overrepresentation | PANTHER | Genes correlated with CA4 response in the **RNA-seq** data only |
| Network / interaction analysis | STRING | The **RPPA proteins plus the RNA-seq genes** correlated with CA4 response |

The RNA-only set is the one tabulated in the model annotation supplementary
table. The combined RPPA + RNA set is the one behind the STRING network panel.
Because the STRING input is the larger set, it contains nodes that have no row
in the PANTHER output, and the two analyses differ in their background
assumptions as well as their inputs: PANTHER tests overrepresentation against a
whole-genome background, while STRING scores functional association among the
submitted proteins.

Neither analysis includes DNA variant features; see `exome_identity_qc.md`.
