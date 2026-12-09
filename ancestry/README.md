# Genetic ancestry inference

Continental ancestry proportions for the models were estimated from the exome
variant calls by supervised ADMIXTURE against 1000 Genomes reference
populations. `ancestry_admixture.sh` records the procedure as run.

## Settings

| | |
|---|---|
| ADMIXTURE | v1.4.0, supervised mode |
| K | 4 (AFR, EUR, EAS, SAS) |
| Markers | ~29,000 exome sites shared with the reference panel |
| LD pruning | PLINK `--indep-pairwise 50 5 0.2` |
| Contamination / heterozygosity QC | somalier v0.3.5 (CHARR) |

## Reference panel

The 1000 Genomes high-coverage (30x) GRCh38 callset from the New York Genome
Center, 3,202 samples (Byrska-Bishop et al., *Cell* 2022), obtained from the
PLINK 2 resources page as the "2022-08-04 Byrska-Bishop et al." callset.

- https://www.internationalgenome.org/data-portal/data-collection/30x-grch38
- https://www.cog-genomics.org/plink/2.0/resources

Four superpopulations were used as the supervised reference. AMR was not used,
because admixed American ancestry cannot be modelled as a distinct ancestral
component against these four.

| Superpopulation | Populations |
|---|---|
| AFR | YRI, LWK, GWD, MSL, ESN |
| EUR | GBR, CEU, TSI, IBS |
| EAS | CHB, JPT, CHS, CDX, KHV |
| SAS | GIH, PJL, BEB, STU, ITU |

Population definitions: https://www.internationalgenome.org/category/population/

Note that the admixed African-ancestry populations (ASW, ACB) and FIN are
excluded, so each superpopulation is represented by its least admixed
populations.

## Interpretation

Ancestry proportions are reported per model in the model annotation
supplementary table. Three caveats stated in the Methods apply: these are
exome-based estimates on tumour-derived material without matched normals;
Native American ancestry cannot be estimated with this reference; and HCC70
could not be assigned because of contamination. The three libraries described in
`../docs/exome_identity_qc.md` should be read with that document in hand.
