# Capture interval BED: hg19 to GRCh38

`SeqCap_EZ_Exome_v3_capture.GRCh38.bed.gz` is the SeqCap EZ Exome v3 capture
design used for this cohort, lifted from hg19 to GRCh38 on 2026-09-15.

Roche and UCSC distribute this kit's design for hg19 only, so the supplied hg19
BED was lifted locally with UCSC `liftOver` and the `hg19ToHg38.over.chain`
chain file.

## Result, confirmed against the deposited file

| | |
|---|---|
| Intervals in, hg19 | 368,146 |
| Intervals mapped | 367,731 (99.89%) |
| Target bases retained | 64,179,063 bp (64.18 Mb) |
| Contigs | 34, all `chr`-prefixed, all present in the GATK GRCh38 reference |
| Sort order | coordinate-sorted, no overlapping out-of-order records |

64.18 Mb matches the kit's nominal 64 Mb design size, so the lift did not lose a
material fraction of the target.

Ten of the 34 contigs are alt or random contigs (for example
`chr15_KI270850v1_alt`, `chr1_KI270706v1_random`). These are present in the GATK
GRCh38 bundle used as the sarek reference, so the intervals are valid; they
contribute a small fraction of the target.

`intervals:` in `sarek_params.yaml` points at this file.
