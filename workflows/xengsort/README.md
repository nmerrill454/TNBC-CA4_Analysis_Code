# PDX host/graft read separation

The eight PDX samples were sequenced from xenograft tissue and contain mouse
reads. Before either nf-core pipeline was run, reads were classified with
xengsort and only reads assigned to the **graft** (human) class were carried
forward. The sample sheets in `../rnaseq/` and `../wes/` therefore point at
`*-graft.1.fq.gz` / `*-graft.2.fq.gz` for those eight samples and at the raw
FASTQ files for the 27 cell lines.

## Version and references

| | |
|---|---|
| xengsort | 1.5.0.3 |
| k-mer size | 25 |
| Graft (human) | Ensembl release 104, `Homo_sapiens.GRCh38.dna.toplevel.fa.gz` |
| Host (mouse) | Ensembl release 104, `Mus_musculus.GRCm39.dna.toplevel.fa.gz` |

## Commands

Build the combined index once. `-n` sets the hash table capacity; it affects
memory use, not classification.

```bash
xengsort index \
    --index xengsort_index \
    -G Homo_sapiens.GRCh38.dna.toplevel.fa.gz \
    -H Mus_musculus.GRCm39.dna.toplevel.fa.gz \
    -k 25 \
    -n 4496607845
```

Then classify each PDX sample against that index:

```bash
xengsort classify \
    --index xengsort_index \
    --fastq <sample>_R1.fastq \
    --pairs <sample>_R2.fastq \
    --prefix <sample>
```

This writes one FASTQ pair per class. Only the `graft` pair was used; `host`,
`both`, `neither` and `ambiguous` were discarded.

## Measured host content

| Assay | Mouse (host) reads | Ambiguous ("both") class |
|---|---|---|
| WES | 0.039% mean (0.006-0.093%) | 0.01% |
| RNA-seq | 1.004% mean (0.404-1.655%) | 2.94% (1.66-4.70%) |

The ambiguous class was excluded from both. For RNA-seq, where that class is
large enough to matter, its composition was checked: approximately 95% is
rDNA-region lncRNA and SRP RNA, only about 25% maps to human transcripts at all,
and 26 checked cancer genes contribute 0.000% of it.

The eight PDX samples are: `PDX2001075184PEP38-31`, `PDX2001075248LNP108-8`,
`PDX24009040P3`, `PDX24009040P4`, `PDX3402P308-30`, `PDX4110P210-17`,
`PDXBC3P29-10`, `VARI068HighPassagePDX9-4`.
