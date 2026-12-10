# Rat: which assembly and gene annotation

**Date:** 2026-12-10, for [#236](https://github.com/liuhlab/liulab-genome/issues/236) under the
map [#235](https://github.com/liuhlab/liulab-genome/issues/235). **Method:** the providers' own
directory listings, APIs, assembly reports and file headers, read on the day. The GTF's column 1
and the FASTA headers were read by streaming the files, or ranged requests for them, through
`gzip -dc`. No genome was saved to disk. Sizes are the `Content-Length` of a HEAD request. No
package code was involved.

**Answer: GRCr8, with Ensembl release 116 as the default annotation and Ensembl's own soft-masked
top-level FASTA as the source.** All 26 sequence names in the GTF are among the 77 top-level
sequences in Ensembl's FASTA.
UCSC has no native GRCr8 build, so `ucsc_name` is blank. No source backs a rat intron cap, so
that is blank too.

## Proposed rows

`assembly_metadata.tsv` (sha256 comes from the first download; blank cells stay blank):

| Column | Value |
| --- | --- |
| `assembly_name` | `GRCr8` |
| `species` | `Rattus norvegicus` |
| `ucsc_name` | blank |
| `ncbi_name` | `GRCr8` |
| `ncbi_assembly_id` | `GCA_036323735.1` |
| `ncbi_taxid` | `10116` |
| `source_url` | `https://ftp.ensembl.org/pub/release-116/fasta/rattus_norvegicus/dna/Rattus_norvegicus.GRCr8.dna_sm.toplevel.fa.gz` |
| `intron_length_cap` | blank |
| `intron_length_cap_rationale` | blank |

`annotation_metadata.tsv`:

| Column | Value |
| --- | --- |
| `assembly` | `GRCr8` |
| `name` | `ensembl_v116` |
| `provider` | `Ensembl` |
| `version` | `116` |
| `url` | `https://ftp.ensembl.org/pub/release-116/gtf/rattus_norvegicus/Rattus_norvegicus.GRCr8.116.gtf.gz` |
| `default` | `yes` |

Both URLs returned HTTP 200 to a HEAD request on 2026-12-10.

| File | Compressed bytes | Last-Modified |
| --- | --- | --- |
| `Rattus_norvegicus.GRCr8.dna_sm.toplevel.fa.gz` | 909,037,913 | 2026-03-23 |
| `Rattus_norvegicus.GRCr8.116.gtf.gz` | 23,181,146 | 2026-03-26 |

## 1. The assembly: GRCr8

NCBI Datasets lists 18 chromosome-level *Rattus norvegicus* assemblies
(`/datasets/v2/genome/taxon/10116/dataset_report`). The candidates that matter:

| Assembly | Accession | Released | Strain | Who annotates it |
| --- | --- | --- | --- | --- |
| Rnor_6.0 (rn6) | GCF_000001895.5 | 2014-07 | mixed | RefSeq release 106; Ensembl up to 104 |
| mRatBN7.2 (rn7) | GCF_015227675.2 | 2020-11 | BN/NHsdMcwi | RefSeq RS_2023_06; Ensembl 105–113 |
| **GRCr8** | GCA_/GCF_036323735.1 | 2024-01-31 | BN/NHsdMcwi | **Ensembl 114–116**; RefSeq RS_2026_08 |
| SHRSP_T2T | GCF_021556685.1 | 2026-05-21 | SHRSP/BbbUtx | RefSeq RS_2026_08 only |

GRCr8 is the assembly NCBI marks `refseq_category: reference genome` for rat, and the only one.
Ensembl switched to it in release 114: the rat GTF directory reads `mRatBN7.2.113` in release 113
and `GRCr8.114` from release 114 onward. Release 116 is the newest on the Ensembl FTP. Its REST
endpoint `/info/assembly/rattus_norvegicus` reports `assembly_name GRCr8`,
`assembly_accession GCA_036323735.1`, `genebuild_method full_genebuild` and
`genebuild_last_geneset_update 2024-03`.

The losers:

- **SHRSP_T2T** (GCF_021556685.1). It is newer and RefSeq annotates it, so it passes a literal
  reading of "the newest assembly a major provider annotates". It loses because it is a
  strain-specific assembly of a disease model (the stroke-prone spontaneously hypertensive rat),
  not the species reference. NCBI gives it no `refseq_category`, and Ensembl, the provider the
  map ranks first among those that annotate rat, does not annotate it. This is a judgement on
  the rule's intent, not something a source settles. The eight other
  assemblies released after GRCr8 are other strains too (SHR, F344, WKY, two Lyon, two Dahl,
  LE), and NCBI Datasets lists no annotation for any of them.
- **mRatBN7.2 / rn7.** It is superseded by GRCr8 from the same BN/NHsdMcwi animal. Ensembl
  stopped annotating it after release 113, and its last RefSeq annotation is RS_2023_06.
- **Rnor_6.0 / rn6.** It is two assemblies old, with no current annotation from either provider.

## 2. The annotation provider: Ensembl

The map's order is the species' own database, then Ensembl, then RefSeq.

- **RGD (Rat Genome Database) publishes no GTF.** Its `data_release/GFF3/Gene/Rat/` holds GFF3
  only, and only up to `rn7_genes.gff3.gz` (2023-05). Its `data_release/GFF3/Ensembl/` holds
  re-published Ensembl GFF3 up to `mRatBN7.2.110`. For GRCr8, RGD publishes only
  `RAT/GRCr8-derived_transcript_sequences.fa.gz`, which is sequence, not annotation.
- **Ensembl publishes a GTF for GRCr8**, in three forms in release 116: `.gtf.gz` (all
  top-level sequences), `.chr.gtf.gz` (chromosomes only) and `.abinitio.gtf.gz` (predictions).
  The default is the first. It is only 127 bytes larger than `.chr.gtf.gz`, so the unplaced
  scaffolds carry almost nothing, and it is the form whose names are a subset of the top-level
  FASTA.

The GTF's own header confirms the build:

```text
#!genome-build GRCr8
#!genome-version GRCr8
#!genome-date 2024-01
#!genome-build-accession GCA_036323735.1
#!genebuild-last-updated 2024-03
```

It holds 95,472 transcripts.

## 3. Chromosome names: the FASTA must come from Ensembl

The GTF's column 1 has 26 distinct values, with their row counts:

```text
1..20, X, Y, MT
JAXUCZ010000023.1 (70 rows), JAXUCZ010000028.1 (381), JAXUCZ010000075.1 (28)
```

Ensembl names chromosomes without a `chr` prefix, and names a scaffold by its GenBank accession.
None of the other GRCr8 FASTAs use those names:

| FASTA | First header | Matches the Ensembl GTF? |
| --- | --- | --- |
| Ensembl `dna_sm.toplevel` | `>1 dna_sm:primary_assembly primary_assembly:GRCr8:1:1:270518180:1 REF` | **yes** |
| UCSC GenArk `GCF_036323735.1.fa.gz` | `>NC_086019.1` | no: RefSeq accessions |
| NCBI `GCF_036323735.1_GRCr8_genomic.fna.gz` | `>NC_086019.1 Rattus norvegicus strain BN/NHsdMcwi chromosome 1, GRCr8, …` | no: RefSeq accessions |

UCSC has no native GRCr8 browser: `goldenPath/rn8/` returns 404. GRCr8 exists at UCSC only as the
GenArk hub `GCF_036323735.1`, whose sequences are named by RefSeq accession (its
`chromAlias.txt` maps `NC_086019.1` to `chr1`). The GenArk FASTA is not UCSC-named, so the map's
naming rule gives `GRCr8` and a blank `ucsc_name`.

**The Ensembl FASTA holds all 26 GTF names.** Ensembl's top-level FASTA is its 23 per-chromosome
files plus its `nonchromosomal` file. The first header of each of the 23 per-chromosome
`dna_sm.primary_assembly.<chr>.fa.gz` files was read from a ranged request, and every header of
`dna_sm.nonchromosomal.fa.gz` (11 MB, 54 scaffolds) from a full stream. That gives 77 names:
`1`..`20`, `X`, `Y`, `MT` and 54 `JAXUCZ0100000NN.1` scaffolds. This set is equal to the 77
`top_level_region` names from Ensembl REST. All 26 GTF names are in it, and `comm -23` of the
two sorted lists is empty. A full stream of the 909 MB `toplevel` file was started too. It read
the headers `1`, `2` and `3` in the same form, but sibling downloads slowed it and it was
stopped. The one-file top-level form was therefore not read end to end. The first registration
run checks it, because registration raises on any GTF name that `chrom.sizes` lacks.

**Use `GCA_036323735.1` as `ncbi_assembly_id`, not `GCF_`.** The two differ in the
mitochondrion. NCBI's paired-assembly record for `GCF_036323735.1` reads
`differences: Removed chromosome MT`. So the GenBank assembly has 77 sequences, `chrM` being
`CM070413.1` (16,315 bp), and the RefSeq one has 76. Ensembl's GTF header and REST endpoint both
name `GCA_036323735.1`, and the GTF has 148 rows on `MT`.

**Ensembl's `MT` is not `CM070413.1`.** Ensembl REST `info/assembly/rattus_norvegicus/MT` gives
length 16,300, with synonyms `AC_000022.2` and `X14848`. That is the older reference rat
mitochondrial genome, not the 16,315 bp GRCr8 one. The 76 nuclear sequences are GRCr8's. Only
the mitochondrion comes from elsewhere, so no NCBI accession describes the Ensembl FASTA exactly.
`GCA_` is the closest match, and it is the one Ensembl itself declares.

## 4. Intron length cap: blank

No source gives a rat-specific number. The 1,000,000 used for hg38 and mm39 is ENCODE's STAR
setting for its human and mouse RNA-seq pipelines. ENCODE does not process rat, so that
rationale does not carry over. For whoever decides otherwise, here is the measured distribution
over the 305,407 distinct introns in the GTF, computed from consecutive exons per transcript:

| Statistic | Length (bp) |
| --- | --- |
| median | 1,587 |
| p99 | 97,273 |
| p99.9 | 278,572 |
| p99.99 | 565,418 |
| max | 1,028,912 (chr14) |
| introns over 1,000,000 | 2 |
| introns over 500,000 | 60 |

A 1,000,000 cap would clip 2 annotated rat introns, against 8 for hg38 and 6 for mm39. That is
context, not a source, so the row leaves the cap blank.

## Sources

- NCBI Datasets v2 `genome/taxon/10116/dataset_report` and
  `genome/accession/{GCF_036323735.1,GCF_021556685.1}/dataset_report`.
- NCBI FTP `genomes/all/GCF/036/323/735/GCF_036323735.1_GRCr8/`, including
  `GCF_036323735.1_GRCr8_assembly_report.txt`.
- Ensembl FTP `pub/release-{111..116}/gtf/rattus_norvegicus/` and
  `pub/release-116/fasta/rattus_norvegicus/dna/`. Ensembl REST `info/assembly/rattus_norvegicus`.
- UCSC `goldenPath/rn7/bigZips/`, `goldenPath/rn8/` (404) and GenArk
  `hubs/GCF/036/323/735/GCF_036323735.1/`.
- RGD `download.rgd.mcw.edu/data_release/` (`GFF3/Gene/Rat/`, `GFF3/Ensembl/`, `RAT/`).
