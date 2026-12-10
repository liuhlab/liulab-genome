# Fruit fly: which assembly, which FASTA, which gene annotation

**Date:** 2026-12-10, for [#237](https://github.com/liuhlab/liulab-genome/issues/237) under the
map [#235](https://github.com/liuhlab/liulab-genome/issues/235). **Method:** the providers' own
files and APIs, read over HTTPS. FASTA headers and GTF column 1 were streamed through
`gzip -dc` and nothing genomic was kept on disk. Sequence identity was checked by streaming both
FASTAs through a per-record MD5 of the upper-cased sequence. Every URL below answered `HEAD` with
200 on this date.

**Recommendation: BDGP Release 6 (`dm6`, `GCF_000001215.4`), with the FASTA and the GTF both
from FlyBase release FB2026_03 (`r6.69`).** All 25 seqnames in the FlyBase GTF are among the
1,870 sequence names in the FlyBase chromosome FASTA. None of them is among UCSC `dm6.fa.gz`'s
names, because every UCSC name carries a `chr` prefix. The two FASTAs hold the same sequence:
all 1,870 (length, MD5) pairs match. So `ucsc_name` is `dm6`, but the FASTA has to come from
FlyBase. No source found backs an intron-length cap, so that cell stays blank.

## Proposed rows

`sha256` is left blank here. It comes from the first download.

```text
# assembly_metadata.tsv
assembly_name	species	ucsc_name	ncbi_name	ncbi_assembly_id	ncbi_taxid	source_url	sha256	intron_length_cap	intron_length_cap_rationale
BDGP6	Drosophila melanogaster	dm6	Release 6 plus ISO1 MT	GCF_000001215.4	7227	https://s3ftp.flybase.org/genomes/dmel/dmel_r6.69_FB2026_03/fasta/dmel-all-chromosome-r6.69.fasta.gz

# annotation_metadata.tsv
assembly	name	provider	version	url	sha256	default
BDGP6	flybase_r6_69	FlyBase	r6.69	https://s3ftp.flybase.org/genomes/dmel/dmel_r6.69_FB2026_03/gtf/dmel-all-r6.69.gtf.gz		yes
```

Two cells are judgement calls, and the orchestrator can overrule either one:

- **`assembly_name` = `BDGP6`.** The map's rule allows `dm6` only when the FASTA is UCSC's own
  file, and this one is FlyBase's. FlyBase gives the build as `FlyBase r6.69` (the
  `##genome-build` line of its GFF). That string changes with each annotation release while
  the sequence does not, so it names the annotation and not the assembly. NCBI's
  name, `Release 6 plus ISO1 MT`, contains spaces. `BDGP6` is the name of the
  Berkeley Drosophila Genome Project's Release 6. Ensembl uses it (`BDGP6.54`), and UCSC's
  label for `dm6` uses it too ("BDGP Release 6 + ISO1 MT"). The fallback is `dmel_r6`.
- **`name` = `flybase_r6_69`.** This follows `wormbase_ws298` in form. The dot is dropped
  because the registered name becomes a file stem (`<name>.gtf`, `<name>.db`).

## Why this assembly

Rule: the newest assembly that a major annotation provider annotates.

| Candidate | Released | Annotated by | Verdict |
| --- | --- | --- | --- |
| **BDGP Release 6 + ISO1 MT**, `GCF_000001215.4` / `GCA_000001215.4`, UCSC `dm6` | 2014-08-01 | FlyBase (r6.69, FB2026_03), Ensembl (`BDGP6.54`, release 116), NCBI RefSeq (imports FlyBase r6.54) | **Wins** |
| `GCA_062029496.1` `UCI-dmel_w1118` (w1118, chromosome level) | 2026-10-10 | none | Loses: no annotation |
| `GCA_056747195.1` / `GCA_056747215.1` `Dmel_OSC_genome_hap1/2_v1.0` | 2026-04-16 | none | Loses: no annotation |
| `GCA_042606445.1` `ASM4260644v1` (ISO-1, the reference strain; PacBio HiFi + hifiasm, contig N50 22.97 Mb, 168.6 Mb) | 2024-10-04 | none | Loses: no annotation, although it is the same strain and is more contiguous than Release 6 |
| 75 other chromosome-level `GCA_` assemblies of other strains | 2017–2026 | none | Lose: no annotation |

Source: NCBI Datasets v2 `genome/taxon/7227/dataset_report` filtered to chromosome and
complete-genome level. It returned 81 assemblies, and only `GCF_000001215.4` (and its GenBank
twin) carries an `annotation_info` block (`FlyBase Release 6.54`, provider FlyBase, 17,872
genes). Ensembl release 116 has a single *D. melanogaster* assembly, `BDGP6.54`. The newest fly
assembly in the UCSC `list/ucscGenomes` API is `dm6`, and there is no `dm7`. FlyBase publishes
only Release 6 (`genomes/dmel/` holds `dmel_r6.01_FB2014_04` through `dmel_r6.69_FB2026_03`).

## Why FlyBase's GTF

The map's provider order is the species' own database first, then Ensembl, then RefSeq. FlyBase
is that database and publishes a GTF, so it wins. The other two derive from FlyBase anyway and
lag behind it:

- **Ensembl** `Drosophila_melanogaster.BDGP6.54.63.gtf.gz` (release 116): all 24,254 `gene`
  rows have source `FlyBase`, and the header reads `#!genebuild-last-updated 2023-09`. It is an
  older FlyBase import. It also carries transposable-element insertions (`FBti` ids) as genes;
  all 17,872 FlyBase GTF genes are `FBgn` ids.
- **NCBI RefSeq** `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` (UCSC mirrors it as
  `dm6.ncbiRefSeq.gtf.gz`): this is a FlyBase r6.54 import (NCBI's `annotation_info`). Its
  seqnames are RefSeq accessions in NCBI's file and `chr` names in UCSC's copy.

## Chromosome-name agreement

| Set | Count | Source |
| --- | --- | --- |
| FlyBase GTF r6.69 seqnames | 25 | streamed column 1 of `dmel-all-r6.69.gtf.gz` |
| FlyBase chromosome FASTA r6.69 names (first header token) | 1,870 | streamed `>` lines of `dmel-all-chromosome-r6.69.fasta.gz` |
| GTF names missing from the FlyBase FASTA | **0** | `comm -23` |
| GTF names present in UCSC `dm6.fa.gz` | **0** | all 1,870 UCSC names start with `chr` |
| Ensembl `BDGP6.54` toplevel FASTA names | 1,870, set-equal to FlyBase's | streamed `dna_sm.toplevel` headers |
| Ensembl GTF (release 116) seqnames missing from its FASTA | 0 of 29 | — |

The 25 FlyBase GTF seqnames are `2L 2R 3L 3R 4 X Y mitochondrion_genome rDNA
Unmapped_Scaffold_8_D1580_D1567` and 15 numeric contigs `2110000222xxxxx`. UCSC's
`dm6.chromAlias.txt` maps them one-to-one (`chr2L`↔`2L`, `chrM`↔`mitochondrion_genome`,
`chrUn_CP007120v1`↔`rDNA`, …). The map rules out renaming code, so the FASTA must come from
FlyBase.

A FlyBase header looks like
`>2L type=golden_path; loc=2L:1..23513712; ID=2L; dbxref=…; MD5=…; length=23513712; release=r6.69; species=Dmel;`.
The sequence name is the first whitespace-delimited token, which is what `samtools faidx` reads.
The `ecHT115` NCBI FASTA that is already registered also has text after the first token.

**Same sequence as `dm6`.** Upper-cased, each of FlyBase's 1,870 records matches a UCSC `dm6`
record in both length and MD5. Both total 143,726,002 bp. FlyBase's own `MD5=` header field
equals the computed MD5 for all 1,870 records. The masking differs: the FlyBase FASTA has no
lowercase bases (unmasked), and UCSC `dm6` has 30,048,337 (20.9%) soft-masked.

## Files and sizes

| File | Compressed bytes | Publisher MD5 |
| --- | --- | --- |
| `dmel-all-chromosome-r6.69.fasta.gz` | 42,393,062 | `bfa02cd8cead5a2be98b5b416aea89b4` (`fasta/md5sum.txt`) |
| `dmel-all-r6.69.gtf.gz` | 4,059,756 | `348148581b678d50d73b1f78a6cb1920` (`gtf/md5sum.txt`) |

**URL stability.** FlyBase still serves every Release 6 directory, from `dmel_r6.01_FB2014_04`
onward (an `r6.32` and an `r6.66` GTF both answered 200). The `releases/FB2026_03/` index links
its `dmel_r6.69` entry to `/genomes/dmel/dmel_r6.69_FB2026_03`, so the proposed URLs use that
versioned path and not `releases/current/`. The old `ftp.flybase.net` host failed the TLS
handshake over HTTPS and returned a CloudFront 403 over HTTP, so files are fetched from
`s3ftp.flybase.org`.

## Intron-length cap: leave blank

Neither FlyBase nor modENCODE publishes an aligner intron limit, and no other primary source
backing one turned up. The nearest is a STAR developer's forum suggestion of
`--alignIntronMax 100000` for fly, which is not a source the map's rule accepts. For reference,
this is the annotated-intron distribution in r6.69: 60,518 unique introns (chrom, start, end)
from 34,991 transcripts. The longest is 268,107 bp (3R:567,269–835,375), p99.99 is 158,159,
p99.9 is 78,340 and p99 is 27,659. A 100,000 cap would clip 39 annotated introns and 200,000
would clip 2. None exceeds 300,000.

## Notes for the registration task

- The FlyBase GTF has 17,872 `gene` rows, and every gene id that appears on an `exon` row has
  one. It has **no `transcript` rows**: transcripts are typed `mRNA`, `ncRNA`, `miRNA`,
  `pseudogene`, `tRNA`, `rRNA`, `snoRNA`, `snRNA` and `pre_miRNA`. The package builds its
  annotation database with feature inference off and reads back only `gene` ids, so this does
  not block registration (read from the code). Anything that later asks for
  `featuretype = 'transcript'` would find none.
- Nine `mRNA` rows of `mod(mdg4)` (FBgn0002781, which is trans-spliced) have strand `.`. The
  package's coordinate rules already treat `.` as unknown.
- FlyBase release cadence: FB2026_01, _02 and _03 were all published in 2026, and FB2026_04 had
  not appeared by this date. Pin `r6.69` and do not follow `current`.
