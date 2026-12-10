# Zebrafish: which assembly and gene annotation?

Read 2026-12-10 for [#238](https://github.com/liuhlab/liulab-genome/issues/238), from the
providers' own servers. **The newest annotated zebrafish assembly is GRCz13ab
(`GCF_052040795.2`, released 2026-08-28), not GRCz12tu. Ensembl annotates it (genebuild
`2026_09`) and so does RefSeq (`RS_2026_08`). ZFIN publishes no GTF, so Ensembl is next under
the map's provider order and wins. Ensembl's GTF names its chromosomes `1`–`25` and `MT`. The
same 26 names, and no others, head the records of Ensembl's own FASTA, so the FASTA is pinned
from Ensembl. UCSC has no `danRer` build for GRCz13ab.**

This is a measurement, not a decision. The rows below are a proposal.

## Proposed rows

`assembly_metadata.tsv` (sha256 blank until the first download):

```text
assembly_name	species	ucsc_name	ncbi_name	ncbi_assembly_id	ncbi_taxid	source_url	sha256	intron_length_cap	intron_length_cap_rationale
GRCz13ab	Danio rerio		GRCz13ab	GCF_052040795.2	7955	https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/052/040/795/2/ensembl/2026_09/genome/softmasked.fa.bgz			
```

`annotation_metadata.tsv`:

```text
assembly	name	provider	version	url	sha256	default
GRCz13ab	ensembl_2026_09	Ensembl	2026_09	https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/052/040/795/2/ensembl/2026_09/geneset/genes.gtf.gz		yes
```

| Field | Value | Why |
| --- | --- | --- |
| `assembly_name` | `GRCz13ab` | The FASTA is Ensembl's file, not UCSC's, so the provider's assembly name is used |
| `ucsc_name` | blank | `goldenPath/danRer12/` returns 404. UCSC carries GRCz13ab only as a GenArk hub named after the accession, `GCF_052040795.2` |
| `ncbi_name` | `GRCz13ab` | NCBI assembly report |
| `ncbi_assembly_id` | `GCF_052040795.2` | RefSeq accession, as every other row uses. The GenBank twin is `GCA_052040795.2`, which is the accession Ensembl built on |
| `ncbi_taxid` | `7955` | NCBI assembly report |
| `source_url` | Ensembl `softmasked.fa.bgz`, 447,222,799 bytes | Soft-masked, like the UCSC FASTA the existing rows pin |
| GTF | Ensembl `genes.gtf.gz`, 17,607,240 bytes | Versioned path: GenBank accession and version, provider, genebuild `2026_09` |
| Intron cap | blank | No source backs a number. See [Intron length](#intron-length) |

Both URLs returned HTTP 200 to a HEAD request on 2026-12-10. The sizes are their
`Content-Length`.

**The FASTA is BGZF (blocked gzip), not plain gzip.** No plain `.fa.gz` exists at that path:
`softmasked.fa.gz` returns 404, though Ensembl's `md5sum.txt` still lists one. BGZF is a valid
multi-member gzip stream. The pinned-source fetch in `genome/assembly/download.py` gzip-decompresses
whatever URL a row pins, whatever its suffix, so it should read the file as it stands. That claim
comes from reading the code. It was not run.

## Which assembly wins

The map's rule is the newest assembly that a major annotation provider annotates. The sources
were NCBI Datasets (`/genome/taxon/7955/dataset_report`, all 25 zebrafish assemblies) and
Ensembl's catalogue `ensemblorganisms/species.json` (last updated 2026-11-18).

| Assembly | Accession | Released | RefSeq | Ensembl | Verdict |
| --- | --- | --- | --- | --- | --- |
| ASM62068135v1 | `GCA_062068135.1` | 2026-10-29 | none | none | **Loses:** newest, but nobody annotates it. Chromosome-level, from a Fujian hospital |
| **GRCz13ab** | `GCF_052040795.2` | 2026-08-28 | `RS_2026_08` | `2026_09` | **Wins.** NCBI's `refseq_category` is `reference genome` |
| GRCz12ab | `GCA_052040795.1` | 2025-08-15 | `RS_2026_07` (now `previous`) | `2025_12` | **Loses:** superseded by version 2 of the same accession. NCBI: "an error in the original submission … resulted in the inclusion of chr4 and chr19 from the GRCz12tu … Tuebingen strain" |
| GRCz12tu | `GCF_049306965.2` | 2025-04-04 | `RS_2026_08` | `2025_12` | **Loses:** annotated by both providers, but older than GRCz13ab, and NCBI no longer marks it as the reference genome |
| ASM3317019v3 | `GCA_033170195.3` | 2025-03-19 | none | `2025_12` | **Loses:** older |
| GRCz11 / danRer11 | `GCF_000002035.6` | 2017-05-09 | `RS_2024_08` | release 116 (main site) | **Loses:** oldest. NCBI now lists the RefSeq record as `suppressed`, "superseded by newer assembly for species" |

GRCz12tu is out, and both providers annotate it: RefSeq as `GCF_049306965.2-RS_2026_08` with
53,359 genes, Ensembl as genebuild `2025_12`. It loses only because GRCz13ab is newer.

GRCz13ab comes from NHGRI. It is a complete Verkko assembly of the Mishima-AB strain (sample
SAMN50304324): 25 gapless chromosomes of 1,455,310,570 bp, with 25 contigs. RefSeq adds the
mitochondrion `NC_002333.2`.

**One caveat about the GRC's own pages.** The GRC zebrafish page
(`ncbi.nlm.nih.gov/grc/zebrafish`) still calls GRCz11 the "latest major release". The new
assemblies are NHGRI submissions carrying GRC-style names, and NCBI's assembly records are what
mark GRCz13ab as the reference.

**Ensembl's main site has not moved.** `ftp.ensembl.org/pub/release-114` to `release-116`
carry only `Danio_rerio.GRCz11.*.gtf.gz`. The GRCz12tu, GRCz12ab and GRCz13ab genebuilds are
published only on Ensembl's new platform, the `ftp.ebi.ac.uk/pub/ensemblorganisms/` tree. Its
paths carry the genebuild date, so they are versioned.

## Which annotation provider wins

The map's order is the species' own database, then Ensembl, then RefSeq.

- **ZFIN publishes no GTF.** Its gene-model download, `zfin_genes.gff3`, is GFF3 only, and its
  coordinates are GRCz11: its `##sequence-region 1` is 59,578,282 bp long, which is GRCz11's
  chromosome 1 and not GRCz13ab's 62,059,388. ZFIN is skipped.
- **Ensembl** `2026_09` on GRCz13ab therefore wins. Its GTF has 62,635 genes, 26,955 of them
  `protein_coding`.
- **RefSeq** `RS_2026_08` on GRCz13ab is the fallback. NCBI counts 54,900 genes, 28,509 of them
  protein-coding. Its GTF and FASTA both use `NC_` accessions (`NC_141021.1` and so on), so the
  RefSeq FASTA and RefSeq GTF would also pair cleanly.

**The Ensembl GTF uses mixed gene-symbol styles. The map's rule does not cover this, but anyone
used to ZFIN names will notice.** Only 20,614 of the 62,635 genes carry a `gene_name`. Of those,
9,587 contain a lower-case letter, as ZFIN symbols do. The rest are upper-case, human-style
symbols. For six marker genes the GTF has `gata1a`, `tbxta`, `pax6a` and `shha`, but `SOX2`
and `MYOD1`. A separate `GATA1` gene sits beside `gata1a`. RefSeq's GRCz13ab GTF uses the ZFIN
symbol for all six as its `gene_id`, and 24,989 of its 55,086 gene ids are `LOC` placeholders.
Ensembl's gene ids are in a new namespace, `ENSDARG00180…`, so they do not carry over from
GRCz11's `ENSDARG00000…`.

## Chromosome-name agreement

**The GTF's chromosome names and the FASTA's are set-equal: the same 26 names, `1`–`25` and
`MT`.**

- **GTF.** The whole `genes.gtf.gz` was read. Its MD5,
  `cc1ac6234fba72554dfda5f4a858601b`, matches Ensembl's `geneset/md5sum.txt`. All unique
  column-1 values: `1 2 3 … 25 MT`, 26 in all.
- **FASTA.** Every header was read from the bytes of `softmasked.fa.bgz` itself. Each record's
  BGZF block was located through Ensembl's `.fai` and `.gzi` indexes and fetched by HTTP range
  request, so the genome was never downloaded whole. There are 26 headers, for example
  `>4 softmasked:chromosome primary_assembly:GRCz13ab:4:1:81415375:1` and
  `>MT softmasked:chromosome primary_assembly:GRCz13ab:MT:1:16596:1`. The first token, the only
  part `samtools faidx` keeps, is the bare chromosome name. Records are ordered by length, not
  by number. Ensembl's `chromosomes.tsv.gz` lists the same 26 names and lengths.
- **Lengths agree with NCBI.** All 26 lengths equal those in
  `GCF_052040795.2_GRCz13ab_assembly_report.txt`. That includes the corrected version-2
  chromosomes `CM124810.2`/`NC_141024.2` (chr4, 81,415,375 bp) and
  `CM124825.2`/`NC_141039.2` (chr19, 51,337,948 bp). Ensembl therefore built on the corrected
  version, not on GRCz12ab.
- **Why the FASTA comes from Ensembl.** UCSC's GenArk FASTA for this assembly names its
  sequences `chr1`…`chr25` and `chrM` (its `chromAlias.txt`), and NCBI's FASTA uses `NC_`
  accessions. Neither matches the Ensembl GTF's bare `1` and `MT`.

## Intron length

**No source found that backs a number, so the cap is blank.** ENCODE's 1,000,000 bp value is set
for human and mouse. No zebrafish intron cap appears on the ZFIN or Ensembl pages read for this
note. No wider search was made.

For whoever sets one later, this is a measurement from the Ensembl GTF, not a proposed value.
Introns were taken as the gaps between consecutive exons of each transcript. There are 494,986
introns. The longest is 611,950 bp, p99.99 is 284,709 bp, 7 introns exceed 500 kb and none
exceeds 1 Mb.

## Downloading from Ensembl's FTP server

On 2026-12-10, `ftp.ebi.ac.uk` repeatedly dropped long transfers part-way through
(`curl: (18) transfer closed with … bytes remaining`) and sometimes refused connections
outright. A 17.6 MB file finished only after resumed retries, and five full streams of the
447 MB FASTA all broke off. Small HEAD and range requests succeeded. On the cluster, the
download should retry or resume, and the sha256 should be taken only from a download that
passes `gzip -t`.

## Sources

- NCBI Datasets v2: `genome/taxon/7955/dataset_report`, `genome/accession/GCA_052040795.2/revision_history`
- NCBI FTP: `genomes/all/GCF/052/040/795/GCF_052040795.2_GRCz13ab/` — `_assembly_report.txt`, `_genomic.gtf.gz` (44,039,093 bytes), `_genomic.fna.gz` (437,613,298 bytes)
- Ensembl: `ftp.ebi.ac.uk/pub/ensemblorganisms/species.json`, and `…/GCA/052/040/795/2/ensembl/2026_09/{genome,geneset}/` including both `md5sum.txt`, `chromosomes.tsv.gz` and `softmasked.fa.bgz.{fai,gzi}`; `ftp.ensembl.org/pub/release-{114,115,116}/gtf/danio_rerio/`
- UCSC: `hgdownload.soe.ucsc.edu/goldenPath/danRer11/` (200), `…/danRer12/` (404), GenArk `hubs/GCF/052/040/795/GCF_052040795.2/` `chromAlias.txt`
- ZFIN: `zfin.org/downloads`, `zfin.org/downloads/zfin_genes.gff3`
- GRC: `ncbi.nlm.nih.gov/grc/zebrafish`
