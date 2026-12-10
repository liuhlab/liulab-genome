# Arabidopsis: which assembly and gene annotation

**Date:** 2026-12-10, for [#239](https://github.com/liuhlab/liulab-genome/issues/239) on the
species map [#235](https://github.com/liuhlab/liulab-genome/issues/235). **Method:** every
candidate file was read from its provider. FASTA headers and GTF seqnames were streamed and
counted without saving a genome to disk. Per-record sequence md5s were taken over upper-cased
sequence. A 3,000-line head of each GTF was loaded into `gffutils` with the package's settings
(both inference flags off). No package code was changed.

**Answer: TAIR10 with TAIR's own Araport11 GTF, and the FASTA from TAIR.** TAIR12 on Col-CC v2
is newer, and TAIR now recommends it for new work. It loses because no provider publishes a usable
GTF for it. TAIR's Araport11 file is GTF in syntax only: it uses GFF3 feature types, so `gffutils`
hangs exons directly off genes. Ensembl Plants 63 is the runner-up. It ships a true GTF at a stable
URL, but its mitochondrion is the older C24 sequence.

## Proposed rows

`assembly_metadata.tsv` (sha256 left for the first download):

```tsv
TAIR10	Arabidopsis thaliana		TAIR10.1	GCF_000001735.4	3702	https://www.arabidopsis.org/api/download-files/download?filePath=Genes/TAIR10_genome_release/TAIR10_chromosome_files/TAIR10_chr_all.fas.gz
```

`annotation_metadata.tsv`:

```tsv
TAIR10	araport11_20241001	TAIR	Araport11_20241001	https://www.arabidopsis.org/api/download-files/download?filePath=Genes/Araport11_genome_release/Araport11_GTF_genes_transposons.20241001.gtf.gz		yes
```

- `assembly_name` is `TAIR10`, the provider's name, because the FASTA is not UCSC's. `ucsc_name`
  is blank, as for `ecHT115`: UCSC has no golden-path build. `goldenPath/araTha1/` returns 404, and
  UCSC carries the species only as a GenArk hub for `GCF_000001735.4`.
- `ncbi_name`/`ncbi_assembly_id` are `TAIR10.1`/`GCF_000001735.4` because the TAIR FASTA matches
  that assembly, not the 2011 `TAIR10`. That match is close but not exact: see the section on
  sequences.
- Intron length cap: blank. No provider states one. For context only, introns measured in the
  Ensembl Plants 63 Araport11 GTF: 259,939 introns, median 100 bp, p99 841, p99.99 4,472, longest
  11,602.
- Compressed sizes: FASTA 35,981,237 bytes; GTF 6,644,560 bytes (from TAIR's download listing; a
  full GET of the GTF returned exactly that many bytes).

## Candidate assemblies

| Assembly | Accession | Who annotates it | GTF from a provider? | Outcome |
| --- | --- | --- | --- | --- |
| **Col-CC v2 / TAIR12** | GCA_978657495.1 (TAIR12); TAIR cites Col-CC v2 as GCA_028009825.2 | TAIR (2026 community re-annotation, submitted to ENA/GenBank) | No usable one: TAIR ships GFF3 only, and NCBI's GenBank GTF is malformed (below) | loses |
| **TAIR10 / TAIR10.1** | GCF_000001735.4 = GCA_000001735.2 | TAIR (Araport11), Ensembl Plants 63, RefSeq | yes, all three | **wins** |
| Col-CEN, Col-XJTU, Col-PEK | — | no major provider. TAIR hosts Col-CEN only with a lifted Araport11 GFF3 | no | lose |

NCBI Datasets lists ten annotated *A. thaliana* assemblies. The only Col-0 one newer than TAIR10.1
is `GCA_978657495.1` "TAIR12", released 2026-02-10 with annotation submitted by TAIR. Ensembl Plants
63 (`current`) still annotates TAIR10. Its GTF header says `GCA_000001735.1`, and its source column
is `araport11`. RefSeq's current Arabidopsis annotation is on `GCF_000001735.4`, dated 2022-10-20.

### Why TAIR12 loses

TAIR12 is the newest assembly a major provider annotates. TAIR's README for it says "New analyses
(2026 onward): TAIR12". The data are still being revised: the folder changed on 2026-08-28,
10-14, 10-20, 10-21, 11-13, 11-16 and 11-24, and `KNOWN_ISSUES.md` lists eight issues. The blocking
problem is the format:

- **TAIR publishes no TAIR12 GTF.** The folder holds `TAIR12_1Feb26.gff3.gz` (nuclear Chr1–Chr5
  only) and a separate organellar GFF3. Neither the README nor the CHANGELOG mentions a GTF.
- **NCBI's GenBank GTF for `GCA_978657495.1` cannot be used.** It was streamed and counted in
  full:
  - All 58,717 gene ids carry a `TAIR12_` prefix, and 58,455 carry it twice
    (`gene_id "TAIR12_TAIR12_AT1G01010"`).
  - All 54,420 transcripts are `transcript_id "unassigned_transcript_N"`.
  - 186,994 CDS rows have a locus id in the feature column (`AT1G01010.1:CDS:1`) instead of
    `CDS`.
  - It has no organelles: seqnames are `OZ408683.1`–`OZ408687.1`, which do match its own FASTA.
  - Its annotation hash last changed on 2026-02-12, before TAIR's 2026-08-28 structural fixes.
- Ensembl Plants and RefSeq do not annotate Col-CC.

The map says an assembly with no maintained annotation loses. TAIR12 has one, but in no form the
package can register, so it loses for now. Check again when TAIR or Ensembl Plants ships a TAIR12
GTF.

## Annotation for TAIR10: provider order

| Provider | File | True GTF? | Seqnames | Matching FASTA | Size (gz) |
| --- | --- | --- | --- | --- | --- |
| **TAIR (Araport11)** | `Araport11_GTF_genes_transposons.20241001.gtf.gz` | syntax only (see below) | `Chr1`–`Chr5`, `ChrC`, `ChrM` | TAIR `TAIR10_chr_all.fas.gz` | 6.6 MB |
| Ensembl Plants 63 | `Arabidopsis_thaliana.TAIR10.63.gtf.gz` | yes | `1`–`5`, `Mt`, `Pt` | Ensembl `…TAIR10.dna_sm.toplevel.fa.gz` (38,452,174 B) | 11.2 MB |
| RefSeq | `GCF_000001735.4_TAIR10.1_genomic.gtf.gz` | yes | `NC_003070.9` … `NC_037304.1`, `NC_000932.1` | RefSeq `…_genomic.fna.gz` (37,482,399 B) | 38.7 MB |

Under the map's order the species' own database comes first wherever it publishes a GTF, and TAIR
publishes one. The cost of following that order, measured:

- **GFF3 feature types inside GTF syntax.** Every row carries `gene_id` and `transcript_id`, but
  transcripts are `mRNA`, `lnc_RNA`, `tRNA` and the like, never `transcript`. Gene rows carry
  `transcript_id` equal to the gene id. Extra types appear (`protein`, `transposable_element`,
  `transposon_fragment`). In `gffutils` with inference off, the first exon's only parent is the
  gene (`AT1G01010`), and transcripts get autoincrement ids (`mRNA_1`). Gene ids, which are all
  the package reads today, come out right: `AT1G01010`. A transcript-level query would not work.
  Ensembl's file, loaded the same way, gives exon → transcript `AT1G30814.1` → gene `AT1G30814`.
- **No biotype attribute.** The type is only in the feature column, such as
  `transposable_element_gene` or `pseudogene`. Ensembl carries `gene_biotype`.
- **The URL will move.** TAIR keeps only the latest file at the top of
  `Araport11_genome_release/` and moves older ones to `archived/`. The `Apr2024` GTF and the
  `20241001` GFF3 already sit there. The GTF has not been refreshed since 2024-10-01, though the
  GFF3 was refreshed on 2025-08-13, and Araport11 is now superseded. A later Araport11 GTF would
  turn the pinned URL into a 404, but the sha256 pin cannot be silently fooled.
- **What TAIR has and Ensembl lacks:** the Col-0 mitochondrion (below), and transposable-element
  genes and pseudogenes. TAIR has 33,326 `gene` + 3,901 `transposable_element_gene` + 948
  `pseudogene` rows. Ensembl has 32,833 genes, 27,628 of them protein-coding, with no TE genes or
  pseudogenes.

The proposed row follows the map's order. If transcript-level structure matters more than
following the order, Ensembl Plants 63 is a pair that registers as cleanly: both its URLs sit under
a release directory that Ensembl keeps.

```tsv
TAIR10	Arabidopsis thaliana		TAIR10	GCF_000001735.3	3702	https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna_sm.toplevel.fa.gz
TAIR10	ensembl_plants_63	Ensembl Plants	63	https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.63.gtf.gz		yes
```

(`GCF_000001735.3` is the 2011 TAIR10 RefSeq record; NCBI's revision history lists it as replaced
by `.4`.)

## Chromosome names agree: evidence

All counts below come from the full files, streamed.

- **TAIR GTF seqnames:** `Chr1` 245,227 rows, `Chr2` 147,209, `Chr3` 180,689, `Chr4` 143,331,
  `Chr5` 209,684, `ChrC` 620, `ChrM` 350. One source column, `Araport11`.
- **TAIR FASTA headers:** `>Chr1` 30,427,671 bp, `>Chr2` 19,698,289, `>Chr3` 23,459,830, `>Chr4`
  18,585,056, `>Chr5` 26,975,502, `>ChrC` 154,478, `>ChrM` 367,808. The ChrM header reads "TPA_asm:
  Arabidopsis thaliana ecotype Col-0 mitochondrion, complete genome … last updated: 2018-10-10".
- The two sets of names are equal. Every GTF feature ends within its sequence: the largest ChrM end
  is 367,757, past the 366,924 bp of the older mitochondrion, so this GTF needs TAIR's ChrM.
- **Ensembl, for comparison:** the GTF has `1`–`5`, `Mt`, `Pt`, and the release-63 FASTA has the
  same seven. `Mt` is 366,924 bp and `Pt` 154,478.

## Which sequences the TAIR FASTA holds

The TAIR FASTA was compared with the RefSeq `GCF_000001735.4` FASTA record by record, by md5:

| TAIR | RefSeq | Identical? |
| --- | --- | --- |
| Chr1–Chr5 | NC_003070.9, NC_003071.7, NC_003074.8, NC_003075.7, NC_003076.8 | yes, all five |
| ChrC | NC_000932.1 (AP000423.1) | yes |
| ChrM | NC_037304.1 (BK010421.1) | **no**: same length, but 54 positions differ, all between 211 and 280 |

The ChrM difference is one indel pair: TAIR's copy lacks the `A` at BK010421.1 position 211
(`…AGTA|CGGG…` against GenBank's `…AGTAACGGG…`), and an extra base later restores the length. The
current BK010421.1, fetched from GenBank, matches RefSeq. So the TAIR FASTA is TAIR10.1 except for
a 70-bp window of the mitochondrion. That is why `ncbi_name` is `TAIR10.1`, not an exact claim.

The Ensembl release-63 soft-masked FASTA, compared the same way, has `1`–`5` and `Pt` identical to
TAIR's `Chr1`–`Chr5` and `ChrC`. Only the mitochondrion differs. The Ensembl `Mt` (366,924 bp) is
the older mitochondrion that TAIR's TAIR12 README calls "the older
C24 mitochondrial sequence in the TAIR10 assembly". Ensembl's GTF header names `GCA_000001735.1`,
the 2011 TAIR10.

## URLs checked

All returned HTTP 200 to a HEAD request on 2026-12-10. TAIR's API answers HEAD without a
`Content-Length`, so its sizes come from TAIR's download listing
(`/api/download-files/list?dir=…`), and a full GET of the GTF matched.

| URL | Bytes |
| --- | --- |
| `https://www.arabidopsis.org/api/download-files/download?filePath=Genes/TAIR10_genome_release/TAIR10_chromosome_files/TAIR10_chr_all.fas.gz` | 35,981,237 |
| `https://www.arabidopsis.org/api/download-files/download?filePath=Genes/Araport11_genome_release/Araport11_GTF_genes_transposons.20241001.gtf.gz` | 6,644,560 |
| `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna_sm.toplevel.fa.gz` | 38,452,174 |
| `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.63.gtf.gz` | 11,240,897 |
| `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/978/657/495/GCA_978657495.1_TAIR12/GCA_978657495.1_TAIR12_genomic.gtf.gz` | 11,533,152 |
| `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/735/GCF_000001735.4_TAIR10.1/GCF_000001735.4_TAIR10.1_genomic.fna.gz` | 37,482,399 |

The URLs `https://www.arabidopsis.org/download/file?path=…` and `…/download_files/…` return 403.
Only the `/api/download-files/download?filePath=` form serves files.

## Sources

- TAIR download API listings for `Genes/` and `Sequences/`, and the READMEs
  `Genes/Araport11_genome_release/README.20250815.md`, `archived/README.202410.md`,
  `Genes/TAIR12_genome_release/README.md`, `CHANGELOG.md` and `KNOWN_ISSUES.md`.
- Ensembl Plants FTP `release-63` (`current` points to it): the GTF `README`, `CHECKSUMS`, and the
  GTF and FASTA themselves.
- NCBI Datasets v2: `genome/taxon/3702/dataset_report?filters.has_annotation=true`, the accession
  reports, and the `revision_history` of `GCA_000001735.2`. NCBI FTP assembly reports for
  `GCA_978657495.1` and `GCF_000001735.4`, plus `annotation_hashes.txt`. E-utilities efetch and
  esummary for BK010421.1.
- UCSC `hgdownload.soe.ucsc.edu`: `goldenPath/araTha1/` returns 404, and
  `hubs/GCF/000/001/735/GCF_000001735.4/` returns 200.
