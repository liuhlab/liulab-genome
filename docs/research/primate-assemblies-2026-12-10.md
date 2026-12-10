# Primate assemblies and gene annotations: marmoset, rhesus macaque, chimpanzee

**Date:** 2026-12-10. **Method:** read from the providers' own metadata and files. Ensembl's
release-116 REST API and the Ensembl Beta FTP index (`species.json`, dated 2026-11-18) and its
changelogs; NCBI Datasets v2 assembly reports, the RefSeq FTP assembly reports and annotation
READMEs; UCSC's `list/ucscGenomes` API and golden-path `chrom.sizes`. The GTF column-1 values and the
NCBI FASTA headers were read by streaming each file through `gzip -dc | cut -f1 | sort | uniq -c`
and `gzip -dc | grep '^>'`; the Ensembl FASTA's headers by HTTP range requests (section 3).
No genome was saved to disk. No package code was involved,
apart from reading how it names and decompresses a source. Every URL below was `HEAD`-checked
on the same day.

For the selection rules this note applies, see
[#235](https://github.com/liuhlab/liulab-genome/issues/235). The note answers
[#240](https://github.com/liuhlab/liulab-genome/issues/240).

## Answer

| Species | Assembly | Released | Annotation | Provider | FASTA source |
| --- | --- | --- | --- | --- | --- |
| Marmoset | `calJac240_pri` (GCF_049354715.1) | 2025-04-08 | GCF_049354715.1-RS_2025_12 | RefSeq | NCBI |
| Rhesus macaque | `T2T-MMU8v2.0` (GCF_049350105.2) | 2025-07-24 | GCF_049350105.2-RS_2025_08 | RefSeq | NCBI |
| Chimpanzee | `NHGRI_mPanTro3-v2.1_pri` (GCA_028858775.3 = GCF_028858775.2) | 2024-01-08 | genebuild 2025_05 | Ensembl | Ensembl |

None of the three older UCSC builds (calJac4, rheMac10, panTro6) wins. Each species has a newer
chromosome-level assembly that a major provider annotates. Where the chosen provider is RefSeq,
the FASTA comes from NCBI because RefSeq's GTF names sequences by RefSeq accession (`NC_…`).
Where the provider is Ensembl, the FASTA comes from Ensembl because Ensembl's GTF uses bare names
(`1`, `X`, `MT`). UCSC has no golden-path FASTA for any of the three chosen assemblies.

## 1. What each provider annotates

Ensembl (release 116, and Ensembl Beta's accession-keyed FTP), read from `species.json`:

| Species | Assembly | Level | Ensembl genebuild |
| --- | --- | --- | --- |
| Marmoset | mCalJac1.pat.X, GCA_011100555.1 | chromosome | 2020_11 |
| Marmoset | CJ1700_CJA_hifiasm-v0.15.2.pri, GCA_030222145.1 | contig | 2025_04 |
| Macaque | Mmul_10, GCA_003339765.3 | chromosome | 2019_12 |
| Macaque | AG07107_MMU_hifiasm-v0.15.2.pri, GCA_030222105.1 | contig | 2025_03 |
| Chimpanzee | Pan_tro_3.0, GCA_000001515.5 | chromosome | 2020_03 |
| Chimpanzee | **NHGRI_mPanTro3-v2.1_pri, GCA_028858775.3** | chromosome | **2025_05** |
| Chimpanzee | Clint_PTR_hifiasm-v0.15.2.pri, GCA_030128855.1 | contig | 2025_06 |

The release-116 REST API (`/info/genomes/<species>`) still reports Pan_tro_3.0 for chimpanzee.
The mPanTro3 genebuild exists only on Ensembl Beta. That FTP's changelog
`CHANGELOG/integrated_releases/2026-07.csv` lists it as `New`, with geneset date 2025-07-14.
The three contig-level assemblies were all released on 2023-05-30 or 2023-06-07 (NCBI
Datasets). Each is older than the assembly chosen for its species, so the rule rejects them on
date. Their contig level is a second reason.

RefSeq, read from NCBI Datasets with `filters.has_annotation=true`:

| Species | Assembly | Level, contigs | Released | RefSeq annotation | Protein-coding genes |
| --- | --- | --- | --- | --- | --- |
| Marmoset | **calJac240_pri, GCF_049354715.1** | chromosome, 27 contigs in 24 scaffolds | 2025-04-08 | **RS_2025_12** (released 2026-01-01) | 21,743 |
| Marmoset | mCalJa1.2.pat.X, GCF_011100555.1 | chromosome, 2,398 | 2021-04-28 | RS_2023_03 | 22,355 |
| Marmoset | Callithrix_jacchus_cj1700_1.1 (calJac4), GCF_009663435.1 | chromosome, 1,335 | 2020-05-22 | Release 105 | 22,252 |
| Macaque | **T2T-MMU8v2.0, GCF_049350105.2** | complete genome, 22 contigs | 2025-07-24 | **RS_2025_08** (released 2025-12-09) | 21,513 |
| Macaque | Mmul_10 (rheMac10), GCF_003339765.1 | chromosome, 3,181 | 2019-02-13 | Release 103 | 21,121 |
| Chimpanzee | **NHGRI_mPanTro3-v2.1_pri, GCF_028858775.2** | chromosome, 30 contigs in 25 scaffolds | 2024-01-08 | **RS_2026_05** (released 2026-05-22) | 22,543 |
| Chimpanzee | Clint_PTRv2 (panTro6), GCF_002880755.1 | chromosome, 5,060 | 2018-01-19 | Release 105 | 21,522 |

The newest chromosome-level assemblies that nobody annotates lose under the map's rule:

* marmoset `calJac220_pri` and `calJac220_alt` (GCA_049354665.1 and GCA_049354675.1, both
  2025-04-08, same date as `calJac240_pri`);
* macaque `MacMul_CN_1` (GCA_036172295.1, 2024-01-26), which is also older than T2T-MMU8.

UCSC carries none of the three chosen assemblies as a golden-path database. Its genome list
holds `calJac240_pri` only as a GenArk hub (`nibPath hub:/gbdb/genark/GCA/049/354/715/…`,
default position `CM111785.1:…`). It holds no entry for T2T-MMU8 or mPanTro3. Both exist only
as GenArk hub directories, named by accession. `goldenPath/calJac240_pri/bigZips/` returns 404.

## 2. The choice per species

**Marmoset gets calJac240_pri, RefSeq RS_2025_12.** It is the newest annotated assembly. Ensembl
annotates only mCalJac1.pat.X (2021) and a 2023 contig assembly, so Ensembl falls out of the
provider order and RefSeq is next. Losers: calJac4 (2020, 1,335 contigs); mCalJac1.pat.X (2021,
Ensembl's and RefSeq's previous reference); calJac220 (2025, unannotated).

**Rhesus macaque gets T2T-MMU8v2.0, RefSeq RS_2025_08.** It is gapless (22 sequences, 22 contigs)
and the newest annotated assembly. Ensembl annotates only Mmul_10 (genebuild 2019_12) and a
2023 contig assembly. Losers: rheMac10/Mmul_10 (2019, superseded by an annotated T2T);
MacMul_CN_1 (2024, unannotated).

**Chimpanzee gets NHGRI_mPanTro3-v2.1_pri, Ensembl genebuild 2025_05.** Ensembl and RefSeq both
annotate it, so the provider order picks Ensembl. Losers: panTro6/Clint_PTRv2 (2018, 4,346 UCSC
sequences, annotated by RefSeq only at Release 105); RefSeq RS_2026_05 on the same assembly
(second in the provider order).

## 3. Chromosome-name agreement

Each GTF's column-1 values, streamed in full, against the chosen FASTA's headers, streamed in
full. Where a name is present in the GTF it must be in the FASTA.

| Species | FASTA sequences | GTF seqnames | In GTF, not in FASTA | In FASTA, not in GTF |
| --- | --- | --- | --- | --- |
| Marmoset | 25: `NC_133502.1` … `NC_133525.1` (chr 1–22, X, Y), `NC_025586.1` (MT) | 25 | 0 | 0 |
| Rhesus macaque | 22: `NC_133406.1` … `NC_133427.1` (chr 1–20, X, Y) | 22 | 0 | 0 |
| Chimpanzee | 26: `1` … `23`, `X`, `Y`, `MT` | 26 | 0 | 0 |

The two name sets are equal for every species. The NCBI headers read, for example,
`>NC_133502.1 Callithrix jacchus isolate 240 chromosome 1, calJac240_pri, whole genome shotgun
sequence` and `>NC_133406.1 Macaca mulatta isolate MMU2019108-1 chromosome 1, T2T-MMU8v2.0, …`.
Ensembl's read `>1 softmasked:chromosome primary_assembly:NHGRI_mPanTro3-v2.0_pri:1:1:231299448:1`.

How each FASTA was read:

* The two NCBI FASTAs were streamed end to end; curl and gzip both exited 0.
* The Ensembl chimpanzee FASTA broke off mid-stream three times (curl exit 18 and 56; EBI
  dropped the connection). Its headers were instead read out of the file's own bytes by HTTP
  range requests: the published `.fai` gives each sequence's uncompressed start, the `.gzi`
  maps that to a bgzip block, and only the blocks just before each start were fetched and
  inflated. All 26 header lines were found that way, each the line immediately before its
  sequence, and each first token equals the `.fai` name. Ensembl's `chromosomes.tsv.gz` lists
  the same 26 names and lengths.
* Every GTF was streamed twice, and the second pass gave byte-identical name counts.

Ensembl's headers say `NHGRI_mPanTro3-v2.0_pri` although Ensembl files the assembly as
GCA_028858775.3, `-v2.1`. NCBI's sequence reports show why that does not matter: GCA_028858775.2
and .3 hold the same 25 nuclear sequences at the same accession versions (`CM054434.2` …) and
lengths, and .3 only adds the mitochondrion.

Every sequence's length in Ensembl's `.fai` equals the NCBI assembly report's length for the
same chromosome, MT aside (below).

**UCSC FASTAs would fail.** calJac4, rheMac10 and panTro6 name sequences `chr1`, `chr2`, …
(their `chrom.sizes` files, 964, 2,939 and 4,346 lines). No RefSeq or Ensembl GTF uses those
names, and the chosen assemblies are not those builds in any case.

## 4. Proposed rows

Columns as in `assembly_metadata.tsv` and `annotation_metadata.tsv`, tab-separated, sha256
blank until the first download.

```tsv
calJac240_pri	Callithrix jacchus		calJac240_pri	GCF_049354715.1	9483	https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9483/GCF_049354715.1-RS_2025_12/GCF_049354715.1_calJac240_pri_genomic.fna.gz			
T2T-MMU8v2.0	Macaca mulatta		T2T-MMU8v2.0	GCF_049350105.2	9544	https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9544/GCF_049350105.2-RS_2025_08/GCF_049350105.2_T2T-MMU8v2.0_genomic.fna.gz			
NHGRI_mPanTro3-v2.1_pri	Pan troglodytes		NHGRI_mPanTro3-v2.1_pri	GCF_028858775.2	9598	https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/028/858/775/3/ensembl/2025_05/genome/softmasked.fa.bgz			
```

```tsv
calJac240_pri	refseq_rs_2025_12	RefSeq	RS_2025_12	https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9483/GCF_049354715.1-RS_2025_12/GCF_049354715.1_calJac240_pri_genomic.gtf.gz		yes
T2T-MMU8v2.0	refseq_rs_2025_08	RefSeq	RS_2025_08	https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9544/GCF_049350105.2-RS_2025_08/GCF_049350105.2_T2T-MMU8v2.0_genomic.gtf.gz		yes
NHGRI_mPanTro3-v2.1_pri	ensembl_2025_05	Ensembl	2025_05	https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/028/858/775/3/ensembl/2025_05/geneset/genes.gtf.gz		yes
```

Field by field:

* **`assembly_name`** is the provider's assembly name, because none of the FASTAs is UCSC's own
  file. The names contain `_`, `-` and `.`. Read from `assembly/source.py`: a name splitting on
  `_` is read as a chimera only when every part is prepared or listed in the table. `calJac240`,
  `pri`, `NHGRI` and `mPanTro3-v2.1` are none of those, so the names resolve as plain assemblies.
  They cannot themselves be chimera components, whose names must be alphanumeric
  (`_COMPONENT_RE` in `assembly/chimera.py`).
* **`ucsc_name`** is blank for all three, because UCSC has no golden-path database for them.
  `calJac240_pri` is UCSC's GenArk label for GCA_049354715.1, and it equals the assembly name
  already, so the lookup finds the row either way.
* **`ncbi_assembly_id`** for chimpanzee is the RefSeq accession GCF_028858775.2, for consistency
  with every existing row. Ensembl files the FASTA under GenBank GCA_028858775.3. The NCBI
  assembly report says all 25 nuclear sequences are identical (`=`) between the two. Only MT
  differs: GenBank CM054459.2 is 16,569 bp, RefSeq NC_001643.1 is 16,554 bp. Ensembl's FASTA
  index gives MT as 16,554 bp. So, inferred from length, Ensembl's FASTA carries the RefSeq
  mitochondrion and GCF_028858775.2 describes its sequence set exactly.
* **`source_url`** for the RefSeq pairs is the `annotation_releases/<taxid>/<release>/` copy,
  not `genomes/all/GCF/…`. The GCF directory is rewritten whenever RefSeq re-annotates the
  assembly. The release directory is kept: `annotation_releases/9544/103/` (Mmul_10, 2019) is
  still served. FASTA and GTF come from the same directory, so the pair cannot drift apart.
* **Ensembl's FASTA is bgzip (`.fa.bgz`).** bgzip writes a multi-member gzip stream. The package
  decompresses through `pooch.Decompress(method="gzip")`, which opens the file with Python's
  `gzip` module (pooch `processors.py`). That module reads concatenated members: checked with
  two concatenated `gzip.compress` outputs, which decompressed to both records. The package
  names the archive `<assembly>.fa.gz` whatever the URL's suffix (`assembly/download.py`).
* **`intron_length_cap`** is blank for all three. No provider or paper read for this note states
  a cap for these assemblies.
* **Annotation `name` and `version`** follow the existing RefSeq row (`refseq_rs_…`,
  `RS_…`). For Ensembl Beta, whose genebuilds have dates rather than release numbers, they use
  the genebuild date.

## 5. Sizes, for the run plan

`Content-Length` from `HEAD`:

| File | Bytes | Last-Modified |
| --- | --- | --- |
| calJac240_pri FASTA | 907,027,141 | 2026-01-01 |
| calJac240_pri GTF | 40,542,866 | 2026-01-01 |
| T2T-MMU8v2.0 FASTA | 920,292,229 | 2025-12-11 |
| T2T-MMU8v2.0 GTF | 38,390,590 | 2025-12-11 |
| mPanTro3 Ensembl FASTA (`softmasked.fa.bgz`) | 974,372,182 | 2026-04-13 |
| mPanTro3 Ensembl GTF | 22,857,932 | 2026-04-13 |

About 2.9 GB compressed for all six. Unpacked, each FASTA is about 3 Gb of sequence: total
sequence length 2,933,409,465, 3,115,120,525 and 3,177,739,762 bp (NCBI Datasets).
Ensembl publishes `md5sum.txt` beside its files: `softmasked.fa.bgz` is
`1cc8ecf9451b553cfd714944d279af82` and `genes.gtf.gz` is `0995afa9017bbafc57ee57f57077b9df`.

## 6. What a user should know

* **Chimpanzee chromosome numbers are not panTro6's.** mPanTro3 numbers its chromosomes 1–23
  in its own order, and records the human homolog in each sequence name. For example,
  `chr12_hap1_hsa2a` and `chr13_hap1_hsa2b` are the two halves that panTro6 calls `chr2A` and
  `chr2B`, and `chr2_hap1_hsa3` is homologous to human 3 (NCBI assembly report). Coordinates and
  chromosome numbers from panTro6 do not carry over.
* **The macaque reference has no mitochondrion.** RefSeq's T2T-MMU8v2.0 holds 22 sequences:
  chr1–20, X and Y. The GenBank twin has `chrMT` (CM111681.1) with no RefSeq counterpart
  (`<>`, `na`), and the GTF has no MT gene. Mitochondrial reads will align to nuclear
  mitochondrial insertions instead, or not at all.
* **Ensembl Beta re-dumps files.** mPanTro3's GTF is dated 2026-04-13 for a 2025_05 genebuild,
  and `md5sum.txt` was rewritten on 2026-09-11. The path keeps the genebuild date. If Ensembl
  regenerates the file, the pinned sha256 will catch it; it is not guaranteed byte-stable.
