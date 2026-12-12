# How to register the lab's assemblies on a cluster

This page registers every shipped assembly and its default annotation into the cluster's
shared data directory. Every project on the cluster then reads the same copy. The shipped
tables pin each FASTA and GTF by URL and checksum, so the files you get are the ones the
lab registered. Both tables are in `src/genome/data/`: `assembly_metadata.tsv` and
`annotation_metadata.tsv`.

## Before you start

- You hold a Slurm job on a compute node that can reach the internet. Every step on this
  page runs on that node. A cluster whose compute nodes have no internet needs the
  downloads done elsewhere first.
- `pixi` is installed and the repository is cloned on the cluster. Run `git pull` so the
  tables are current.
- The shared data directory has room. For the space each assembly takes, see
  [Expect this much disk](#expect-this-much-disk).

## Let the data directory resolve itself

Leave `LIULAB_DATA` unset. When it is unset, the package uses the first lab path that
exists on the machine, and on a lab cluster that path is the shared root. For how the root
is chosen, see [the data directory](../index.md#the-data-directory).

Point `TMPDIR` at scratch. The downloads and unpacked files pass through it before they
move into place:

```bash
unset LIULAB_DATA
export TMPDIR=/path/to/your/scratch/genome-tmp
mkdir -p "$TMPDIR"
```

## Register every assembly in parallel

Each assembly is independent, so all of them run at once. Within one assembly the order
is fixed: the annotation comes second, because its chromosome check reads the assembly's
`chrom.sizes`. A chimera such as `ce11_ecHT115` is built from assemblies already on disk,
so it runs after the others finish.

Save this script as `register-all.sh` and run it from the repository root:

```bash
#!/usr/bin/env bash
set -uo pipefail
mkdir -p logs

retry() {  # a long download can drop; try three times
  local n
  for n in 1 2 3; do "$@" && return 0; echo "attempt $n failed: $*"; sleep 60; done
  return 1
}

one() {  # one assembly, then its default annotation if the table names one
  local asm=$1 ann
  ann=$(awk -F'\t' -v a="$asm" '$1==a && $7=="yes" {print $2}' \
    src/genome/data/annotation_metadata.tsv)
  {
    retry pixi run genome assembly register "$asm" --json \
      && { [[ -z $ann ]] || retry pixi run genome annotation register "$asm" "$ann" --json; }
  } >>"logs/$asm.log" 2>&1 && echo "OK $asm" || echo "FAILED $asm (see logs/$asm.log)"
}

assemblies=$(awk -F'\t' 'NR>1 {print $1}' src/genome/data/assembly_metadata.tsv)

for asm in $assemblies; do
  [[ $asm == *_* ]] || one "$asm" &
done
wait

for asm in $assemblies; do   # chimeras, once their parts are registered
  [[ $asm == *_* ]] && one "$asm" &
done
wait
```

Each line of output names one assembly: `OK` if both of its steps finished, `FAILED` with
the log to read if not.

Run the script again after a failure. A step that already finished reads its record,
reports itself and downloads nothing, so only the failed steps do any work.

## Check the result

```bash
pixi run genome assembly list
```

Every shipped assembly reads as registered. For any one of them,
`pixi run genome annotation list <assembly>` shows its default annotation as registered.

If an annotation registration fails with a chromosome mismatch, the GTF and the FASTA
spell chromosome names differently. That pair is unusable together, so report it rather
than turning the check off. See
[when a registration is refused](annotations.md#when-a-registration-is-refused).

## Expect this much disk

The space each assembly takes, with its default annotation and the annotation's database:

| Assembly | Species | Disk |
| --- | --- | --- |
| `BDGP6` | fruit fly | 0.5 GB |
| `TAIR10` | Arabidopsis | 0.6 GB |
| `GRCz13ab` | zebrafish | 3.2 GB |
| `GRCr8` | rat | 5.3 GB |
| `mPanTro3` | chimpanzee | 5.9 GB |
| `T2TMMU8` | rhesus macaque | 8.1 GB |
| `calJac240` | marmoset | 8.3 GB |

These seven together took 22 minutes in parallel on one node with 16 CPUs. The slowest
download sets that time.
