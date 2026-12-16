# Paired-end reads downloaded from the SRA

Paired-end FASTQ files downloaded from the NCBI Sequence Read Archive (SRA) with
`fasterq-dump` or `fastq-dump` usually give **both reads of a pair the same name**. BeeGees'
concat mode puts R1 and R2 reads into one file, so MitoGeneExtractor (MGE) finds every pair
twice and stops. Add `_R1` / `_R2` to the read names before running BeeGees, as described below.

Merge mode and SE mode are not affected: each read name appears only once in the files MGE
reads in those modes. Reads straight from an Illumina sequencer are not affected either (see
[Why it happens](#why-it-happens)).

## Symptoms
In concat mode, the MGE job for an affected sample fails after reading its input. Retries
fail in the same way, whatever memory they are given.

- `03_barcode_recovery/concat_mode/out/{sample}_r_{r}_s_{s}_summary.out`:
  ```
  ===== MitoGeneExtractor Failed =====
  Exit code: 253
  ERROR: Unknown failure (exit code 253)
  ```
- `03_barcode_recovery/concat_mode/err/{sample}_r_{r}_s_{s}_summary.err`:
  ```
  ERROR: The sequence names in the DNA input file (typically the read sequences) are not unique when trimming them at the first space. ...
  ```

Exit code 253 is MGE exiting with error -3. It is not an out-of-memory kill, which shows up as
exit code 137.

## Why it happens
MGE (and exonerate) use the read name up to the first space as the read's ID, and every ID
must be unique. BeeGees already replaces spaces with underscores before MGE runs. That is
enough for Illumina reads, but not for SRA reads.

**Illumina:** the part after the space starts with the read number (`1:` or `2:`), so the two
reads of a pair still have different names:
```
R1: @LH00179:25:22GY7JLT3:8:1101:35201:1080 1:N:0:GNCCAAGTTA+AATATGCCAG
R2: @LH00179:25:22GY7JLT3:8:1101:35201:1080 2:N:0:GNCCAAGTTA+AATATGCCAG
```

**SRA:** the default `fasterq-dump` header is `@<accession>.<spot> <spot> length=<length>`.
Nothing in it says which read of the pair it is, so R1 and R2 get identical headers, and they
are still identical after the spaces are replaced:
```
R1: @SRR3262630.1 1 length=90    ->  @SRR3262630.1_1_length=90
R2: @SRR3262630.1 1 length=90    ->  @SRR3262630.1_1_length=90
```

## Check your files
Compare the first header of R1 and R2 for a sample:
```bash
zcat -f SRR3262630_1.fastq.gz | head -n 1
```
```bash
zcat -f SRR3262630_2.fastq.gz | head -n 1
```
If the two lines are identical, fix the files as described below. If they differ (for example
`1:N:0:...` and `2:N:0:...`), nothing needs to be done.

## Fix: add `_R1` / `_R2` to the read names
The commands below write new, gzipped copies of the files with `_R1` or `_R2` added straight
after each read ID. Nothing else in the files changes, and the original files are left as they
are:
```
R1: @SRR3262630.1 1 length=90    ->  @SRR3262630.1_R1 1 length=90
R2: @SRR3262630.1 1 length=90    ->  @SRR3262630.1_R2 1 length=90
```

Use `_R1` / `_R2`, **not** `/1` / `/2`. The aligners used by BeeGees' human and reference
filters (minimap2 and bwa) remove a trailing `/1` or `/2` from read names. The filters then
cannot match reads back to their alignments by name.

### One sample
```bash
set -euo pipefail

R1=/path/to/SRR3262630_1.fastq.gz   # raw R1 file (gzipped or not)
R2=/path/to/SRR3262630_2.fastq.gz   # raw R2 file (gzipped or not)
OUT_DIR=/path/to/relabelled          # where the new files are written
SAMPLE=SRR3262630

mkdir -p "$OUT_DIR"
# Header lines are lines 1, 5, 9, ... ("1~4"); only those are changed.
zcat -f "$R1" | sed -E '1~4 s/^(@[^ ]*)/\1_R1/' | gzip > "$OUT_DIR/${SAMPLE}_R1.fastq.gz"
zcat -f "$R2" | sed -E '1~4 s/^(@[^ ]*)/\1_R2/' | gzip > "$OUT_DIR/${SAMPLE}_R2.fastq.gz"
```

### Every sample in a directory
This expects the `fasterq-dump --split-files` naming (`<accession>_1.fastq.gz` and
`<accession>_2.fastq.gz`) and looks in `RAW_DIR` and its subdirectories. Change the patterns
if your files are named differently.
```bash
set -euo pipefail

RAW_DIR=/path/to/sra_downloads
OUT_DIR=/path/to/relabelled
mkdir -p "$OUT_DIR"

find "$RAW_DIR" -name '*_1.fastq.gz' | sort | while read -r R1; do
    R2="${R1%_1.fastq.gz}_2.fastq.gz"
    SAMPLE=$(basename "${R1%_1.fastq.gz}")
    if [ ! -f "$R2" ]; then
        echo "Skipping $SAMPLE: no R2 file at $R2" >&2
        continue
    fi
    echo "Relabelling $SAMPLE"
    zcat -f "$R1" | sed -E '1~4 s/^(@[^ ]*)/\1_R1/' | gzip > "$OUT_DIR/${SAMPLE}_R1.fastq.gz"
    zcat -f "$R2" | sed -E '1~4 s/^(@[^ ]*)/\1_R2/' | gzip > "$OUT_DIR/${SAMPLE}_R2.fastq.gz"
done
```
Large files take a while to recompress. On an HPC cluster, run this as a job rather than on a
login node. If `pigz` is installed, replace `gzip` with `pigz -p 4` to compress with 4 threads.

### Check the new files
The first headers should now differ only in `_R1` / `_R2`, and each pair of files should have
the same number of reads:
```bash
zcat /path/to/relabelled/SRR3262630_R1.fastq.gz | head -n 1
```
```bash
zcat /path/to/relabelled/SRR3262630_R2.fastq.gz | head -n 1
```
```bash
echo "R1 reads: $(( $(zcat /path/to/relabelled/SRR3262630_R1.fastq.gz | wc -l) / 4 ))"
```
```bash
echo "R2 reads: $(( $(zcat /path/to/relabelled/SRR3262630_R2.fastq.gz | wc -l) / 4 ))"
```

### Point samples.csv at the new files
Use the relabelled files in the `forward` and `reverse` columns of `samples.csv`:

| ID | forward | reverse | taxid |
|---|---|---|---|
| SRR3262630 | /path/to/relabelled/SRR3262630_R1.fastq.gz | /path/to/relabelled/SRR3262630_R2.fastq.gz | `<taxid>` |

If a run has already failed for these samples, rerun BeeGees after updating `samples.csv`.
The changed input files make Snakemake rerun those samples from the start.
