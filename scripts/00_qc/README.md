# Computational Mollicutes screen (Additional file 13: Table S12)

`screen_mycoplasma_84libs.py` screens paired-end RNA-seq reads against nine complete *Mycoplasma*/*Acholeplasma* genomes with human rRNA and mitochondrial competitive decoys.

## Reference panel

The bundled directory `scripts/00_qc/reference_panel/` (override with `--ref-dir`) contains all required public NCBI reference sequences and annotations:

| File | Content |
|---|---|
| `mycoplasma_panel_9species.fa` | The nine complete genomes listed in `mycoplasma_panel_manifest.csv`; FASTA headers start with the panel ID followed by `|` (e.g. `>M_hyorhinis|NC_014448.1`) |
| `human_decoy_rRNA_mtDNA.fa` | Human 45S pre-rRNA (`NR_146144.1`) and mitochondrial genome (`NC_012920.1`) |
| `mycoplasma_panel_rRNA.bed` | Annotated rRNA loci of the nine genomes with 100-bp flanks (41 intervals) |
| `panel_manifest.csv` | Accession, genome length, GC% and rRNA locus counts (same as `mycoplasma_panel_manifest.csv`) |

All sequences are public NCBI records (accessions in `mycoplasma_panel_manifest.csv`).

## Reproducing the reported screen

```bash
python scripts/00_qc/screen_mycoplasma_84libs.py --fastq-dir /path/to/raw_fastq \
    --ref-dir scripts/00_qc/reference_panel --engine python --max-pairs 1000000
```

Use raw demultiplexed FASTQ files (before rRNA depletion). The reported results used the built-in Python engine on the first 1,000,000 read pairs of each library in file order; with `--engine auto` the script switches to bowtie2 on all reads when bowtie2 is installed, which will give different counts.

FASTQ files must be named `<Lineage><Day>d[C]<Replicate>_R1.fq.gz` / `_R2.fq.gz` (e.g. `Adipo4d1_R1.fq.gz`, `Chondro7dC2_R2.fq.gz`). Files downloaded from GSA-Human are named by run accession and need renaming with the run-to-sample table provided with the dataset.
