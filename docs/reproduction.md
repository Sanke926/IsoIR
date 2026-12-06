# Analysis reproduction

## Software

| Stage | Software used |
| --- | --- |
| IsoIR allocation | Python 3.8.10, pysam 0.22.1, NumPy 1.24.4, pandas 2.0.3 |
| Intronic coverage and depth | iREAD 0.8.9, BEDOPS 2.4.20, samtools 1.20, Perl Parallel::ForkManager 2.02 |
| Transcript quantification | Salmon 1.4.0 |
| Differential analysis | R 4.4.1, limma 3.60.6 |
| Controlled simulation | STAR 2.5.3a, SciPy 1.10.1, kallisto 0.50.1, SUPPA2 v2.4 |
| GO analysis | R 4.5.3, clusterProfiler 4.18.4, org.Hs.eg.db 3.22.0, GO.db 3.22.0 |

GTFtools generates the independent-intron and transcript-intron tables. The programs listed above are installed separately. Add the iREAD helper programs and BEDOPS to `PATH`. On systems where the iREAD wrapper passes a Unicode dash to BEDOPS, use the ASCII `-r` and `-m` flags in its `bam2bed` command.

## MayoRNAseq analysis

Request the temporal cortex RNA-seq files through [Synapse accession syn5550404](https://www.synapse.org/Synapse:syn5550404). The analysis included 84 Alzheimer's disease samples and 80 controls. The cohort tables use the input quantifications and differential analysis matrices of that cohort analysis. One control sample's iREAD count file contained 38,605 of the 232,511 independent intron rows.

To prepare the annotation inputs, generate the intron tables from the Ensembl 77 GRCh38 GTF and derive the group file as described in the [command reference](api.md). Keep chromosome and transcript identifiers consistent across the BAM, annotation, and transcript reference.

For each sample, quantify transcript expression with Salmon using the matched transcriptome index and paired-end library type. Use iREAD with the independent-intron table and the coordinate BAM. The commands below show the options and file interfaces.

```bash
salmon quant -p 4 -i "$salmon_index" -l "$library_type" \
    -1 "$reads_1" -2 "$reads_2" --gcBias --seqBias --validateMappings -o salmon
bam_count=$(python -c 'import pysam,sys; print(pysam.AlignmentFile(sys.argv[1], "rb").count())' "$bam")
python "$ISOIR_IREAD" "$bam" introns_d.bed -o iread -t "$bam_count" -k 4 -s 3 -m 3
mkdir -p isoir
python src/isoir.py "$bam" -g groups.tsv --iread_output "$iread_table" -e salmon/quant.sf -o isoir/
```

For differential analysis, prepare a TSV manifest with one row per sample and the following columns.

| Column | Content |
| --- | --- |
| `sample` | Unique sample name |
| `group` | `exp` for AD and `ctrl` for controls |
| `paired_fragment_depth` | QC-passed `paired in sequencing` count from `samtools flagstat`, divided by two |
| `counts` | IsoIR result path, absolute or relative to the manifest |

```bash
python scripts/build_matrix.py samples.tsv cohort_results --mode isoir
Rscript scripts/collapsed_limma.R cohort_results/matrix.csv.gz \
    cohort_results/groups.csv cohort_results/limma.tsv.gz
```

The matrix builder applies the paper's log CPM transformation with an offset of two divided by mean library size in millions of fragments. The limma script returns one row per event with log fold change, raw p value, and BH-adjusted p value (`q`). Significant events satisfy `q < 0.05`. To analyze independent introns, use `--mode collapsed` for IsoIR or `--mode iread` with iREAD result files in the manifest.

## Controlled simulation

Set `ISOIR_IREAD` and `ISOIR_SUPPA` to the absolute paths to `iread.py` and `suppa.py`. STAR, Salmon, and kallisto are picked up from `PATH` by default. Set `ISOIR_STAR`, `ISOIR_SALMON`, `ISOIR_KALLISTO`, or `ISOIR_SUPPA_PYTHON` to select particular installations.

```bash
python -m pip install -r requirements-benchmark.txt
python scripts/controlled_simulation.py
python scripts/benchmark_kallisto.py
```

The simulation generates a synthetic reference and nine paired-end read sets under `sim/`. It evaluates 96 genes with shared introns across three coverage settings and three seeds. The kallisto script uses the same read sets and augmented transcriptome and writes its output to `sim_kallisto/`. Supply `--pilot` to the simulation script to run the first setting by itself in a separate checkout.

To compute the detection and attribution tables directly from the synthetic scores used in the paper, run:

```bash
python scripts/benchmark_kallisto.py --score-table results/simulation_scores.tsv.gz
```
