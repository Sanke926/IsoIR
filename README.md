# IsoIR

IsoIR estimates intron retention at transcript resolution. It allocates reads from each independent intron to splice-junction groups and then to transcripts using transcript abundance. The output contains an allocated intronic read count for each transcript and intron.

## 1. Installation

```bash
git clone --branch v1.0.0 https://github.com/Sanke926/IsoIR.git
cd IsoIR
python3.8 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The paper used Python 3.8.10. GTFtools, iREAD, samtools, and Salmon prepare the inputs. The [reproduction guide](docs/reproduction.md) lists versions and the software needed for the cohort and simulation analyses.

## 2. IsoIR input

| File | Contents |
| --- | --- |
| Coordinate BAM | Alignments on the same reference as the annotation and intron coordinates |
| Group table | Independent-intron coordinates, splice-intron coordinates, and the transcripts in each group |
| iREAD count table | Per-intron fragment counts from the sample BAM |
| Salmon `quant.sf` | Transcript identifiers and expression in TPM |

See the [command and input reference](docs/api.md) for the group builder and file columns.

## 3. Example usage

The example is synthetic and uses two transcripts, two introns, and one observed splice junction.

```bash
mkdir -p sample_output/run
python scripts/make_example.py sample_output/run/toy.bam
python src/isoir.py sample_output/run/toy.bam \
    -g sample_input/groups.tsv \
    --iread_output sample_input/toy.ir.txt \
    -e sample_input/quant.sf \
    -o sample_output/run/
diff -u sample_output/toy.expected.tsv sample_output/run/toy.txt
```

In the expected output, IsoIR allocates 9 and 3 reads to the two transcripts at the supported intron. The other intron receives zero because it has no matching splice-junction evidence.

## 4. Paper results

The MayoRNAseq analysis included 84 Alzheimer's disease samples and 80 controls. IsoIR identified 49,517 significant transcript-intron events across 7,633 genes at BH FDR below 0.05. The [cohort summary](results/mayo_tcx_summary.json) and [GWAS enrichment table](results/mayo_tcx_gwas_enrichment.tsv) report the cohort results.

In the controlled shared-intron simulation, IsoIR achieved higher average precision than Salmon and kallisto with an intron-augmented transcriptome when a single fragment could not connect the retained sequence to a transcript-specific marker. Salmon and kallisto achieved higher average precision overall and under the near-marker condition. The [detection table](results/detection_summary.tsv) and [transcript attribution table](results/attribution_summary.tsv) report these metrics by condition.

MayoRNAseq sequencing data are available by request via the [AD Knowledge Portal, syn5550404](https://www.synapse.org/Synapse:syn5550404). The repository provides code, synthetic examples, and aggregate tables.

## 5. License and citation

IsoIR is available under the [MIT License](LICENSE). Cite the [software release](https://github.com/Sanke926/IsoIR/releases/tag/v1.0.0) and the associated manuscript by Yu-He Liu, Cui-Xiang Lin, and Hong-Dong Li.
