# Structural variant calling on chr21 from Oxford Nanopore reads

A Nextflow pipeline that aligns ONT reads, calls structural variants (SVs) with Sniffles2 and benchmarks the calls against a truth set with Truvari. It was developed during the NGSCN Winter School and runs each sample separately (here: `merged` and `simulated`).

## Pipeline

| Step | Process | Tool | Output folder |
|---|---|---|---|
| 1 | `RAW_QC` | samtools stats | `01_raw_qc` |
| 2 | `ALIGN_READS` | minimap2 (`-ax map-ont`), samtools | `02_aligned` |
| 3 | `ALIGN_QC` | samtools flagstat, coverage | `03_align_qc` |
| 4 | `CALL_SVS` | Sniffles2 (germline mode) | `04_raw_vcf` |
| 5 | `FILTER_SVS` | bcftools: PASS, `QUAL>=20`, `SUPPORT>=3` | `05_filtered_vcf` |
| 6 | `BENCHMARK_SVS` | Truvari bench | `06_benchmark` |

Results are written to `<outdir>/<sample>/<step folder>/`.

## Requirements

- Nextflow (tested with 25.04.6)
- samtools, minimap2 and bcftools (loaded as cluster modules in `nextflow.config`)
- Sniffles2, Truvari and tabix, for example from conda:

```bash
conda env create -f environment.yml
conda activate sv_pipeline
```

The module names, queue and input paths in `nextflow.config` are specific to the cluster used during the course. Change them for your own system.

## Input

| Parameter | Meaning |
|---|---|
| `--ref` | Reference FASTA (chr21) |
| `--truthset` | Truth set VCF, bgzipped, with a `.tbi` index |
| `--samples` | Glob of unaligned BAMs; each file's parent folder name becomes the sample name |

## Usage

```bash
nextflow run main.nf -resume
nextflow run main.nf -resume --outdir results_test --min_support 5
```

| Parameter | Default | Meaning |
|---|---|---|
| `--outdir` | `results` | Output folder |
| `--min_support` | 3 | Minimum supporting reads (step 5) |
| `--min_qual` | 20 | Minimum QUAL (step 5) |
| `--sizemax` | 3000000 | Largest SV size in bp compared by Truvari (its default is 50000) |

## Notes from the analysis

- **Mosaic mode:** a first run with Sniffles2 `--mosaic` found none of the 9 benchmarked truth variants. Without `--mosaic`, all 9 were found in both samples, because the truth variants are supported by many reads (germline-like). The input data also changed between the two runs, so this is not a strict comparison.
- **Recall and precision:** with the final run, recall was 100% in both samples. Precision was 1.5% for `merged` (606 unmatched calls) and 47.4% for `simulated` (10 unmatched calls, all breakend records at the ends of known inversions). Unmatched calls are not necessarily wrong: they may be real variants missing from the truth set.
- **Truth set size:** the truth set lists 13 variants. These results were produced with Truvari's default 50 kb limit, so only 9 were benchmarked. The `--sizemax` parameter in this version includes the four larger ones; results with it have not been recorded here yet.
- **Low-frequency variants** were not assessed in the germline-mode run.

## Next steps

- Rerun the benchmark with `--sizemax 3000000` and update the numbers above
- Inspect the breakend calls and the `merged` calls in IGV
- Optionally compare with another caller such as cuteSV
