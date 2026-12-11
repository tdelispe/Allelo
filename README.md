# allelo

A Nextflow (DSL2) pipeline with two modes, built on public data:

- **`call`** – reads to filtered variants: fastp → bwa-mem2 → samtools → bcftools → MultiQC.
- **`impute`** – 1000 Genomes phased panel → PLINK 2 QC → stratified reference/target split →
  masking → Beagle 5.4 → accuracy per MAF bin and per super-population, plus one
  self-contained interactive HTML report.

## Why this repo exists

I build production WGS pipelines in Snakemake (QC, alignment, variant calling,
PRS, pharmacogenomics) but had not written my own Nextflow pipeline. This repo
is how I learn Nextflow: by rebuilding, on public data, the kind of genomics
work I already do. Design decisions and mistakes are recorded in
[`DEVLOG.md`](DEVLOG.md); the step checklist is in [`PLAN.md`](PLAN.md).

## Workflow

```mermaid
flowchart LR
  subgraph call [mode: call]
    R[FASTQ samplesheet] --> FP[fastp] --> BW[bwa-mem2 mem] --> SO[samtools sort]
    SO --> MD[markdup] --> MP[bcftools mpileup/call] --> NO[norm] --> FI[filter]
    FI --> ST[bcftools stats] --> MQ[MultiQC]
    FP --> MQ
    MD --> MQ
  end
  subgraph impute [mode: impute]
    P[1000G panel, region streamed] --> QC[PLINK2 QC] --> SP[split samples]
    SP --> MK[mask: random 10% / array-like 5%]
    MK --> BE[Beagle 5.4]
    MK --> NA[PLINK naive fill]
    BE --> EV[evaluate]
    NA --> EV
    EV --> RP[build_report: HTML]
    GW[GWAS Catalog associations] --> RP
  end
```

## Running it

Requirements: Java 17+ and Nextflow. `scripts/setup_env.sh` installs micromamba and a
Nextflow environment if you have neither.

```bash
# variant calling on a tiny public test set (~2 minutes)
nextflow run . -profile test,conda

# imputation on one 1 Mb locus (~1.5 minutes)
nextflow run . -profile test_impute,conda

# imputation on three loci (CYP1A2, ALDH2, FTO)
nextflow run . --mode impute --regions assets/regions.csv -profile conda --outdir results_all
```

Use `-profile docker` instead of `conda` to run in containers. Both profiles use the same
pinned tool versions. The report step uses a small image built from `docker/report`:

```bash
docker build -t allelo-report:0.1.0 docker/report
```

Parameters are validated by nf-schema against `nextflow_schema.json`
(`nextflow run . --help` lists them).

## Outputs

| Path | Content |
|---|---|
| `fastp/`, `alignments/`, `variants/` | read QC, duplicate-marked BAM + index, filtered VCF |
| `multiqc/multiqc_report.html` | MultiQC report including a software-versions table |
| `impute/report/allelo_report.html` | the interactive imputation report |
| `impute/client_reports/*.html` | personal trait-tendency pages, one per ancestry group |
| `impute/report/accuracy_summary.tsv` | headline accuracy per locus, scenario and method |
| `impute/{qc,split,masking,beagle,…}/` | QC summary, sample split, masking summary, Beagle output, accuracy tables |

## The personal trait report

Separate from the technical report, the pipeline writes one short client-style page per ancestry group
(`impute/client_reports/client_report_<POP>.html`): a reference sample's genotypes at the strongest reported variants for
coffee, alcohol, sleep, taste and diet, drawn as a wheel (one spoke per variant, two beads for the two copies, spoke length
for strength of evidence) with plain-language cards. It is written as tendencies in populations, never as advice.

![personal report](docs/client_report.png)

## The technical report

The report opens with a pass/fail verdict for the run (QC yield, target size per
population, masking fraction, accuracy thresholds, Beagle ≥ naive baseline in every MAF bin).
Each locus then gets a tab with:

- a **locus map**: reported GWAS associations by category, allele frequency by super-population,
  the largest frequency difference between populations, and imputation accuracy along the region;
- a **genotype matrix** around the strongest reported association, samples grouped by population;
- an **imputation view** showing observed, correctly imputed and wrongly imputed genotypes;
- a **trait atlas**: for the lead variants of each trait category, how common the reported effect allele is in each
  super-population next to the strength of the reported evidence;
- **accuracy** by MAF bin and by super-population, and the underlying GWAS association tables.

![overview](docs/report_overview.png)
![locus map](docs/cyp1a2_map.png)
![imputation view](docs/cyp1a2_imputation.png)
![trait atlas (ALDH2)](docs/aldh2_atlas.png)
![accuracy by MAF](docs/cyp1a2_accuracy_maf.png)

The GWAS associations (diet, coffee, alcohol, sleep, taste) come from the public GWAS
Catalog (`scripts/gwas_region_scan.py` → `assets/trait_associations.tsv`). They are shown as
reported statistical tendencies in a population, for education. They are not medical advice
and say nothing about what any individual can or cannot eat or drink.

## Results

2,590 unrelated founders from the 1000 Genomes high-coverage GRCh38 phased panel, split
stratified by super-population into 2,332 reference and 258 target samples (AFR 69, AMR 35,
EAS 51, EUR 52, SAS 51 in the target). Beagle 5.4 with the GRCh38 genetic map. The naive
baseline fills missing genotypes with PLINK `--fill-missing-a2`.

Concordance / dosage r² on the masked genotypes:

| Locus | Scenario | Beagle | Naive baseline |
|---|---|---|---|
| CYP1A2 (chr15) | random 10% masked | 99.42% / 0.986 | 78.10% / 0.285 |
| CYP1A2 (chr15) | array-like (5% of sites kept) | 97.78% / 0.953 | 74.98% / 0.000 |
| ALDH2 (chr12) | random 10% masked | 99.74% / 0.991 | 82.21% / 0.176 |
| ALDH2 (chr12) | array-like | 98.97% / 0.968 | 81.87% / 0.000 |
| FTO (chr16) | random 10% masked | 99.60% / 0.990 | 74.86% / 0.259 |
| FTO (chr16) | array-like | 97.20% / 0.941 | 71.94% / 0.000 |

The naive baseline has r² 0 in the array scenario because it predicts a constant per site.

## Testing

```bash
nf-test test modules                                         # module tests
nf-test test tests/call.nf.test   --profile conda,test        # CALL workflow
nf-test test tests/impute.nf.test --profile conda,test_impute # IMPUTE workflow
```

GitHub Actions runs the same suites with the docker profile (`.github/workflows/ci.yml`).

## Design decisions

- **Real regions, streamed.** The panel is never downloaded in full; `bcftools view -r` reads
  only the requested loci over HTTPS, so the pipeline is reproducible on large data but light by default.
- **Per-super-population Hardy–Weinberg.** Testing HWE on the pooled panel removed ~20% of
  variants through population structure alone (Wahlund effect), so it is tested per super-population.
- **Stratified split, unphased masked input.** Target samples are drawn per super-population and the
  masked genotypes are written unphased so the truth's phase cannot leak into Beagle.
- **A held-out site in the random scenario.** Beagle only writes DS/GP when at least one reference
  marker is missing from the target; one site is hidden entirely so dosage exists in every scenario.
- **Two scenarios.** Random masking tests general imputation; array-like keeps ~5% of common sites,
  which is closer to genotyping-array use.
- **A baseline.** Accuracy numbers mean little alone; the major-allele fill shows what "no model" scores.
- **Report as a separate script.** `bin/build_report.py` is a plain Python script run by one process,
  so it can be tested and re-run without touching the imputation.
- **Same versions in conda and docker.** Each module declares both with matching pinned versions.

## Data, tools and licences

- 1000 Genomes high-coverage phased panel (Byrska-Bishop et al. 2022, *Cell*); please cite it when reusing results.
- GWAS Catalog (EMBL-EBI), open data.
- nf-core test datasets (MIT) for the CALL test reads.
- Tools: Nextflow (Apache-2.0); fastp, bwa-mem2, samtools, nf-test (MIT); bcftools, MultiQC,
  PLINK 2, PLINK 1.9, Beagle (GPL-3).
- This repository is MIT licensed (`LICENSE`).
