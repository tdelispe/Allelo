# allelo

A Nextflow (DSL2) pipeline for SNP calling, genotype QC and imputation, with an
interactive genotype report.

## Why this repo exists

I build production WGS pipelines in Snakemake (QC, alignment, variant calling,
PRS, pharmacogenomics) but had not written my own Nextflow pipeline. This repo
is how I learn Nextflow: by rebuilding, on public data, the kind of genomics
work I already do. Design decisions and mistakes are recorded in `DEVLOG.md`.

## Status

Work in progress. See `PLAN.md` for the step checklist.
