# Plan

Working rule: small steps (skeleton -> one module -> wire -> run -> test).
Before each step: plan and options, decide, then implement, run, commit, push.
This file and `DEVLOG.md` are the project memory; read them first in a new session.

## Environment notes (checked 2026-12-10, cloud sandbox)
- Java 21, Python 3.13, git present. No Nextflow, conda/micromamba, R.
- Docker CLI present but no daemon -> use `conda` profile locally, `docker` profile for CI/users.
- Reachable: raw.githubusercontent.com, conda.anaconda.org, pypi.org, maven central.
- Blocked (needs allowing in environment settings):  ftp.1000genomes.ebi.ac.uk,
  bochet.gcc.biostat.washington.edu, get.nextflow.io, github.com releases,
  quay.io, depot.galaxyproject.org.
- Everything installed in the sandbox is ephemeral; `scripts/setup_env.sh`
  recreates it (micromamba 2.10.0 + Nextflow 26.10.6 from bioconda).
- Plugins (nf-schema) are downloaded by Nextflow from a plugin registry; this host
  is likely blocked too (check in step 2). www.nextflow.io is blocked but harmless.

## Principles (from the owner)
- Demo/test data must stay light: no heavy files in the repo or in the test profile;
  the pipeline must simply be reproducible on large data.
- The visualisation (step 10) is where we invest the most effort.

## IMPUTE design decision: trait-locus panel (decided with owner)
Instead of one few-Mb chr22 window, IMPUTE runs on three ~1 Mb loci chosen from a scan of the
GWAS Catalog v2 (open data) for reported diet / coffee / alcohol / sleep / taste associations.
Each locus is streamed with `bcftools view -r` from the 1000G high-coverage GRCh38 panel.
- chr15:74-75 Mb  CYP1A2/CYP1A1  caffeine, coffee/tea, sleep, alcohol
- chr12:111-112 Mb ALDH2          alcohol, coffee/tea, diet
- chr16:53-54 Mb  FTO             taste/food liking, alcohol, sleep/chronotype, diet
Regions travel as a channel, so the workflow scatters over loci in parallel (Nextflow
showcase; Snakemake equivalent: expand() over wildcards). Test profile may run one locus.
Report framing: associations are with habits/measurements ("tendency"), never "can/cannot eat X";
each SNP shown with evidence (study, PMID, p-value); educational, not medical advice.
GWAS scan script to be added under scripts/ (requires www.ebi.ac.uk).

## Code style
Code comments are production-grade: describe what and why of the code only. No conversation,
decisions, debugging notes or references to DEVLOG/Snakemake in code. Those belong in DEVLOG/README.

## Licensing rule
Only openly licensed data and tools; nothing restricted. Checked 2026-12-10 from
conda package metadata: fastp, bwa-mem2, samtools, nf-test = MIT; bcftools, MultiQC,
PLINK 2, Beagle 5.4 = GPL-3.0; Nextflow = Apache-2.0; nf-core test-datasets = MIT;
1000 Genomes = open data (cite it in the README). Tools are fetched at run time,
never committed. Add a LICENSE for this repo and a citations section in step 13.

## Network
Allowed via the personal environment `allelo`: registry.nextflow.io and
public-cr-prod.seqera.io (nf-schema plugin), ftp.1000genomes.ebi.ac.uk,
bochet.gcc.biostat.washington.edu. Still blocked: quay.io, depot.galaxyproject.org,
get.nextflow.io, www.nextflow.io (harmless).

## Checklist
- [x] 0. Repo hygiene: .gitignore, README stub, PLAN, DEVLOG
- [x] 1. Install micromamba + Nextflow (scripts/setup_env.sh), hello-world check
- [x] 2. Skeleton: main.nf, nextflow.config, profiles (test/conda/docker), nf-schema, nextflow_schema.json
- [x] 3. CALL modules (fastp, bwamem2 index+mem, samtools sort/markdup/index + bcftools mpileup/call/norm/filter done, verified standalone; todo: bcftools stats, MultiQC): fastp, bwa-mem2, samtools, bcftools (mpileup/call, norm/filter, stats), MultiQC
- [x] 4. CALL workflow wired + run on test data (`-profile test,conda`, ~2 min)
- [ ] 5. nf-test for two modules + CALL workflow
- [x] 6. IMPUTE: fetch region (bcftools view -r), PLINK2 QC + summary table (cyp1a2 verified)
- [x] 7. IMPUTE: stratified reference/target split
- [x] 8. IMPUTE: masking (random 10%, array-like ~5%), Beagle 5.4, naive --fill-missing-a2 baseline
- [x] 9. IMPUTE: accuracy (concordance, dosage r2; per MAF bin and super-population)
- [ ] 10. Report: plotly HTML (genotype matrix, imputation view, AF differences), PNGs in docs/
- [ ] 11. nf-test for IMPUTE workflow
- [ ] 12. GitHub Actions CI (docker profile)
- [ ] 13. README: mermaid, usage, outputs, screenshots, results table, design decisions

## Open decisions
- Repo visibility (public/private): undecided.
