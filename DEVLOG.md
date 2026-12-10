# DEVLOG

Honest log of what the AI assistant proposed, what I accepted, changed or
rejected, and any bug or wrong assumption caught (by either of us).

## Step 0: environment check and repo hygiene
- Proposed: check tools and host reachability before building anything.
- Found: no Nextflow/conda; Docker CLI without a daemon; several hosts blocked
  (1000G FTP, Beagle maps, get.nextflow.io, quay.io, galaxyproject depot).
- Decision: use a `conda` profile locally and a `docker` profile for CI/users.
- Decision: project memory lives in the repo (PLAN.md, DEVLOG.md) because the
  sandbox is ephemeral.
- Note: first answer to "where do things get installed" was ambiguous; it
  means the cloud sandbox, not my own machine. Cost/billing claims were
  unverified and corrected.

## Step 1: micromamba and Nextflow
- Proposed three ways to get Nextflow; I chose bioconda via micromamba because
  get.nextflow.io and GitHub releases are blocked and bioconda is reachable.
- Installed micromamba 2.10.0 from conda-forge (static binary, no root) and
  Nextflow 26.10.6 (pinned) into a `nf` env. Everything lives in the ephemeral
  sandbox; `scripts/setup_env.sh` recreates it.
- Verified with a hello-world: a process with `conda 'bioconda::samtools=1.21'`
  ran and printed the version, so the conda profile mechanism works.
- Snakemake difference: Nextflow builds the conda env itself per process from the
  `conda` directive (like `conda:` in a rule), cached under the work dir.
- Side effect noticed: downloading conda-forge `current_repodata.json` to find the
  micromamba version cost ~90 MB; the script now pins the version instead.
- Possible problem ahead: nf-schema plugin download may hit a blocked host.

## Step 2: skeleton (WIP, not yet verified)
- Agreed: single `workflow {}` in main.nf dispatching on `--mode` to CALL/IMPUTE
  in workflows/; nf-core style meta maps (`tuple val(meta), path(...)`); tool
  versions defined once per module for both conda and docker.
- Wrote main.nf, nextflow.config (conda/docker/test profiles), conf/test.config,
  nextflow_schema.json, stub workflows.
- NOT verified: `nextflow run .` fails because the nf-schema plugin is fetched
  from registry.nextflow.io, which this sandbox blocks (403). Waiting for the
  host to be allowed; no workaround attempted.

### Step 2 resolved
- Allowed registry.nextflow.io, then also public-cr-prod.seqera.io (plugin files
  are served from there; wrong assumption on my side that one host was enough).
- Verified: no --mode -> "Missing required parameter(s): mode"; --mode bogus ->
  "Expected any of [call, impute]"; --mode call -> stub workflow runs, exit 0.
- Snakemake difference: nf-schema validates params against a JSON schema before
  any process runs, similar to `validate(config, schema)` in Snakemake.
- Created a dedicated environment `allelo` instead of editing Default.

## Step 3a: licences and the fastp module
- You asked to use only openly licensed data/tools. I checked licences from the
  conda metadata rather than from memory (results in PLAN.md).
- Agreed options: samplesheet CSV as input (wired in a later step); keep only trimmed
  FASTQ + JSON/HTML from fastp.
- Wrote modules/fastp/main.nf (conda fastp=1.4.0, container tag 1.4.0--h43da1c4_0,
  meta map, versions.yml, stub). Ran it standalone on nf-core test_1/test_2 FASTQ:
  success, versions.yml says fastp 1.4.0.
- Caught: my stub only created the _1 output for a paired-end sample; fixed.
- Not verified: the docker image tag (quay.io/depot are blocked here). The tag
  follows the BioContainers convention from the conda build string; CI will be
  the first real check.
- Snakemake difference: a process has no wildcards; the sample identity travels in
  the `meta` map next to the files, and `$task.cpus` replaces `threads`.

## Step 3b: bwa-mem2 index + mem
- Agreed: separate BWAMEM2_INDEX process; its output is a single-item channel that
  is turned into a value channel with `.first()` so every sample can reuse it.
- Ran FASTP -> BWAMEM2_INDEX -> BWAMEM2_MEM standalone on nf-core data: success.
  Reference is only 40 kb of chr22 (header `@SQ SN:chr22 LN:40001`), index builds in seconds.
- Observation (wrong assumption caught): bwa-mem2 2.3 prints version "2.2.1"
  (upstream did not bump the string). versions.yml therefore says 2.2.1 although
  conda installs 2.3. Need to handle this honestly in the MultiQC versions table.
- Problem: writing SAM produced a 143 MB file and ~533k reads from a 40 kb reference.
  Too heavy for a test profile. You said demos must stay light; so the test profile
  will subsample reads (fastp --reads_to_process via ext.args) and alignment should
  not keep a SAM (pipe into samtools instead). Decision pending.

## Step 3c: choosing a trait region (pivot in the visualisation idea)
- You wanted specific, reported associations grouped by theme (diet, sleep...) in one
  genomic region, any chromosome, light demo. My first answer was too generic
  (candidate SNPs from memory); I replaced it with a data-driven scan.
- Allowed www.ebi.ac.uk (GWAS Catalog, open data). Legacy REST API is gone (HTTP 410);
  used v2. Wrong assumptions caught: `efo_trait` text filter needs exact labels
  (returned 0 for "vegetable consumption"); the Catalog has no vegetable-intake term,
  so I listed all 24,515 EFO traits and picked 156 diet/coffee/alcohol/sleep/taste ones.
- Scan: 1 Mb windows, ranked by number of distinct traits. Top regions:
  chr16:53 Mb FTO (taste liking, alcohol, chronotype), chr12:111 Mb ALDH2 (alcohol,
  tea, coffee), chr4:102 Mb SLC39A8, chr15:74 Mb CYP1A2/CYP1A1/AHR (caffeine metabolite,
  coffee, insomnia, alcohol), chr4:99 Mb ADH cluster (alcohol).
- Caveat: counts are association rows across studies, not independent signals, and
  traits are habits/measurements, not "can/cannot eat X".
- Decision pending: which region.
