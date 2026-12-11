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

## Step 3d: light test data, samtools sort
- Region decision recorded in PLAN.md: three trait loci (CYP1A2, ALDH2, FTO) scattered in parallel.
- Light data: test profile passes `--reads_to_process 20000` to fastp via `ext.args`
  (conf/test.config). Real runs are unaffected. SAM went from 143 MB to 10.6 MB, sorted BAM 2.5 MB.
- Deviation from what I recommended: I proposed one bwa-mem2+samtools "mulled" module, but I
  cannot verify a mulled docker image tag here (quay.io blocked) and a wrong tag would break CI.
  So I kept one tool per process: BWAMEM2_MEM writes SAM, SAMTOOLS_SORT turns it into BAM.
  Trade-off: a temporary SAM on large data (users can set `cleanup = true`). Easy to revisit.
- Fixed the bwa-mem2 version problem: versions.yml now reports the pinned 2.3 instead of the
  binary's misleading "2.2.1" (comment in the modules explains why). Drift risk: the number is
  written next to the conda/container pins in each module.
- Verified: samtools flagstat 40000 reads (20000 pairs), header SO:coordinate, @RG present.
- Unverified: container tags for samtools (1.21--h96c455f_1) and bwa-mem2/fastp; CI will check.

## Step 3e: markdup + index, and a problem with the test data
- Agreed option A: one SAMTOOLS_MARKDUP process (sort -n | fixmate -m | sort | markdup via pipes),
  plus a small SAMTOOLS_INDEX. Ran FASTP -> BWA index/mem -> sort -> markdup -> index: success,
  header SO:coordinate, .bai produced.
- Redundancy I accepted: SAMTOOLS_SORT sorts by coordinate, then MARKDUP re-sorts by name.
  Wasteful; could be dropped later by feeding MARKDUP the SAM directly.
- WRONG ASSUMPTION (mine): I capped the test at 20,000 read pairs to keep it light without checking
  how many reads map. flagstat: 412/40000 mapped (1.03%). The nf-core reference is a 40 kb chunk of
  chr22 but the FASTQ comes from a much larger region, so most reads cannot map. With the cap the
  coverage is ~1x, so variant calling would find nothing meaningful.
- Options (pending): (A) drop the cap: all reads (~533k lines in the SAM earlier, ~1% mapping, roughly
  13x on 40 kb); (B) cap, but only for module tests; (C) look for another small dataset with a
  real mapping rate.

## Step 3f: no read cap, bcftools mpileup + call
- You chose option A (use all reads; I had recommended B). Removed the cap from conf/test.config
  and explained why in a comment. Your call was the simpler one: one test config, real variants.
- Wrote BCFTOOLS_MPILEUP_CALL (bcftools 1.21, mpileup piped into call, tabix index). Reference is
  passed as a second input channel (`fasta.first()`, a value channel reused by every sample).
- Ran the whole chain (7 processes) in 1m24s: mean depth 9.4x on the 40 kb reference
  (my "~13x" estimate was too optimistic), 135 records = 133 SNPs + 2 indels.
- Observation: many calls are junk-level (QUAL ~4, DP 1-3). That is exactly what the next
  module (norm + filter) is for; we will choose thresholds there instead of guessing now.
- Harmless warning: "MQ should be declared as Type=Float" from bcftools (header quirk).
- Unverified: bcftools container tag (1.21--h3a4d415_1).

## Step 3g: bcftools norm and filter
- Agreed option A: two separate modules, thresholds `QUAL>=20 && FORMAT/DP>=4` as a starting point.
- BCFTOOLS_NORM: split multiallelics (-m -any), drop REF mismatches against the FASTA (-c x).
  BCFTOOLS_FILTER: hard filter with `--include`. Thresholds are pipeline params (`--min_qual`,
  `--min_dp`), declared in nextflow_schema.json so they are validated.
- Result on the test sample: 135 called -> 137 after norm (2 multiallelic sites split) ->
  57 after filter (56 SNPs + 1 indel). So ~58% of raw calls were low-evidence noise.
- Not yet decided: whether QUAL>=20 / DP>=4 is the right cut for real WGS (at 30x you would use
  much higher DP); here depth is only ~9x. Kept as parameters on purpose.
- Hard filter means rejected calls disappear; a soft filter (FILTER column) would keep them for
  inspection. Left hard for now; revisit if the report needs rejected-call counts.

## Step 3h/4: CALL workflow wired (autopilot mode)
- You asked me to stop asking about small choices and finish. I decided: samplesheet CSV via
  nf-schema `samplesheetToList` (assets/schema_input.json), meta = [id, single_end], reference as
  a value channel (`channel.value`) so one item is reused by every sample, publishDir rules in
  conf/modules.config, SAMTOOLS_FLAGSTAT + BCFTOOLS_STATS added so MultiQC has real content.
- Software versions: every process emits versions.yml; they are mixed, collected into one file
  and converted by a small Groovy function into a MultiQC custom-content table.
- Result: `nextflow run . -profile test,conda` -> 12 processes succeed; results/ has fastp reports,
  BAM+BAI, filtered VCF, and a 2.3 MB multiqc_report.html with fastp, flagstat, bcftools stats
  and the versions table.
- Bug caught (mine): I assumed MultiQC writes `multiqc_data`; 1.35 writes `multiqc_report_data`
  when --filename is given. The process failed on the missing output; fixed.
- Bug caught: the MULTIQC publishDir also copied versions.yml into results; restricted with a pattern.
- Harmless: api.multiqc.info and www.nextflow.io are blocked here (update checks only).

## Comment cleanup
- You asked for production-quality code comments. I had left chat/decision-style comments
  (see DEVLOG, NB:, Snakemake analogies) in modules and configs. Rewrote them as plain technical
  comments and added a code-style rule to PLAN.md. Re-ran the test profile after the edit: success.

## Step 6: IMPUTE data fetch and PLINK 2 QC
- Verified hosts: 1000G FTP, Beagle genetic maps (one 47 MB zip with all chromosomes; the only
  distribution, so it is downloaded once) and metadata all work.
- Streamed chr15:74-75 Mb from the remote phased panel with `bcftools view --regions`:
  8.7 MB for 3,202 samples, ~1.5 min. 22,568 records (19,320 SNPs, 3,214 indels, 34 SVs), fully
  phased, no missing genotypes (so all missingness in this project is created by our masking).
- My bug: I exported HTS_PATH to the conda env while testing; that is htslib's plugin search path
  and it disabled https support ("Protocol not supported"). Unsetting it fixed it. Not a pipeline issue.
- Samples: "founders" (no parents in the pedigree) = 2,590, not the canonical 2,504 unrelated set;
  may include a few second-degree relatives. Acceptable for a demo, noted for the README.
- Tools: PLINK 2.0.0b1.post4, Beagle 5.4 (29Oct24), PLINK 1.9 for the baseline: plink2 has no
  --fill-missing-a2, only PLINK 1.9 does.
- Wrong first design (mine): HWE on all ancestries pooled removed 658 of 3,077 variants (21%).
  Pooled data violates HWE through population structure (Wahlund effect), so it removed exactly the
  population-differentiated variants this project wants to show. Replaced by HWE tested within each
  super-population, removing a variant only if it fails in any of them: 14 removed.
- QC cascade (cyp1a2): 22,568 -> 19,320 biallelic SNPs -> 3,077 (MAF>=0.01) -> 3,063 (HWE).
- Regions now come from a CSV (assets/regions.csv, three loci) validated by a schema; each locus
  is an independent parallel branch.

## Steps 7-9: split, masking, Beagle, naive baseline, accuracy (autopilot)
- Split: stratified by super-population, 10% target (258 samples), 90% reference (2,332).
- Masking in Python (stdlib): random scenario hides 10.0% of target calls; array scenario keeps 153
  of 3,063 sites (5%), drawn from common sites (MAF >= 0.05), like a genotyping array. Target
  genotypes are written unphased so phase information of the truth is not leaked to Beagle.
- Beagle 5.4 (29Oct24): 11 s per scenario for 2,332 reference samples.
- Caught: Beagle only prints DS/GP when at least one reference marker is absent from the target.
  In the random scenario every marker is typed, so the output had GT only and no dosage. Fix: hold
  out one site completely (hidden in the masked file too, so evaluation stays consistent).
- Caught: PLINK 1.9 swaps REF/ALT (A1 = minor allele) when importing, so the evaluation matches
  alleles instead of column order and flips the dosage when REF/ALT are swapped.
- PLINK 1.9 `--fill-missing-a2` needs `--make-bed` first (errors with --recode directly), hence two calls.
  At sites with no observed calls PLINK has no allele frequency and fills with REF.
- Dosage r2 of a constant predictor is undefined; reported as 0 (no information).
- First results, cyp1a2 locus. Random 10%: Beagle concordance 99.42%, r2 0.986; naive 78.1%, r2 0.285.
  Array 5%: Beagle 97.78%, r2 0.953; naive 74.98%, r2 0. The naive baseline gets worse as MAF rises
  (97% concordant at MAF<0.02, 45% at MAF 0.2-0.5), as expected: filling with the major allele is
  nearly right for rare variants.
- Observation: nextflow -resume does notice edits to scripts in bin/ (only the evaluation re-ran).

## Step 10-13: report, tests, CI, README
- Report: plotly, one self-contained HTML (~6 MB for one locus, ~10 MB for three; plotly.js is 3.6 MB of it).
  Built by `bin/build_report.py` in the BUILD_REPORT process (conda: python 3.12.9 + plotly 5.24.1).
- GWAS associations: the catalog REST v2 has no positional filter, so `scripts/gwas_region_scan.py` lists
  EFO traits matching diet/coffee/alcohol/sleep/taste terms, pulls their associations and keeps those inside
  the configured regions. The scan makes hundreds of requests and was slow; the committed
  `assets/trait_associations.tsv` (255 associations) was built from the cached hits of an earlier run with the
  same filtering logic. Re-run the script to refresh it.
- Caught: two processes both write `versions.yml`, so staging them into one process collided on the file name.
  Fixed by concatenating them with `collectFile` before the report.
- Caught: scripts in `bin/` need the executable bit or Nextflow cannot run them from PATH.
- nf-test: module tests for BCFTOOLS_FILTER and SPLIT_SAMPLES (tiny fixtures in `tests/data`, each with a stub test);
  pipeline tests for both workflows on their test profiles. The nf-test VCF helper needs a plugin, so the VCF
  assertion reads gzip lines instead.
- CI: docker profile. Docker image tags were never pulled locally (no daemon, quay.io blocked), so the first CI run
  is their first real check. Expect to fix tags if a pull fails.

## Personal report
- Added a separate client-style page (`bin/build_client_report.py`): per ancestry group, one reference sample's genotypes at the
  strongest reported variants per category. No scripts, pure SVG/HTML.
- First version only had the spoke chart where length means evidence; a reader focused on length and could not tell what they carry.
  Added a ring overview (one arc per variant, two tracks for the two copies, filled = carried) as the first graphic and kept the spoke
  chart as "how solid is each finding". Cards now have a Carried / Not carried badge and a plain-language description of the studied trait.
- Evidence label comes from the GWAS Catalog p-value (-log10 p: >=30 very solid, >=15 solid, otherwise reliable at genome-wide significance).
  It is statistical certainty, not effect size, and the page says so. The catalog gives the effect allele but not a direction of effect here,
  so the page never says more or less of anything.
- Disease-like traits (alcohol use disorder, dependence, liver disease, allergy, hypertension diet) are left out of the client page.
- README: removed the Design decisions section on request; the reasoning stays in this log.

## Direction and automatic wording
- The summary per category needs the direction of each finding (effect allele raises or lowers the trait). The GWAS Catalog v2 `beta` text
  ("unit increase"/"decrease") and `or_per_copy_num` provide it; `scripts/gwas_region_scan.py` now writes a `direction` column, and a
  `description` column taken from the EFO ontology (OLS) so trait explanations are not hand-written.
- The catalog API timed out repeatedly on large traits (alcohol drinking, insomnia, taste liking). Parallel requests made it worse; fetching
  two traits at a time with smaller pages and a per-trait cache completed. Expect the full scan to take tens of minutes.
- The per-category verdict uses the trait with the most directional findings in that category (no hand-picked regexes). Interaction studies
  ("x environments") and disease-like traits are excluded from the client page. A verdict needs at least 2 variants with a stated direction.
- The page text is templates filled from the data: gene, copies, trait name, ontology description, the study's own wording, direction, p-value.

## Client report: one chapter per trait
- Cards were per variant, which hid the conclusion. The page now has one chapter per trait ("insomnia", "chronotype", ...): what it is
  (EFO description), how the studies measured it, the combined result for this person, then the variants behind it with the person's own letters.
- Related traits are merged automatically when they share a word stem (sugar / sweet / sugar-sweetened beverage, coffee / cups of coffee).
- Found while checking: most catalog hits for "alcohol drinking" in these loci are gene-by-environment interaction studies about blood pressure
  or cholesterol. They were previously shown as alcohol findings, which was wrong. They are now filtered out, so the alcohol panel has few
  entries and says so rather than inventing a tendency.
- An explainer box describes gene, variant and the two copies in one paragraph.
