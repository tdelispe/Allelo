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
