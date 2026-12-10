#!/usr/bin/env bash
# Recreate the local development environment (micromamba + Nextflow) without root.
# Usage: source scripts/setup_env.sh   (or run it, then export the two variables below)
set -euo pipefail

MICROMAMBA_VERSION=2.10.0
NEXTFLOW_VERSION=26.10.6

export PATH="$HOME/.local/bin:$PATH"
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"

if ! command -v micromamba >/dev/null; then
    tmp=$(mktemp -d)
    curl -fsSL -o "$tmp/mm.tar.bz2" \
        "https://conda.anaconda.org/conda-forge/linux-64/micromamba-${MICROMAMBA_VERSION}-0.tar.bz2"
    tar -xjf "$tmp/mm.tar.bz2" -C "$tmp" bin/micromamba
    mkdir -p "$HOME/.local/bin"
    cp "$tmp/bin/micromamba" "$HOME/.local/bin/"
    rm -rf "$tmp"
fi

if ! micromamba env list | grep -qE '^\s*nf\s'; then
    micromamba create -y -q -n nf -c conda-forge -c bioconda "nextflow=${NEXTFLOW_VERSION}"
fi

echo "micromamba $(micromamba --version)"
micromamba run -n nf nextflow -version | grep -i version
echo "Run pipelines with: micromamba run -n nf nextflow run . -profile test,conda"
