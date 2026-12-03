#!/usr/bin/env bash
# Everything behind the report, from SILVA 144's files. Needs python3 with numpy, blastn/makeblastdb (BLAST+ 2.12),
# and a checkout of rec3141/earthdna at the commit below. About 40 min on 30 cores, ~10 GB of disk.
# usage: ./run.sh SILVA_DIR WORK EARTHDNA_REPO [SERVED_GLOBE_DIR GREX_BUILD_DIR]
#   SILVA_DIR: SILVA_144_SSURef_tax_silva_trunc.fasta.gz, SILVA_144_SSURef.full_metadata.gz, tax_slv_ssu_144.txt.gz
#   SERVED_GLOBE_DIR: the SSURef globe as served (globe.json, flags.bin, pos.bin), for join_flags.py
#   GREX_BUILD_DIR: the EarthDNA SSURef build (ssuref.knn, ssuref.conflicts.tsv), for the flags before and after
set -euo pipefail
S=$1 W=$2 E=$3 SERVED=${4:-} BUILD=${5:-}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$W"; cd "$W"
git -C "$E" rev-parse --short HEAD | grep -q '^d954745' || echo "warning: earthdna is not at d954745" >&2
[ -s headers.tsv ] || "$here/headers.sh" "$S/SILVA_144_SSURef_tax_silva_trunc.fasta.gz" > headers.tsv
# each organelle-labelled gene's compartment, the relabel and note tables, the cleaned panel
[ -s ssuref.organelle.tsv ] || python3 "$E/pipeline/organelle_check.py" "$S/SILVA_144_SSURef_tax_silva_trunc.fasta.gz" \
    "$S/SILVA_144_SSURef.full_metadata.gz" ssuref --threads 30
# baseline: 30,000 random Embryophyta-labelled genes, same panel and rule
[ -s embryophyta_sample.tsv ] || python3 "$here/sample.py" headers.tsv "$S/SILVA_144_SSURef_tax_silva_trunc.fasta.gz" \
    ssuref.panel.tsv organelle_* embryophyta_sample.tsv --threads 30
if [ -n "$SERVED" ]; then   # the served globe's flags, joined back to SILVA ids and metadata
    python3 "$here/join_flags.py" headers.tsv "$S/tax_slv_ssu_144.txt.gz" "$SERVED" "$S/SILVA_144_SSURef.full_metadata.gz" served
fi
if [ -n "$BUILD" ]; then    # the label check rerun on the relabelled taxonomy
    python3 "$E/pipeline/silva_prep.py" "$S/SILVA_144_SSURef_tax_silva_trunc.fasta.gz" "$S/tax_slv_ssu_144.txt.gz" ssuref \
        --relabel ssuref.relabel.tsv --tax-only
    python3 "$E/pipeline/conflicts.py" ssuref.tax.tsv "$BUILD/ssuref.knn" 48 ssuref.conflicts.tsv
    python3 "$here/report_data.py" headers.tsv ssuref.organelle.tsv "$S/SILVA_144_SSURef.full_metadata.gz" \
        embryophyta_sample.tsv "$BUILD/ssuref.conflicts.tsv" ssuref.conflicts.tsv "$here/data" "$here/results"
fi
