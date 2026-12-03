#!/usr/bin/env bash
# SILVA fasta -> id, length, GC count, header taxonomy (path;organism), one line per sequence, in fasta order.
# usage: ./headers.sh SILVA_144_SSURef_tax_silva_trunc.fasta.gz > headers.tsv
set -euo pipefail
zcat "$1" | awk '/^>/ { if (id) print id "\t" len "\t" gc "\t" h
                         id = substr($1, 2); h = substr($0, length($1) + 2); len = 0; gc = 0; next }
                 { len += length($0); gc += gsub(/[GCgc]/, "") }
                 END { print id "\t" len "\t" gc "\t" h }'
