#!/usr/bin/env python3
"""Baseline: compartment calls for a random 30,000 Embryophyta-labelled SSURef genes, with organelle_check.py's cleaned
panel and calling rule (best hit's compartment at >= 85% identity over >= 60% of the gene).

usage: sample.py headers.tsv SILVA_144_SSURef_tax_silva_trunc.fasta.gz OUT.panel.tsv ORGANELLE_WORKDIR out.tsv [--n 30000]
  OUT.panel.tsv: organelle_check.py's cleaned panel; ORGANELLE_WORKDIR: the organelle_*/ folder it left beside its
  output (the panel's blast database, clean.*)
"""
import argparse, gzip, os, random, subprocess
ap = argparse.ArgumentParser()
ap.add_argument("headers"); ap.add_argument("fasta"); ap.add_argument("panel"); ap.add_argument("workdir"); ap.add_argument("out")
ap.add_argument("--n", type=int, default=30000); ap.add_argument("--threads", type=int, default=16)
a = ap.parse_args()
emb = [l.split("\t", 1)[0] for l in open(a.headers) if ";Embryophyta;" in l.split("\t", 3)[3]]
pick = set(random.Random(2).sample(emb, a.n))
qfa = a.out + ".fa"
with gzip.open(a.fasta, "rt") as f, open(qfa, "w") as o:
    keep = False
    for line in f:
        if line[0] == ">": keep = line[1:].split(" ", 1)[0] in pick; line = line.split(" ", 1)[0] + "\n"
        if keep: o.write(line if line[0] == ">" else line.replace("U", "T"))
cls = dict(l.rstrip("\n").split("\t") for l in list(open(a.panel))[1:])
hits = a.out + ".hits.tsv"
subprocess.run(["blastn", "-task", "megablast", "-query", qfa, "-db", os.path.join(a.workdir, "clean"), "-outfmt",
                "6 qseqid sseqid pident length qlen bitscore", "-max_target_seqs", "5", "-evalue", "1e-30",
                "-num_threads", str(a.threads), "-out", hits], check=True)
best, qlen = {}, {}
for line in open(hits):
    q, s, pid, ln, ql, bs = line.split("\t")
    if float(pid) < 85 or int(ln) < 0.6 * int(ql): continue
    if q not in best or float(bs) > best[q][1]: best[q] = (cls[s], float(bs), float(pid))
lens = {}
for line in open(qfa):
    if line[0] == ">": cur = line[1:].strip(); lens[cur] = 0
    else: lens[cur] += len(line.strip())
with open(a.out, "w") as o:
    o.write("id\tsilva_label\tlength\tcall\tpident\n")
    for q in sorted(pick):
        c, _, pid = best.get(q, ("none", 0, 0))
        o.write(f"{q}\tEmbryophyta\t{lens.get(q, 0)}\t{c}\t{pid:g}\n")
