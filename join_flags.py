#!/usr/bin/env python3
"""Join the served SSURef globe's flags back to SILVA ids and metadata.

usage: join_flags.py headers.tsv tax_slv_ssu_144.txt.gz served_dir full_metadata.gz out_prefix
headers.tsv: id, length, GC count, header taxonomy (headers.sh; fasta order, as silva_prep.py reads it)
"""
import sys, gzip, json, collections
import numpy as np

hdr, rankf, served, meta, out = sys.argv[1:6]
rank = {}
with gzip.open(rankf, "rt") as f:
    for line in f:
        p, _, r, *_ = line.rstrip("\n").split("\t")
        rank[p] = r

ids, L, GC, dom, grp, lin = [], [], [], [], [], []
with open(hdr) as f:
    for line in f:
        i, l, gc, tx = line.rstrip("\n").split("\t", 3)
        t = tx.split(";"); path = t[:-1]
        R = {}
        for d in range(1, len(path) + 1):
            R.setdefault(rank.get(";".join(path[:d]) + ";"), path[d - 1])
        dm = path[0] if path else ""
        g = (path[1] if len(path) > 1 else "") if dm == "Eukaryota" else R.get("phylum", "")
        ln = ""
        for rk in ("family", "order", "class", "phylum"):
            v = R.get(rk, "")
            if v and v != "Incertae Sedis": ln = v; break
        ids.append(i); L.append(int(l)); GC.append(int(gc)); dom.append(dm); grp.append(dm + " · " + (g or "?")); lin.append((ln, tx))
N = len(ids)
g = json.load(open(f"{served}/globe.json"))
assert g["n"] == N, (g["n"], N)
perm = np.random.default_rng(3).permutation(N)
fl = np.fromfile(f"{served}/flags.bin", np.uint8)
pos = np.fromfile(f"{served}/pos.bin", np.uint8)
G = g["groups"]
flag = np.empty(N, np.uint8); flag[perm] = fl[:N]
maj = np.empty(N, np.uint8); maj[perm] = fl[N:]
sgrp = np.empty(N, np.uint8); sgrp[perm] = pos[4 * N:]
agree = np.mean([G[sgrp[k]] == grp[k] for k in range(0, N, 97)])
print(f"{N} rows; served group == rebuilt group for {agree:.4%} of sampled rows")
if agree < 0.999: sys.exit("row order does not match the served globe")

want = set(np.nonzero(flag)[0].tolist())
cols = None; M = {}
key2row = {ids[k]: k for k in want}
with gzip.open(meta, "rt", errors="replace") as f:
    for line in f:
        r = line.rstrip("\n").split("\t")
        if cols is None: cols = r; ix = {c: j for j, c in enumerate(cols)}; continue
        k = f"{r[0]}.{r[1]}.{r[2]}"
        if k in key2row: M[k] = r
print(f"metadata for {len(M)} of {len(want)} flagged rows")
keep = ["organelle", "ann_src_slv", "embl_class", "embl_division", "description", "class_slv", "class_ident_slv",
        "align_quality_slv", "align_ident_slv", "nuc_gene_slv", "seq_quality_slv", "flags", "tax_xref_ncbi"]
with open(out + ".flagged.tsv", "w") as f:
    f.write("\t".join(["id", "flag", "group", "lineage", "neighbour_group", "length", "gc"] + keep + ["silva_tax"]) + "\n")
    for k in sorted(want):
        r = M.get(ids[k])
        vals = [r[ix[c]] if r else "" for c in keep]
        f.write("\t".join([ids[k], str(flag[k]), grp[k], lin[k][0], G[maj[k]] if maj[k] < 255 else "",
                           str(L[k]), f"{GC[k] / max(L[k], 1):.3f}"] + vals + [lin[k][1]]) + "\n")
np.save(out + ".flag_rows.npy", flag)
print("wrote", out + ".flagged.tsv")
