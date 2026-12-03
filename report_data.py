#!/usr/bin/env python3
"""Small CSVs for the report's figures, and the lists of SSURef genes and records we think are in the wrong compartment.

usage: report_data.py headers.tsv OUT.organelle.tsv full_metadata.gz sample.tsv flags_before.tsv flags_after.tsv DATA RESULTS
  headers.tsv         headers.sh output for SILVA_144_SSURef_tax_silva_trunc.fasta.gz
  OUT.organelle.tsv   earthdna pipeline/organelle_check.py: every queried gene and its compartment call
  sample.tsv          organelle_check.py's calls for a random 30,000 Embryophyta-labelled genes (sample.sh), the baseline
  flags_before/after  earthdna conflicts.py on the SSURef globe with SILVA's labels, and with the relabelled ones
  DATA                report data folder (figures), RESULTS: the lists for SILVA (gzipped TSV)
"""
import collections, csv, gzip, os, sys

hdr, org_tsv, meta, sample, fb, fa, data, results = sys.argv[1:9]
os.makedirs(data, exist_ok=True); os.makedirs(results, exist_ok=True)
CALL = {"plastid": "chloroplast", "mito": "mitochondrion", "nuclear": "nuclear", "none": "no call"}

calls = {}
with open(org_tsv) as f:
    next(f)
    for line in f:
        i, lab, ln, c, pid, hit, new = line.rstrip("\n").split("\t")
        calls[i] = (lab, int(ln), c, pid, hit, new)
samp = {}
with open(sample) as f:
    next(f)
    for line in f:
        i, lab, ln, c, *_ = line.rstrip("\n").split("\t")
        samp[i] = (int(ln), c)

# taxonomy of every queried gene, and the queried genes of each record
rec_genes = collections.defaultdict(list)
tax = {}
with open(hdr) as f:
    for line in f:
        i, ln, gc, tx = line.rstrip("\n").split("\t", 3)
        if i in calls:
            tax[i] = tx
            rec_genes[i.rsplit(".", 2)[0]].append(i)
desc = {}
want = set(rec_genes)
with gzip.open(meta, "rt", errors="replace") as f:
    ix = {c: j for j, c in enumerate(next(f).rstrip("\n").split("\t"))}
    for line in f:
        r = line.rstrip("\n").split("\t")
        if r[0] in want and r[0] not in desc:
            desc[r[0]] = (r[ix["description"]], r[ix["embl_class"]], r[ix["embl_division"]], r[ix["ann_src_slv"]])

# ---- figure 1: SILVA label x call
fig1 = collections.Counter((lab, c) for lab, ln, c, *_ in calls.values())
with open(f"{data}/compartments.csv", "w", newline="") as o:
    w = csv.writer(o); w.writerow(["silva_label", "chloroplast", "mitochondrion", "nuclear", "no_call", "total"])
    rows = [("Chloroplast", "Chloroplast"), ("Mitochondria", "Mitochondria"),
            ("Eukaryota", "Eukaryote, organelle-like length")]
    for key, name in rows:
        n = [fig1[(key, c)] for c in ("plastid", "mito", "nuclear", "none")]
        w.writerow([name, *n, sum(n)])
    sc = collections.Counter(c for _, c in samp.values())
    n = [sc[c] for c in ("plastid", "mito", "nuclear", "none")]
    w.writerow(["Embryophyta, random sample", *n, sum(n)])

# ---- figure 2: length by call (20 nt bins), per SILVA label
bins = collections.Counter()
for lab, ln, c, *_ in calls.values():
    if c != "none": bins[(lab, c, min(max(ln // 20 * 20, 1200), 2100))] += 1
with open(f"{data}/lengths.csv", "w", newline="") as o:
    w = csv.writer(o); w.writerow(["silva_label", "call", "length", "n"])
    for (lab, c, b), n in sorted(bins.items()): w.writerow([lab, CALL[c], b, n])

# ---- figure 3: one barley chromosome, every SSU gene
EX = "OX638754"
with open(f"{data}/barley_6H.csv", "w", newline="") as o:
    w = csv.writer(o); w.writerow(["start", "stop", "length", "silva_label", "call"])
    for i in sorted(rec_genes[EX], key=lambda x: int(x.rsplit(".", 2)[1])):
        _, s, e = i.rsplit(".", 2); lab, ln, c, *_ = calls[i]
        w.writerow([s, e, ln, lab, CALL[c]])

# ---- the lists for SILVA
moved = {i: v for i, v in calls.items() if v[5]}
with gzip.open(f"{results}/silva144_ssuref_wrong_compartment.tsv.gz", "wt") as o:
    o.write("silva_id\tprimary_accession\tstart\tstop\torganism\tsilva_taxonomy\tsilva_label\tsequence_compartment\t"
            "length\tbest_panel_hit\tidentity\tsuggested_taxonomy\n")
    for i, (lab, ln, c, pid, hit, new) in moved.items():
        acc, s, e = i.rsplit(".", 2); path, _, org = tax[i].rpartition(";")
        o.write(f"{i}\t{acc}\t{s}\t{e}\t{org}\t{path}\t{lab}\t{CALL[c]}\t{ln}\t{hit}\t{pid}\t{new.rpartition(';')[0]}\n")
recs = collections.defaultdict(collections.Counter)
for i, (lab, ln, c, *_r) in calls.items(): recs[i.rsplit(".", 2)[0]][c] += 1
moved_recs = collections.Counter(i.rsplit(".", 2)[0] for i in moved)
with gzip.open(f"{results}/silva144_ssuref_records.tsv.gz", "wt") as o:
    o.write("primary_accession\tdescription\tembl_class\tembl_division\tsilva_label\tgenes_checked\tnuclear\tchloroplast\t"
            "mitochondrion\tno_call\twrong_compartment\n")
    for acc, n in sorted(moved_recs.items(), key=lambda t: -t[1]):
        d = desc.get(acc, ("", "", "", "")); lab = calls[rec_genes[acc][0]][0]; c = recs[acc]
        o.write(f"{acc}\t{d[0]}\t{d[1]}\t{d[2]}\t{lab}\t{sum(c.values())}\t{c['nuclear']}\t{c['plastid']}\t{c['mito']}\t"
                f"{c['none']}\t{n}\n")

# ---- figure 4a: hosts with the most genes moved
hosts = collections.Counter()
for i, (lab, ln, c, *_r) in moved.items():
    w = tax[i].rpartition(";")[2].split()
    hosts[(" ".join(w[:2]), f"{lab} to {CALL[c]}")] += 1
tot = collections.Counter()
for (h, k), n in hosts.items(): tot[h] += n
with open(f"{data}/hosts.csv", "w", newline="") as o:
    w = csv.writer(o); kinds = sorted({k for _, k in hosts})
    w.writerow(["organism", *kinds, "total"])
    for h, t in tot.most_common(30): w.writerow([h, *(hosts[(h, k)] for k in kinds), t])

# ---- figure 4b: the globe's flags before and after
def flagcount(path):
    n = collections.Counter()
    with open(path) as f:
        next(f)
        for line in f: n[line.split("\t", 2)[1]] += 1
    return n
b, a = flagcount(fb), flagcount(fa)
with open(f"{data}/flags.csv", "w", newline="") as o:
    w = csv.writer(o); w.writerow(["flag", "silva_labels", "relabelled"])
    w.writerow(["wrong domain", b["2"], a["2"]]); w.writerow(["wrong phylum", b["1"], a["1"]])

summary = dict(queried=len(calls), moved=len(moved), records=len(moved_recs),
               by_move={f"{lab} to {CALL[c]}": n for (lab, c), n in collections.Counter((v[0], v[2]) for v in moved.values()).items()},
               flags_before={"domain": b["2"], "phylum": b["1"]}, flags_after={"domain": a["2"], "phylum": a["1"]})
import json
json.dump(summary, open(f"{data}/summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
