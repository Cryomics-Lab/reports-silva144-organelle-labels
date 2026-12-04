# SILVA 144: plant rRNA genes in the wrong cell compartment

SILVA 144 gives every INSDC record one taxonomy path for all the SSU rRNA genes in it. A plant chromosome assembly
holds hundreds of nuclear 18S copies and a few chloroplast- or mitochondrion-derived genes, so whenever the record's
path is an organelle one, every 18S copy carries it. In SILVA 144 SSURef we find 144,570 genes in the wrong
compartment: 74,563 nuclear 18S labelled Chloroplast, 59,211 nuclear 18S labelled Mitochondria, 9,094 chloroplast
16S labelled Mitochondria, 1,611 mitochondrial genes labelled as plants and 91 labelled Chloroplast.

Write-up: https://cryomics.org/reports/silva144-organelle-labels/
EarthDNA issue and fix: https://github.com/rec3141/earthdna/issues/11, https://github.com/rec3141/earthdna/pull/12

## For SILVA's curators

`results/silva144_ssuref_wrong_compartment.tsv.gz`, one row per gene:

| column | |
|---|---|
| `silva_id` | SILVA's sequence id, `<primary accession>.<start>.<stop>` |
| `primary_accession`, `start`, `stop` | the same, split |
| `organism` | the organism name in SILVA's fasta header |
| `silva_taxonomy` | SILVA 144's path |
| `silva_label` | Chloroplast, Mitochondria or Eukaryota |
| `sequence_compartment` | nuclear, chloroplast or mitochondrion, called from the sequence |
| `length` | nt |
| `best_panel_hit`, `identity` | the panel gene the call rests on (a SILVA id) and the blastn identity |
| `suggested_taxonomy` | SILVA's path for that compartment (host genus's eukaryote path, or Chloroplast/Mitochondria) |

`results/silva144_ssuref_records.tsv.gz`, one row per affected INSDC record: description, EMBL class and division,
SILVA's label for the record, how many of its genes we checked, how many we called nuclear, chloroplast and
mitochondrion, and how many are in the wrong compartment.

Calls come from blastn (BLAST+ 2.12, megablast, e-value 1e-30) against a panel of SILVA genes whose source record
gives the compartment: 1,500 from plant (PLN) records with `/organelle` plastid, 1,128 with `/organelle` mitochondrion
(genes that look plastid or nuclear removed), and 462 submitter-annotated plant nuclear 18S. A call needs a hit with
at least 85% identity over at least 60% of the gene. Genes without one (9,173 organelle-labelled genes) are not listed.

## Pipeline

| step | script | output |
|---|---|---|
| headers of the SSURef fasta | `headers.sh` | `headers.tsv` |
| compartment calls, relabel and note tables, panel | earthdna `pipeline/organelle_check.py` (commit d954745) | `ssuref.organelle.tsv`, `.relabel.tsv`, `.notes.tsv`, `.panel.tsv` |
| baseline: 30,000 random Embryophyta-labelled genes | `sample.py` | `embryophyta_sample.tsv` |
| the served globe's flags, joined to SILVA ids and metadata | `join_flags.py` | `served.flagged.tsv` |
| the label check on the relabelled taxonomy | earthdna `silva_prep.py --relabel --tax-only`, `conflicts.py` | `ssuref.conflicts.tsv` |
| figure data and the lists for SILVA | `report_data.py` | `data/*.csv`, `results/*.tsv.gz` |

```bash
./run.sh /path/to/silva144 work /path/to/earthdna [served_globe_dir earthdna_ssuref_build_dir]
```

SILVA 144 files: https://ftp.arb-silva.de/release_144/Exports/ (downloaded 2026-12-02, MD5 sums checked).
SILVA data are CC BY 4.0 (SILVA's LICENSE.txt). Code here is MIT.

## Report backup

`report/` is a copy of the write-up as built for cryomics.org: the whole `site/reports/silva144-organelle-labels/`
folder of the site's repository (the page, `report.json` and the data and images it loads). It is refreshed
whenever the report changes. The page needs the site's shared `/assets/` styles and script to render, so read
it at https://cryomics.org/reports/silva144-organelle-labels/.
