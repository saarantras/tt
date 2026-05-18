#!/usr/bin/env python3
"""
Prepare the Twist oligo order from tt.tsv, reproducibly.

Two modifications:
  1. Fix Excel corruption of fasta_id. 366 rows (sample id "25E7") were mangled
     by spreadsheet software, which read "25E7" as scientific notation and
     CSV-quoted the whole field, e.g.
         "autism2:""25E7"":ASD:1:34893201:C:A:left:ref"
     The fix unwraps the CSV quoting and strips the stray double-quote chars,
     restoring the intended id  autism2:25E7:ASD:1:34893201:C:A:left:ref
  2. Add a compact `short_name` column (Twist dislikes long names). Scheme:
       autism          v<NNNNN><tile><allele>   e.g. v00001Lr
                        tile  : L/M/R = left/middle/right
                        allele: r/a   = ref/alt
       condel          cd<NNN>                  e.g. cd001
       condel_geuvadis gv<NN><allele>           e.g. gv01r
     Indices are assigned after sorting variants deterministically, so re-running
     this script always yields identical short names.

Output: tt_twist.tsv  with columns  short_name  oligo_seq  fasta_id
        (fasta_id is the cleaned long name, kept for traceability.)
"""
import csv

IN = "tt.tsv"
OUT = "tt_twist.tsv"

# ---- chromosome sort key (1..22, then X) ----
def chrom_key(c):
    return (0, int(c)) if c.isdigit() else (1, c)

# ---- read & clean ----
def clean_id(fid):
    """Undo CSV quoting and strip stray double-quotes left by Excel."""
    s = fid
    if s.startswith('"') and s.endswith('"'):
        s = s[1:-1].replace('""', '"')
    return s.replace('"', '')

rows = []          # (clean_id, seq, was_corrupted)
with open(IN) as f:
    header = f.readline().rstrip("\n").split("\t")
    assert header == ["fasta_id", "oligo_seq"], header
    for line in f:
        fid, seq = line.rstrip("\n").split("\t")
        cid = clean_id(fid)
        rows.append((cid, seq, cid != fid))

# ---- classify each row ----
def classify(cid):
    p = cid.split(":")
    if p[0] == "autism2":
        return "autism", p
    if cid.endswith(":condel"):
        return "condel", p
    if cid.endswith("condel_geuvadis"):
        return "condel_geuvadis", p
    raise ValueError("unrecognised id: " + cid)

TILE = {"left": "L", "middle": "M", "right": "R"}

# ---- assign deterministic variant indices ----
# autism: variant = (chrom,pos,ref,alt); fields p[3],p[4],p[5],p[6]
aut_variants = set()
cdg_variants = set()
condel_loci = set()
for cid, seq, _ in rows:
    kind, p = classify(cid)
    if kind == "autism":
        aut_variants.add((p[3], int(p[4]), p[5], p[6]))
    elif kind == "condel_geuvadis":
        cdg_variants.add((p[0], int(p[1]), p[2], p[3]))
    else:  # condel
        condel_loci.add((p[0], int(p[1])))

aut_idx = {v: i + 1 for i, v in enumerate(
    sorted(aut_variants, key=lambda v: (chrom_key(v[0]), v[1], v[2], v[3])))}
cdg_idx = {v: i + 1 for i, v in enumerate(
    sorted(cdg_variants, key=lambda v: (chrom_key(v[0]), v[1], v[2], v[3])))}
cd_idx = {v: i + 1 for i, v in enumerate(
    sorted(condel_loci, key=lambda v: (chrom_key(v[0]), v[1])))}

# ---- build short names ----
def short_name(cid):
    kind, p = classify(cid)
    if kind == "autism":
        v = (p[3], int(p[4]), p[5], p[6])
        tile = TILE[p[7]]
        allele = "r" if p[8] == "ref" else "a"
        return f"v{aut_idx[v]:05d}{tile}{allele}"
    if kind == "condel_geuvadis":
        v = (p[0], int(p[1]), p[2], p[3])
        allele = "r" if p[4] == "R" else "a"
        return f"gv{cdg_idx[v]:02d}{allele}"
    # condel
    return f"cd{cd_idx[(p[0], int(p[1]))]:03d}"

out = []
seen = set()
for cid, seq, _ in rows:
    sn = short_name(cid)
    if sn in seen:
        raise SystemExit("FATAL: duplicate short_name " + sn)
    seen.add(sn)
    out.append((sn, seq, cid))

# ---- write ----
with open(OUT, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["short_name", "oligo_seq", "fasta_id"])
    w.writerows(out)

# ---- report ----
n_fixed = sum(1 for _, _, c in rows if c)
print(f"rows processed      : {len(rows)}")
print(f"excel-corrupted ids : {n_fixed} fixed")
print(f"short_name length   : {min(len(s) for s,_,_ in out)}-{max(len(s) for s,_,_ in out)} chars")
print(f"short_name unique   : {len(seen)}/{len(out)}")
print(f"  autism oligos     : {sum(1 for s,_,_ in out if s[0]=='v')}")
print(f"  condel oligos     : {sum(1 for s,_,_ in out if s.startswith('cd'))}")
print(f"  condel_geuvadis   : {sum(1 for s,_,_ in out if s.startswith('gv'))}")
print(f"wrote {OUT}")
