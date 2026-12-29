#!/usr/bin/env python3
"""03_build.py -- parse raw NCBI records into tidy tables.

usage: 03_build.py CACHE OUTDIR
writes OUTDIR/chromosomes.csv.gz (one row per chromosome) and OUTDIR/species.csv (one row per species).
"""
import sys, json, re, hashlib
import numpy as np, pandas as pd

CACHE, OUT = sys.argv[1], sys.argv[2]
ORG = re.compile(r"organelle|mitochond|chloroplast|plastid|apicoplast|kinetoplast|plasmid|nucleomorph|macronucle", re.I)
BAD = re.compile(r"unplaced|unlocali[sz]ed|_unloc|scaffold|contig|random", re.I)
TIT = re.compile(r"(?:chromosome|linkage group|chr)[:\s_]+([A-Za-z0-9_.\-]+)", re.I)
SEX = re.compile(r"^(neo-?)?([XYZW]|XL|XR|UV|U|V|XY|ZW)\d*[A-Za-z]?\d?$", re.I)


def chrom_name(r):
    st, sn = (r.get("subtype") or "").split("|"), (r.get("subname") or "").split("|")
    if "chromosome" in st:
        i = st.index("chromosome")
        if i < len(sn) and sn[i].strip():
            return sn[i].strip()
    if "linkage_group" in st:
        i = st.index("linkage_group")
        if i < len(sn) and sn[i].strip():
            return sn[i].strip()
    m = TIT.search(r.get("title") or "")
    return m.group(1).rstrip(",.") if m else None


def norm(s):
    s = re.sub(r"^(chromosome|chrom|chr|lg|superscaffold|super|hic_scaffold|scaffold)[_\s\-:]*", "", str(s), flags=re.I)
    return s.lstrip("0") or "0"


meta = {}
for l in open(f"{CACHE}/assembly_meta.jsonl"):
    d = json.loads(l)
    meta[d["uid"]] = d
tax = {}
for l in open(f"{CACHE}/taxonomy.jsonl"):
    t = json.loads(l)
    for k in [t["taxid"]] + t["aka"]:
        tax[k] = t
links = {}
for l in open(f"{CACHE}/links.jsonl"):
    d = json.loads(l)
    links[d["a"]] = d["ids"]
seqs = {}
for l in open(f"{CACHE}/seqs.jsonl"):
    d = json.loads(l)
    seqs[d["uid"]] = d

RANKS = ["superkingdom", "domain", "kingdom", "phylum", "class", "order", "family", "genus"]
crow, srow = [], []
for a, m in meta.items():
    t = tax.get(str(m["taxid"]))
    lin = {r: n for _, n, r in t["lineage"]} if t else {}
    names = [n for _, n, _ in t["lineage"]] if t else []
    s = dict(assembly=m["assemblyaccession"], asm_name=m["assemblyname"], taxid=m["taxid"], species=m["speciesname"],
             submitter=m["submitterorganization"], release=(m["asmreleasedate_genbank"] or "")[:10], wgs=m["wgs"],
             asm_type=m["assemblytype"], contig_n50=m["contign50"], scaffold_n50=m["scaffoldn50"],
             total_length=m["stats"].get("total_length|all"), ungapped=m["stats"].get("ungapped_length|all"),
             chrom_count=m["stats"].get("chromosome_count|all"), lineage=";".join(names))
    for r in RANKS:
        s[r] = lin.get(r)
    fam = s["family"] or s["genus"] or s["species"]
    s["half"] = "explore" if int(hashlib.md5(str(fam).encode()).hexdigest(), 16) % 2 == 0 else "confirm"
    best = {}
    for u in links.get(a, []):
        r = seqs.get(u)
        if r is None:
            continue
        ti = r.get("title") or ""
        if ORG.search(ti) or BAD.search(ti) or "plasmid" in (r.get("subtype") or ""):
            continue
        nm = chrom_name(r)
        if nm is None:
            continue
        nn = norm(nm)
        if nn.lower() in ("un", "unknown", "0", "mt", "pltd", "na", "unassigned"):
            continue
        L = int(r["slen"])
        if nn not in best or L > best[nn][0]:
            best[nn] = (L, r["accessionversion"], nm)
    nb = [k for k in best if re.match(r"^B\d*$", k)]
    isB = set(nb) if 0 < len(nb) <= 3 and len(best) - len(nb) >= 5 and not any(re.match(r"^[ACD]\d+$", k) for k in best) else set()
    for k, (L, acc, nm) in best.items():
        kind = "sex" if SEX.match(k) else ("B" if k in isB else "auto")
        crow.append((s["assembly"], k, acc, L, kind))
    s["n_chr"] = len(best)
    s["n_sex"] = sum(1 for k in best if SEX.match(k))
    s["n_auto"] = sum(1 for k in best if not SEX.match(k) and k not in isB)
    s["chr_sum"] = sum(v[0] for v in best.values())
    srow.append(s)

S = pd.DataFrame(srow)
for c in ("contig_n50", "scaffold_n50", "total_length", "ungapped", "chrom_count"):
    S[c] = pd.to_numeric(S[c], errors="coerce")
S["placed"] = S.chr_sum / S.total_length
Cc = pd.DataFrame(crow, columns=["assembly", "name", "accession", "length", "kind"])
S.to_csv(f"{OUT}/species.csv", index=False)
Cc.to_csv(f"{OUT}/chromosomes.csv.gz", index=False)
print(len(S), "assemblies;", (S.n_chr > 0).sum(), "with chromosomes;", len(Cc), "chromosomes")
