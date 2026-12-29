#!/usr/bin/env python3
"""02_download_genes.py -- positions of same-symbol protein-coding genes in annotated vertebrate genomes.

usage: 02_download_genes.py PLAN.json OUTDIR [client.py]
PLAN.json: {group: {"taxids": [...], "ref": taxid, "n_genes": N, "seed": s}}
For every group, N protein-coding genes with an official (non-LOC) symbol are drawn at random from the
reference species; genes with the same preferred symbol are then looked up in every species of the group.
Output: OUTDIR/<group>.symbols.json and OUTDIR/<group>.genes.tsv (one row per gene placement). Resumable.
"""
import sys, os, json, time, random, urllib.request, urllib.parse

plan, out = json.load(open(sys.argv[1])), sys.argv[2]
client = sys.argv[3] if len(sys.argv) > 3 else None
os.makedirs(out, exist_ok=True)
_c = None
if client == "loaded":
    import science_skill_client as m
    _c = m.Client("NCBI E-utilities")
elif client:
    import importlib.util
    spec = importlib.util.spec_from_file_location("science_skill_client", client)
    m = importlib.util.module_from_spec(spec)
    sys.modules["science_skill_client"] = m
    spec.loader.exec_module(m)
    _c = m.Client("NCBI E-utilities")


def es(ep, **q):
    q = {k: str(v) for k, v in q.items()}
    err = None
    for k in range(7):
        try:
            if _c is not None:
                return _c.get_text("/entrez/eutils/" + ep, query=q)
            time.sleep(0.4)
            return urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + ep + "?" + urllib.parse.urlencode(q), timeout=300).read().decode()
        except Exception as e:
            if type(e).__name__ in ("NetworkRefused", "NotDeclared"):
                raise
            err = e
            print("retry", repr(e)[:160], flush=True)
            time.sleep(min(60, 4 * 2 ** k))
    raise err


def search(term, retmax=10000):
    for k in range(5):
        try:
            r = json.loads(es("esearch.fcgi", db="gene", term=term, retmax=retmax, retmode="json"), strict=False)["esearchresult"]
            return r["idlist"]
        except (KeyError, ValueError) as e:
            time.sleep(3)
    raise RuntimeError("esearch failed")


def table(ids):
    rows = []
    for i in range(0, len(ids), 220):
        t = es("efetch.fcgi", db="gene", id=",".join(ids[i:i + 220]), rettype="tabular", retmode="text")
        for l in t.splitlines():
            f = l.split("\t")
            if len(f) >= 15 and f[0] != "tax_id":
                # taxid, GeneID, symbol, chromosome, accession, start, end, strand
                rows.append([f[0], f[2], f[5], f[10], f[11], f[12], f[13], f[14]])
    return rows


for g, p in plan.items():
    fs = f"{out}/{g}.symbols.json"
    if not os.path.exists(fs):
        ids = search(f'txid{p["ref"]}[orgn] AND alive[prop] AND "genetype protein coding"[prop]')
        rnd = random.Random(p["seed"])
        rnd.shuffle(ids)
        syms = []
        i = 0
        while len(syms) < p["n_genes"] and i < len(ids):
            for r in table(ids[i:i + 220]):
                s = r[2]
                if s and not s.startswith("LOC") and r[4] and len(s) <= 12 and s.replace("-", "").replace(".", "").isalnum() and s not in syms:
                    syms.append(s)
            i += 220
        syms = syms[:p["n_genes"]]
        json.dump(syms, open(fs, "w"))
    syms = json.load(open(fs))
    fo, fd = f"{out}/{g}.genes.tsv", f"{out}/{g}.done"
    done = set(open(fd).read().split()) if os.path.exists(fd) else set()
    tx = p["taxids"]
    SP, SY = 6, 110
    jobs = [(i, j) for i in range(0, len(tx), SP) for j in range(0, len(syms), SY)]
    for n, (i, j) in enumerate(jobs):
        key = f"{i}_{j}"
        if key in done:
            continue
        term = "(" + " OR ".join(f"txid{t}[orgn]" for t in tx[i:i + SP]) + ") AND alive[prop] AND (" + \
               " OR ".join(f"{s}[PREF]" for s in syms[j:j + SY]) + ")"
        rows = table(search(term))
        with open(fo, "a") as f:
            for r in rows:
                f.write("\t".join(r) + "\n")
        with open(fd, "a") as f:
            f.write(key + "\n")
        if n % 10 == 0:
            print(time.strftime("%H:%M:%S"), g, n, "/", len(jobs), len(rows), flush=True)
print("ALL DONE")
