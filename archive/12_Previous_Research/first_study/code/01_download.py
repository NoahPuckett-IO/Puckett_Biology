#!/usr/bin/env python3
"""01_download.py -- build a table of chromosome lengths for every eukaryotic
chromosome-level (or complete) *reference* genome assembly in NCBI.

Only NCBI E-utilities are used (no FTP, no API key).  Steps
  1. esearch  db=assembly        -> assembly UIDs
  2. esummary db=assembly        -> assembly metadata (accession, N50, BUSCO, ...)
  3. esearch  db=nuccore         -> UIDs of all non-WGS, non-RefSeq eukaryotic records >= 100 kb
  4. elink    assembly->nuccore  -> INSDC sequence UIDs of each assembly (intersected with 3)
  5. esummary db=nuccore         -> length, title, chromosome name of each sequence
  6. efetch   db=taxonomy        -> lineage of every species

Every stage is checkpointed in the cache directory given as argv[1], so that the
script can be interrupted and re-run.
"""
import sys, os, json, time, urllib.request, urllib.parse, re
import xml.etree.ElementTree as ET

CACHE = sys.argv[1]
CLIENT = sys.argv[2] if len(sys.argv) > 2 else None   # optional: path of a paced HTTP client module
os.makedirs(CACHE, exist_ok=True)
EU = "https://eutils.ncbi.nlm.nih.gov"
_last = [0.0]
_client = None
if CLIENT:
    import importlib.util
    spec = importlib.util.spec_from_file_location("science_skill_client", CLIENT)
    m = importlib.util.module_from_spec(spec)
    sys.modules["science_skill_client"] = m
    spec.loader.exec_module(m)
    _client = m.Client("NCBI E-utilities")


def eget(ep, pairs):
    """GET request to an E-utility, paced to < 3 requests/s, with retries. Returns text."""
    q = {}
    for k, v in pairs:
        q.setdefault(k, []).append(str(v))
    err = None
    for k in range(6):
        try:
            if _client is not None:
                qq = {a: (b[0] if len(b) == 1 else m.Repeated(b)) for a, b in q.items()}
                return _client.get_text("/entrez/eutils/" + ep, query=qq)
            dt = time.time() - _last[0]
            if dt < 0.4:
                time.sleep(0.4 - dt)
            _last[0] = time.time()
            url = EU + "/entrez/eutils/" + ep + "?" + urllib.parse.urlencode(q, doseq=True)
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read().decode()
        except Exception as e:
            if "NetworkRefused" in type(e).__name__ or "NotDeclared" in type(e).__name__:
                raise
            err = e
            print("retry", k, repr(e)[:200], flush=True)
            time.sleep(min(60, 5 * 2 ** k))
    raise err


def jget(ep, pairs):
    err = None
    for k in range(5):
        b = eget(ep, pairs + [("retmode", "json")])
        try:
            return json.loads(b, strict=False)
        except Exception as e:
            err = e
            time.sleep(2 ** k)
    raise err


def search_all(db, term, page=10000):
    """esearch with paging (10,000 identifiers a page)."""
    ids, start, n = [], 0, None
    while n is None or start < n:
        r = jget("esearch.fcgi", [("db", db), ("term", term), ("retmax", page), ("retstart", start)])["esearchresult"]
        n = int(r["count"])
        ids += r["idlist"]
        start += page
        log(db, len(ids), "/", n)
    return ids, n


def path(n):
    return os.path.join(CACHE, n)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ---------------------------------------------------------------- 1. assemblies
TERM = ('Eukaryota[orgn] AND ("chromosome level"[filter] OR "complete genome"[filter]) '
        'AND "latest"[filter] AND "reference genome"[filter]')
if not os.path.exists(path("assembly_uids.json")):
    ids, n = search_all("assembly", TERM)
    assert len(ids) == n, (len(ids), n)
    json.dump({"term": TERM, "date": time.strftime("%Y-%m-%d"), "uids": ids}, open(path("assembly_uids.json"), "w"))
uids = json.load(open(path("assembly_uids.json")))["uids"]
log("assemblies", len(uids))

# ---------------------------------------------------------------- 2. metadata
KEEP = ["uid", "assemblyaccession", "assemblyname", "taxid", "speciestaxid", "organism", "speciesname",
        "assemblytype", "assemblystatus", "wgs", "biosampleaccn", "coverage", "asmreleasedate_genbank",
        "submitterorganization", "refseq_category", "contign50", "scaffoldn50", "exclfromrefseq",
        "propertylist", "busco", "synonym", "biosource"]
f = path("assembly_meta.jsonl")
done = set()
if os.path.exists(f):
    done = {json.loads(l)["uid"] for l in open(f)}
todo = [u for u in uids if u not in done]
with open(f, "a") as fo:
    for i in range(0, len(todo), 200):
        b = todo[i:i + 200]
        res = jget("esummary.fcgi", [("db", "assembly"), ("id", ",".join(b))])["result"]
        for u in res["uids"]:
            d = res[u]
            o = {k: d.get(k) for k in KEEP}
            o["stats"] = {f"{c}|{t}": v for c, t, v in
                          re.findall(r'<Stat category="([^"]+)" sequence_tag="([^"]+)">([^<]*)</Stat>', d.get("meta", ""))}
            fo.write(json.dumps(o) + "\n")
        fo.flush()
        log("meta", i + len(b), "/", len(todo))

# ---------------------------------------------------------------- 3. candidate nuccore UIDs
f = path("nuc_candidates.json")
if not os.path.exists(f):
    base = 'Eukaryota[orgn] AND 100000:99999999999[SLEN] AND biomol_genomic[PROP] NOT srcdb_refseq[PROP]'
    # (a) records outside the WGS division; (b) WGS-flagged records whose title names a chromosome or linkage group
    qs = [base + ' NOT wgs[FILT]',
          base + ' AND wgs[FILT] AND (chromosome[title] OR "linkage group"[title]) NOT unplaced[title] NOT unlocalized[title]']
    cand, counts = [], []
    for q in qs:
        ids, n = search_all("nuccore", q)
        cand += ids
        counts.append(n)
    json.dump({"term": qs, "count": counts, "uids": sorted(set(cand))}, open(f, "w"))
cand = set(json.load(open(f))["uids"])
log("candidate sequences", len(cand))

# ---------------------------------------------------------------- 4. assembly -> sequences
f = path("links.jsonl")
done = set()
if os.path.exists(f):
    done = {json.loads(l)["a"] for l in open(f)}
todo = [u for u in uids if u not in done]
B = 20
with open(f, "a") as fo:
    for i in range(0, len(todo), B):
        b = todo[i:i + B]
        raw = eget("elink.fcgi", [("dbfrom", "assembly"), ("db", "nuccore"), ("linkname", "assembly_nuccore_insdc")]
                   + [("id", u) for u in b])
        seen = {}
        for ls in ET.fromstring(raw).findall("LinkSet"):
            a = ls.findtext("IdList/Id")
            ids = [e.text for e in ls.findall("LinkSetDb/Link/Id")]
            seen[a] = {"a": a, "n_all": len(ids), "ids": [x for x in ids if x in cand]}
        for u in b:
            fo.write(json.dumps(seen.get(u, {"a": u, "n_all": -1, "ids": []})) + "\n")
        fo.flush()
        if (i // B) % 20 == 0:
            log("links", i + len(b), "/", len(todo))

# ---------------------------------------------------------------- 5. sequence summaries
need = []
for l in open(path("links.jsonl")):
    need += json.loads(l)["ids"]
need = sorted(set(need))
f = path("seqs.jsonl")
done = set()
if os.path.exists(f):
    done = {json.loads(l)["uid"] for l in open(f)}
todo = [u for u in need if u not in done]
log("sequences needed", len(need), "to do", len(todo))
SK = ["uid", "accessionversion", "title", "slen", "taxid", "subtype", "subname", "topology", "biomol", "createdate", "projectid"]
with open(f, "a") as fo:
    for i in range(0, len(todo), 250):
        b = todo[i:i + 250]
        res = jget("esummary.fcgi", [("db", "nuccore"), ("id", ",".join(b))])["result"]
        for u in res["uids"]:
            fo.write(json.dumps({k: res[u].get(k) for k in SK}) + "\n")
        fo.flush()
        if (i // 250) % 20 == 0:
            log("seqs", i + len(b), "/", len(todo))

# ---------------------------------------------------------------- 6. taxonomy
meta = [json.loads(l) for l in open(path("assembly_meta.jsonl"))]
tx = sorted({str(m["taxid"]) for m in meta})
f = path("taxonomy.jsonl")
done = set()
if os.path.exists(f):
    done = {json.loads(l)["taxid"] for l in open(f)}
todo = [t for t in tx if t not in done]
with open(f, "a") as fo:
    for i in range(0, len(todo), 200):
        b = todo[i:i + 200]
        root = ET.fromstring(eget("efetch.fcgi", [("db", "taxonomy"), ("id", ",".join(b)), ("retmode", "xml")]))
        for t in root.findall("Taxon"):
            lin = [(x.findtext("TaxId"), x.findtext("ScientificName"), x.findtext("Rank")) for x in t.findall("LineageEx/Taxon")]
            aka = [x.text for x in t.findall("AkaTaxIds/TaxId")]
            fo.write(json.dumps({"taxid": t.findtext("TaxId"), "aka": aka, "name": t.findtext("ScientificName"),
                                 "rank": t.findtext("Rank"), "lineage": lin}) + "\n")
        fo.flush()
        log("tax", i + len(b), "/", len(todo))
log("ALL DONE")
