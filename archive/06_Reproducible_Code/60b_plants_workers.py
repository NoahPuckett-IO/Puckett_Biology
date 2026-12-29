"""60b_plants_workers.py -- the same requests as the last part of 60_plants_download.py, split over several polite workers (the client still spaces requests). Needs `es`, WORKER, NWORK, MAXCHUNK in scope."""
import json, os, re, time, pandas as pd
from urllib.parse import quote
src = open(os.environ.get("BF", "/home/claude/Biology_Findings") + "/06_Reproducible_Code/60_plants_download.py").read(); exec(src[src.index("import json"):src.index('fn = OUT + "/plants_names.json"')]); n = json.load(open(OUT + "/plants_names.json")); ok = set(n); fo, fd = f"{OUT}/plants.genes.{WORKER}.tsv", f"{OUT}/plants.done.{WORKER}"; done = set(open(fd).read().split()) if os.path.exists(fd) else set(); chunks, cur, ln = [], [], 0
for d in n:
    q = len(quote(f' OR "{d}"[TITL]', safe=""))
    if cur and ln + q > 2500: chunks.append(cur); cur, ln = [], 0
    cur.append(d); ln += q
chunks.append(cur); jobs = [(i, c) for c in range(min(MAXCHUNK, len(chunks))) for i in range(0, len(ALL), 10)][WORKER::NWORK]; print("chunks", len(chunks), "names in use", sum(map(len, chunks[:MAXCHUNK])), "my jobs", len(jobs), flush=True)
for k, (i, c) in enumerate(jobs):
    if f"{i}_{c}" in done: continue
    for a in range(5):
        try: rows = [r for r in table(search("(" + " OR ".join(f"txid{t}[orgn]" for t in ALL[i:i + 10]) + ") AND alive[prop] AND (" + " OR ".join(f'"{d}"[TITL]' for d in chunks[c]) + ")")) if r[2] in ok]; break
        except Exception as e: print("wait", type(e).__name__, str(e)[:160], flush=True); time.sleep(60)
    else: raise SystemExit("stopped after five failures")
    open(fo, "a").write("".join("\t".join(r) + "\n" for r in rows)); open(fd, "a").write(f"{i}_{c}\n")
    if k % 10 == 0: print(time.strftime("%H:%M:%S"), k, len(rows), flush=True)
print("ALL DONE", WORKER)
