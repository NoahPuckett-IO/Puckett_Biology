"""93_gc_download.py -- percentage GC of every protein-coding gene (Ensembl 116 BioMart) for the species pairs of 91_spatial_scale.py. Uses the gene-lookup plugin's get_data, loaded before this file is run; writes inputs/ensembl_gc/*.tsv."""
import os, re, time, json, pandas as pd
os.makedirs("inputs/ensembl_gc", exist_ok=True); D = {d[0].replace("_gene_ensembl", ""): d for d in json.load(open("inputs/ensembl/datasets.json"))}; q = pd.read_csv("tables/spatial_scale_pairs.csv"); ks = sorted(set(q.a) | set(q.b)); todo = [k for k in ks if not os.path.exists(f"inputs/ensembl_gc/{k}.tsv")]; bad = {}
while todo:
    k = todo[0]
    try: r = get_data(D[k][0], ["ensembl_gene_id", "percentage_gene_gc_content"], {"biotype": "protein_coding"}, out_path=f"inputs/ensembl_gc/{k}.tsv", mart=D[k][2]); todo.pop(0); print(k, r["num_rows"], flush=True)
    except Exception as e:
        m = str(e); w = re.search(r"[Ww]ait (\d+)", m); print(k, m[:160], flush=True); bad[k] = bad.get(k, 0) + 1
        if bad[k] > 4: todo.pop(0); continue
        time.sleep(int(w.group(1)) + 3 if w else 60)
    time.sleep(1)
print("done", len(ks), "missing", [k for k in ks if not os.path.exists(f"inputs/ensembl_gc/{k}.tsv")])
