"""161_compare_rebuild.py CLEAN REF START -- compares every table of a clean rebuild (folder CLEAN/06_Reproducible_Code/tables) with the delivered tables (REF/06_Reproducible_Code/tables). A table counts as regenerated if its modification time is after START (UTC, ISO). Numbers are compared at relative tolerance 1e-9 (identical) and 1e-3 (within 0.1%); text columns must match exactly. Writes CLEAN/rebuild_comparison.csv and prints a summary."""
import sys, os, json, datetime as dt, numpy as np, pandas as pd
C, R, T0 = sys.argv[1], sys.argv[2], dt.datetime.fromisoformat(sys.argv[3]).timestamp()
ct, rt = C + "/06_Reproducible_Code/tables", R + "/06_Reproducible_Code/tables"; rows = []
for f in sorted(os.listdir(ct)):
    p = f"{ct}/{f}"; q = f"{rt}/{f}"; regen = os.path.getmtime(p) >= T0; row = dict(table=f, regenerated=regen, in_delivered=os.path.exists(q))
    if not (regen and row["in_delivered"]): rows.append(row); continue
    try:
        if f.endswith((".csv", ".csv.gz", ".tsv")):
            a, b = (pd.read_csv(x, sep="\t" if f.endswith(".tsv") else ",") for x in (p, q)); row["shape_equal"] = a.shape == b.shape
            if a.shape == b.shape:
                n = [c for c in a.columns if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c])]; o = [c for c in a.columns if c not in n]
                x, y = a[n].to_numpy(float), b[n].to_numpy(float); row["identical"] = bool(np.allclose(x, y, rtol=1e-9, atol=1e-12, equal_nan=True)) and a[o].astype(str).equals(b[o].astype(str)); row["within_0.1pct"] = bool(np.allclose(x, y, rtol=1e-3, atol=1e-6, equal_nan=True)) and a[o].astype(str).equals(b[o].astype(str))
                d = np.abs(x - y) / np.maximum(np.abs(y), 1e-9); d = d[np.isfinite(d)]; row["max_rel_diff"] = float(d.max()) if d.size else 0.0
        elif f.endswith(".json"):
            row["identical"] = json.load(open(p)) == json.load(open(q))
        else: row["note"] = "not compared (format)"
    except Exception as e: row["note"] = f"error: {type(e).__name__}"
    rows.append(row)
D = pd.DataFrame(rows); D.to_csv(C + "/rebuild_comparison.csv", index=False); g = D[D.regenerated & D.in_delivered]
print("tables in clean copy", len(D), "| regenerated", int(D.regenerated.sum()), "| not regenerated", int((~D.regenerated).sum()), "| regenerated and comparable", len(g))
for k in ("identical", "within_0.1pct"):
    if k in g: print(k, int(g[k].fillna(False).sum()))
print(g[~g.get("within_0.1pct", pd.Series(True, index=g.index)).fillna(False).astype(bool)].to_string())
