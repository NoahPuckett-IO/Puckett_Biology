"""20_new_species_plan.py -- species with NCBI gene annotation that neither earlier study used, and genes not drawn before."""
import pandas as pd, json, regions as G
s = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False); s = s[s.assembly.str.startswith("GCF")].drop_duplicates("taxid"); old = json.load(open(G.R0 + "/data/genes/plan.json")); plan = {}
for g, c, n in (("fishes", "Actinopteri", 1500), ("birds", "Aves", 1300), ("mammals", "Mammalia", 1300)):
    t = s[(s["class"] == c) & ~s.taxid.isin(old[g]["taxids"])].taxid.astype(int).tolist(); plan[g + "_new"] = dict(taxids=t, ref=old[g]["ref"], n_genes=n, seed=20261219); print(g, "new annotated species", len(t), "genera", s[s.taxid.isin(t)].genus.nunique())
json.dump(plan, open("inputs/plan_new.json", "w"))
