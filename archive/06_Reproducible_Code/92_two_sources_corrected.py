"""92_two_sources_corrected.py -- reruns 80_two_sources.py and 89_floor_share.py with species names resolved by species_keys.py. The scripts themselves are kept as they were run; tables/two_sources*.csv and tables/floor_share.csv now hold the corrected values."""
import importlib, sys, species_keys; T = importlib.import_module("80_two_sources"); T.key = species_keys.key
for f in ("80_two_sources.py", "89_floor_share.py"):
    src = open(f).read()
    if f.startswith("80"): src = src.replace('def key(s): a = s.split("_"); return (a[0][0] + a[1]).lower()', "from species_keys import key"); assert "from species_keys import key" in src
    print("=====", f, flush=True); exec(compile(src, f, "exec"), dict(__name__="__main__"))
