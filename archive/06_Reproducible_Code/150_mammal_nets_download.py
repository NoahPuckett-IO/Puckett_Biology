"""150_mammal_nets_download.py -- download for the FROZEN mammal alignment test (FROZEN_PLAN_MAMMAL_ALIGNMENTS.md). Run only after the UCSC allowance has reset. Variable K = path of the gene-regulation plugin's kernel.py, set by the caller (as for 131).
Selection rule, fixed before any mammal is seen:
 1 one call: ucsc_list_tracks('hg38', filter_text='net'); keep tracks 'net' + Code + digits.
 2 map Code's letters to a species by the fixed table UCSC below (written before any listing was seen; a first rule by Genus[:3]+species[:3] was abandoned when a made-up list showed that it matched rheMac to a squirrel); codes not in the table, or species not on the mammal tree (Upham et al. 2019), are skipped and listed; human excluded; tips whose tree distance to human exceeds 1.25 x the human-mouse distance excluded (marsupials, monotremes).
 3 per species the highest assembly number is the TEST assembly; the next highest, if any, a CONTROL assembly.
 4 test pairs: disjoint closest pairs on the tree (50_shift.disjoint_pairs), at most 18 pairs, closest first. Mouse, rat and dog are NOT test species: their windows were seen in a dry run of 151 before freezing; they serve as controls only.
 5 controls: dog, mouse and rat (CanFam4/6, Mm10/39, Rn6/7, on disk from 131) always; then up to 5 more same-species pairs, by species order on the tree.
 6 windows: as in 131 (0, 1/4, 1/2, 3/4, 1 of length; 1 Mb), one request a second, on all 22 autosomes in two stages on two different days, each below the daily allowance: STAGE = 1 (chr1-12, 60 windows; at most 36 x 60 + 16 x 60 = 3,120 requests, fewer since dog, mouse and rat are on disk) and STAGE = 2 (chr13-22, 50 windows; at most 52 x 50 = 2,600). The caller sets STAGE. The test is opened only after both stages.
Writes inputs/nets_mammals/<Code>.pkl (stage 1) and <Code>_b.pkl (stage 2), raw rows not redistributed, and in stage 1 tables/mammal_selection.csv."""
import os, re, time, importlib, numpy as np, pandas as pd; N1 = importlib.import_module("131_nets_download"); S = importlib.import_module("50_shift"); OUT = "inputs/nets_mammals"
HG2 = dict(chr13=114364328, chr14=107043718, chr15=101991189, chr16=90338345, chr17=83257441, chr18=80373285, chr19=58617616, chr20=64444167, chr21=46709983, chr22=50818468)
def fetch(code, S, suffix):
    f = f"{OUT}/{code}{suffix}.pkl"
    if os.path.exists(f): return
    R = []
    for c, s, u in N1.windows(S):
        r = None
        for k in range(3):
            try: r = ucsc_track_data("net" + code, c, s, s + 1_000_000, genome="hg38", max_rows=100000); break
            except Exception as e: print(code, c, s, str(e)[:160], flush=True); time.sleep(20 * (k + 1))
        if r is None: continue
        D = pd.DataFrame(r["rows"]); D = D[D.level <= 2][N1.COLS] if len(D) else D; R.append((c, s, u, bool(r["truncated"]), D))
    pd.to_pickle(R, f); print(time.strftime("%H:%M:%S"), code, suffix, len(R), flush=True)
UCSC = dict(panTro="Pan_troglodytes", panPan="Pan_paniscus", gorGor="Gorilla_gorilla", ponAbe="Pongo_abelii", nomLeu="Nomascus_leucogenys", rheMac="Macaca_mulatta", macFas="Macaca_fascicularis", macNem="Macaca_nemestrina", papAnu="Papio_anubis", papHam="Papio_hamadryas", chlSab="Chlorocebus_sabaeus", rhiRox="Rhinopithecus_roxellana", nasLar="Nasalis_larvatus", calJac="Callithrix_jacchus", saiBol="Saimiri_boliviensis", aotNan="Aotus_nancymaae", cebCap="Cebus_capucinus", tarSyr="Carlito_syrichta", micMur="Microcebus_murinus", otoGar="Otolemur_garnettii", proCoq="Propithecus_coquereli", tupBel="Tupaia_belangeri", tupChi="Tupaia_chinensis",
    mm="Mus_musculus", rn="Rattus_norvegicus", cavPor="Cavia_porcellus", criGri="Cricetulus_griseus", mesAur="Mesocricetus_auratus", speTri="Ictidomys_tridecemlineatus", dipOrd="Dipodomys_ordii", jacJac="Jaculus_jaculus", hetGla="Heterocephalus_glaber", chiLan="Chinchilla_lanigera", octDeg="Octodon_degus", oryCun="Oryctolagus_cuniculus", ochPri="Ochotona_princeps",
    canFam="Canis_lupus", felCat="Felis_catus", ailMel="Ailuropoda_melanoleuca", musFur="Mustela_putorius", enhLut="Enhydra_lutris", lepWed="Leptonychotes_weddellii", neoSch="Neomonachus_schauinslandi", equCab="Equus_caballus", cerSim="Ceratotherium_simum", bosTau="Bos_taurus", bisBis="Bison_bison", oviAri="Ovis_aries", capHir="Capra_hircus", susScr="Sus_scrofa", turTru="Tursiops_truncatus", orcOrc="Orcinus_orca", balAcu="Balaenoptera_acutorostrata", camFer="Camelus_ferus", vicPac="Vicugna_pacos",
    myoLuc="Myotis_lucifugus", myoDav="Myotis_davidii", eptFus="Eptesicus_fuscus", pteAle="Pteropus_alecto", pteVam="Pteropus_vampyrus", rouAeg="Rousettus_aegyptiacus", eriEur="Erinaceus_europaeus", sorAra="Sorex_araneus", conCri="Condylura_cristata", manPen="Manis_pentadactyla",
    loxAfr="Loxodonta_africana", triMan="Trichechus_manatus", proCap="Procavia_capensis", echTel="Echinops_telfairi", chrAsi="Chrysochloris_asiatica", eleEdw="Elephantulus_edwardii", oryAfe="Orycteropus_afer", dasNov="Dasypus_novemcinctus", choHof="Choloepus_hoffmanni")
def select(tracks):
    T = S.TREES["mammals"](); rows = []; skipped = []
    for tr in tracks:
        m = re.fullmatch(r"net([A-Z][A-Za-z]*?)(\d+)", tr)
        if not m: continue
        k = m.group(1)[0].lower() + m.group(1)[1:]; sp = UCSC.get(k)
        if sp is None or sp not in T.ix: skipped.append(tr); continue
        rows.append(dict(track=tr, code=m.group(1) + m.group(2), letters=k, version=int(m.group(2)), species=sp))
    D = pd.DataFrame(rows); sps = list(D.species.unique()); V = T.vcv(sps + ["Homo_sapiens", "Mus_musculus"]); t = np.diag(V); n = len(t); dist = t + t[n - 2] - 2 * V[:, n - 2]; lim = 1.25 * dist[n - 1]
    ok = {s for s, d in zip(sps, dist[: n - 2]) if d <= lim}; D = D[D.species.isin(ok)].sort_values(["species", "version"], ascending=[True, False])
    newest = D.groupby("species").head(1); ctrl = D.groupby("species").nth(1); code = dict(zip(newest.species, newest.code)); seen = {"Mus_musculus", "Rattus_norvegicus", "Canis_lupus"}
    test = newest[~newest.species.isin(seen)]; pairs = S.disjoint_pairs(T, list(test.species))[:18]
    P = pd.DataFrame([dict(role="test", a=code[a], b=code[b], time=tm) for a, b, tm in pairs])
    C = [("CanFam4", "CanFam6"), ("Mm10", "Mm39"), ("Rn6", "Rn7")] + [(r.code, code[r.species]) for r in ctrl[~ctrl.species.isin(seen)].itertuples()][:5]
    C = pd.DataFrame([dict(role="control", a=a, b=b, time=0.) for a, b in C]); D.attrs["skipped"] = skipped; return pd.concat([P, C]), D
if "K" in globals():
    SKILL_DIR = os.path.dirname(K); exec(open(K).read()); os.makedirs(OUT, exist_ok=True); STAGE = globals().get("STAGE", 1)
    if STAGE == 1:
        L = ucsc_list_tracks("hg38", filter_text="net", max_tracks=400); sel, D = select([x["track"] for x in L["tracks"]]); D.to_csv("tables/mammal_assemblies.csv", index=False); print("skipped tracks:", D.attrs.get("skipped"), flush=True); sel.to_csv("tables/mammal_selection.csv", index=False); print(sel.to_string(), flush=True)
    sel = pd.read_csv("tables/mammal_selection.csv")
    for a in sorted(set(sel.a) | set(sel.b)):
        if STAGE == 1 and os.path.exists(f"inputs/nets/{a}.pkl"):
            if not os.path.exists(f"{OUT}/{a}.pkl"): os.link(f"inputs/nets/{a}.pkl", f"{OUT}/{a}.pkl")
            continue
        fetch(a, N1.HG if STAGE == 1 else HG2, "" if STAGE == 1 else "_b")
    print("ALL DONE, stage", STAGE)
