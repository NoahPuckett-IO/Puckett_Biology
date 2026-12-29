"""131_nets_download.py -- whole-genome alignment nets of birds on chicken (galGal6) and of three pairs of assemblies of ONE species on human (hg38), read through the gene-regulation plugin's client (variable K = path of its kernel.py is set by the caller). One request a second; 80 windows of 1 Mb per bird, 60 per control assembly. Raw rows are kept outside the archive (third-party data); tables/nets_windows.csv.gz holds the per-window summaries made by 132."""
import os, time, numpy as np, pandas as pd
BIRDS = dict(AcaChl1="Acanthisitta_chloris", AmaVit1="Amazona_vittata", AnaPla1="Anas_platyrhynchos", ApaVit1="Apaloderma_vittatum", AptFor1="Aptenodytes_forsteri", AquChr2="Aquila_chrysaetos", AraMac1="Ara_macao", BalPav1="Balearica_regulorum", BucRhi1="Buceros_rhinoceros", CalAnn1="Calypte_anna", CapCar1="Antrostomus_carolinensis", CarCri1="Cariama_cristata", ChaVoc2="Charadrius_vociferus", ChlUnd1="Chlamydotis_macqueenii", ColLiv1="Columba_livia", ColStr1="Colius_striatus", CorBra1="Corvus_brachyrhynchos", CorCor1="Corvus_cornix", CotJap2="Coturnix_japonica", CucCan1="Cuculus_canorus", EgrGar1="Egretta_garzetta", EurHel1="Eurypyga_helias", FalChe1="Falco_cherrug", FalPer1="Falco_peregrinus", FicAlb2="Ficedula_albicollis", FulGla1="Fulmarus_glacialis", GavSte1="Gavia_stellata", GeoFor1="Geospiza_fortis", HalAlb1="Haliaeetus_albicilla", HalLeu1="Haliaeetus_leucocephalus", LepDis1="Leptosomus_discolor", MelGal5="Meleagris_gallopavo", MelUnd1="Melopsittacus_undulatus", MerNub1="Merops_nubicus", MesUni1="Mesitornis_unicolor", NipNip1="Nipponia_nippon", OpiHoa1="Opisthocomus_hoazin", PelCri1="Pelecanus_crispus", PhaCar1="Phalacrocorax_carbo", PhaLep1="Phaethon_lepturus", PhoRub1="Phoenicopterus_ruber", PicPub1="Dryobates_pubescens", PseHum1="Pseudopodoces_humilis", PteGut1="Pterocles_gutturalis", PygAde1="Pygoscelis_adeliae", SerCan1="Serinus_canaria", StrCam1="Struthio_camelus", TaeGut2="Taeniopygia_guttata", TauEry1="Tauraco_erythrolophus", TinGut2="Tinamus_guttatus", TytAlb1="Tyto_alba", ZonAlb1="Zonotrichia_albicollis")
CONTROL = [("CanFam4", "CanFam6"), ("Mm10", "Mm39"), ("Rn6", "Rn7")]
GG = dict(chr1=197608386, chr2=149682049, chr3=110838418, chr4=91315245, chr5=59809098, chr6=36374701, chr7=36742308, chr8=30219446, chr9=24153086, chr10=21119840, chr11=20200042, chr12=20387278, chr13=19166714, chr14=16219308, chr20=13897287, chr15=13062184)
HG = dict(chr1=248956422, chr2=242193529, chr3=198295559, chr4=190214555, chr5=181538259, chr6=170805979, chr7=159345973, chr8=145138636, chr9=138394717, chr10=133797422, chr11=135086622, chr12=133275309)
def windows(S): return [(c, int(min(max(f * L - 5e5, 5e5), L - 1.5e6)), f) for c, L in S.items() for f in (0., .25, .5, .75, 1.)]
COLS = ["level", "type", "tStart", "tEnd", "strand", "qName", "qStart", "qEnd", "chainId", "qN", "tN", "tTrf"]; OUT = "inputs/nets"
def fetch(genome, code, S):
    f = f"{OUT}/{code}.pkl"
    if os.path.exists(f): return
    R = []
    for c, s, u in windows(S):
        for k in range(3):
            try: r = ucsc_track_data("net" + code, c, s, s + 1_000_000, genome=genome, max_rows=100000); break
            except Exception as e:
                print(code, c, s, str(e)[:160], flush=True); time.sleep(20 * (k + 1)); r = None
        if r is None: continue
        D = pd.DataFrame(r["rows"])
        if len(D): D = D[D.level <= 2][COLS]
        R.append((c, s, u, bool(r["truncated"]), D))
    pd.to_pickle(R, f); print(time.strftime("%H:%M:%S"), code, len(R), sum(len(x[4]) for x in R), flush=True)
if "K" in globals():
    SKILL_DIR = os.path.dirname(K); exec(open(K).read()); os.makedirs(OUT, exist_ok=True)
    for a in sum(map(list, CONTROL), []): fetch("hg38", a, HG)
    for a in BIRDS: fetch("galGal6", a, GG)
    print("ALL DONE")
