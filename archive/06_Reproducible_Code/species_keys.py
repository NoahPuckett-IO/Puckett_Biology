"""species_keys.py -- Ensembl short names (first initial + species name) are ambiguous. The species each ambiguous name stands for in Ensembl 116, from its data-set description. Found on 20 December 2026: 80_two_sources.py had compared the starling (Sturnus vulgaris, NCBI) with the red squirrel (Sciurus vulgaris, Ensembl) as if one species."""
ENSEMBL = dict(aplatyrhynchos="Anas platyrhynchos", bgrunniens="Bos grunniens", bsplendens="Betta splendens", cauratus="Carassius auratus", cgobio="Cottoperca gobio", cjaponica="Coturnix japonica", mdomestica="Monodelphis domestica", pmajor="Parus major", svulgaris="Sciurus vulgaris")
def key(s):
    """short name for a species name, or '' when Ensembl uses that short name for another species"""
    a = str(s).replace(" ", "_").split("_")
    if len(a) < 2 or " x " in str(s): return ""
    k = (a[0][0] + a[1]).lower(); return k if ENSEMBL.get(k, " ".join(a[:2])) == " ".join(a[:2]) else ""
