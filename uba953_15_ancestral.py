#!/usr/bin/env python3
"""Codes the habitat of the outgroups and reconstructs the ancestral state."""
import glob, gzip, json, math, os, re, sys, time, urllib.parse, urllib.request
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
ARV = "/var/tmp/uba953tree/uba953_scg.treefile"
CACHE = f"{PROJ}/09_ancestral/habitat_externos.tsv"
EMAIL = os.environ.get("NCBI_EMAIL", "").strip()   # export NCBI_EMAIL=you@example.org
if not EMAIL:
    print("WARNING: NCBI_EMAIL not set; NCBI asks for a contact on its queries")
os.makedirs(f"{PROJ}/09_ancestral", exist_ok=True)

if not os.path.exists(ARV):
    alt = glob.glob(f"{PROJ}/05_filogenia/*.treefile") + glob.glob(f"{PROJ}/**/*.treefile", recursive=True)
    if not alt:
        sys.exit(f"tree not found at {ARV}")
    ARV = alt[0]
print(f"tree: {ARV}")

# ---------------- habitat rules ----------------
REGRAS = [
    ("hospedeiro", ("gut", "faec", "fece", "cecum", "caecum", "rumen", "intestin",
                    "colon", "stool", "manure", "termite", "insect", "host-associated",
                    "oral", "saliva", "skin", "digestive", "gastrointestinal",
                    "cecal", "caecal", "fecal", "faecal", "chicken", "poultry",
                    "swine", "porcine", "piglet", "bovine", "cattle", "rumin",
                    "human", "mouse", "mice", "primate", "sheep", "goat",
                    "koala", "panda", "bird", "avian", "fish ", "symbiont")),
    ("sedimento",  ("sediment", "mud", "sandy bottom", "subsurface", "borehole")),
    ("solo",       ("soil", "rhizosphere", "peat", "permafrost", "tundra")),
    ("engenhado",  ("wastewater", "waste water", "sludge", "bioreactor", "reactor",
                    "sewage", "effluent", "digester", "acid mine", "mine drainage",
                    "fractur", "well fluid", "produced water", "drill", "landfill")),
    ("agua doce",  ("lake", "freshwater", "fresh water", "river", "pond", "reservoir",
                    "stream", "groundwater", "aquifer", "spring water")),
    ("agua marinha", ("marine", "seawater", "sea water", "ocean", "estuar", "saline",
                      "coastal", "hydrothermal", "seagrass", "stromatolite",
                      "shark bay", "pacific", "atlantic", "mediterran", "reef",
                      "shallow sea", "brackish", "hypersalin", "salt marsh",
                      "tidal", "halite", "mangrove", "sponge", "coral",
                      "deep sea", "cold seep", "deep-sea", "abyssal",
                      "nanhai", "south china sea")),
]
MANUAL = {
    "GCA_001831095.1": "sedimento",      # Rifle aquifer, CO
    "GCA_949524905.1": "agua marinha",   # North Pacific
    "GCF_019603315.1": "agua marinha",   # deep sea cold seep, Nanhai
}
TIPO_HOSP = {}
_cam = f"{PROJ}/09_ancestral/fonte_basais.tsv"
if os.path.exists(_cam):
    for _ln in open(_cam):
        if _ln.startswith("accession"):
            continue
        _p = _ln.rstrip("\n").split("\t")
        _t = " ".join(_p[4:7]).lower()
        if any(k in _t for k in ("termit", "coptoterm", "mastoterm", "zootermops",
                                 "neoterm", "porotermes", "prorhinoterm",
                                 "odontoterm", "epibolus", "milliped", "insect")):
            TIPO_HOSP[_p[0]] = "I"
        elif any(k in _t for k in ("fish", "salmo", "danio", "oncorhynchus")):
            TIPO_HOSP[_p[0]] = "P"
        elif any(k in _t for k in ("homo", "gallus", "sus ", "bos ", "ovis",
                                   "capra", "yak", "camel", "buffalo", "deer",
                                   "koala", "phascolarctos", "pig", "sheep",
                                   "goat", "chicken", "turkey")):
            TIPO_HOSP[_p[0]] = "V"


def estado3(h):
    t = (h or "").lower()
    if not t or "nao classific" in t or t == "?":
        return "?"
    if "hospedeiro" in t or "intestin" in t:
        return "H"
    if "marinh" in t or "estuar" in t or "costeir" in t:
        return "M"
    if "lago" in t or "rio" in t or "doce" in t:
        return "F"
    if "sediment" in t or "solo" in t or "turfa" in t or "peat" in t \
       or "esgoto" in t or "reator" in t or "drenagem" in t or "mina" in t:
        return "S"
    return "?"


def classifica(txt):
    t = (txt or "").lower()
    for nome, chaves in REGRAS:
        if any(k in t for k in chaves):
            return nome
    return "?"


# ---------------- genomes and BioSamples ----------------
ext_acc = {os.path.basename(c)[:-4] for c in glob.glob(f"{PROJ}/05_filogenia/fna/*.fna")}
if not ext_acc:
    ext_acc = {os.path.basename(c)[:-4] for c in glob.glob(f"{PROJ}/05_filogenia/*/*.fna")}
print(f"{len(ext_acc)} outgroup genomes")

info = {}
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    iB = i.get("ncbi_biosample"); iI = i.get("ncbi_isolation_source")
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        acc = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        if acc not in ext_acc:
            continue
        tax = dict(x.split("__", 1) for x in p[i["gtdb_taxonomy"]].split(";"))
        info[acc] = {"fam": tax.get("f", "?"),
                     "biosample": (p[iB] if iB is not None else "").strip(),
                     "fonte": (p[iI] if iI is not None else "").strip()}
print(f"{len(info)} with metadata")

# ---------------- Entrez (with cache) ----------------
if os.path.exists(CACHE):
    print(f"using cache {CACHE}")
    hab_ext = {}
    for ln in open(CACHE):
        if ln.startswith("accession"):
            continue
        p = ln.rstrip("\n").split("\t")
        txt = p[3] if len(p) > 3 else ""
        hab_ext[p[0]] = {"fam": p[1], "texto": txt,
                         "habitat": MANUAL.get(p[0], classifica(txt))}
else:
    ids = {d["biosample"]: a for a, d in info.items() if d["biosample"].startswith("SAM")}
    print(f"fetching {len(ids)} BioSamples from Entrez...")
    bruto = {}
    lote = list(ids)
    for k in range(0, len(lote), 100):
        q = urllib.parse.urlencode({"db": "biosample", "id": ",".join(lote[k:k+100]),
                                    "rettype": "full", "retmode": "text",
                                    "tool": "uba953", "email": EMAIL})
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + q
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                txt = r.read().decode("utf-8", "replace")
        except Exception as e:
            print(f"  batch failed {k}: {e}")
            time.sleep(3)
            continue
        atual = None
        for ln in txt.splitlines():
            m = re.search(r"Identifiers:.*BioSample:\s*(SAM\w+)", ln)
            if m:
                atual = m.group(1); bruto[atual] = []
            elif atual and ("=" in ln or "/" in ln):
                bruto[atual].append(ln.strip())
        print(f"  {min(k+100, len(lote))}/{len(lote)}", flush=True)
        time.sleep(0.4)

    hab_ext = {}
    for acc, d in info.items():
        txt = " ".join(bruto.get(d["biosample"], [])) + " " + d["fonte"]
        hab_ext[acc] = {"fam": d["fam"], "habitat": classifica(txt),
                        "texto": txt[:1000].replace("\t", " ")}
    with open(CACHE, "w") as out:
        out.write("accession\tfamilia\thabitat\ttexto\n")
        for a, h in sorted(hab_ext.items()):
            out.write(f"{a}\t{h['fam']}\t{h['habitat']}\t{h['texto']}\n")
    print(f"cache written to {CACHE}")

pend = {info[a]["biosample"]: a for a, h in hab_ext.items()
        if h["habitat"] == "?" and a in info
        and info[a]["biosample"].startswith("SAM")}
if pend:
    print(f"\nfetching {len(pend)} samples from ENA...")
    campos = ("sample_accession,description,isolation_source,environment_biome,"
              "environment_feature,environment_material,host,host_body_site,country")
    ids = list(pend)
    for k in range(0, len(ids), 50):
        url = ("https://www.ebi.ac.uk/ena/portal/api/search?result=sample"
               f"&includeAccessions={','.join(ids[k:k+50])}"
               f"&fields={campos}&format=tsv&limit=0")
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                tsv = r.read().decode("utf-8", "replace").splitlines()
        except Exception as e:
            print(f"  batch failed {k}: {e}")
            continue
        for ln in tsv[1:]:
            c = ln.split("\t")
            if not c or c[0] not in pend:
                continue
            txt = " ".join(x for x in c[1:] if x and x.lower() != "not collected")
            a = pend[c[0]]
            if txt.strip():
                hab_ext[a]["texto"] = txt[:1000].replace("\t", " ")
                hab_ext[a]["habitat"] = MANUAL.get(a, classifica(txt))
        print(f"  {min(k+50, len(ids))}/{len(ids)}", flush=True)
    with open(CACHE, "w") as out:
        out.write("accession\tfamilia\thabitat\ttexto\n")
        for a, h in sorted(hab_ext.items()):
            out.write(f"{a}\t{h['fam']}\t{h['habitat']}\t{h['texto']}\n")
    print("cache updated")

print("\n=== HABITAT OF THE OUTGROUPS ===")
cont = defaultdict(int)
for h in hab_ext.values():
    cont[h["habitat"]] += 1
for k, v in sorted(cont.items(), key=lambda x: -x[1]):
    print(f"  {k:<16}{v:>4}")

porfam = defaultdict(lambda: defaultdict(int))
for h in hab_ext.values():
    porfam[h["fam"]][h["habitat"]] += 1
sobra = [(a, h) for a, h in sorted(hab_ext.items()) if h["habitat"] == "?"]
if sobra:
    print(f"\n=== {len(sobra)} WITH NO HABITAT (review and add to MANUAL) ===")
    for a, h in sobra:
        print(f"  {a}  {h['fam'][:22]:<24}{h['texto'][:150]}")
print("\n  outgroup family                      habitats")
for f in sorted(porfam):
    print(f"  {f[:34]:<36}" + "  ".join(f"{k}:{v}" for k, v in sorted(porfam[f].items())))

# ---------------- habitat of the ingroup ----------------
hab_in = {}
cen = f"{PROJ}/02_habitat/censo_por_genoma.tsv"
if os.path.exists(cen):
    with open(cen) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        ia = 0
        ih = next((k for k, c in enumerate(cab) if "habitat" in c.lower()), None)
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            a = p[ia][3:] if p[ia][:3] in ("GB_", "RS_") else p[ia]
            hab_in[a] = p[ih] if ih is not None else "?"
print(f"\n{len(hab_in)} ingroup genomes with a habitat")

# ---------------- tree ----------------
nwk = open(ARV).read().strip().rstrip(";")


def parse(s):
    viz = defaultdict(list); rot = {}; cont = [0]

    def novo():
        cont[0] += 1
        return f"n{cont[0]}"

    def rec(txt):
        txt = txt.strip()
        if not txt.startswith("("):
            nome = txt.split(":")[0].strip().strip("'\"")
            v = novo(); rot[v] = nome
            return v
        prof = 0; partes = []; ini = 1
        for k, ch in enumerate(txt):
            if ch == "(":
                prof += 1
            elif ch == ")":
                prof -= 1
                if prof == 0:
                    partes.append(txt[ini:k]); resto = txt[k+1:]; break
            elif ch == "," and prof == 1:
                partes.append(txt[ini:k]); ini = k + 1
        v = novo(); rot[v] = ""
        for p in partes:
            prof2 = 0; corte = len(p)
            for k in range(len(p) - 1, -1, -1):
                if p[k] == ")":
                    prof2 += 1
                elif p[k] == "(":
                    prof2 -= 1
                elif p[k] == ":" and prof2 == 0:
                    corte = k; break
            try:
                bl = float(p[corte+1:].split(")")[0]) if corte < len(p) else 0.1
            except ValueError:
                bl = 0.1
            f = rec(p[:corte])
            viz[v].append((f, max(bl, 1e-6))); viz[f].append((v, max(bl, 1e-6)))
        return v

    rec(s)
    return viz, rot


viz, rot = parse(nwk)
folhas = [v for v in viz if len(viz[v]) == 1]
print(f"{len(folhas)} leaves in the tree")


def acc_de(nome):
    m = re.search(r"GC[AF][_.]?(\d{9})\.?(\d)?", nome.replace("_", "_"))
    if not m:
        return None
    return f"GCA_{m.group(1)}.{m.group(2) or '1'}"


estado = {}
for v in folhas:
    a = acc_de(rot[v])
    h = None
    if a:
        for cand in (a, a.replace("GCA_", "GCF_")):
            if cand in hab_in:
                h = hab_in[cand]; break
            if cand in hab_ext:
                h = hab_ext[cand]["habitat"]; break
    e = estado3(h)
    if e == "H":
        e = TIPO_HOSP.get(a, "H")
        if e == "H":
            tx = hab_ext[a]["texto"].lower() if a in hab_ext else ""
            if any(k in tx for k in ("termit", "insect", "milliped")):
                e = "I"
            elif any(k in tx for k in ("fish", "salmo")):
                e = "P"
            else:
                e = "V"
    estado[v] = e
atrib = sum(1 for v in folhas if estado[v] != "?")
print(f"{atrib}/{len(folhas)} leaves with an assigned state")
c = defaultdict(int)
for v in folhas:
    c[estado[v]] += 1
print("  " + "  ".join(f"{k}:{v}" for k, v in sorted(c.items())))
if atrib < 100:
    sys.exit("too few leaves assigned; check the tree labels")

# ---------------- find the basal node of f__UBA953 ----------------
dentro = set()
for v in folhas:
    a = acc_de(rot[v])
    if a and (a in hab_in or a.replace("GCA_", "GCF_") in hab_in):
        dentro.add(v)
print(f"{len(dentro)} ingroup leaves in the tree")


def lado(u, v):
    """leaves on v's side, coming from u"""
    vis = {u}; pilha = [v]; out = set()
    while pilha:
        x = pilha.pop()
        if x in vis:
            continue
        vis.add(x)
        if len(viz[x]) == 1:
            out.add(x)
        for y, _ in viz[x]:
            if y not in vis:
                pilha.append(y)
    return out


mrca = pai = None
for u in list(viz):
    for v, _ in viz[u]:
        if lado(u, v) == dentro:
            mrca, pai = v, u; break
    if mrca:
        break
if not mrca:
    print("WARNING: the ingroup is not monophyletic in the tree; using an arbitrary root")
    mrca = folhas[0]

if pai:
    print("\n=== LADDER OF SISTERS BELOW THE FAMILY STEM ===")
    u, v = mrca, pai
    for passo in range(1, 7):
        outros = [y for y, _ in viz[v] if y != u]
        if not outros:
            break
        lados = sorted(((lado(v, y), y) for y in outros), key=lambda t: len(t[0]))
        irm, _ = lados[0]
        c = defaultdict(int)
        for t in irm:
            c[estado[t]] += 1
        print(f"  sister {passo}: {len(irm):>3} leaves   " +
              "  ".join(f"{k}:{n}" for k, n in sorted(c.items())))
        if len(lados) < 2:
            break
        u, v = v, lados[-1][1]
        if len(viz[v]) == 1:
            break

# ---------------- Fitch parsimony ----------------
def fitch(raiz):
    conj, ordem = {}, []
    pilha = [(raiz, None)]
    while pilha:
        x, p = pilha.pop()
        ordem.append((x, p))
        for y, _ in viz[x]:
            if y != p:
                pilha.append((y, x))
    mudancas = [0]
    for x, p in reversed(ordem):
        fs = [y for y, _ in viz[x] if y != p]
        if not fs:
            conj[x] = {estado[x]} if estado[x] != "?" else {"V", "I", "P", "F", "M", "S"}
            continue
        cs = [conj[y] for y in fs]
        inter = set.intersection(*cs)
        if inter:
            conj[x] = inter
        else:
            conj[x] = set.union(*cs); mudancas[0] += 1
    return conj, mudancas[0]


conj, nmud = fitch(mrca)
print(f"\n=== FITCH PARSIMONY (rooted at the basal node of f__UBA953) ===")
print(f"minimum habitat changes over the whole tree: {nmud}")
print(f"state(s) at the basal node of f__UBA953: {'/'.join(sorted(conj[mrca]))}")

conj_t, nmud_t = fitch(pai) if pai else (conj, nmud)
if pai:
    print(f"state(s) at the node immediately below (stem branch): "
          f"{'/'.join(sorted(conj_t.get(pai, {'?'})))}")

# ---------------- Mk by maximum likelihood ----------------
EST = ["V", "I", "P", "F", "M", "S"]; K = 6


def P(t, q):
    e = math.exp(-K*q*t)
    return (1/K + (1-1/K)*e, 1/K - (1/K)*e)   # (same, different)


def partial(raiz, q, fixo=None):
    ordem, pilha = [], [(raiz, None)]
    while pilha:
        x, p = pilha.pop(); ordem.append((x, p))
        for y, _ in viz[x]:
            if y != p:
                pilha.append((y, x))
    L = {}
    for x, p in reversed(ordem):
        fs = [(y, b) for y, b in viz[x] if y != p]
        if not fs:
            L[x] = [1.0 if (estado[x] == s or estado[x] == "?") else 0.0 for s in EST]
            continue
        v = [1.0]*K
        for y, b in fs:
            pi, pd = P(b, q)
            for a in range(K):
                v[a] *= sum((pi if a == c else pd)*L[y][c] for c in range(K))
        L[x] = v
    return L


melhor = (-1e18, None)
for e in [x/4 for x in range(-16, 13)]:
    q = 10**e
    L = partial(mrca, q)
    ver = math.log(max(sum(L[mrca][a]/K for a in range(K)), 1e-300))
    if ver > melhor[0]:
        melhor = (ver, q)
ver, q = melhor
L = partial(mrca, q)
post = [L[mrca][a]/K for a in range(K)]
tot = sum(post) or 1
print(f"\n=== Mk BY MAXIMUM LIKELIHOOD ===")
print(f"rate q = {q:.4g}   lnL = {ver:.2f}")
print(f"probability at the basal node of f__UBA953:")
for a, s in enumerate(EST):
    print(f"  {s} = {100*post[a]/tot:5.1f}%")

print("\n>>> SCRIPT FINISHED <<<")
