#!/usr/bin/env python3
"""Census of genomes, quality, habitat and deposit independence of a GTDB taxon.

Written for f__UBA953 (Verrucomicrobiota; Opitutales), but the label and the domain
are parameterised. Answers in one pass: how many genomes, how many HQ, how many
species, how many BioProjects, concentration in the largest deposit, composition by
habitat and coordinate coverage.

Usage:
  python3 scripts/uba953_01_census.py [path_to_bac120_metadata.tsv.gz]
"""
import csv, gzip, os, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

PROJ = "/home/mestre-leandro/Área de trabalho/Dark matter/UBA953"
TAXON = "f__UBA953"
PREFIXO_META = "bac120_metadata"     # ar53_metadata for archaea
EMAIL = os.environ.get("NCBI_EMAIL", "").strip()   # export NCBI_EMAIL=you@example.org
if not EMAIL:
    print("WARNING: NCBI_EMAIL not set; NCBI asks for a contact on its queries")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

D_GTDB = os.path.join(PROJ, "00_gtdb_metadata")
D_BIO = os.path.join(PROJ, "01_biosample")
D_HAB = os.path.join(PROJ, "02_habitat")
for d in (D_GTDB, D_BIO, D_HAB):
    os.makedirs(d, exist_ok=True)

# order matters: the first rule that matches wins. Specific before generic.
REGRAS = [
    ("drenagem acida",      ["acid mine", "mine drainage", "mine water", "tailing", "amd sediment"]),
    ("esgoto/reator",       ["wastewater", "waste water", "sewage", "sludge", "bioreactor",
                             "anaerobic digest", "effluent", "treatment plant", "wwtp"]),
    ("lago soda/alcalino",  ["soda lake", "alkaline lake", "haloalkaline", "hypersaline", "salt lake"]),
    ("fonte termal",        ["hot spring", "geothermal", "thermal spring", "hydrothermal"]),
    ("hospedeiro animal",   ["gut", "feces", "faec", "rumen", "intestin", "termite", "sponge",
                             "coral", "insect", "cecum", "manure", "digesta"]),
    ("rizosfera/planta",    ["rhizosphere", "phyllosphere", "root", "rhizoplane", "endosphere"]),
    ("turfa/pantano",       ["peat", "bog", "fen", "mire", "swamp", "wetland", "marsh", "palsa"]),
    ("permafrost",          ["permafrost", "active layer", "tundra", "cryosol"]),
    ("solo",                ["soil", "topsoil", "subsoil", "podzol", "grassland", "agricultur",
                             "pasture", "cropland", "paddy", "forest floor"]),
    ("agua subterranea",    ["groundwater", "aquifer", "borehole", "well water"]),
    ("sedimento marinho",   ["marine sediment", "ocean sediment", "seafloor", "deep-sea sediment",
                             "deep sea sediment", "cold seep"]),
    ("sedimento dulcicola", ["lake sediment", "river sediment", "freshwater sediment",
                             "pond sediment", "reservoir sediment"]),
    ("estuario/costeiro",   ["estuar", "coastal", "mangrove", "intertidal", "salt marsh"]),
    ("agua marinha",        ["seawater", "sea water", "marine water", "ocean water", "marine metagenome"]),
    ("agua doce - lago",    ["lake", "lacustrine", "reservoir", "pond", "limnetic", "epilimnion",
                             "hypolimnion", "freshwater"]),
    ("agua doce - rio",     ["river", "stream", "creek", "fluvial"]),
    ("sedimento (indef.)",  ["sediment"]),
    ("agua (indef.)",       ["water", "aquatic"]),
]
CAMPOS_AMB = ["isolation_source", "env_broad_scale", "env_local_scale", "env_medium",
              "host", "samp_mat_type"]
DESCARTE = {"na", "n/a", "missing", "not applicable", "not collected", "unknown", "none", "-"}


def classificar(texto):
    t = texto.lower()
    for rotulo, chaves in REGRAS:
        if any(k in t for k in chaves):
            return rotulo
    return "nao classificado"


def achar_metadata():
    if len(sys.argv) > 1 and os.path.exists(sys.argv[1]):
        return sys.argv[1]
    raizes = [PROJ, os.path.expanduser("~/Área de trabalho"), os.path.expanduser("~/Downloads"),
              os.path.expanduser("~"), "/media/mestre-leandro/TOSHIBA EXT"]
    vistos = set()
    for raiz in raizes:
        if not os.path.isdir(raiz):
            continue
        for dirpath, _, nomes in os.walk(raiz):
            for n in nomes:
                if n.startswith(PREFIXO_META) and n.endswith(".tsv.gz"):
                    c = os.path.join(dirpath, n)
                    if c not in vistos:
                        return c
    sys.exit(f"ERROR: could not find {PREFIXO_META}*.tsv.gz. Pass the path as an argument.")


def ler_gtdb(caminho):
    print(f"reading {caminho}", flush=True)
    with gzip.open(caminho, "rt", encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(cab)}
        def col(*cands):
            for c in cands:
                if c in idx:
                    return idx[c]
            return None
        i_tax, i_acc = idx["gtdb_taxonomy"], idx["accession"]
        i_bios, i_proj = col("ncbi_biosample"), col("ncbi_bioproject")
        i_comp = col("checkm2_completeness", "checkm_completeness")
        i_cont = col("checkm2_contamination", "checkm_contamination")
        i_size, i_iso = col("genome_size"), col("ncbi_isolation_source")
        linhas = []
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if TAXON not in p[i_tax]:
                continue
            tax = dict(x.split("__", 1) for x in p[i_tax].split(";"))
            def g(i):
                return p[i] if i is not None and i < len(p) else ""
            linhas.append({
                "accession": p[i_acc], "genero": tax.get("g", ""), "especie": tax.get("s", ""),
                "biosample": g(i_bios), "bioproject": g(i_proj),
                "completeness": g(i_comp), "contamination": g(i_cont),
                "genome_size": g(i_size), "isolation_source_gtdb": g(i_iso),
            })
    return linhas


def eutils(endpoint, **params):
    params.update(tool="dm_censo", email=EMAIL)
    dados = urllib.parse.urlencode(params).encode()
    for t in range(4):
        try:
            with urllib.request.urlopen(f"{EUTILS}/{endpoint}.fcgi", dados, timeout=120) as r:
                return r.read()
        except Exception as e:
            print(f"  retry {t+1}: {e}", flush=True)
            time.sleep(3 * (t + 1))
    return b""


def buscar_biosamples(accs):
    uids = []
    for i in range(0, len(accs), 100):
        termo = " OR ".join(f"{a}[accn]" for a in accs[i:i + 100])
        x = eutils("esearch", db="biosample", term=termo, retmax=500)
        if x:
            uids += [m.text for m in ET.fromstring(x).iter("Id")]
        time.sleep(0.4)
    print(f"  {len(uids)} UIDs", flush=True)
    regs = {}
    for i in range(0, len(uids), 100):
        x = eutils("efetch", db="biosample", id=",".join(uids[i:i + 100]),
                   rettype="full", retmode="xml")
        if not x:
            continue
        for bs in ET.fromstring(x).iter("BioSample"):
            atrs = {}
            for a in bs.iter("Attribute"):
                k = (a.get("harmonized_name") or a.get("attribute_name") or "").lower()
                v = (a.text or "").strip()
                if k and v and v.lower() not in DESCARTE:
                    atrs.setdefault(k, v)
            pk = bs.find(".//Package")
            if pk is not None and pk.text:
                atrs["_package"] = pk.text
            regs[bs.get("accession")] = atrs
        time.sleep(0.4)
    return regs


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def main():
    linhas = ler_gtdb(achar_metadata())
    if not linhas:
        sys.exit(f"ERROR: no genome with {TAXON}. Check the label in the release you have.")

    accs = sorted({l["biosample"] for l in linhas if l["biosample"].startswith("SAM")})
    print(f"{len(linhas)} genomes; querying NCBI for {len(accs)} BioSamples", flush=True)
    regs = buscar_biosamples(accs)
    print(f"  {len(regs)} BioSamples retrieved", flush=True)

    for l in linhas:
        w = regs.get(l["biosample"], {})
        texto = " | ".join(w.get(c, "") for c in CAMPOS_AMB if w.get(c)) or l["isolation_source_gtdb"]
        c, ct = num(l["completeness"]), num(l["contamination"])
        l["hq"] = bool(c and ct is not None and c >= 90 and ct <= 5)
        l["mq"] = bool(c and ct is not None and c >= 50 and ct <= 10)
        l["habitat"] = classificar(texto)
        l["lat_lon"] = w.get("lat_lon", "")
        l["depth"] = w.get("depth", "")
        l["ph"] = w.get("ph", "")
        l["geo_loc_name"] = w.get("geo_loc_name", "")
        l["package"] = w.get("_package", "")
        l["texto_ambiental"] = texto

    campos = list(linhas[0].keys())
    with open(os.path.join(D_HAB, "censo_por_genoma.tsv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=campos, delimiter="\t")
        wr.writeheader()
        wr.writerows(linhas)

    n = len(linhas)
    hq = [l for l in linhas if l["hq"]]
    projs = Counter(l["bioproject"] for l in linhas if l["bioproject"])
    maior = (max(projs.values()) / n) if projs else 0
    print("\n=== MASS AND QUALITY ===")
    print(f"total genomes           {n}")
    print(f"MQ (>=50/<=10)          {sum(l['mq'] for l in linhas)}")
    print(f"HQ (>=90/<=5)           {len(hq)}")
    print(f"GTDB species (all)      {len({l['especie'] for l in linhas})}")
    print(f"GTDB species (HQ)       {len({l['especie'] for l in hq})}")
    print(f"GTDB genera             {len({l['genero'] for l in linhas})}")
    tam = [num(l['genome_size']) for l in hq if num(l['genome_size'])]
    if tam:
        m = sum(tam) / len(tam)
        dp = (sum((x - m) ** 2 for x in tam) / len(tam)) ** 0.5
        print(f"HQ size (Mb)            {m/1e6:.2f} +- {dp/1e6:.2f}")

    print("\n=== DEPOSIT INDEPENDENCE ===")
    print(f"BioProjects distintos   {len(projs)}")
    print(f"fraction in the largest {maior:.2f}   (close to 1 = a single study)")
    for p, c in projs.most_common(6):
        ex = next((l["texto_ambiental"][:55] for l in linhas if l["bioproject"] == p), "")
        print(f"  {c:>4}  {p:<14} {ex}")

    print("\n=== HABITAT ===")
    print(f"{'habitat':<22}{'n':>5}{'HQ':>5}{'esp':>5}{'proj':>6}{'coord':>7}{'pH':>5}")
    for hab, c in Counter(l["habitat"] for l in linhas).most_common():
        s = [l for l in linhas if l["habitat"] == hab]
        print(f"{hab:<22}{len(s):>5}{sum(l['hq'] for l in s):>5}"
              f"{len({l['especie'] for l in s}):>5}{len({l['bioproject'] for l in s}):>6}"
              f"{sum(1 for l in s if l['lat_lon']):>7}{sum(1 for l in s if l['ph']):>5}")

    gen = sorted({l["genero"] for l in hq})
    if gen:
        tab = defaultdict(Counter)
        for l in hq:
            tab[l["habitat"]][l["genero"]] += 1
        print("\n=== HABITAT x GENUS (HQ) ===")
        print(f"{'habitat':<22}" + "".join(f"{g[:12]:>14}" for g in gen))
        for hab in sorted(tab):
            print(f"{hab:<22}" + "".join(f"{tab[hab].get(g,0):>14}" for g in gen))

    nc = [l for l in linhas if l["habitat"] == "nao classificado"]
    if nc:
        print(f"\n=== UNCLASSIFIED ({len(nc)}) ===")
        for l in nc[:12]:
            print(f"  {l['accession']:<18} {l['texto_ambiental'][:70]}")

    print(f"\nOutput in {os.path.join(D_HAB, 'censo_por_genoma.tsv')}")
    print("\n>>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
