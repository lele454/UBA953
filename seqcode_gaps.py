#!/usr/bin/env python3
"""
Fills the gaps the SeqCode batch form leaves open for the type genomes:

  1. GC CONTENT   computed straight from the local .fna, no network. Exact.
  2. SRA          EXPERIMENT accessions (SRX/ERX/DRX), which is what the
                  SeqCode registry accepts in the source field -- not the run
                  (SRR). The script converts run to experiment where needed.
                  These are the raw reads, which SeqCode requires as the
                  "source material" of a type genome (Rule 26.2 and
                  Appendix I). A BioSample is not enough: the registry asks
                  for the raw data.
  3. COVERAGE     (sequencing depth) queried at NCBI, which is where it
                  exists: first the Coverage field of the assembly esummary,
                  then the BioSample attributes, where many MAG deposits keep
                  coverage under assorted names.

For a metagenome MAG the coverage often was simply never deposited. Where that
is the case the script says so instead of inventing one: in the form, leave the
cell empty or declare it as not available.

The NCBI contact comes from the environment, never from the source:
    export NCBI_EMAIL=you@example.org    # recommended by NCBI
    export NCBI_API_KEY=...              # optional, raises the rate limit

Usage:  python3 scripts/seqcode_gaps.py
"""
VERSAO = "2026-12-22g-en"

import os, re, sys, glob, csv, json, time, argparse, textwrap
import urllib.request, urllib.parse, urllib.error
import xml.etree.ElementTree as ET

PROJ_PADRAO = os.path.expanduser("~/uba953")
OUT_PADRAO = os.path.join(PROJ_PADRAO, "20_figuras", "seqcode_gaps.tsv")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# type genomes and the name each one typifies
TIPOS = [
    ("GCA_018713755.1", "Spyradosoma merdigallinarum"),
    ("GCA_031269335.1", "Rhamnosisoma termitis"),
    ("GCA_945957395.1", "Sialidosoma piscium"),
    ("GCA_947479865.1", "Iasonosoma lacustre"),
    ("GCA_030831965.1", "Tiphysoma aestuarii"),
]
# BioSample attribute names that commonly hold coverage
CHAVES_COB = ("coverage", "estimated coverage", "sequencing coverage", "depth",
              "sequencing depth", "read depth", "fold coverage", "genome coverage",
              "assembly coverage", "mean coverage")

PAUSA = 0.12 if os.environ.get("NCBI_API_KEY") else 0.4
DESPEJO = None   # folder to keep the BioSample XMLs in, for inspection


def params(extra):
    p = dict(extra)
    p["tool"] = "uba953_seqcode"
    em = os.environ.get("NCBI_EMAIL", "").strip()
    ch = os.environ.get("NCBI_API_KEY", "").strip()
    if em:
        p["email"] = em
    if ch:
        p["api_key"] = ch
    return p


def pede(caminho, extra, tentativas=3):
    url = f"{EUTILS}/{caminho}?" + urllib.parse.urlencode(params(extra))
    for n in range(tentativas):
        try:
            time.sleep(PAUSA)
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503) and n < tentativas - 1:
                time.sleep(2 ** n)
                continue
            print(f"    [HTTP {e.code}] {caminho}", file=sys.stderr)
            return None
        except Exception as e:
            if n < tentativas - 1:
                time.sleep(2 ** n)
                continue
            print(f"    [{type(e).__name__}] {caminho}: {e}", file=sys.stderr)
            return None
    return None


# ------------------------------------------------------------------ 1. GC
def acha_fna(proj, acc):
    for cam in glob.glob(os.path.join(proj, "**", f"{acc}.fna"), recursive=True):
        return cam
    for cam in glob.glob(os.path.join(proj, "**", f"*{acc}*.fna"), recursive=True):
        return cam
    return None


def gc_do_fna(cam):
    """G+C over the ACGT bases, ignoring N and ambiguities. Returns (gc, n_bases, n_amb)."""
    g = c = a = t = amb = 0
    with open(cam) as fh:
        for ln in fh:
            if ln.startswith(">"):
                continue
            s = ln.strip().upper()
            g += s.count("G"); c += s.count("C")
            a += s.count("A"); t += s.count("T")
            amb += len(s) - s.count("G") - s.count("C") - s.count("A") - s.count("T")
    tot = g + c + a + t
    return (100.0 * (g + c) / tot if tot else None), tot, amb


# ----------------------------------------------------- 2. coverage from NCBI
def uid_assembly(acc):
    b = pede("esearch.fcgi", {"db": "assembly", "term": f"{acc}[Assembly Accession]",
                              "retmode": "json"})
    if not b:
        return None
    try:
        ids = json.loads(b)["esearchresult"]["idlist"]
        return ids[0] if ids else None
    except Exception:
        return None


def cobertura_assembly(uid):
    b = pede("esummary.fcgi", {"db": "assembly", "id": uid})
    if not b:
        return None, None
    try:
        root = ET.fromstring(b)
    except ET.ParseError:
        return None, None
    cov = tec = None
    for el in root.iter():
        tag = (el.tag or "").lower()
        if tag == "coverage" and el.text and el.text.strip() not in ("", "0"):
            cov = el.text.strip()
        if tag in ("sequencingtech", "sequencing_tech") and el.text:
            tec = el.text.strip()
    return cov, tec


def cobertura_biosample(bs):
    b = pede("esearch.fcgi", {"db": "biosample", "term": f"{bs}[Accession]", "retmode": "json"})
    if not b:
        return None
    try:
        ids = json.loads(b)["esearchresult"]["idlist"]
    except Exception:
        return None
    if not ids:
        return None
    b = pede("efetch.fcgi", {"db": "biosample", "id": ids[0], "rettype": "xml"})
    if not b:
        return None
    try:
        root = ET.fromstring(b)
    except ET.ParseError:
        return None
    for at in root.iter("Attribute"):
        nome = (at.get("attribute_name") or at.get("harmonized_name") or "").lower()
        if any(k == nome or k in nome for k in CHAVES_COB):
            v = (at.text or "").strip()
            if v and v.lower() not in ("na", "n/a", "missing", "not applicable", "unknown", "not collected"):
                return f"{at.get('attribute_name') or nome} = {v}"
    return None


def elink(dbfrom, db, uid):
    b = pede("elink.fcgi", {"dbfrom": dbfrom, "db": db, "id": uid, "retmode": "json"})
    if not b:
        return []
    try:
        ls = json.loads(b)["linksets"][0].get("linksetdbs", [])
    except Exception:
        return []
    out = []
    for s_ in ls:
        out += s_.get("links", [])
    return out


def runs_de_uids_sra(uids):
    if not uids:
        return []
    b = pede("esummary.fcgi", {"db": "sra", "id": ",".join(str(u) for u in uids[:60])})
    if not b:
        return []
    try:
        root = ET.fromstring(b)
    except ET.ParseError:
        return []
    runs = []
    brutos = [el.text or "" for el in root.iter()] + \
             [v or "" for el in root.iter() for v in el.attrib.values()]
    for t in brutos:
        for m in re.finditer(r'\b([SED]RR\d{5,})\b', t):
            if m.group(1) not in runs:
                runs.append(m.group(1))
    return runs


def biosample_uid(bs):
    b = pede("esearch.fcgi", {"db": "biosample", "term": f"{bs}[Accession]", "retmode": "json"})
    if not b:
        return None
    try:
        ids = json.loads(b)["esearchresult"]["idlist"]
        return ids[0] if ids else None
    except Exception:
        return None


def biosample_xml(uid):
    b = pede("efetch.fcgi", {"db": "biosample", "id": uid, "rettype": "xml"})
    if not b:
        return None
    try:
        return ET.fromstring(b)
    except ET.ParseError:
        return None


def varre_com_contexto(root):
    """Finds SRR/ERR/DRR and SAM..., reporting the element or attribute they came from.
    Context is what separates a declared 'derived from' from a loose mention."""
    achados = []
    for el in root.iter():
        onde = el.tag
        if el.get("attribute_name"):
            onde = f"Attribute[{el.get('attribute_name')}]"
        elif el.get("target"):
            onde = f"{el.tag}[target={el.get('target')}]"
        alvos = [(el.text or "", onde)]
        for k, v in el.attrib.items():
            alvos.append((v or "", f"{onde}@{k}"))
        for txt, ctx in alvos:
            for m in re.finditer(r'\b([SED]R[RX]\d{5,}|SAM[END]A?\d+)\b', txt):
                achados.append((m.group(1), ctx, txt.strip()))
    return achados


def origem_do_mag(acc, bs, uid_asm):
    """For a MAG the source material is the metagenome, not the bin itself.
    Tries, in order: elink from assembly to SRA; 'derived from' in the MAG's
    BioSample; elink from BioSample; and finally the BioProject's runs.
    Returns (kind, value, how)."""
    if uid_asm:
        runs = runs_de_uids_sra(elink("assembly", "sra", uid_asm))
        if runs:
            return "sra", runs, "elink assembly->sra"
    uid_bs = biosample_uid(bs) if bs else None
    if uid_bs:
        root = biosample_xml(uid_bs)
        if root is not None:
            if DESPEJO:
                cam = os.path.join(DESPEJO, f"{acc}_biosample.xml")
                with open(cam, "wb") as fh:
                    fh.write(ET.tostring(root, encoding="utf-8"))
            ach = [(v, ctx, tx) for v, ctx, tx in varre_com_contexto(root) if v != bs]
            # only counts as a source if the context DECLARES the relationship
            for v, ctx, tx in ach:
                if re.search(r'deriv|source|deriva', ctx + " " + tx, re.I):
                    # one phrase may declare several sources (co-assembly):
                    # returns every one of the same type as the first found
                    tipo = "sra" if v[1:2] == "R" and v[2:3] in "RX" else "biosample"
                    padrao = r'[SED]R[RX]\d{5,}' if tipo == "sra" else r'SAM[END]A?\d+'
                    todas = []
                    for m in re.finditer(padrao, tx):
                        if m.group(0) != bs and m.group(0) not in todas:
                            todas.append(m.group(0))
                    return tipo, todas or [v], f"declared in {ctx}: \u201c{tx}\u201d"
            if ach:
                lista = "; ".join(f"{v} in {ctx}" for v, ctx, _ in ach[:5])
                return None, [], f"MENTIONS WITH NO SOURCE CONTEXT ({lista}) - check in the registry"
        runs = runs_de_uids_sra(elink("biosample", "sra", uid_bs))
        if runs:
            return "sra", runs, "elink biosample->sra"
    return None, [], None


def srx_de_srr(run):
    """SeqCode accepts the experiment (SRX/ERX/DRX), not the run (SRR)."""
    if re.match(r'[SED]RX\d', run):
        return run
    b = pede("esearch.fcgi", {"db": "sra", "term": f"{run}[Accession]", "retmode": "json"})
    if not b:
        return None
    try:
        ids = json.loads(b)["esearchresult"]["idlist"]
    except Exception:
        return None
    if not ids:
        return None
    b = pede("esummary.fcgi", {"db": "sra", "id": ids[0]})
    if not b:
        return None
    try:
        root = ET.fromstring(b)
    except ET.ParseError:
        return None
    alvos = [el.text or "" for el in root.iter()]
    alvos += [v or "" for el in root.iter() for v in el.attrib.values()]
    for t in alvos:
        m = re.search(r'\b([SED]RX\d{5,})\b', t)
        if m:
            return m.group(1)
    return None


def ena_xml(acc):
    url = f"https://www.ebi.ac.uk/ena/browser/api/xml/{urllib.parse.quote(acc)}"
    try:
        time.sleep(0.3)
        with urllib.request.urlopen(url, timeout=60) as r:
            return ET.fromstring(r.read())
    except Exception as e:
        print(f"    [ENA {type(e).__name__}] {acc}", file=sys.stderr)
        return None


def origem_pela_montagem_ena(gca):
    """ENA indexes the assembly under the GCA accession itself, and the assembly
    record usually declares SAMPLE_REF and RUN_REF -- which the 'sample'
    record does not carry."""
    root = ena_xml(gca)
    if root is None:
        return None, [], None
    for tag, tipo in (("RUN_REF", "sra"), ("SAMPLE_REF", "biosample")):
        vals = []
        for el in root.iter(tag):
            for k in ("accession", "refname"):
                v = el.get(k)
                if v and re.match(r'([SED]R[RX]\d{5,}|SAM[END]A?\d+)$', v) and v not in vals:
                    vals.append(v)
        if vals:
            return tipo, vals, f"ENA, assembly {gca}, element {tag}"
    return None, [], None


def origem_no_ena(bs):
    """For ENA samples (SAMEA...), NCBI often does not carry the 'derived from';
    ENA's own record may."""
    url = f"https://www.ebi.ac.uk/ena/browser/api/xml/{urllib.parse.quote(bs)}"
    try:
        time.sleep(0.3)
        with urllib.request.urlopen(url, timeout=60) as r:
            root = ET.fromstring(r.read())
    except Exception as e:
        print(f"    [ENA {type(e).__name__}] {bs}", file=sys.stderr)
        return None, [], None
    for v, ctx, tx in varre_com_contexto(root):
        if v != bs and re.search(r'deriv|source', ctx + " " + tx, re.I):
            tipo = "sra" if v[1:3] == "RR" else "biosample"
            padrao = r'[SED]R[RX]\d{5,}' if tipo == "sra" else r'SAM[END]A?\d+'
            todas = [m.group(0) for m in re.finditer(padrao, tx) if m.group(0) != bs]
            return tipo, todas or [v], f"ENA, declared in {ctx}: \u201c{tx[:200]}\u201d"
    return None, [], None


def runs_do_bioproject(bp):
    b = pede("esearch.fcgi", {"db": "sra", "term": f"{bp}[BioProject]",
                              "retmode": "json", "retmax": "200"})
    if not b:
        return []
    try:
        ids = json.loads(b)["esearchresult"]["idlist"]
    except Exception:
        return []
    return runs_de_uids_sra(ids)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proj", default=PROJ_PADRAO)
    ap.add_argument("--out", default=OUT_PADRAO)
    ap.add_argument("--sem-rede", action="store_true", help="GC only, without querying NCBI")
    ap.add_argument("--guardar-xml", action="store_true",
                    help="keep the BioSample XMLs next to the output, for inspection")
    a = ap.parse_args()
    proj = os.path.expanduser(a.proj)
    out = os.path.expanduser(a.out)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    global DESPEJO
    if a.guardar_xml:
        DESPEJO = os.path.join(os.path.dirname(out), "seqcode_biosamples")
        os.makedirs(DESPEJO, exist_ok=True)
    print(f"seqcode_gaps {VERSAO}\n  project: {proj}")
    if not a.sem_rede and not os.environ.get("NCBI_EMAIL"):
        print("  (NCBI_EMAIL not set; NCBI asks for a contact on its queries)")
    print()

    linhas = []
    for acc, nome in TIPOS:
        print(f"{nome}  ({acc})")
        cam = acha_fna(proj, acc)
        if cam:
            gc, nb, amb = gc_do_fna(cam)
            print(f"   GC         : {gc:.2f}%   ({nb:,} ACGT bases"
                  + (f", {amb:,} ambiguous ignored" if amb else "") + ")")
        else:
            gc, nb, amb = None, None, None
            print(f"   GC         : could not find {acc}.fna under {proj}")
        cov = tec = origem = None
        bs = bp = None
        tipo_o, vals, como = None, [], None
        for cen in glob.glob(os.path.join(proj, "**", "censo_por_genoma.tsv"), recursive=True)[:1]:
            with open(cen, newline="", encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if re.sub(r"^(GB|RS)_", "", r["accession"]) == acc:
                        bs = r.get("biosample"); bp = r.get("bioproject"); break
        if not a.sem_rede:
            uid = uid_assembly(acc)
            if uid:
                cov, tec = cobertura_assembly(uid)
                if cov:
                    origem = "assembly esummary (Coverage field)"
            if not cov:
                if bs:
                    achado = cobertura_biosample(bs)
                    if achado:
                        cov, origem = achado, f"BioSample {bs}"
            tipo_o, vals, como = origem_do_mag(acc, bs, uid)
            if tipo_o == "sra" and vals:
                conv, perdidas = [], []
                for r_ in vals:
                    x = srx_de_srr(r_)
                    (conv if x else perdidas).append(x or r_)
                if conv:
                    vals = conv
                    como = (como or "") + "  [run converted to experiment]"
                if perdidas:
                    como = (como or "") + f"  [no experiment for: {', '.join(perdidas)}]"
            if not vals:
                t3, v3, c3 = origem_pela_montagem_ena(acc)
                if v3:
                    tipo_o, vals, como = t3, v3, c3
            if not vals and bs and bs.startswith("SAMEA"):
                t2, v2, c2 = origem_no_ena(bs)
                if v2:
                    tipo_o, vals, como = t2, v2, c2
            if not vals and bp:
                rr = runs_do_bioproject(bp)
                if rr:
                    tipo_o, vals, como = "sra", rr, f"BioProject runs {bp} (the whole study)"
            if not vals and como:
                print(f"   source     : not confirmed")
                print(f"                {como}")
            elif vals:
                most = ", ".join(vals[:4]) + (f" (+{len(vals)-4})" if len(vals) > 4 else "")
                print(f"   source     : {tipo_o} = {most}")
                for parte in textwrap.wrap(como, 90, initial_indent="                ",
                                           subsequent_indent="                "):
                    print(parte)
            else:
                print(f"   source     : not located")
            print(f"   coverage   : {cov if cov else 'not deposited'}"
                  + (f"   [{origem}]" if origem else ""))
            if tec:
                print(f"   technology : {tec}")
        linhas.append({"nome": nome, "accession": acc, "biosample": bs or "",
                       "bioproject": bp or "",
                       "origem_tipo": tipo_o or "", "origem_valor": ";".join(vals),
                       "origem_como": como or "",
                       "gc_pct": f"{gc:.2f}" if gc is not None else "",
                       "bases_acgt": nb or "", "ambiguas": amb or "",
                       "cobertura": cov or "", "origem_cobertura": origem or "",
                       "tecnologia": tec or "", "arquivo_fna": cam or ""})
        print()

    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0]), delimiter="\t")
        w.writeheader(); w.writerows(linhas)
    print(f"  written: {out}")
    semsra = [l["nome"] for l in linhas if not l.get("origem_valor")]
    if semsra and not a.sem_rede:
        print(f"\n  no SRA run located: {len(semsra)} of {len(linhas)}")
        print("  Without the raw data in INSDC, SeqCode reports 'Missing source data'.")
    semcob = [l["nome"] for l in linhas if not l["cobertura"]]
    if semcob and not a.sem_rede:
        print(f"\n  no coverage deposited: {len(semcob)} of {len(linhas)}")
        print("  In the SeqCode form, leave the cell empty or declare it as not")
        print("  available; for a metagenome MAG this is common and expected.")


if __name__ == "__main__":
    main()
