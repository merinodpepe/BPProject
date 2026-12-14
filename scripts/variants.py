#!/usr/bin/env python3
"""Paso 5: variantes naturales de PKLR (UniProt P30613) en la interfaz y su efecto en dG(A-B).

1. Descarga las anotaciones 'Natural variant' de UniProt (numeracion = la del PDB 2VGB, DBREF 47-574).
2. Se queda con las que caen en la interfaz (corte --cutoff) de algun par de cadenas.
3. Por variante: sustituye el residuo en TODAS las cadenas (homotetramero) con PyMOL (rotamero de menor
   'strain' del asistente de mutagenesis), re-parametriza con pdb2gmx y recalcula dG de cada interfaz.
   ddG_variante = dG(mutante) - dG(wt); >0 = interfaz menos estable.
Uso: python scripts/variants.py results/prep -o results/variants --pairs A-B A-C
"""
import argparse
import csv
import json
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pkenergy as pk
from prepare_structure import build_params

AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS",
       "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
       "Y": "TYR", "V": "VAL"}


def fetch_variants(acc, cache):
    if not cache.exists():
        cache.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(f"https://rest.uniprot.org/uniprotkb/{acc}.json", cache)
    d = json.load(open(cache))
    out = []
    for f in d["features"]:
        if f["type"] != "Natural variant" or "alternativeSequence" not in f:
            continue
        alt = f["alternativeSequence"]
        if len(alt.get("alternativeSequences", [])) != 1 or len(alt["originalSequence"]) != 1:
            continue  # solo sustituciones puntuales
        new = alt["alternativeSequences"][0]
        if len(new) != 1 or new not in AA3:
            continue
        out.append(dict(pos=f["location"]["start"]["value"], wt=alt["originalSequence"], mut=new,
                        desc=f.get("description", ""), vid=f.get("featureId", "")))
    return out


def mutate(clean_pdb, out_pdb, chains, resnum, new3):
    """Sustituye la cadena lateral en todas las `chains` con el asistente de mutagenesis de PyMOL."""
    from pymol import cmd
    cmd.reset(); cmd.delete("all")
    cmd.load(str(clean_pdb), "m")
    for ch in chains:
        cmd.wizard("mutagenesis"); cmd.refresh_wizard()
        w = cmd.get_wizard()
        w.set_mode(new3); w.do_select(f"/m//{ch}/{resnum}/")
        sc = list(w.bump_scores)
        if sc:
            w.do_state(sc.index(min(sc)) + 1)
        w.apply(); cmd.set_wizard()
    cmd.save(str(out_pdb), "m")
    cmd.delete("all")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("prepdir", type=Path, help="carpeta de prepare_structure.py (con *_clean.pdb y *_amberff.*)")
    ap.add_argument("--name", default="2vgb")
    ap.add_argument("--uniprot", default="P30613")
    ap.add_argument("--cutoff", type=float, default=5.5)
    ap.add_argument("--pairs", nargs="+", default=["A-B", "A-C"], help="pares a evaluar (los simetricos se asumen iguales)")
    ap.add_argument("--sigma-rule", default="arithmetic")
    ap.add_argument("--gmx", default="gmx")
    ap.add_argument("--max", type=int, default=0, help="limitar numero de variantes (0 = todas)")
    ap.add_argument("-o", "--outdir", type=Path, default=Path("results/variants"))
    a = ap.parse_args()

    wt = pk.System(str(a.prepdir / f"{a.name}_amberff.pdbqt"), str(a.prepdir / f"{a.name}_amberff.vdwprm"))
    pairs = [tuple(p.split("-")) for p in a.pairs]
    iface = {p: set(map(lambda k: k[1], sum(pk.interface_residues(wt, *p, a.cutoff), []))) for p in pairs}
    base = {p: pk.interaction(wt, *p, a.sigma_rule)["totals"] for p in pairs}
    for p in pairs:
        print(f"dG wt {p[0]}-{p[1]} = {base[p]['total']:.2f}")
    seq = {int(r.id[1]): r.get_resname() for r in wt.model["A"]}
    vs = [v for v in fetch_variants(a.uniprot, a.outdir / "uniprot.json")
          if any(v["pos"] in iface[p] for p in pairs)]
    bad = [v for v in vs if seq.get(v["pos"]) != AA3[v["wt"]]]
    for v in bad:
        print("AVISO: residuo PDB no coincide con UniProt:", v)
    vs = [v for v in vs if v not in bad]
    if a.max:
        vs = vs[:a.max]
    print(f"{len(vs)} variantes puntuales de UniProt en la interfaz")
    a.outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for v in vs:
        tag = f"{v['wt']}{v['pos']}{v['mut']}"
        d = a.outdir / tag
        d.mkdir(exist_ok=True)
        mutate(a.prepdir / f"{a.name}_clean.pdb", d / "mut_clean.pdb", wt.chains(), v["pos"], AA3[v["mut"]])
        build_params(d / "mut_clean.pdb", d, "mut", gmx=a.gmx)
        m = pk.System(str(d / "mut_amberff.pdbqt"), str(d / "mut_amberff.vdwprm"))
        row = dict(variant=tag, uniprot_id=v["vid"], description=v["desc"])
        for p in pairs:
            if v["pos"] not in iface[p]:
                continue
            t = pk.interaction(m, *p, a.sigma_rule)["totals"]
            for k in ("elec", "vdw", "solv", "total"):
                row[f"dd{k}_{p[0]}{p[1]}"] = t[k] - base[p][k]
        rows.append(row)
        print(tag, {k: round(float(x), 2) for k, x in row.items() if k.startswith("ddtotal")}, "|", v["desc"][:60])
        for f in d.glob("*"):  # ahorrar disco: solo se conserva el resumen
            if f.suffix in (".gro", ".top", ".itp", ".txt", ".mdp"):
                f.unlink()
    cols = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("variant", "uniprot_id", "description"), k))
    with open(a.outdir / "variants.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for r in rows:
            w.writerow({k: (f"{x:.3f}" if isinstance(x, float) else x) for k, x in r.items()})


if __name__ == "__main__":
    main()
