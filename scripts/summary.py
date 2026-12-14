#!/usr/bin/env python3
"""Recoge los resultados de results/ en tablas Markdown para el informe. Uso: python scripts/summary.py > results/resumen.md"""
import csv
import re
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

R = Path(sys.argv[1] if len(sys.argv) > 1 else "results")
PAIRS = [p.name for p in sorted(R.glob("[A-Z]-[A-Z]")) if (p / "summary.txt").exists()]


def rd(p):
    return list(csv.DictReader(open(p)))


def grab(txt, pat, g=1):
    m = re.search(pat, txt)
    return m.group(g) if m else "?"


print("## Energia de interaccion por interfaz (kcal/mol, sigma aritmetica)\n")
print("| Par | elec | vdW | solv | **Total** | res. contacto (4.5 A) | res. interfaz (5.5 A) | % E en interfaz 5.5 A | % E a 8 A | Jaccard dist/energia | rho(-dist,\\|E\\|) |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
tot = {}
for p in PAIRS:
    t = (R / p / "summary.txt").read_text()
    v = {k: float(grab(t, rf"{k}\s+(-?\d+\.\d+)")) for k in ("elec", "vdw", "solv", "TOTAL")}
    tot[p] = v["TOTAL"]
    g45 = grab(t, r"corte  4.5 A:\s+(\d+)"); gi = grab(t, r"Residuos de interfaz \(<5.5 A\): (\d+)")
    gc = grab(t, r"interfaz = -?[\d.]+ \((-?[\d.]+)%"); g8 = grab(t, r"corte  8.0 A:.*\(\s*(-?[\d.]+)%")
    gj = grab(t, r"Jaccard ([\d.]+)"); gr = grab(t, r"rho=(-?[\d.]+)")
    print(f"| {p} | {v['elec']:.1f} | {v['vdw']:.1f} | {v['solv']:.1f} | **{v['TOTAL']:.1f}** | {g45} | {gi} | {gc} | {g8} | {gj} | {gr} |")

print("\n## Simetria del tetramero (D2): pares equivalentes\n")
for a, b in (("A-B", "C-D"), ("A-C", "B-D")):
    if a in tot and b in tot:
        ra = {(r["chain"], r["resnum"]): float(r["total"]) for r in rd(R / a / "residues.csv")}
        rb = {(r["chain"], r["resnum"]): float(r["total"]) for r in rd(R / b / "residues.csv")}
        mp = {"A": "C", "B": "D", "C": "A", "D": "B"} if a == "A-B" else {"A": "B", "C": "D", "B": "A", "D": "C"}
        ks = [k for k in ra if (mp[k[0]], k[1]) in rb]
        rho = spearmanr([ra[k] for k in ks], [rb[(mp[k[0]], k[1])] for k in ks])[0]
        print(f"- {a} = {tot[a]:.1f} vs {b} = {tot[b]:.1f} kcal/mol; Spearman de E por residuo ({len(ks)} residuos): {rho:.2f}")

for p in PAIRS:
    print(f"\n## Interfaz {p}\n")
    res = [r for r in rd(R / p / "residues.csv") if r["in_interface"] == "1"]
    res.sort(key=lambda r: float(r["total"]))
    print("Residuos con energia directa mas favorable / desfavorable:\n")
    print("| Residuo | elec | vdW | solv | total |\n|---|---|---|---|---|")
    for r in res[:8] + res[-4:]:
        print(f"| {r['chain']}:{r['resname'].title()}{r['resnum']} | {float(r['elec']):.2f} | {float(r['vdw']):.2f} | {float(r['solv']):.2f} | {float(r['total']):.2f} |")
    print("\nInteracciones residuo-residuo mas favorables (elec+vdW):\n")
    print("| Par | E (kcal/mol) | tipo |\n|---|---|---|")
    for r in rd(R / p / "pairs.csv")[:12]:
        print(f"| {r['res_A']} - {r['res_B']} | {r['E_elec+vdw']} | {r['tipo']} |")
    if (R / p / "alascan.csv").exists():
        al = rd(R / p / "alascan.csv")
        d = {(r["chain"], r["resnum"]): float(r["total"]) for r in rd(R / p / "residues.csv")}
        x = [d[(r["chain"], r["resnum"])] for r in al]; y = [float(r["ddG_total"]) for r in al]
        rho = spearmanr(x, y)[0]
        top = {(r["chain"], r["resnum"]) for r in sorted(res, key=lambda r: float(r["total"]))[:15]}
        topa = {(r["chain"], r["resnum"]) for r in sorted(al, key=lambda r: -float(r["ddG_total"]))[:15]}
        print(f"\nAla-scanning ({len(al)} residuos sin Gly/Ala): Spearman(E directa, ddG_ala) = {rho:.2f}; "
              f"coincidencia del top-15: {len(top & topa)}/15\n")
        print("| Residuo | ddG_ala | elec | vdW | solv |\n|---|---|---|---|---|")
        al.sort(key=lambda r: -float(r["ddG_total"]))
        for r in al[:10]:
            print(f"| {r['chain']}:{r['resname'].title()}{r['resnum']} | {float(r['ddG_total']):.2f} | {float(r['ddG_elec']):.2f} | {float(r['ddG_vdw']):.2f} | {float(r['ddG_solv']):.2f} |")
        print("| ... | | | | |")
        for r in al[-4:]:
            print(f"| {r['chain']}:{r['resname'].title()}{r['resnum']} | {float(r['ddG_total']):.2f} | {float(r['ddG_elec']):.2f} | {float(r['ddG_vdw']):.2f} | {float(r['ddG_solv']):.2f} |")

g = R / "sigma_geometric"
if g.exists():
    print("\n## Sensibilidad a la regla de combinacion de sigma\n\n| Par | aritmetica | geometrica |\n|---|---|---|")
    for p in PAIRS:
        if (g / p / "summary.txt").exists():
            tg = float(grab((g / p / "summary.txt").read_text(), r"TOTAL\s+(-?\d+\.\d+)"))
            print(f"| {p} | {tot[p]:.1f} | {tg:.1f} |")

v = R / "variants" / "variants.csv"
if v.exists():
    rows = rd(v)
    cols = [c for c in rows[0] if c.startswith("ddtotal")]
    print("\n## Variantes de UniProt (P30613) en la interfaz: ddG = dG(mutante) - dG(wt), kcal/mol\n")
    print("| Variante | " + " | ".join(c.replace("ddtotal_", "ddG ") for c in cols) + " | Descripcion UniProt |")
    print("|---|" + "---|" * len(cols) + "---|")
    rows.sort(key=lambda r: -max([float(r[c]) for c in cols if r.get(c)] or [-1e9]))
    for r in rows:
        print(f"| {r['variant']} | " + " | ".join(f"{float(r[c]):.1f}" if r.get(c) else "" for c in cols) + f" | {r['description'][:70]} |")
