#!/usr/bin/env python3
"""Paso 4: figuras PyMOL de una interfaz: residuos mas relevantes (Ala-scanning) como sticks y las
interacciones residuo-residuo mas favorables (pairs.csv) como lineas discontinuas.

Uso: python scripts/figures.py --pair A B [--top 12] [--ray]   (usa results/<par>/alascan.csv y pairs.csv)
"""
import argparse
import csv
import re
from pathlib import Path

from pymol import cmd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--pair", nargs=2, default=["A", "B"])
    ap.add_argument("--pdb", default="results/prep/2vgb_clean.pdb")
    ap.add_argument("--resdir", default="results")
    ap.add_argument("--top", type=int, default=8, help="n residuos con mayor ddG_ala por cadena")
    ap.add_argument("--npairs", type=int, default=8, help="n interacciones residuo-residuo a dibujar")
    ap.add_argument("--ray", action="store_true", help="ray tracing (lento, mejor calidad)")
    a = ap.parse_args()
    ca, cb = a.pair
    d = Path(a.resdir) / f"{ca}-{cb}"
    cmd.load(a.pdb, "pk")
    cmd.hide("everything"); cmd.bg_color("white")
    cmd.select("pair", f"pk and chain {ca}+{cb}"); cmd.hide("everything", f"pk and not pair")
    cmd.show("cartoon", "pair")
    cmd.color("palegreen", f"chain {ca}"); cmd.color("lightblue", f"chain {cb}")
    rows = sorted(csv.DictReader(open(d / "alascan.csv")), key=lambda r: -float(r["ddG_total"]))
    for ch, col in ((ca, "forest"), (cb, "marine")):
        top = [r for r in rows if r["chain"] == ch][:a.top]
        sel = "pk and chain %s and resi %s" % (ch, "+".join(r["resnum"] for r in top))
        cmd.show("sticks", sel); cmd.color(col, sel + " and elem C")
        cmd.util.cnc(sel)
        cmd.label(sel + " and name CA", "'%s%s' % (resn, resi)")
    cmd.set("label_size", 18); cmd.set("label_color", "black"); cmd.set("label_font_id", 7)
    cmd.set("cartoon_transparency", 0.55); cmd.set("stick_radius", 0.18); cmd.set("dash_gap", 0.25); cmd.set("dash_radius", 0.07)
    for i, r in enumerate(list(csv.DictReader(open(d / "pairs.csv")))[:a.npairs]):
        ra, rb = (re.match(r"(\w):(\D+)(\d+)", r[k]).groups() for k in ("res_A", "res_B"))
        sa, sb = f"pk and chain {ra[0]} and resi {ra[2]}", f"pk and chain {rb[0]} and resi {rb[2]}"
        cmd.show("sticks", sa + " or " + sb)
        cmd.distance(f"int{i}", sa + " and elem N+O", sb + " and elem N+O", cutoff=4.0)
        cmd.color("red" if "salt" in r["tipo"] else "orange" if "H-bond" in r["tipo"] else "gray50", f"int{i}")
    cmd.hide("labels", "int*")
    cmd.orient("pair"); cmd.zoom("rep sticks", 6)
    out = d / f"interfaz_{ca}-{cb}.png"
    cmd.png(str(out), width=1600, height=1200, dpi=200, ray=int(a.ray))
    cmd.save(str(d / f"interfaz_{ca}-{cb}.pse"))
    print("Figura:", out)


if __name__ == "__main__":
    main()
