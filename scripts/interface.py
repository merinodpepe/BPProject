#!/usr/bin/env python3
"""Paso 1: interfaz por distancia. Lista de residuos por cadena para cada par de cadenas.

Uso: python scripts/interface.py results/prep/2vgb_amberff.pdbqt --cutoff 5.5 [--pair A B]
Criterio: residuo con algun atomo pesado a < cutoff de algun atomo pesado de la otra cadena.
"""
import argparse
import csv
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pkenergy as pk


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("pdbqt")
    ap.add_argument("--vdw", help="fichero vdwprm (por defecto el hermano del pdbqt)")
    ap.add_argument("--cutoff", type=float, default=5.5, help="corte final (A) [5.5 = contacto 4.5 + 1.0]")
    ap.add_argument("--contact", type=float, default=4.5, help="distancia de contacto estricta (A)")
    ap.add_argument("--pair", nargs=2, metavar=("A", "B"), help="solo este par; por defecto todos con contactos")
    ap.add_argument("-o", "--outdir", default="results/interface")
    a = ap.parse_args()

    vdw = a.vdw or str(Path(a.pdbqt).with_suffix(".vdwprm"))
    s = pk.System(a.pdbqt, vdw)
    pairs = [tuple(a.pair)] if a.pair else list(itertools.combinations(s.chains(), 2))
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    print(f"{'par':<5}{'contacto<%.1f'%a.contact:>14}{'interfaz<%.1f'%a.cutoff:>15}")
    for ca, cb in pairs:
        ra0, rb0 = pk.interface_residues(s, ca, cb, a.contact)
        if not (ra0 or rb0):
            print(f"{ca}-{cb:<3}{'0':>14}{'0':>15}   (sin interfaz)")
            continue
        ra, rb = pk.interface_residues(s, ca, cb, a.cutoff)
        print(f"{ca}-{cb:<3}{len(ra0)+len(rb0):>14}{len(ra)+len(rb):>15}")
        md = pk.mindist_residues(s, ca, cb)
        with open(out / f"interface_{ca}-{cb}.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow(["chain", "resnum", "resname", "min_dist_A"])
            for k in ra + rb:
                w.writerow([*k, f"{md[k]:.2f}"])
        for ch, rs in ((ca, ra), (cb, rb)):
            print(f"  cadena {ch} ({len(rs)}): " + " ".join(f"{n}{r.title()}" for _, n, r in rs))


if __name__ == "__main__":
    main()
