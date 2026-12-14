#!/usr/bin/env python3
"""Paso 3: Ala-scanning in silico de los residuos de interfaz de un par de cadenas.

Como la cadena lateral de Ala esta contenida en las demas (salvo Gly), no se construye la mutacion:
se eliminan los atomos mas alla de CB. ddG_ala = dG(mutante) - dG(wt); >0 = el residuo estabilizaba.
elec y vdw se obtienen restando las contribuciones atomicas (son aditivas por pares); la solvatacion
se recalcula con NACCESS (complejo y cadena libre mutados). Gly se omite (no hay cadena lateral).

Uso: python scripts/alascan.py results/prep/2vgb_amberff.pdbqt --pair A B -o results/A-B -j 8
"""
import argparse
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pkenergy as pk

G = {}  # estado compartido con los procesos hijos (fork)


def mutant(key):
    ch, num, name = key
    s, ca, cb, base = G["s"], G["ca"], G["cb"], G["base"]
    rem = pk.sidechain_atoms(s, ch, num)
    if not rem:
        return key, None
    rem = set(rem)
    ia, ib = base["ia"], base["ib"]
    own, other = (ia, ib) if ch == ca else (ib, ia)
    ea, va = (base["elec_a"], base["vdw_a"]) if ch == ca else (base["elec_b"], base["vdw_b"])
    k = np.array([i in rem for i in own])
    d_elec, d_vdw = -ea[k].sum(), -va[k].sum()
    # solvatacion del mutante: complejo sin los atomos y cadena libre sin los atomos
    keep_c = np.array([i for i in np.concatenate([ia, ib]) if i not in rem])
    a_c = pk.asa(s, keep_c)
    keep_own = np.array([i for i in own if i not in rem])
    a_own = pk.asa(s, keep_own)
    pos = {i: n for n, i in enumerate(keep_c)}
    solv_mut = sum(s.fsrf[i] * (a_c[pos[i]] - a_own[n]) for n, i in enumerate(keep_own)) + \
        sum(s.fsrf[i] * (a_c[pos[i]] - G["free"][other_chain(ch, ca, cb)][m]) for m, i in enumerate(other))
    d_solv = solv_mut - base["totals"]["solv"]
    return key, dict(elec=d_elec, vdw=d_vdw, solv=d_solv, total=d_elec + d_vdw + d_solv, natoms=len(rem))


def other_chain(ch, ca, cb):
    return cb if ch == ca else ca


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("pdbqt")
    ap.add_argument("--vdw")
    ap.add_argument("--pair", nargs=2, required=True, metavar=("A", "B"))
    ap.add_argument("--cutoff", type=float, default=5.5)
    ap.add_argument("--sigma-rule", choices=["arithmetic", "geometric"], default="arithmetic")
    ap.add_argument("-o", "--outdir", type=Path)
    ap.add_argument("-j", "--jobs", type=int, default=4)
    a = ap.parse_args()
    ca, cb = a.pair
    outdir = a.outdir or Path(f"results/{ca}-{cb}")
    s = pk.System(a.pdbqt, a.vdw or str(Path(a.pdbqt).with_suffix(".vdwprm")))
    base = pk.interaction(s, ca, cb, a.sigma_rule)
    ra, rb = pk.interface_residues(s, ca, cb, a.cutoff)
    # ASA libre de cada cadena (referencia para el mutante de la otra cadena)
    G.update(s=s, ca=ca, cb=cb, base=base,
             free={ca: pk.asa(s, base["ia"]), cb: pk.asa(s, base["ib"])})
    print(f"dG(wt) {ca}-{cb} = {base['totals']['total']:.2f} kcal/mol; {len(ra)+len(rb)} residuos de interfaz")
    with Pool(a.jobs) as p:
        out = p.map(mutant, ra + rb)
    rows = [(k, v) for k, v in out if v]
    rows.sort(key=lambda kv: -kv[1]["total"])
    outdir.mkdir(parents=True, exist_ok=True)
    with open(outdir / "alascan.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["chain", "resnum", "resname", "ddG_total", "ddG_elec", "ddG_vdw", "ddG_solv", "atoms_removed"])
        for (c, n, r), v in rows:
            w.writerow([c, n, r, *(f"{v[x]:.3f}" for x in ("total", "elec", "vdw", "solv")), v["natoms"]])
    print(f"{'residuo':<10}{'ddG':>8}{'elec':>8}{'vdw':>8}{'solv':>8}")
    for (c, n, r), v in rows[:15]:
        print(f"{c}:{r}{n:<6}{v['total']:8.2f}{v['elec']:8.2f}{v['vdw']:8.2f}{v['solv']:8.2f}")
    print("  ...\n  Ala mejora la interaccion (ddG<0; suele indicar clash o penalizacion de solvatacion):")
    for (c, n, r), v in rows[-5:]:
        print(f"{c}:{r}{n:<6}{v['total']:8.2f}{v['elec']:8.2f}{v['vdw']:8.2f}{v['solv']:8.2f}")
    # comparacion con energia directa (Q4)
    try:
        import csv as _c
        from scipy.stats import spearmanr
        direct = {(r["chain"], int(r["resnum"])): float(r["total"]) for r in _c.DictReader(open(outdir / "residues.csv"))}
        x = [direct[(c, n)] for (c, n, r), v in rows]; y = [v["total"] for _, v in rows]
        rho, p = spearmanr(x, y)
        print(f"Spearman(E_res directa, ddG_ala) = {rho:.2f} (p={p:.1e}, n={len(x)})")
        plot(rows, direct, outdir, ca, cb)
    except FileNotFoundError:
        print("(ejecuta antes interaction_energy.py para comparar con la energia directa)")


def plot(rows, direct, outdir, ca, cb):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rr = sorted(rows, key=lambda kv: (kv[0][0], kv[0][1]))
    fig, ax = plt.subplots(figsize=(max(10, .2 * len(rr)), 4.5))
    v = np.array([x["total"] for _, x in rr])
    ax.bar(range(len(rr)), v, color=["#d62728" if abs(z) > 2 else "#999999" for z in v])
    ax.set_xticks(range(len(rr))); ax.set_xticklabels([f"{k[0]}:{k[2].title()}{k[1]}" for k, _ in rr], rotation=90, fontsize=6)
    ax.set_ylabel("ddG Ala-scanning (kcal/mol)"); ax.set_title(f"Ala-scanning {ca}-{cb} (rojo: |ddG|>2)"); ax.axhline(0, c="k", lw=.5)
    fig.tight_layout(); fig.savefig(outdir / "alascan.png", dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(4.5, 4.5))
    ax.scatter([direct[(k[0], k[1])] for k, _ in rr], v, s=12); ax.set_xlabel("E directa del residuo (kcal/mol)")
    ax.set_ylabel("ddG Ala-scanning"); ax.axhline(0, c="gray", lw=.5); ax.axvline(0, c="gray", lw=.5)
    fig.tight_layout(); fig.savefig(outdir / "alascan_vs_directa.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
