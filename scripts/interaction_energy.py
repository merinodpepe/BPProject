#!/usr/bin/env python3
"""Paso 2: energia de interaccion entre dos cadenas, descompuesta por residuo.

Uso: python scripts/interaction_energy.py results/prep/2vgb_amberff.pdbqt --pair A B -o results/A-B
Salidas: residues.csv (todos los residuos de ambas cadenas), pairs.csv (interacciones residuo-residuo
mas relevantes, clasificadas), summary.txt, y figuras .png.
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pkenergy as pk

POS = {"ARG", "LYS"}            # HIS no se cuenta como cargada (His neutra en amber99sb-ildn por defecto)
NEG = {"ASP", "GLU"}
APOLAR = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "CYS", "TYR"}
HB_ATOMS = ("N", "O")


def classify_pairs(s, ca, cb, top):
    """Clasifica cada pareja de residuos (a,b) de `top` por geometria de atomos pesados:
    salt bridge (carga +/- con N/O cargados <4.0 A), puente de H (N/O-N/O <3.5 A),
    hidrofobica (C-C <4.5 A entre residuos apolares), otra."""
    out = []
    for (ra, rb) in top:
        ma = (s.chain == ca) & (s.resnum == ra[1]) & ~s.is_h
        mb = (s.chain == cb) & (s.resnum == rb[1]) & ~s.is_h
        xa, xb = s.xyz[ma], s.xyz[mb]
        d = np.linalg.norm(xa[:, None] - xb[None], axis=2)
        na, nb = s.name[ma], s.name[mb]
        ea = np.array([n[0] for n in na]); eb = np.array([n[0] for n in nb])
        isnoa, isnob = np.isin(ea, HB_ATOMS), np.isin(eb, HB_ATOMS)
        kinds = []
        salt = (ra[2] in POS and rb[2] in NEG) or (ra[2] in NEG and rb[2] in POS)
        if salt and (d[np.ix_(isnoa, isnob)] < 4.0).any():
            kinds.append("salt-bridge")
        if (d[np.ix_(isnoa, isnob)] < 3.5).any():
            kinds.append("H-bond")
        cc = d[np.ix_(ea == "C", eb == "C")]
        if ra[2] in APOLAR and rb[2] in APOLAR and cc.size and (cc < 4.5).any():
            kinds.append("hydrophobic")
        out.append("+".join(kinds) if kinds else "other/vdW")
    return out


def residue_pair_energies(s, ia, ib, rule):
    """Matriz de energia (elec+vdw) residuo-residuo entre las dos cadenas (para clasificar)."""
    E = {}
    for k in range(0, len(ia), 500):
        sl = ia[k:k + 500]
        d = np.maximum(np.linalg.norm(s.xyz[sl][:, None] - s.xyz[ib][None], axis=2), 0.1)
        e = pk.elec(s.q[sl][:, None], s.q[ib][None], d) + pk.vdw(
            s.eps[sl][:, None], s.eps[ib][None], s.sig[sl][:, None], s.sig[ib][None], d, rule)
        ra = s.resnum[sl]; rb = s.resnum[ib]
        for u in np.unique(ra):
            row = e[ra == u].sum(0)
            for v in np.unique(rb):
                E[(u, v)] = E.get((u, v), 0.0) + row[rb == v].sum()
    return E


def run(s, ca, cb, cutoff, rule, e_thr, outdir, plots=True):
    outdir.mkdir(parents=True, exist_ok=True)
    res = pk.interaction(s, ca, cb, rule)
    t = res["totals"]
    per = pk.per_residue(s, res)
    md = pk.mindist_residues(s, ca, cb)
    iface, _ = {}, None
    ra, rb = pk.interface_residues(s, ca, cb, cutoff)
    iface = set(ra) | set(rb)
    rows = []
    for k, d in sorted(per.items()):
        rows.append(dict(chain=k[0], resnum=k[1], resname=k[2], elec=d["elec"], vdw=d["vdw"], solv=d["solv"],
                         total=d["total"], min_dist=md.get(k, np.nan), in_interface=int(k in iface)))
    with open(outdir / "residues.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})

    tot = np.array([r["total"] for r in rows]); ifc = np.array([r["in_interface"] for r in rows], bool)
    lines = [f"Interaccion {ca}-{cb}  (sigma: {rule}, corte interfaz {cutoff} A)",
             f"  elec  {t['elec']:9.2f} kcal/mol", f"  vdw   {t['vdw']:9.2f}", f"  solv  {t['solv']:9.2f}",
             f"  TOTAL {t['total']:9.2f}", ""]
    assert abs(tot.sum() - t["total"]) < 1e-6, "la suma por residuo no cuadra con el total"
    lines.append(f"Residuos de interfaz (<{cutoff} A): {int(ifc.sum())} de {len(rows)}; energia en interfaz = "
                 f"{tot[ifc].sum():.2f} ({100*tot[ifc].sum()/t['total']:.1f}% del total)")
    # cobertura vs corte
    cov = []
    for c in (3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0, 10.0):
        a_, b_ = pk.interface_residues(s, ca, cb, c)
        keys = set(a_) | set(b_)
        e = sum(r["total"] for r in rows if (r["chain"], r["resnum"], r["resname"]) in keys)
        cov.append((c, len(keys), e, 100 * e / t["total"]))
        lines.append(f"  corte {c:4.1f} A: {len(keys):3d} residuos, E = {e:8.2f} ({100*e/t['total']:6.1f}%)")
    # interfaz por energia: |E_res| >= umbral
    en = {(r["chain"], r["resnum"], r["resname"]) for r in rows if abs(r["total"]) >= e_thr}
    inter = en & iface
    jac = len(inter) / max(1, len(en | iface))
    from scipy.stats import spearmanr
    ok = ~np.isnan([r["min_dist"] for r in rows])
    rho, p = spearmanr([-r["min_dist"] for r in rows if ok[rows.index(r)]] if False else
                       -np.array([r["min_dist"] for r in rows])[ok], np.abs(tot)[ok])
    lines += ["", f"Interfaz por energia (|E_res| >= {e_thr} kcal/mol): {len(en)} residuos; "
                  f"solapan con la de distancia: {len(inter)} (Jaccard {jac:.2f}); "
                  f"de los {len(iface)} de distancia, {len(inter)} ({100*len(inter)/len(iface):.0f}%) pasan el umbral; "
                  f"{len(en-iface)} residuos fuera del corte superan el umbral",
              f"Spearman(-distancia minima, |E_res|) sobre todos los residuos: rho={rho:.2f} (p={p:.1e})"]
    # interacciones residuo-residuo
    E = residue_pair_energies(s, res["ia"], res["ib"], rule)
    name = {(k[0], k[1]): k for k in per}
    top = sorted(E.items(), key=lambda kv: kv[1])[:25]
    pairs = [(name[(ca, u)], name[(cb, v)]) for (u, v), _ in top]
    kinds = classify_pairs(s, ca, cb, pairs)
    with open(outdir / "pairs.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["res_A", "res_B", "E_elec+vdw", "tipo"])
        for ((u, v), e), (pa, pb), kd in zip(top, pairs, kinds):
            w.writerow([f"{ca}:{pa[2]}{pa[1]}", f"{cb}:{pb[2]}{pb[1]}", f"{e:.2f}", kd])
    lines += ["", "Interacciones residuo-residuo mas favorables (elec+vdw):"]
    lines += [f"  {ca}:{pa[2]}{pa[1]:<4} - {cb}:{pb[2]}{pb[1]:<4} {e:7.2f}  {kd}"
              for ((u, v), e), (pa, pb), kd in zip(top[:15], pairs[:15], kinds[:15])]
    lines += ["", "Residuos de interfaz mas relevantes (E_total):"]
    ranked = sorted([r for r in rows if r["in_interface"]], key=lambda r: r["total"])
    lines += [f"  {r['chain']}:{r['resname']}{r['resnum']:<4} elec {r['elec']:6.2f} vdw {r['vdw']:6.2f} "
              f"solv {r['solv']:6.2f}  total {r['total']:6.2f}" for r in ranked[:10] + ranked[-5:]]
    (outdir / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    if plots:
        plot(rows, cov, t, ca, cb, outdir)
    return res, rows


def plot(rows, cov, t, ca, cb, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 1, figsize=(max(10, 0.22 * sum(r["in_interface"] for r in rows)), 8))
    for ax, ch in zip(axs, (ca, cb)):
        rr = [r for r in rows if r["in_interface"] and r["chain"] == ch]
        x = np.arange(len(rr)); bottom_p = np.zeros(len(rr)); bottom_n = np.zeros(len(rr))
        for key, col in (("elec", "#d62728"), ("vdw", "#1f77b4"), ("solv", "#2ca02c")):
            v = np.array([r[key] for r in rr])
            ax.bar(x, np.where(v > 0, v, 0), bottom=bottom_p, color=col, label=key)
            ax.bar(x, np.where(v < 0, v, 0), bottom=bottom_n, color=col)
            bottom_p += np.where(v > 0, v, 0); bottom_n += np.where(v < 0, v, 0)
        ax.plot(x, [r["total"] for r in rr], "k.", label="total")
        ax.set_xticks(x); ax.set_xticklabels([f"{r['resname'].title()}{r['resnum']}" for r in rr], rotation=90, fontsize=7)
        ax.set_ylabel("kcal/mol"); ax.set_title(f"Cadena {ch}: contribucion de cada residuo de interfaz"); ax.axhline(0, c="gray", lw=.5)
        ax.legend(ncol=4, fontsize=8)
    fig.tight_layout(); fig.savefig(outdir / "residuos_interfaz.png", dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.plot([c[0] for c in cov], [c[3] for c in cov], "o-"); ax.axhline(100, c="gray", ls=":")
    ax.set_xlabel("corte de distancia (A)"); ax.set_ylabel("% de la energia total en la interfaz")
    ax.set_title(f"Cobertura energetica {ca}-{cb}"); fig.tight_layout(); fig.savefig(outdir / "cobertura.png", dpi=150); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("pdbqt")
    ap.add_argument("--vdw", help="vdwprm (por defecto el hermano del pdbqt)")
    ap.add_argument("--pair", nargs=2, required=True, metavar=("A", "B"))
    ap.add_argument("--cutoff", type=float, default=5.5)
    ap.add_argument("--sigma-rule", choices=["arithmetic", "geometric"], default="arithmetic",
                    help="regla de combinacion de sigma (amber/GROMACS comb-rule 2 = arithmetic)")
    ap.add_argument("--e-thr", type=float, default=0.5, help="umbral |E_res| (kcal/mol) para la interfaz energetica")
    ap.add_argument("-o", "--outdir", type=Path)
    ap.add_argument("--no-plots", action="store_true")
    a = ap.parse_args()
    s = pk.System(a.pdbqt, a.vdw or str(Path(a.pdbqt).with_suffix(".vdwprm")))
    run(s, *a.pair, a.cutoff, a.sigma_rule, a.e_thr, a.outdir or Path(f"results/{a.pair[0]}-{a.pair[1]}"),
        plots=not a.no_plots)


if __name__ == "__main__":
    main()
