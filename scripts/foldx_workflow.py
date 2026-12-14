#!/usr/bin/env python3
"""Paso 6: analisis de la misma interfaz con FoldX (sesion 10 dic). ESTE SCRIPT NO SE HA PODIDO EJECUTAR:
FoldX exige registro (foldxsuite.crg.eu) y no esta instalado. Escrito segun los comandos de la sesion;
el formato de los ficheros de salida de FoldX no se ha verificado contra una salida real.

  prepare : extrae el par de cadenas de results/prep/<name>_clean.pdb, genera individual_list.txt
            (una mutacion a Ala por residuo de interfaz, formato RA443A;) y los PDB de dimero y cadenas.
  run     : RepairPDB -> AnalyseComplex -> BuildModel (dimero y cadenas aisladas). Requiere --foldx.
  parse   : ddG_interfaz = ddG_complejo - ddG_cadena y comparacion con results/<par>/alascan.csv.

Uso:  python scripts/foldx_workflow.py prepare --pair A B
      python scripts/foldx_workflow.py run --pair A B --foldx /ruta/foldx
      python scripts/foldx_workflow.py parse --pair A B
"""
import argparse
import csv
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from variants import AA3

ONE = {v: k for k, v in AA3.items()}


def chain_pdb(src, dst, chains):
    with open(dst, "w") as f:
        for l in open(src):
            if l.startswith(("ATOM", "TER")) and (l[21] in chains or l.startswith("TER")):
                f.write(l)
        f.write("END\n")


def work(a):
    return Path(a.workdir) / f"{a.pair[0]}-{a.pair[1]}"


def prepare(a):
    w = work(a); w.mkdir(parents=True, exist_ok=True)
    clean = Path(a.prepdir) / f"{a.name}_clean.pdb"
    ca, cb = a.pair
    chain_pdb(clean, w / "dimer.pdb", {ca, cb})
    # residuos de interfaz de interface.py (results/interface/interface_A-B.csv)
    rows = list(csv.DictReader(open(Path(a.ifacedir) / f"interface_{ca}-{cb}.csv")))
    muts = [f"{ONE[r['resname']]}{r['chain']}{r['resnum']}A;" for r in rows if r["resname"] not in ("GLY", "ALA")]
    (w / "individual_list.txt").write_text("\n".join(muts) + "\n")
    print(f"{w}: dimer.pdb, individual_list.txt ({len(muts)} mutaciones)")


def foldx(a, *args, cwd):
    cmd = [a.foldx, *args]
    print("$", " ".join(cmd))
    subprocess.run(cmd, cwd=cwd, check=True)


def run(a):
    w = work(a)
    if not shutil.which(a.foldx) and not Path(a.foldx).exists():
        sys.exit(f"ERROR: no se encuentra FoldX ({a.foldx}). Descargalo de foldxsuite.crg.eu")
    ca, cb = a.pair
    foldx(a, "--command=RepairPDB", "--pdb=dimer.pdb", cwd=w)
    chain_pdb(w / "dimer_Repair.pdb", w / "chainA.pdb", {ca})
    chain_pdb(w / "dimer_Repair.pdb", w / "chainB.pdb", {cb})
    foldx(a, "--command=AnalyseComplex", "--pdb=dimer_Repair.pdb", cwd=w)
    muts = (w / "individual_list.txt").read_text().split()
    for pdb, chain in (("dimer_Repair.pdb", None), ("chainA.pdb", ca), ("chainB.pdb", cb)):
        sub = w / pdb.replace(".pdb", "_bm"); sub.mkdir(exist_ok=True)
        shutil.copy(w / pdb, sub / pdb)
        lst = [m for m in muts if chain is None or m[1] == chain]
        (sub / "individual_list.txt").write_text("\n".join(lst) + "\n")
        foldx(a, "--command=BuildModel", "--mutant-file=individual_list.txt", f"--pdb={pdb}",
              f"--numberOfRuns={a.runs}", cwd=sub)


def read_dif(path, muts):
    """Media del ddG (columna 'total energy') por mutacion. Formato asumido: una fila por modelo, con el
    indice de mutacion en el nombre del PDB (..._<n>_<run>.pdb)."""
    vals = {}
    for l in open(path):
        t = l.rstrip("\n").split("\t")
        m = re.search(r"_(\d+)(?:_(\d+))?\.pdb$", t[0]) if t else None
        if m and len(t) > 1:
            try:
                vals.setdefault(int(m.group(1)) - 1, []).append(float(t[1]))
            except ValueError:
                pass
    return {muts[i]: sum(v) / len(v) for i, v in vals.items() if i < len(muts)}


def parse(a):
    w = work(a); ca, cb = a.pair
    muts = (w / "individual_list.txt").read_text().split()
    cplx = read_dif(next((w / "dimer_Repair_bm").glob("Dif_*.fxout")), muts)
    chains = {}
    for ch, d in ((ca, "chainA_bm"), (cb, "chainB_bm")):
        chains.update(read_dif(next((w / d).glob("Dif_*.fxout")), (w / d / "individual_list.txt").read_text().split()))
    out = [(m, cplx[m], chains.get(m), cplx[m] - chains[m]) for m in muts if m in cplx and m in chains]
    mine = {(r["chain"], int(r["resnum"])): float(r["ddG_total"]) for r in csv.DictReader(open(Path(a.resdir) / f"{ca}-{cb}" / "alascan.csv"))}
    with open(w / "foldx_ddG.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["mutation", "ddG_complex", "ddG_chain", "ddG_interface", "ddG_own"])
        for m, c, ch, d in out:
            wr.writerow([m, c, ch, d, mine.get((m[1], int(m[2:-2])))])
    pairs = [(d, mine[(m[1], int(m[2:-2]))]) for m, c, ch, d in out if (m[1], int(m[2:-2])) in mine]
    if len(pairs) > 2:
        from scipy.stats import spearmanr
        print("Spearman FoldX vs propio:", spearmanr(*zip(*pairs)))
    print(f"Escrito {w/'foldx_ddG.csv'} ({len(out)} mutaciones)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("cmd", choices=["prepare", "run", "parse"])
    ap.add_argument("--pair", nargs=2, default=["A", "B"])
    ap.add_argument("--name", default="2vgb")
    ap.add_argument("--prepdir", default="results/prep")
    ap.add_argument("--ifacedir", default="results/interface")
    ap.add_argument("--resdir", default="results")
    ap.add_argument("--workdir", default="results/foldx/work")
    ap.add_argument("--foldx", default="foldx")
    ap.add_argument("--runs", type=int, default=5)
    a = ap.parse_args()
    {"prepare": prepare, "run": run, "parse": parse}[a.cmd](a)


if __name__ == "__main__":
    main()
