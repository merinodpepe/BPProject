#!/usr/bin/env python3
"""Paso 1: 2VGB (o cualquier PDB) -> estructura limpia + hidrogenos + cargas/vdW.

PDB -> quita heteroatomos/aguas/altlocs B+ -> pdb2gmx (amber99sb-ildn)
    -> gmx dump -p -> prepare_files_from_gromacs.py (profesor) -> .vdwprm + .pdbqt
Requiere `gmx` en el PATH (entorno conda bpproj).
"""
import argparse
import subprocess
import sys
import urllib.request
import zipfile
from pathlib import Path

from Bio.PDB import PDBIO, PDBParser, Select

HERE = Path(__file__).resolve().parent


class ProteinOnly(Select):
    """Solo residuos estandar (sin HETATM/aguas) y altloc ' ' o 'A'."""
    def accept_residue(self, res):
        return res.id[0] == " "

    def accept_atom(self, at):
        return at.get_altloc() in (" ", "A")


def run(cmd, **kw):
    print("$", " ".join(map(str, cmd)))
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode:
        sys.exit(f"ERROR {cmd[0]}:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    return r


def build_params(clean, out, name, ff="amber99sb-ildn", gmx="gmx"):
    """clean.pdb -> pdb2gmx (H, cargas, tipos) -> {name}_amberff.vdwprm/.pdbqt en `out`."""
    out = Path(out)
    gro, top = out / f"{name}_fixed.gro", out / f"{name}_p2g.top"
    # -ignh: ignora H previos; -chainsep id: una molecula por cadena (Protein_chain_X)
    run([gmx, "pdb2gmx", "-f", clean, "-o", gro, "-p", top, "-ff", ff, "-water", "none",
         "-ignh", "-chainsep", "id", "-merge", "no", "-i", out / "posre.itp"])
    # topologia en texto plano (sin #include) para el script del profesor
    flat = out / f"{name}_topology.txt"
    flat.write_text(run([gmx, "dump", "-p", top]).stdout)
    run([sys.executable, HERE / "prepare_files_from_gromacs.py", "--output_prefix",
         out / f"{name}_amberff", flat, gro])



def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("pdb", help="codigo PDB (p.ej. 2vgb) o ruta a fichero .pdb")
    ap.add_argument("-o", "--outdir", default="results/prep", type=Path)
    ap.add_argument("--ff", default="amber99sb-ildn")
    ap.add_argument("--gmx", default="gmx")
    a = ap.parse_args()

    out = a.outdir
    out.mkdir(parents=True, exist_ok=True)
    src = Path(a.pdb)
    if not src.exists():
        src = out / f"{a.pdb.upper()}.pdb"
        print("Descargando", a.pdb)
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{a.pdb.upper()}.pdb", src)
    name = src.stem.lower()

    st = PDBParser(QUIET=True).get_structure(name, src)
    io = PDBIO()
    io.set_structure(st[0])
    clean = out / f"{name}_clean.pdb"
    io.save(str(clean), ProteinOnly())
    print("Estructura limpia:", clean)

    build_params(clean, out, name, a.ff, a.gmx)


if __name__ == "__main__":
    main()
