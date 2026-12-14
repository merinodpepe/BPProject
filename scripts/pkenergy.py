"""Funciones reutilizables de energia de interaccion entre cadenas (Paso 2 y 3).

Modelo del enunciado (estructura rigida, solo terminos no enlazados entre cadenas):
  dG(A-B) = Gelec + Gvdw + Gsolv(AB) - Gsolv(A) - Gsolv(B)
  Gelec_ij = 332.16 qi qj / (eps_r(r) r)         eps_r: Mehler-Solmajer
  Gvdw_ij  = 4 eps_ij [(s_ij/r)^12 - (s_ij/r)^6] eps_ij=sqrt(ei ej); s_ij segun --sigma-rule
  Gsolv    = sum_i fsrf_i * ASA_i                ASA de NACCESS (H no cuentan)
Unidades: kcal/mol, Angstrom, e.
"""
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO, PDBParser, Select

ROOT = Path(__file__).resolve().parent.parent
NACCESS_BIN = os.environ.get("NACCESS_BIN", str(ROOT / "NACCESS" / "naccess"))

# Mehler-Solmajer (1991): eps(r) = A + B / (1 + k exp(-lambda*B*r)); eps(inf)=A+B=78.4
MS_A, MS_B, MS_K, MS_LB = -8.5525, 86.9525, 7.7839, 0.3153
COULOMB = 332.16
SIDECHAIN_KEEP = {"N", "CA", "C", "O", "CB", "H", "HA", "HA2", "HA3", "HB", "HB1", "HB2", "HB3",
                  "H1", "H2", "H3", "OXT", "OC1", "OC2"}  # para Ala-scanning (ver docs/DECISIONES.md)


# ---------- carga de parametros ----------
def read_vdwprm(path):
    """{tipo: (eps kcal/mol, sigma A, fsrf)} de un fichero vdwprm (formato del profesor)."""
    p = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        t = line.split()
        p[t[0]] = (float(t[1]), float(t[2]), float(t[4]))
    return p


class System:
    """Atomos de un PDBQT con parametros, como arrays numpy (uno por atomo)."""

    def __init__(self, pdbqt, vdwprm):
        prm = read_vdwprm(vdwprm)
        st = PDBParser(QUIET=True).get_structure("s", pdbqt)
        self.structure = st
        self.model = st[0]
        rows, self.atoms = [], []
        for line in open(pdbqt):  # carga y tipo estan en columnas fijas del PDBQT
            if line.startswith("ATOM"):
                rows.append((float(line[69:76]), line[77:].split()[0]))
        for at, (q, t) in zip(self.model.get_atoms(), rows):
            self.atoms.append(at)
        n = len(rows)
        self.n = n
        self.xyz = np.array([a.coord for a in self.atoms], float)
        self.q = np.array([r[0] for r in rows])
        self.type = [r[1] for r in rows]
        self.eps = np.array([prm[t][0] for t in self.type])
        self.sig = np.array([prm[t][1] for t in self.type])
        self.fsrf = np.array([prm[t][2] for t in self.type])
        self.name = np.array([a.get_name() for a in self.atoms])
        self.chain = np.array([a.get_parent().get_parent().id for a in self.atoms])
        self.resnum = np.array([a.get_parent().id[1] for a in self.atoms])
        self.resname = np.array([a.get_parent().get_resname() for a in self.atoms])
        self.is_h = np.array([a.get_name().lstrip("0123456789")[:1] == "H" for a in self.atoms])
        self.idx = np.arange(n)

    def chains(self):
        return sorted(set(self.chain))

    def sel(self, chain):
        return self.idx[self.chain == chain]


# ---------- terminos de energia (reutilizables) ----------
def eps_r(r):
    """Dielectrico dependiente de la distancia de Mehler-Solmajer."""
    return MS_A + MS_B / (1.0 + MS_K * np.exp(-MS_LB * r))


def elec(qi, qj, r):
    return COULOMB * qi * qj / (eps_r(r) * r)


def combine_sigma(si, sj, rule="arithmetic"):
    return 0.5 * (si + sj) if rule == "arithmetic" else np.sqrt(si * sj)


def vdw(ei, ej, si, sj, r, rule="arithmetic"):
    e = np.sqrt(ei * ej)
    s6 = (combine_sigma(si, sj, rule) / r) ** 6
    return 4.0 * e * (s6 * s6 - s6)


def pair_energies(s, ia, ib, rule="arithmetic", chunk=400):
    """Devuelve (E_elec, E_vdw) por atomo de ia y por atomo de ib (cada par se reparte 50/50
    a efectos de descomposicion; la suma de cualquiera de los dos vectores = total).
    Retorna: elec_a, vdw_a, elec_b, vdw_b (kcal/mol)."""
    ea, va = np.zeros(len(ia)), np.zeros(len(ia))
    eb, vb = np.zeros(len(ib)), np.zeros(len(ib))
    xb, qb, eb_, sb = s.xyz[ib], s.q[ib], s.eps[ib], s.sig[ib]
    for k in range(0, len(ia), chunk):
        sl = ia[k:k + chunk]
        d = np.linalg.norm(s.xyz[sl][:, None, :] - xb[None, :, :], axis=2)
        d = np.maximum(d, 0.1)
        E = elec(s.q[sl][:, None], qb[None, :], d)
        V = vdw(s.eps[sl][:, None], eb_[None, :], s.sig[sl][:, None], sb[None, :], d, rule)
        ea[k:k + chunk] = E.sum(1); va[k:k + chunk] = V.sum(1)
        eb += E.sum(0); vb += V.sum(0)
    return ea, va, eb, vb


# ---------- superficie accesible ----------
class _Atoms(Select):
    def __init__(self, keep): self.keep = keep
    def accept_atom(self, at): return id(at) in self.keep


def asa(s, indices):
    """ASA atomica (A^2) de NACCESS para el subconjunto `indices` aislado. H -> 0 (NACCESS los ignora)."""
    out = np.zeros(len(indices))
    if len(indices) == 0:
        return out
    keep = {id(s.atoms[i]) for i in indices if not s.is_h[i]}  # H fuera: NACCESS mal-lee H de 4 caracteres (HE21...)
    io = PDBIO(); io.set_structure(s.structure)
    with tempfile.TemporaryDirectory() as td:
        pdb = Path(td) / "x.pdb"
        io.save(str(pdb), _Atoms(keep))
        r = subprocess.run([NACCESS_BIN, str(pdb)], cwd=td, capture_output=True, text=True)
        asa_file = Path(td) / "x.asa"
        if not asa_file.exists():
            raise RuntimeError(f"NACCESS fallo: {r.stdout[-300:]} {r.stderr[-300:]}")
        vals = [float(l[54:62]) for l in open(asa_file) if l.startswith("ATOM")]
    # NACCESS omite los H: reasignar por orden a los atomos no-H del subconjunto
    heavy = [k for k, i in enumerate(indices) if not s.is_h[i]]
    if len(vals) != len(heavy):
        raise RuntimeError(f"NACCESS devolvio {len(vals)} atomos, esperados {len(heavy)}")
    out[heavy] = vals
    return out


def solvation(s, indices, asa_vals=None):
    a = asa(s, indices) if asa_vals is None else asa_vals
    return a, s.fsrf[indices] * a


# ---------- interfaz por distancia ----------
def interface_residues(s, ca, cb, cutoff):
    """Residuos (chain,resnum,resname) de ca y cb con algun atomo pesado a < cutoff del otro."""
    from scipy.spatial import cKDTree
    ia = s.idx[(s.chain == ca) & ~s.is_h]; ib = s.idx[(s.chain == cb) & ~s.is_h]
    ta, tb = cKDTree(s.xyz[ia]), cKDTree(s.xyz[ib])
    pairs = ta.query_ball_tree(tb, cutoff)
    ra = sorted({(ca, int(s.resnum[ia[i]]), str(s.resname[ia[i]])) for i, p in enumerate(pairs) if p})
    hit_b = {j for p in pairs for j in p}
    rb = sorted({(cb, int(s.resnum[ib[j]]), str(s.resname[ib[j]])) for j in hit_b})
    return ra, rb


def mindist_residues(s, ca, cb):
    """Distancia minima (atomos pesados) de cada residuo de ca/cb a la otra cadena."""
    from scipy.spatial import cKDTree
    out = {}
    for x, y in ((ca, cb), (cb, ca)):
        ix = s.idx[(s.chain == x) & ~s.is_h]; iy = s.idx[(s.chain == y) & ~s.is_h]
        d, _ = cKDTree(s.xyz[iy]).query(s.xyz[ix])
        for i, di in zip(ix, d):
            k = (x, int(s.resnum[i]), str(s.resname[i]))
            out[k] = min(out.get(k, 1e9), float(di))
    return out


# ---------- energia de interaccion de un par de cadenas ----------
def interaction(s, ca, cb, rule="arithmetic", removed=None, free_asa=None):
    """dG(A-B) y descomposicion atomica.

    removed: indices de atomos eliminados (Ala-scanning); free_asa: {chain: (asa)} precalculado
    para las cadenas sin mutar. Devuelve dict con totales y arrays por atomo (indices de ca y cb)."""
    removed = set() if removed is None else set(removed)
    ia = np.array([i for i in s.sel(ca) if i not in removed]); ib = np.array([i for i in s.sel(cb) if i not in removed])
    ea, va, eb, vb = pair_energies(s, ia, ib, rule)
    both = np.concatenate([ia, ib])
    a_c = asa(s, both)
    a_a = free_asa[ca] if (free_asa and not removed & set(s.sel(ca))) else asa(s, ia)
    a_b = free_asa[cb] if (free_asa and not removed & set(s.sel(cb))) else asa(s, ib)
    # solvatacion: fsrf*(ASA_complejo - ASA_libre); por atomo
    sa = s.fsrf[ia] * (a_c[:len(ia)] - a_a)
    sb_ = s.fsrf[ib] * (a_c[len(ia):] - a_b)
    tot = dict(elec=ea.sum(), vdw=va.sum(), solv=sa.sum() + sb_.sum())
    tot["total"] = tot["elec"] + tot["vdw"] + tot["solv"]
    return dict(totals=tot, ia=ia, ib=ib, elec_a=ea, vdw_a=va, elec_b=eb, vdw_b=vb, solv_a=sa, solv_b=sb_)


def per_residue(s, res):
    """Agrega la descomposicion atomica por residuo: {(chain,resnum,resname): dict(elec,vdw,solv,total)}.
    Elec y vdw: la mitad de cada par a cada residuo (la suma por residuo da el total)."""
    out = {}
    for side, (idx, e, v, so) in {"a": (res["ia"], res["elec_a"], res["vdw_a"], res["solv_a"]),
                                  "b": (res["ib"], res["elec_b"], res["vdw_b"], res["solv_b"])}.items():
        for k, i in enumerate(idx):
            key = (str(s.chain[i]), int(s.resnum[i]), str(s.resname[i]))
            d = out.setdefault(key, dict(elec=0.0, vdw=0.0, solv=0.0))
            d["elec"] += 0.5 * e[k]; d["vdw"] += 0.5 * v[k]; d["solv"] += so[k]
    for d in out.values():
        d["total"] = d["elec"] + d["vdw"] + d["solv"]
    return out


def sidechain_atoms(s, chain, resnum):
    """Indices de los atomos que se pierden al pasar a Ala (todo menos esqueleto, CB y sus H). Gly -> []"""
    m = (s.chain == chain) & (s.resnum == resnum)
    if s.resname[m][0] in ("GLY", "ALA"):
        return []
    return [int(i) for i in s.idx[m] if s.name[i] not in SIDECHAIN_KEEP]
