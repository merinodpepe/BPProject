"""Comprobaciones sencillas de las funciones de energia. Ejecutar: pytest -q tests"""
import os
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import pkenergy as pk

HAS_NACCESS = os.path.exists(pk.NACCESS_BIN) and os.path.exists(os.path.join(os.path.dirname(pk.NACCESS_BIN), "accall"))


def test_mehler_solmajer_limits():
    # eps(0)=A+B/(1+k) ~ 1.35 ; eps(inf)=A+B = 78.4 ; crece de forma monotona (el signo '+' es el correcto)
    assert pk.eps_r(np.array(0.0)) == pytest.approx(1.346, abs=0.01)
    assert pk.eps_r(np.array(1e4)) == pytest.approx(78.4, abs=0.01)
    r = np.linspace(0.5, 30, 100)
    assert np.all(np.diff(pk.eps_r(r)) > 0)


def test_lennard_jones():
    e, s = 0.2, 3.0
    assert pk.vdw(e, e, s, s, 2 ** (1 / 6) * s) == pytest.approx(-e)   # minimo = -eps
    assert pk.vdw(e, e, s, s, s) == pytest.approx(0.0, abs=1e-12)       # cero en r = sigma


def test_combination_rules():
    assert pk.combine_sigma(2.0, 4.0, "arithmetic") == 3.0
    assert pk.combine_sigma(2.0, 8.0, "geometric") == 4.0
    # Good-Hope: A_ij = A_i A_j, C_ij = C_i C_j reproduce eps=sqrt(ei ej), sigma geometrica
    e1, s1, e2, s2, r = 0.1, 3.0, 0.3, 3.6, 4.0
    A = lambda e, s: 2 * np.sqrt(e) * s ** 6
    C = lambda e, s: 2 * np.sqrt(e) * s ** 3
    gh = A(e1, s1) * A(e2, s2) / r ** 12 - C(e1, s1) * C(e2, s2) / r ** 6
    assert gh == pytest.approx(pk.vdw(e1, e2, s1, s2, r, "geometric"))


def test_coulomb_sign_and_scale():
    assert pk.elec(1, -1, 3.0) < 0 < pk.elec(1, 1, 3.0)
    assert pk.elec(1, 1, 1e3) == pytest.approx(332.16 / (78.4 * 1e3), rel=1e-3)


def _toy(tmp_path):
    def line(i, name, res, ch, n, xyz, q, t):
        return f"ATOM  {i:5d} {name:>4s} {res:3s} {ch}{n:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.0:6.2f}{0.0:6.2f}   {q:7.4f} {t}\n"
    at = [("N", (0, 0, 0)), ("CA", (1.4, 0, 0)), ("C", (2, 1.3, 0)), ("O", (1.4, 2.3, 0)), ("CB", (2, -1.2, 0)),
          ("CG", (3.5, -1.3, 0)), ("CD", (4.2, -2.5, 0))]
    out, i = [], 1
    for ch, dz, num in (("A", 0.0, 1), ("B", 3.8, 1)):
        for nm, (x, y, z) in at:
            out.append(line(i, nm, "LYS", ch, num, (x, y, z + dz), 0.1 if nm == "N" else -0.05, "C" if nm != "N" else "N")); i += 1
    (tmp_path / "t.pdbqt").write_text("".join(out))
    (tmp_path / "t.vdwprm").write_text("# t\nC 0.086 3.4 12 0.019\nN 0.17 3.25 14 -0.124\n")
    return pk.System(str(tmp_path / "t.pdbqt"), str(tmp_path / "t.vdwprm"))


def test_interface_and_sidechain(tmp_path):
    s = _toy(tmp_path)
    ra, rb = pk.interface_residues(s, "A", "B", 5.0)
    assert len(ra) == len(rb) == 1
    assert pk.interface_residues(s, "A", "B", 1.0) == ([], [])
    assert sorted(s.name[pk.sidechain_atoms(s, "A", 1)]) == ["CD", "CG"]  # todo menos esqueleto y CB


def test_pair_energies_match_bruteforce(tmp_path):
    s = _toy(tmp_path)
    ia, ib = s.sel("A"), s.sel("B")
    ea, va, eb, vb = pk.pair_energies(s, ia, ib)
    E = V = 0.0
    for i in ia:
        for j in ib:
            r = np.linalg.norm(s.xyz[i] - s.xyz[j])
            E += pk.elec(s.q[i], s.q[j], r); V += pk.vdw(s.eps[i], s.eps[j], s.sig[i], s.sig[j], r)
    assert ea.sum() == pytest.approx(E) and eb.sum() == pytest.approx(E)
    assert va.sum() == pytest.approx(V) and vb.sum() == pytest.approx(V)


@pytest.mark.skipif(not HAS_NACCESS, reason="NACCESS no instalado (scripts/setup_naccess.sh)")
def test_residue_decomposition_sums_to_total(tmp_path):
    s = _toy(tmp_path)
    res = pk.interaction(s, "A", "B")
    per = pk.per_residue(s, res)
    assert sum(d["total"] for d in per.values()) == pytest.approx(res["totals"]["total"])
    assert res["totals"]["solv"] != 0  # el contacto tapa superficie


@pytest.mark.skipif(not HAS_NACCESS, reason="NACCESS no instalado (scripts/setup_naccess.sh)")
def test_alascan_equals_direct_recalculation(tmp_path):
    """El atajo de alascan.py (restar contribuciones atomicas) debe igualar recalcular quitando los atomos."""
    import alascan
    s = _toy(tmp_path)
    base = pk.interaction(s, "A", "B")
    alascan.G.update(s=s, ca="A", cb="B", base=base, free={"A": pk.asa(s, base["ia"]), "B": pk.asa(s, base["ib"])})
    _, d = alascan.mutant(("A", 1, "LYS"))
    direct = pk.interaction(s, "A", "B", removed=pk.sidechain_atoms(s, "A", 1))["totals"]
    assert d["total"] == pytest.approx(direct["total"] - base["totals"]["total"], abs=1e-6)
