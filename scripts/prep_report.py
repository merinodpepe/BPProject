#!/usr/bin/env python3
"""Respuestas de la sesion del 26 nov sobre el sistema preparado: campo de fuerzas, His y carga total.
Uso: python scripts/prep_report.py results/prep/2vgb_amberff.pdbqt > results/prep/prep_report.txt
"""
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import pkenergy as pk

pdbqt = sys.argv[1]
s = pk.System(pdbqt, pdbqt.replace(".pdbqt", ".vdwprm"))
print("Campo de fuerzas: amber99sb-ildn (GROMACS pdb2gmx, comb-rule 2: sigma aritmetica, epsilon geometrica)")
print(f"Atomos: {s.n}; carga total del tetramero: {s.q.sum():+.3f} e")
for c in s.chains():
    m = s.chain == c
    nums = sorted(set(s.resnum[m]))
    br = [(a, b) for a, b in zip(nums, nums[1:]) if b - a != 1]
    br = [(int(a), int(b)) for a, b in br]
    print(f"  cadena {c}: {len(nums)} residuos ({nums[0]}-{nums[-1]}), carga {s.q[m].sum():+.3f}, saltos de numeracion: {br or 'ninguno'}")
his = defaultdict(list)
for c in s.chains():
    for n in sorted(set(s.resnum[(s.chain == c) & (s.resname == "HIS")])):
        names = set(s.name[(s.chain == c) & (s.resnum == n)])
        st = "HIP (+, ambos N protonados)" if {"HD1", "HE2"} <= names else "HID (H en ND1)" if "HD1" in names else "HIE (H en NE2)"
        his[st].append(f"{c}{n}")
print("Histidinas (tautomero elegido automaticamente por pdb2gmx segun puentes de H):")
for k, v in his.items():
    print(f"  {k}: {len(v)} -> {' '.join(v)}")
print("Hay His protonadas doblemente (HIP):", "si" if any(k.startswith("HIP") for k in his) else "no")
