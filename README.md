# Análisis energético de la interfaz de PKLR (PDB 2VGB)

Proyecto de Biofísica 2026-27. Energía de interacción entre cadenas (electrostática + van der Waals + solvatación
por superficie), Ala-scanning in silico, variantes de UniProt y comparación con FoldX.

## Entorno
```bash
mamba env create -f environment.yml && conda activate bpproj   # biopython, scipy, gromacs, pymol, tcsh...
bash scripts/setup_naccess.sh                                  # NACCESS desde el repo de la asignatura (necesita gfortran)
python -m pytest -q tests                                      # comprobaciones
```
FoldX requiere registro (https://foldxsuite.crg.eu) y no se incluye.

## Flujo completo
`bash scripts/run_pipeline.sh 2vgb` (≈ 40 min; el paso de variantes es el más lento). Resultados en `results/`; el informe es
[`results/informe.md`](results/informe.md) y las tablas de datos `results/resumen.md`.

| Paso | Script | Salida |
|---|---|---|
| 1 Preparar estructura | `scripts/prepare_structure.py 2vgb` | `results/prep/` (PDB limpio, topología amber99sb-ildn, `.pdbqt`, `.vdwprm`) |
| 1 Informe del sistema | `scripts/prep_report.py` | `results/prep/prep_report.txt` (His, carga) |
| 1 Interfaz por distancia | `scripts/interface.py <pdbqt> --cutoff 5.5` | `results/interface/*.csv` |
| 2 Energía de interacción | `scripts/interaction_energy.py <pdbqt> --pair A B` | `results/A-B/{summary.txt,residues.csv,pairs.csv,*.png}` |
| 3 Ala-scanning | `scripts/alascan.py <pdbqt> --pair A B -j 6` | `results/A-B/alascan.{csv,png}` |
| 4 Figuras PyMOL | `scripts/figures.py --pair A B` | `results/A-B/interfaz_A-B.{png,pse}` |
| 5 Variantes | `scripts/variants.py results/prep` | `results/variants/variants.csv` |
| 6 FoldX | `scripts/foldx_workflow.py prepare/run/parse --pair A B` | **no ejecutado** (sin binario) |

Las funciones de energía reutilizables están en `scripts/pkenergy.py`. `forcefield.py`, `basic_setup.py` y
`prepare_files_from_gromacs.py` son los del repositorio de la asignatura (jlgelpi/BioPhysics), sin modificar.
Todos los scripts aceptan otro PDB/parámetros por línea de comandos (`--help`).
