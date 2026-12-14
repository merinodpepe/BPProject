#!/usr/bin/env bash
# Flujo completo de principio a fin. Uso: conda activate bpproj && bash scripts/run_pipeline.sh [pdb=2vgb]
set -euo pipefail
cd "$(dirname "$0")/.."
PDB=${1:-2vgb}; P=results/prep/${PDB}_amberff
[ -x NACCESS/naccess ] || bash scripts/setup_naccess.sh
python scripts/prepare_structure.py "$PDB" -o results/prep                       # Paso 1: limpieza + pdb2gmx
python scripts/prep_report.py $P.pdbqt > results/prep/prep_report.txt
python scripts/interface.py $P.pdbqt --cutoff 5.5                                # Paso 1: interfaz por distancia
for pair in $(ls results/interface/interface_*.csv | sed 's/.*interface_//; s/.csv//'); do
  set -- ${pair/-/ }
  python scripts/interaction_energy.py $P.pdbqt --pair $1 $2 -o results/$pair    # Paso 2
  python scripts/alascan.py $P.pdbqt --pair $1 $2 -o results/$pair -j 6          # Paso 3
  python scripts/figures.py --pair $1 $2                                         # Paso 4
done
python scripts/variants.py results/prep -o results/variants                      # Paso 5
python scripts/summary.py > results/resumen.md                                   # tablas para el informe
# Paso 6 (FoldX, requiere binario con licencia): python scripts/foldx_workflow.py prepare|run|parse --pair A B
