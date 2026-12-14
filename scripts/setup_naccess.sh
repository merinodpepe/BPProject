#!/usr/bin/env bash
# Instala NACCESS desde el repositorio de la asignatura (https://github.com/jlgelpi/BioPhysics) en ./NACCESS.
# Requiere gfortran y tcsh (conda: `mamba install tcsh`); el script `naccess` original es csh.
set -euo pipefail
cd "$(dirname "$0")/.."
tmp=$(mktemp -d); git clone --depth 1 https://github.com/jlgelpi/BioPhysics "$tmp/bp"
rm -rf NACCESS; cp -r "$tmp/bp/Energy_analysis_project/NACCESS" NACCESS; cd NACCESS
gfortran accall.f -o accall -O -std=legacy            # -std=legacy: el codigo es Fortran antiguo
sed -i "s#^set EXE_PATH = .*#set EXE_PATH = $PWD#" naccess
sed -i '1s#.*#\#!/usr/bin/env tcsh#' naccess; chmod +x naccess accall
cd TEST && ../naccess 1sro_cryst.pdb >/dev/null && echo "NACCESS OK" && rm -f 1sro_cryst.asa.new
