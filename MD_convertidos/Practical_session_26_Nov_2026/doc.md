# Practical_session_26_Nov_2026

## Página 1

# **Practical session 26 Nov 2026** 

System setup for the energy analysis project 

**Objective:** Setup the pyruvate kinase system for the analysis project. 

**Structure:** PKLR structure from PDB (2vgb) 

**Software and data sources** 

- Protein Data Bank: https://rcsb.org <u>https://www.ebi.ac.uk/pdbe/</u> 

- Uniprot: https://www.uniprot.org/ 

- BioBB Structure Checking: https://github.com/bioexcel/biobb_structure_checking 

BioBB Structure Checking  Visualizer: https://mmb.irbbarcelona.org/biobb- <u>checking/checking?code=2vgbModeller: https://salilab.org/modeller/BioBB gromacs</u> module: https://github.com/bioexcel/biobb_gromacsBiophysics data and helper scripts: <u>https://github.com/jlgelpi/BioPhysics/tree/master/Energy_analysis_project/</u> 

**1. Prepare conda environment** (if not available) containing: 

- biopython (-c conda-forge) 

- biobb_structure_checking (v.3.16.4) (-c bioconda) 

- modeller (-c salilab)  (free but requires registration) 

- gromacs (-c conda-forge) 

- biobb_gromacs (-c bioconda) 

- jupyterlab 

## **2. Clone biophysics repository** 

```
git clone https://github.com/jlgelpi/BioPhysics
```

**3. Identify the contents of the Energy_analysis_project folder.** 

- **2vgb/2vgb_check_setup.ipynb.** Setup notebook 

- **NACCESS.** Folder containing NACCESS program for accessibility surfaces. Follow <u>BioPhys_README for installation. Requires gfortran compiler</u> 

- **prepare_files_from_gromacs.py.** Scripts to extract charges and vdw parameters from Gromacs setup files 

- **forcefield.py basic_setup.py.** Scripts to load structures and forcefield parameters 

- **data.** Folder with example parameters files (vdwprm) 

## **4. Install NACCESS following BioPhys_README.** (test data available) 

**5. Using 2vgb/2vgb_check_setup.ipynb** check structure and prepare a fixed structure as a pdb file. 

```
jupyter-notebook 2vgb_check_setup.ipynb
```

## Página 2

Check the generated files: 

- Which force-field has been used? 

- There is any protonated His residue? Which tautomers have been selected? 

- Total charge? 

# **6. Obtain a plain text version of the topology** 

```
unzip 2vgb_fixed.top.zip
gmx dump -p p2g.top > 2vgb_topology.txt
```

examine the produced files and identify the contents. 

# 7. **Prepare parameters file and pdbqt file using prepare_files_from_gromacs.py** 

```
python prepare_files_from_gromacs.py --output_prefix 2vgb_amberff
2vgb_topology.txt 2vgb_fixed.gro
```

# **8. Prepare an empty analysis.py and copy basic_setup.py code.** 

load structure and parameters into biopython Bio.PDB object Identify charges, vdw and solvation parameters in Biopython structure. 

# **9. Prepare python functions for electrostatic, vdw interactions and surface-based solvation** 

Follow equations below. Be aware of the combination rules for VdW parameters 

# **10. Evaluate total interaction energy between chains A-B of 2vgb** 

ΔG<sup>A-B</sup> = ΔGelect<sup>A-B</sup> + ΔGvdw<sup>A-B</sup> + ΔGSolv<sup>A-B</sup> - ΔGSolv<sup>A</sup> - ΔGSolv<sup>B</sup> 

You may need to prepare separated pdbqt files for A and B chains

## Página 3

# Equations 

**Vdw interaction:** 



<!-- Start of picture text -->
12 6<br>𝐸𝑣𝑑𝑤𝑖𝑗 = 4𝜖𝑖𝑗  ( ( 𝜎 𝑟𝑖𝑗 𝑖𝑗 ) −  ( 𝜎 𝑟𝑖𝑗 𝑖𝑗 ) )<br><!-- End of picture text -->

**Note:** Consider Combination Rules for vdw parameters 

## **Electrostatic interaction:** 



<!-- Start of picture text -->
𝑞𝑖𝑞𝑗<br>𝐸𝑒𝑙𝑒𝑐 𝑖𝑗 = 332.16<br>𝜀𝑟𝑖𝑗<br><!-- End of picture text -->

## **Mehler-Solmajer Dielectric** 



<!-- Start of picture text -->
86.9525<br>𝜀𝑟 =  −8.5525<br>1 ∓7.7839 𝑒 −0.3153 𝑟<br>M-S Dielectric<br>80<br>60<br>40<br>20<br>0<br>0 5 10 15 20 25 30<br>Distance (Å)<br>Relative Dielectric<br><!-- End of picture text -->

**Solvation:** 



<!-- Start of picture text -->
∆𝐺=  𝜎𝑖 𝐴𝑆𝐴𝑖<br>∑<br>𝐴𝑡𝑇𝑦𝑝𝑒𝑠<br><!-- End of picture text -->

**Note:** We will use only this term for solvation, including also non-hydrophobic atoms

