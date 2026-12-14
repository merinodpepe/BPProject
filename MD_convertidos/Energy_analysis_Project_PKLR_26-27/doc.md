# Energy_analysis_Project_PKLR_26-27

## Página 1

# Energy analysis exercise 2026-27 Pyruvate Kinase Protein-protein interfaces and mutational analysis 

**Objective:** To evaluate the relative contribution of interface residues and the influence of sequence variants to the interaction energies in a protein-protein interfaces. Case Erythrocyte Pyruvate Kinase. 

**Background:** The growing amount of genomics data given by the abundance of large-scale sequencing projects is releasing large amounts of protein sequence variants. There is an increasing interest in understanding the effect of sequence variants on protein stability. As an initial approach to that analysis, we pretend to evaluate the relative contribution of the amino acid residues forming the protein-protein interfaces in tetrameric Pyruvate Kinase, identify known sequence variants (either neutral or pathologic) in the interaction energy between the protein subunits. 

As a case study we will concentrate on the Erythrocyte/Liver Pyruvate Kinase (PKLR) tetramer. PKLR is a key enzyme in the regulation of glycolysis, being responsible for the production of ATP from phosphoenolpyruvate. It is activated allosterically by 1,6-fructose-bis-phosphate. A large series of sequence variants have been identified in human PKLR, many of them leading to protein inactivation. Since erythrocytes rely only on glycolysis as energy source, the lack of PKLR leads to severe hemolytic anemia. 

**Strategy:** We will evaluate the contribution of individual amino acid residues through the following steps: 

1. Determine which amino acid residues form the interfaces between protein subunits (use 2VGB) 

2. Determine the contribution to the stability of the complex using two strategies: 

   - a. Evaluate contribution of each residue of the interface to the interaction energy of the dimer across it (Corresponds to the ΔG of moving one chain from solution to the interface) 

   - b. by mimicking a traditional Ala-scanning experiment, i.e. replacing each residue in turn with Ala and evaluating the changes in the complex interaction energy. 

3. Identify known PKLR sequence variants that are part of any interface and evaluate their effect on the interaction energy (Replace the appropriate residue with the variant and reevaluate the interaction energy). 

4. Perform the same analysis using FoldX (http://foldxsuite.crg.eu/), and compare results

## Página 2

## **Methodology:** 

## **Step 1.** 

The interface between can be defined by a list of residues on both chains that have at least one atom below a given distance. 

1. Using pyMol inspect visually the structure and choose a suitable distance in the way that all contact residues are included. Add 1-2 Å to that distance so the adjacent residues are also considered. 

2. Prepare a python script to define the list of interface residues on each chain. 

3. Setup the initial protein structure as necessary (notebook and scripts provided) 

   1. Obtain the required structure from the PDB (2vgb) 

   2. Check at PDB which is the composition of a “Biological assembly”. Identify the interfaces to analyze. 

   3. Remove all heteroatoms. 

   4. Perform a quality check on the structures, and add missing side-chains, backbone. Store the fixed structure in PDB format. 

   5. Use gromacs setup tools (pdb2gmx) to add hydrogen atoms and generate charges and Vdw parameters from to the amber99sb-ildn forcefield. Generate a parameters file and a pdbqt file. 

## **Step 2.** 

Interaction energy between chains corresponds to the difference between the total energy of each chain in the bound state (the complex) and the unbound state (the two chains are isolated in solution). To simplify the calculation, we will take the following approximations: 

- We will assume that 3D structure does not change between bound and unbound states, hence bonded terms and non-bonded terms between atoms belonging to the same chain will not change and will not be considered. 

- We will assume that the effects of heteroatoms not related to the interface are negligible. 

- We will consider solvation energies obtained from ASA values for all atom types (not only hydrophobic ones). 

With these assumptions prepare a python script or notebook to evaluate the Interaction energy among chains. Interaction energy between components of an A-B complex will come from the following: 

# ΔG<sup>A-B</sup> = ΔGelect<sup>A-B</sup> + ΔGvdw<sup>A-B</sup> + ΔGSolv<sup>A-B</sup> - ΔGSolv<sup>A</sup> - ΔGSolv<sup>B</sup> 

This can be done will all residues or only with the interface residues. Check that the interfaces from Step 1 represent most of the energy involved. If this is not the case modify the cut-off distance accordingly. 

Prepare the necessary plots to show the results, and a table with the most relevant interactions energies. 

Identify the interactions across the interface responsible for such energies and classify the type of interaction.

## Página 3

# _Optional:_ 

- Derive and implement an algorithm to define the interface from the interaction energy instead of distance based. 

- Replace the surface-only solvation by the PBSA approach (Poisson-Boltzmann for the electrostatic solvation and surface for the hydrophobic one) 

# **Step 3** 

Determine the effect of replacing each interface residue by Ala in the overall ΔG<sup>A-B</sup> , and make a plot of the results obtained, highlighting those residues that are more relevant for the stability of the interface. Discuss the results obtained in relation to the nature of the amino acids involved (hint, as Ala sidechain is part of all others, except Gly, there is no need to do the replacement, just consider the different atoms) 

# **Step 4** 

Prepare images with pymol of the interface highlighting the relevant residues and interactions. 

# **Step 5** 

Find the most relevant sequence variants for PKLR that are part of the analyzed interfaces (Use Uniprot annotations or PMUT at https://pmut.bsc.es)  and check the effect of the actual mutations on the energy. Build structure with the replaced sidechains, either using pymol or using biobb_structure_checking. 

# **General hints** 

- You can prepare all functionality in a single script or (probably better), prepare a series of reusable scripts that run in a pipeline. 

- For standalone scripts make sure that they have a proper command line in a way that can be re-used with different input PDBs or parameters. 

- All output should be properly formatted and human readable. 

- Prepare re-usable functions for calculating energy components 

- Report preparation, comment on the following questions: 

   1. Which residues form the interfaces 

   2. Which is the correlation between the interface residues obtained from a distance criterium and those obtained from an energy criterium 

   3. Plot energies (interaction, solvation, etc.) for the interface residues 

   4. Is the Ala scanning experiment providing the same information as direct interaction energies? 

   5. Can we identify specific interactions (electrostatic, Hbond, hydrophobic) that are relevant to the interface stability? 

   6. How does the direct analysis compare with the equivalent analysis done with FoldX? 

Include plots and images as necessary. 

Discuss the validity of the approximations assumed in step2

## Página 4

# **Software and data sources** 

- Protein Data Bank: <u>https://rcsb.org https://www.ebi.ac.uk/pdbe/</u> 

- Uniprot: <u>https://www.uniprot.org/</u> 

- PMut: <u>https://pmut.bsc.es</u> 

- Uniprot API at BSC: https://mdb-login.bsc.es/api/uniprot/{uniprot_id} 

- PDB API at BSC: https://mdb-login.bsc.es/api/pdb/{pdb_id}[/entry | .pdb | .cif | .fasta] 

- BioBB Structure Checking: https://github.com/bioexcel/biobb_structure_checking 

- BioBB Structure Checking  Visualizer: <u>https://mmb.irbbarcelona.org/biobbchecking/checking?code={pdb_id}Modeller: https://salilab.org/modeller/BioBB</u> gromacs module: https://github.com/bioexcel/biobb_gromacsBiophysics data and helper scripts: 

<u>https://github.com/jlgelpi/BioPhysics/tree/master/Energy_analysis_project/FoldX: http://foldxsuite.crg.eu/</u> 

# **Setup: Parameters and energy calculations** 

- Parameters for electrostatic, var der Waals and solvation and the necessary scripts can be taken from 

<u>https://github.com/jlgelpi/BioPhysics/tree/master/Energy_analysis_project/</u> 

- The repo provides three python scripts: 

   - forcefield.py: simple example interface to read VDW parameters 

   - basic_setup.py: example script to set up the system using PDB and PDBQT files as input 

   - prepare_files_from_gromacs.py: script to set up the system using GROMACS forcefield-data 

- Structure checking and management can be done with the biobb_structure_checking python module either from PiPy or BioConda distributions: 

   - conda install -c source-forge -c bioconda  -c salilab biobb_structure_checking modeller (preferred) 

   - Documentation at https://biobb-structure-checking.readthedocs.io/en/latest/ 

- Forcefield parameters from GROMACS (additionally) 

   - Conda install -c bioconda gromacs biobb_gromacs 

   - Documentation at https://biobb- 

gromacs.readthedocs.io/en/latest/gromacs.html 

- Surface areas will be calculated using NACCESS though Biopython (instructions at Biophysics github repo) 

- Electrostatic energies will be calculated using the Mehler-Solmajer dielectric.

## Página 5

# **Equations** 

## **Vdw interaction:** 



<!-- Start of picture text -->
12 6<br>𝐸𝑣𝑑𝑤𝑖𝑗 = 4𝜖𝑖𝑗  ( ( 𝜎 𝑟𝑖𝑗 𝑖𝑗 ) −  ( 𝜎 𝑟𝑖𝑗 𝑖𝑗 ) )<br><!-- End of picture text -->

**Note:** Consider <u>Combination Rules for vdw parameters</u> 

## **Electrostatic interaction:** 



<!-- Start of picture text -->
𝑞𝑖𝑞𝑗<br>𝐸𝑒𝑙𝑒𝑐 𝑖𝑗 = 332.16<br>𝜀𝑟𝑖𝑗<br><!-- End of picture text -->

## **Mehler-Solmajer Dielectric** 



<!-- Start of picture text -->
86.9525<br>𝜀𝑟 =  −8.5525<br>1 + 7.7839 𝑒 −0.3153 𝑟<br>M-S Dielectric<br>80<br>60<br>40<br>20<br>0<br>0 5 10 15 20 25 30<br>Distance (Å)<br>Relative Dielectric<br><!-- End of picture text -->

## **Solvation:** 



<!-- Start of picture text -->
∆𝐺=  𝜎𝑖 𝐴𝑆𝐴𝑖<br>∑<br>𝐴𝑡𝑇𝑦𝑝𝑒𝑠<br><!-- End of picture text -->

**Note:** We will use only this term for solvation, including also non-hydrophobic atoms 

# **Software and Materials** 

Modelling, visualization: PyMol, 

Scripting: Python (v3), BioPython modules. Other python modules for graphics and maths. Text Editor. Jupyter notebook optional

## Página 6

Other software: NACCESS (copy and instructions at the repository) 

Structure setup: Biobb_structure_checking python library. 

Software Version Control: Git 

# **Evaluation** 

The exercise will be done in groups of **3 people** and will be evaluated from a written report (PDF, uploaded to Atenea) including the analysis results, plots and the necessary figures. Code or notebook should be uploaded or made available in a git repository. 

The report should describe the operation performed, the results of the analysis and a critical discussion of the results (See hints above) 

AI helper tools can be used to prepare code, but code and methodology should be fully explained in the report.

