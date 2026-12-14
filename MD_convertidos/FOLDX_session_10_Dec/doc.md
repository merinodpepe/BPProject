# FOLDX session 10 Dec

## Página 1

# **Practical session on FoldX 10 Dec 2026** 

Interaction energy analysis 

**Objective:** Perform an analysis of interaction energies and relevance of residues using FoldX 

**Structure:** PKLR structure from PDB (2vgb) 

## **Software and data sources** 

- Protein Data Bank: <u>https://rcsb.org https://www.ebi.ac.uk/pdbe/</u> 

- Uniprot: <u>https://www.uniprot.org/</u> 

- FoldX: https://foldxsuite.crg.eu/ (requires registration) 

- FoldX documentation: https://foldxsuite.crg.eu/documentation#manual 

FoldX is a programme suite oriented to the evaluation of macromolecular energies either for stability, interaction/binding, and mutation effects. It works at the classical level, with its own force-field parameterization, combining physical based potentials and statistical potentials.  FoldX uses fragment and rotamer libraries taken from experimental structures. It incorporates additional components like LoopX for loop reconstruction and PepX for peptide binding. Is mainly oriented to proteins although DNA or RNA are also usable. FoldX is free for academic use. 

## **FoldX ForceField** 

The FoldX energy function includes terms that have been found to be important for protein stability. The free energy of unfolding (ΔG) of a target protein is calculated using the equation: 

∆𝐺= 𝑊𝑣𝑑𝑤∆𝐺𝑣𝑑𝑤 + 𝑊𝑠𝑜𝑙𝑣𝐻∆𝐺𝑠𝑜𝑙𝑣𝐻 + 𝑊𝑠𝑜𝑙𝑣𝑃∆𝐺𝑠𝑜𝑙𝑣𝑃 + ∆𝐺𝑤𝑏 + ∆𝐺ℎ𝑏𝑜𝑛𝑑 + ∆𝐺𝑒𝑙 + ∆𝐺𝐾𝑜𝑛 + 𝑊𝑚𝑐𝑇∆𝑆𝑚𝑐 + 𝑊𝑠𝑐𝑇∆𝑆𝑠𝑐 

## where 

∆Gvdw  is the sum of the van der Waals contributions of all atoms with respect to the same interactions with the solvent. 

∆GsolvH and ∆GsolvP are the differences in solvation energy for apolar and polar groups respectively when these change from the unfolded to the folded state. 

∆Ghbond is the free energy difference between the formation of an intra-molecular hydrogen bond compared to inter-molecular hydrogen-bond formation (with solvent). 

∆Gwb is the extra stabilising free energy provided by a water molecule making more than one hydrogen bond to the protein (water bridges) that cannot be taken into account with non-explicit solvent approximations.

## Página 2

∆Gel is the electrostatic contribution of charged groups, including the helix dipole. ∆Smc is the entropy cost of fixing the backbone in the folded state; this term is dependent on the intrinsic tendency of a particular amino acid to adopt certain dihedral angles. ∆Ssc is the entropic cost of fixing a side chain in a particular conformation. 

While working with oligomeric proteins or protein complexes, two extra terms are involved: ∆Gkon which reflects the effect of electrostatic interactions on the association constant kon (this applies only to the subunit binding energies) ∆Str which is the loss of translational and rotational entropy that ensues on formation of the complex. The latter term cancels out when we are looking at the effect of point mutations on complexes. 

The energy values of ∆Gvdw, ∆GsolvH, ∆GsolvP and ∆Ghbond attributed to each atom type have been derived from a set of experimental data, and ∆Smc and ∆Smc have been taken from theoretical estimates. 

The terms Wvdw, WsolvH, WsolvP, Wmc and Wsc correspond to the weighting factors applied to the raw energy terms. They are all 1, except for the van der Waals’ contribution which is 0.33 (the van der Waals’ contributions are derived from vapor to water energy transfer, while in the protein we are going from solvent to protein) 

# **Activities** 

**1. Obtain FoldX after registration** 

2. **Prepare a clean folder to hold, obtain Fixed PDB structure from previous sessions.** Remove ligands and water molecules 

**3. Apply Repair PDB to optimize the structure** 

```
foldx --command=RepairPDB --pdb=your_pdb_file
```

**`4. Prepare individual PDB files for the different chains`** 

**5. Evaluate inter-chain interaction energies** 

```
foldx --command=AnalyseComplex --pdb=your_pdb_file
```

Identify the interaction energies with the actual interfaces (PyMol). 

Identify the interface residues reported by FoldX. Which criteria it's been followed? 

Compare the interaction energies with the unRepaired structure, which is the effect of RepairPDB. Compare this action with the approximations defined in the project 

**6. Prepare a set of mutations to Ala on the interface residues** Build a file named "individual_list.txt" including a mutation per line in the form: RA443A;    (original aa|chain|residue number|final aa). Use the interface residues, considering symmetry,

## Página 3

Prepare the mutants with 

```
foldx --command=BuildModel --mutant-
file=individual_list.txt --pdb=your_pdb_file --
numberOfRuns=5
```

This command is slow, prepare a single interface. Extract the ΔΔG values from the output files. 

Repeat the analysis for the individual structures forming the interface. Obtain the final energy values as **ΔΔG= ΔΔGcomplex - ΔΔGchain**

