<p align="center"><img src="proteinsetup-logo.png" alt="Protein Setup: PDB Analysis Suite" width="600"></p>

# Protein Setup: PDB Analysis Suite

<p align="center"><em>Version 2.0.0 (2026-12-31)</em></p>

The version is three numbers: the first changes when the program is no longer used in the same way, the second when a command or an option is added, and the third for a correction. The second and the third run from 0 to 9, so that 2.0.9 is followed by 2.1.0 and 2.9.9 by 3.0.0. The versions up to 01.69 were numbered with two numbers, and the notes below that say 'since version 01.41' and the like refer to those.

## Overview

Protein Setup: PDB Analysis Suite is a Python-based, interactive command-line toolkit for preprocessing, analysing, and manipulating Protein Data Bank (PDB) files. It is designed for computational chemists, structural biologists, and molecular modellers who require a lightweight environment for structural analysis and PDB preparation.

The suite provides utilities for:

- Loading a local PDB file or downloading a structure from the Protein Data Bank
- Cleaning and organising PDB files
- Structural and geometric analysis
- Cap-centre location and repositioning
- Stereochemical modifications
- Chain and residue manipulation
- Protonation-state editing
- Detection of structural inconsistencies

The program is particularly useful for preparing biomolecular systems for molecular dynamics (MD), QM/MM calculations, docking studies, and general structural analysis workflows. It is a companion tool to PDBtoORCA, which sets up multiscale QM/MM calculations for ORCA.

## Getting Started

Start the program. It lists the PDB files of the working directory, and you enter the name of your PDB file or its number in that list (since version 01.66); alternatively, press Enter without typing a name to download a structure from the Protein Data Bank (see below). When the directory holds no PDB file, the program says so and asks for the path of a file in another directory, or for an entry to download. Files ending in .pdb and .ent are listed, sorted by name, at most twenty of them; the rest can still be given by name. The program loads the structure and prints a summary of its contents (the example shows PDB entry 1A8O):

```text
$ proteinsetup
PDB files in this directory:
   1. 1a8o.pdb
   2. 1ubq.pdb

Enter the name of your PDB file, or its number in the list above
(or press Enter to download a structure from the Protein Data Bank): 1a8o.pdb
Number of atoms:               644
Number of amino acids:          66
Number of water molecules:      88
Number of hetero groups:         4
Hetero group details:
  MSE | Chains: A | Count: 4 | SELENOMETHIONINE
  HET records in the file: 4; HETNAM names: 1

Chains and completeness:
  Number of chains: 1 (A)
    Chain A: 70 residues (151-220), 88 water molecules
  Missing residues (REMARK 465): none
  Residues with missing atoms (REMARK 470): none
  Chain breaks found in the coordinates: none
  => The structure appears complete.

Metal centres: none
Disulfide bonds (S-S distance below 2.5 Å): 1; SSBOND records in the file: 1
    CYS A 198 - CYS A 218 (2.04 Å)

Experimental details:
  Method:       X-RAY DIFFRACTION
  Resolution:   1.70 Å
  pH:           8.0
  Temperature:  100 K
  R-work/R-free: 0.215 / 0.253
  Space group:  P 43 21 2 (Z = 8)
  Unit cell:    a = 41.980, b = 41.980, c = 88.920 Å;
                alpha = 90.00, beta = 90.00, gamma = 90.00 degrees

Alternate locations: none
```

### The structure summary

The summary printed after loading reports:

- Counts: the numbers of atoms, amino acids, water molecules, and hetero groups.
- Hetero groups (non-standard molecules): each group with its chains and number of occurrences, and its chemical name when the file contains HETNAM records. The numbers of HET records and HETNAM names in the file are also shown.
- Chains: the number of chains and, for each chain, the number of residues with their numbering range, hetero groups, and water molecules. Modified residues inside a chain (for example MSE) are counted as residues of that chain.
- Missing residues and atoms: the residues listed in REMARK 465 (grouped by chain) and the residues with missing atoms listed in REMARK 470.
- Chain breaks: gaps found in the coordinates themselves, where the C atom of one amino acid and the N atom of the next are more than 2.0 Å apart. This check also works for files without header records.
- Completeness: the structure is reported as incomplete if any residues or atoms are missing or a chain break is found, and as apparently complete otherwise.
- Metal centres: every metal atom, with its element, residue, chain, and residue number, including metals inside larger groups (for example the Fe atom of a haem group).
- Disulfide bonds: Cys–Cys pairs whose SG atoms are closer than 2.5 Å, with the S–S distance, together with the number of SSBOND records in the file.
- Experimental details: the method (EXPDTA), resolution, pH and temperature (REMARK 200, or the corresponding remark for NMR entries), R-work and R-free, space group, and unit cell (CRYST1).
- Alternate locations: the numbers of atoms and residues with alternate locations; use the occ command to inspect or resolve them.

Lists are limited to ten lines, followed by the number of omitted items. For entries with several models (NMR), the number of models is shown and the chain, metal, and disulfide analysis uses the first model.

For files without header records, such as files written by tidy or by other programs, the summary reports what can be derived from the coordinates (chains, chain breaks, metal centres, disulfide bonds, alternate locations) and states that missing residues, missing atoms, and experimental details are not available in the file.

### Downloading a structure from the Protein Data Bank

If you press Enter at the file-name prompt, the program asks for a PDB ID (four characters, starting with a digit, for example 1UBQ; upper or lower case). The entry is downloaded from the RCSB Protein Data Bank, saved in the current working directory as \<id\>.pdb in lower case (for example 1ubq.pdb), and loaded exactly as a local file would be:

```text
There is no PDB file in this directory. Give the path of a file in another
directory, or press Enter to download an entry of the Protein Data Bank.

Enter the name of your PDB file
(or press Enter to download a structure from the Protein Data Bank):
Enter the PDB ID (e.g. 1UBQ; press Enter to cancel): 1ubq
Downloading 1UBQ from the Protein Data Bank ...
The structure has been saved as '1ubq.pdb'.
```

- An invalid PDB ID is rejected and the prompt is repeated; pressing Enter at the PDB ID prompt cancels the download and returns to the file-name prompt.
- If a file with that name already exists, the program asks whether to download it again and overwrite it; by default the existing file is used.
- If the entry does not exist, is not available in PDB format (very large entries are distributed in mmCIF format only), or the Protein Data Bank cannot be reached, an error message is shown and the program returns to the file-name prompt.
- An internet connection is needed only for this option.

### Entering commands

Commands are then entered interactively. Press Enter at the command prompt to list the available commands. Where a prompt shows a default in parentheses, pressing Enter accepts it. Commands that write a PDB file ask for an output file name. All commands that belong to a protein set-up (tidy, chain, het, occ, missing, shortcon, flip, cys, ps, ter, renumber, ile and thr) suggest a step-numbered name (see below); only the cap centre command overwrites the opened file when the name is left blank.

### Working through a set-up in one session

Whenever a command writes a PDB file, that file becomes the opened structure, and the next command is applied to it. A complete set-up can therefore be carried out in one session, without restarting the program to open the output of the previous step. The tidy, chain, and het commands suggest an output name that continues the step numbering of the opened file and says what the step did, so that every stage is kept (the example uses PDB entry 4E43, and every suggestion is accepted by pressing Enter):

```text
Enter a command: tidy
Suggested output file name: '01-4E43-tidied.pdb'
Press Enter to accept it, type 'o' to overwrite '4E43.pdb', or enter another name:
The tidied structure has been written to '01-4E43-tidied.pdb'.
The program now operates on '01-4E43-tidied.pdb' (1877 atoms).

Enter a command: chain
Chains in '01-4E43-tidied.pdb':
    Chain A: 99 residues (1-99), 7 hetero groups, 86 water molecules
    Chain B: 99 residues (1-99), 9 hetero groups, 101 water molecules
    Chain C: 6 residues (2-7), 1 water molecule
Enter the chain(s) to extract, for example A or A B (default: A): A
Suggested output file name: '02-4E43-chainA.pdb'
Press Enter to accept it, type 'o' to overwrite '01-4E43-tidied.pdb', or enter another name:
The structure with chain A has been written to '02-4E43-chainA.pdb'.
The program now operates on '02-4E43-chainA.pdb' (908 atoms).

Enter a command: het
...
Suggested output file name: '03-4E43-HetRemoved.pdb'
Press Enter to accept it, type 'o' to overwrite '02-4E43-chainA.pdb', or enter another name:
Removed: 1 buffer ion, 6 crystallisation additives, 86 crystal waters (122 atoms).
The structure has been written to '03-4E43-HetRemoved.pdb'.
The removed crystal waters have been saved in 'HOH.pdb'.
The program now operates on '03-4E43-HetRemoved.pdb' (786 atoms).
```

- This applies to tidy, chain, het, missing, shortcon, flip, cys, ps, renumber, occ, ile, thr, ter, and cap centre. The program reports the new file name and its number of atoms.
- Suggested names have the form NN-name-step.pdb. NN is the two-digit prefix of the opened file plus one (01 if the file has no prefix), name is the structure name, and step is tidied, chainA (with the chain or chains you selected, for example chainAC), HetRemoved, rebuilt (after the missing command), NoShortContacts (after the shortcon command), cys (after the cys command), flipped (after the flip command), protonated (after the ps command), occ (after the occ command), ter (after the ter command), renumbered (after the renumber command), or CBinv-ILE and CBinv-THR (after the ile and thr commands; see there); the label of the previous step is replaced. For example: 1ubq.pdb or 00-1ubq.pdb → 01-1ubq-tidied.pdb → 02-1ubq-chainA.pdb → 03-1ubq-HetRemoved.pdb.
- At the prompt, press Enter to accept the suggestion, type o to overwrite the opened file, or enter any other file name.
- If the output overwrites the opened file, the file name stays the same and the structure is reloaded.
- If a command writes nothing (for example, the requested chain does not exist, or nothing was selected for removal), the opened file does not change.
- The original file is not modified unless you choose to overwrite it. To return to an earlier stage, restart the program and open that file.

## Available Commands

| **Command** | **Description** |
| --- | --- |
| `tidy (t)` | Clean the PDB file: keep only ATOM, HETATM, and TER records |
| `het` | List the hetero groups and crystal waters, and keep or remove them |
| `missing (miss)` | Show missing residues and atoms; rebuild missing residues and side-chain atoms |
| `rmsd` | RMSD between the opened structure and a second PDB file, as they are and after superposition |
| `charge (cc)` | Sum the partial charges stored in columns 55–64 of the file |
| `chain (ch)` | List the chains and extract one or more of them |
| `cap centre (cap)` | Report the cap centre and, optionally, move it to a new position |
| `dist (d)` | Distance between two atoms |
| `ang` | Bond angle defined by three atoms |
| `tor` | Torsion (dihedral) angle defined by four atoms |
| `ter` | Insert TER records, for a protein or for a mixture of molecules |
| `renumber (re)` | Renumber residues with a uniform shift or a custom mapping |
| `rename (rn)` | Rename the opened PDB file (proposes the prefix 00-) |
| `ile` | Invert the Cβ stereochemistry of isoleucine residues (S → R) |
| `thr` | Invert the Cβ stereochemistry of threonine residues (R → S) |
| `flip (fl)` | Check the orientation of the side-chain amide groups of Asn and Gln and flip those modelled the wrong way round |
| `cys (cy)` | Set cysteine protonation states (free, disulfide, metal-bound) |
| `ps` | Set protonation states of Asp, Glu, His, Lys and Arg (pKa, burial, ion pairs, hydrogen bonds) |
| `report (rep)` | Write an overall report of the set-up steps, with text for a manuscript |
| `occ (oc)` | Identify and optionally resolve alternate atom locations |
| `shortcon (shc)` | Show short contacts and remove water molecules in short contact |
| `q` | Quit the program |
| `dock` | Write the structure as a receptor file for AutoDock or AutoDock Vina (PDBQT format) from the opened PDB file or from the files of an MD program with force-field charges (AMBER, GROMACS, CHARMM or NAMD, or a PQR file), or as a ligand file when the opened structure is one molecule |
| `xyz` | Write the structure, or named residues and groups of it, as an xyz file for ORCA, Gaussian and other quantum-chemical programs |
| `cut` | Keep only the residues, or the atoms, that lie within a radius of a point, to make a cluster model for a quantum-chemical calculation |

The short forms shown in parentheses can be used instead of the full command names.

## Command Reference

### 🧹 File preparation

tidy — Cleans the PDB file by retaining only ATOM, HETATM, and TER records. Useful for preparing structures from downloaded or poorly formatted PDB files. The other set-up commands keep the header of the file, because some of them read it (missing: REMARK 465 and 470; cys: SSBOND and LINK; shortcon: CRYST1 and REMARK 290), so run tidy as the last step, before the simulation system is built. If tidy is run earlier, these commands ask for the original PDB file.

ter — Inserts TER records. A TER record marks the end of a chain or molecule; programs that build the simulation system, such as tleap, start a new molecule after each of them. The command asks where the records are needed:

- p — protein structure (the default): after every protein chain (at a change of chain identifier, after a C-terminal OXT atom, and where residues are missing inside a chain), between the protein and the hetero groups, and after every ligand, ion and water molecule. Only the ATOM and HETATM lines are kept.
- m — mixture of molecules, for example a solute in a box of solvent made with Packmol: after every residue, that is, after every molecule. Do not use this mode for a protein, because it would separate all its residues.

The command reports the number of TER records in the result. The former command terp is still accepted and selects the protein mode.

renumber — Renumbers residues. A simple mode applies a uniform shift (you give the original and the new first residue numbers), and a mapping mode applies different shifts to different residue ranges, for example 1-52:696, 53-291:752.

rename — Renames the opened PDB file on disk. By default the program proposes adding the prefix 00- to the file name (for example, 1ubq.pdb becomes 00-1ubq.pdb); you can accept this, enter a different name, or keep the current name. This follows a common convention when preparing a structure for MD simulations: the starting structure is named 00-\<name\>.pdb, and the file written at each later step is saved with the prefix 01-, 02-, and so on. After renaming, the program continues to operate on the renamed file. If the file name already starts with a two-digit prefix, no further prefix is proposed and you are asked for the new name directly; an existing file is overwritten only after confirmation.

```text
Enter a command: rename
The opened PDB file is '1ubq.pdb'.
Do you want to rename it to '00-1ubq.pdb'? (y)
The file has been renamed to '00-1ubq.pdb'.
The program now operates on '00-1ubq.pdb'.
```

### 🧪 Hetero groups and crystal waters (het)

The het command first prints a one-line overview with the number of hetero groups in each of five categories. It then goes through the categories that are present, one at a time: for each it prints short guidance, lists the groups of that category found in the opened file, and asks whether to remove them. Pressing Enter accepts the default shown in parentheses.

- (1) Buffer ions, for example sulfate (SO4), acetate (ACT), phosphate (PO4), or chloride (CL). They come from the crystallisation solution and are normally removed. Default: remove.
- (2) Crystallisation additives: cryoprotectants, precipitants and other additives of the crystallisation solution, for example glycerol (GOL), ethylene glycol (EDO), polyethylene glycols, or DMSO (DMS). They are not part of the biological system and are almost always removed. Default: remove. (Before version 01.38 this category was called 'Irrelevant molecules'.)
- (3) Metal ions. Metal ions in the active site that have catalytic importance must be kept. Zn or other metal ions at the edge of the protein chains can have structural importance, connecting two chains of the protein. This information must be taken from the crystallographic article. To help, each metal ion is listed with the residues bound to it (atoms within 3.0 Å), and the program states when an ion bridges two chains. Default: keep.
- (4) Other hetero groups: ligands, cofactors, and any group not recognised as belonging to categories 1 to 3. Default: keep.
- (5) Crystal waters (residues named HOH, WAT or, in neutron structures, DOD). Removing them is optional and is useful before docking. After docking, the waters can be put back, except those in short contact with the docked ligand (the shortcon command finds and removes these). The command first lists the waters that are coordinated to a metal ion: those whose oxygen lies within 3.0 Å of a metal atom (first model) or that a LINK record joins to a metal atom; metal ions selected for removal earlier in the command are not considered. Such a water is a ligand of the metal ion and often belongs to the active site; it may in fact be a hydroxide or oxide ion, which X-ray data do not distinguish. It is therefore usually kept, also for docking. If there are such waters, you choose between n (remove none; the default), a (remove all) and m (remove all except those coordinated to a metal ion). If there are none, the question is a simple yes or no (default: no). If waters are removed, the program tells you that they will be saved in the file HOH.pdb in the working directory for later use; press Enter to accept this name or enter another file name. The program does not rename a water that you consider a hydroxide or oxide ion; this needs its own residue name and parameters.
- Example with waters at a metal ion (1HET, both chains):

```text
Crystal waters in '1HET.pdb': 1436
Waters coordinated to a metal ion (oxygen within 3.0 Å, or joined to it by a LINK record): 4
    HOH A 2740     ZN of ZN A 400 (2.28 Å)
    HOH A 2741     ZN of ZN A 400 (2.13 Å)
    HOH B 2672     ZN of ZN B 400 (2.12 Å)
    HOH B 2673     ZN of ZN B 400 (2.32 Å)
    Such a water is a ligand of the metal ion (it may in fact be a hydroxide or
    oxide ion, which X-ray data do not distinguish) and often belongs to the
    active site, so it is usually kept, also for docking.
Remove crystal waters? [n = none, a = all, m = all except those coordinated to
a metal ion] (n) m
The removed crystal waters will be saved in 'HOH.pdb'.
Press Enter to accept this name, or enter another file name:
Removed: 3 crystallisation additives, 1432 crystal waters (4 waters coordinated to a metal ion kept) (1472 atoms).
```

For categories 1 to 4 you can answer y (remove all), n (keep all), or s (decide for each group individually); for the waters the answer is y or n. Any other answer is rejected and the question is repeated.

```text
Enter a command: het

Hetero groups in '02-4E43-chainA.pdb':
    Buffer ions: 1 | Crystallisation additives: 6 | Metal ions: none | Other hetero groups: none | Crystal waters: 86

(1) Buffer ions
    Buffer and salt ions (for example, sulfate, SO4) come from the
    crystallisation solution and are normally removed.
Buffer ions in '02-4E43-chainA.pdb':
    ACT | Chains: A | Count: 1
Remove the 1 buffer ion? [y/n/s] (y)

(2) Crystallisation additives
    Cryoprotectants, precipitants and other additives of the
    crystallisation solution (for example, glycerol, GOL, or ethylene
    glycol, EDO) are not part of the biological system and are almost
    always removed.
Crystallisation additives in '02-4E43-chainA.pdb':
    DMS | Chains: A | Count: 2
    GOL | Chains: A | Count: 4
Remove the 6 crystallisation additives? [y/n/s] (y)

(5) Crystal waters
    Removing the crystal waters is optional and is useful before docking.
    After docking, the waters can be put back, except those in short
    contact with the docked ligand (see the 'shortcon' command).
    Removed waters are saved in a separate file for later use.
Crystal waters in '02-4E43-chainA.pdb': 86
No crystal water is coordinated to a metal ion (within 3.0 Å).
Remove the 86 crystal waters? [y/n] (n) y
The removed crystal waters will be saved in 'HOH.pdb'.
Press Enter to accept this name, or enter another file name:
Suggested output file name: '03-4E43-HetRemoved.pdb'
Press Enter to accept it, type 'o' to overwrite '02-4E43-chainA.pdb', or enter another name:
Removed: 1 buffer ion, 6 crystallisation additives, 86 crystal waters (122 atoms).
The structure has been written to '03-4E43-HetRemoved.pdb'.
The removed crystal waters have been saved in 'HOH.pdb'.
The program now operates on '03-4E43-HetRemoved.pdb' (786 atoms).
```

Notes:

- Modified residues that are part of a protein chain (for example selenomethionine, MSE) are listed separately and are never removed. They are recognised as HETATM residues located before the TER record of their chain or, in files without TER records, as residues that are peptide-bonded to the chain.
- The selected groups are removed from every model of the file, together with their ANISOU records and the CONECT records that refer to them. All other records are written unchanged.
- The suggested output file name has the next step prefix and the label HetRemoved (for example 03-1ubq-HetRemoved.pdb). The program continues with the file written, as after every command that writes a PDB file.
- If the water file already exists, the program says that it will be overwritten before you confirm the name. The water file must be different from the opened file and from the output file.
- If nothing is selected for removal, no file is written.

### 🧩 Missing residues and atoms (missing)

The missing command reports the residues and atoms that are missing from the structure, and rebuilds missing residues (on request) and missing side-chain atoms. The example shows PDB entry 2XHE, with the gaps inside the chains selected for rebuilding:

```text
Enter a command: missing

Missing residues (REMARK 465): 142
    1. Chain A 510-560: 51 residues, gap inside the chain (28.8 Å between its ends) -- cannot be rebuilt: longer than 30 residues; use a dedicated modelling program
    2. Chain A 618-649: 32 residues, at the C-terminus -- cannot be rebuilt: a neighbouring residue has an incomplete backbone
    3. Chain B 1: 1 residue, at the N-terminus
    4. Chain B 16-38: 23 residues, gap inside the chain (28.4 Å between its ends) -- long loop
    5. Chain B 193-209: 17 residues, gap inside the chain (14.2 Å between its ends) -- long loop
    6. Chain B 262-279: 18 residues, at the C-terminus

Residues with missing atoms (REMARK 470): 1
    ALA A 617: CA C O CB

Missing residues are normally left out, especially at the chain termini.
If you rebuild them, a gap inside a chain is built as a loop that connects
both of its ends, and a terminal run as a free tail. Both have ideal
geometry and avoid short contacts, but their conformation is not a prediction:
treat them as a starting model, above all loops longer than 12 residues.
Rebuild missing residues? [n = none, g = gaps inside the chains, a = all, s = select] (n) g

Building the backbone of the missing residues ...
    Chain B 16-38: built 23 residues; closure error 0.05 Å; backbone atoms in short contact: 0
    Chain B 193-209: built 17 residues; closure error 0.04 Å; backbone atoms in short contact: 1

Residues with missing side-chain atoms (including the residues just built): 35
    PRO B 16: CB CG CD
    ...
Residues with missing backbone atoms (not rebuilt): 1
    ALA A 617: CA C O CB

Rebuild the missing side-chain atoms of 35 residues? (y)

Rebuilding the side chains ...
    (35 residues rebuilt; only those with a short contact are listed.)
Suggested output file name: '01-2XHE-rebuilt.pdb'
Press Enter to accept it, type 'o' to overwrite '2XHE.pdb', or enter another name:
Built 40 missing residues, rebuilt 118 side-chain atoms in 35 residues.
The atoms have been renumbered consecutively.
Warning: the backbone still has short contacts in Chain B 193-209.
The rebuilt atoms have ideal bond lengths and angles, and their conformations
were chosen only to avoid short contacts. Refine them by energy minimisation
before production calculations.
The structure has been written to '01-2XHE-rebuilt.pdb'.
The program now operates on '01-2XHE-rebuilt.pdb' (6593 atoms).
```

1\. Report. The command lists the runs of missing residues (REMARK 465), numbered, with their length and position: at the N-terminus, at the C-terminus, or as a gap inside the chain, with the distance between the two ends of the gap. It also lists the residues with missing atoms (REMARK 470). If the opened file has no REMARK records, for example because it has been tidied, the command says so and asks for the name of the original PDB file that still contains them. Press Enter to skip this; the missing residues are then unknown and cannot be rebuilt, but missing side-chain atoms are still found from the coordinates.

2\. Missing residues. Missing residues are normally left out, especially at the chain termini, so the default answer is n. The choices are:

- n (default): rebuild no missing residues.
- g: rebuild the gaps inside the chains.
- a: rebuild all runs, including those at the chain termini.
- s: decide for each run.

How missing residues are built:

- A gap inside a chain is built as a loop with ideal backbone geometry. The loop is grown residue by residue from the residue before the gap, choosing backbone torsion angles from the common conformations that avoid short contacts, and is then closed exactly onto the residue after the gap by small rotations of its torsion angles (cyclic coordinate descent). Many loops are built in this way; the one with the fewest short contacts is kept and refined further.
- A run at a chain terminus is built as a free tail in an extended conformation that avoids short contacts and points away from the structure.
- The new residues get the residue names and numbers of REMARK 465. Their side chains are then added in step 3, like any other missing side chain.
- For each run the command reports the closure error of the loop (the distance by which the loop misses the far end; normally below 0.1 Å) and the number of backbone atoms left in short contact.
- The REMARK 465 and 470 entries of rebuilt residues are removed from the output file, and a TER record inside a rebuilt gap is removed.

A run is not rebuilt, and the reason is shown, if it is a gap of more than 30 residues, if its ends are too far apart for the number of missing residues, if it contains a non-standard residue, if a neighbouring residue has an incomplete backbone, or if the residue numbers next to it do not match the structure (for example after renumbering).

Reliability. The rebuilt residues have correct geometry and connectivity, but their conformation is not a prediction. In tests on real structures, loops of up to about 6 residues were usually within about 1 Å of the crystal structure, because the two ends leave little freedom; longer loops and tails often differed by several ångströms. Loops of more than 12 residues are marked as long. Treat rebuilt residues as a starting model and refine them by energy minimisation and equilibration; for long loops, a dedicated modelling program is the better choice.

3\. Missing side-chain atoms. The command compares every amino-acid residue with the complete side chain of its residue type, lists the residues with missing side-chain atoms (including residues just built), and asks whether to rebuild them (default: yes).

- Existing atoms are not moved. Each new atom is placed with ideal bond length, bond angle, and fixed torsion angles (median values from well-resolved crystal structures). The one exception: if an atom inside the side chain is missing while atoms beyond it are present (for example CG missing, CD present), the atoms beyond it are rebuilt as well, because they would not fit the new atom. If only CB is missing, the rest of the side chain is kept.
- Free side-chain torsion angles (chi angles) that are already defined by existing atoms are kept. The others are sampled over their preferred values, and the conformation with the largest clearance from the surrounding atoms is chosen. If a short contact remains, the residue is built again on a finer torsion grid, with all other rebuilt atoms in place.
- A short contact is a distance below 3.0 Å between two non-polar atoms, 2.8 Å between a polar (N, O) and a non-polar atom, and 2.4 Å between two polar atoms, which can form a hydrogen bond. These limits lie at the lower end of the distances found in crystal structures. The surroundings include all protein atoms, hetero groups, and waters.
- Crystal waters are sometimes modelled in the space of a disordered side chain. If a rebuilt side chain cannot avoid such a water, the command names the water and asks whether to remove it (default: yes).
- For each residue the command reports the rebuilt atoms and their tightest contact, and marks any residue that still has a short contact. If more than 30 residues are rebuilt, only the marked ones are listed.
- The new atoms get an occupancy of 1.00 and the average temperature factor of the residue (for new residues, of the neighbouring residues). The atoms are renumbered consecutively, and CONECT records are updated.

Limitations:

- Conformations are chosen only to avoid short contacts, not by an energy function. Refine all rebuilt atoms by energy minimisation before production calculations.
- Residues with missing backbone atoms (N, CA, C, or O) are listed but not rebuilt.
- Only the 20 standard amino acids and their protonation variants (HID, HIE, HIP, CYX, CYM, ASH, GLH, LYN) are handled; modified residues and hetero groups are not. The atom names CD (isoleucine) and OT1 (C-terminal oxygen) of other naming conventions are recognised.
- Only heavy atoms are rebuilt. If the structure already contains hydrogen atoms, add the hydrogens of the rebuilt atoms afterwards.
- Files with several models are reported but not rebuilt.
- If a residue has alternate locations, the first one is used; resolve them with the occ command first.

### 📐 Structural analysis

rmsd — Calculates the root-mean-square deviation (RMSD) between the opened structure and a second PDB file, both for the coordinates as they are and after a least-squares superposition, that is, after one structure has been rotated and shifted as a rigid body onto the other (since version 01.49; earlier versions compared the coordinates as they are and required the same atoms in the same order). The opened structure is not changed, and the command does not start a new step of the numbered series. Enter the name of the second PDB file; pressing Enter cancels the command. The example compares the two chains of PDB entry 1HET, each extracted with the chain command; the two chains are related by a rotation of about 180°:

```text
Enter a command: rmsd
Enter the name of the second PDB file (press Enter to cancel): 01-1het-chainB.pdb

Both files hold water molecules, and 684 water molecules were matched. Water
molecules correspond to each other only if the two files describe the same
system; in two different crystal structures they are numbered independently.
Compare the water molecules as well? (n)

The second structure can be superposed on the opened one before the RMSD is
calculated: it is rotated and shifted as a rigid body until the RMSD of the
chosen atoms is as low as possible (a least-squares superposition). This is
needed if the two structures are not in the same frame.
    e   every line of the table on its own atoms: the lowest RMSD that a
        rotation and a shift can give for these atoms (the default)
    b   on the backbone atoms (N, CA, C, O)
    c   on the CA atoms
    h   on the non-hydrogen atoms
    a   on all atoms
    n   no superposition: the coordinates are compared as they are
With b, c, h or a, all lines of the table are given in the frame of that one
superposition.
Superpose on which atoms? [e, b, c, h, a or n] (e)

'01-1het-chainA.pdb' has alternate locations; the first location of every atom
is used.
'01-1het-chainB.pdb' has alternate locations; the first location of every atom
is used.
Atoms matched: 3523 (of 3591 in '01-1het-chainA.pdb' and 3531 in
'01-1het-chainB.pdb'), by residue number and atom name; the chain identifiers
of the two files differ.
Atoms of '01-1het-chainA.pdb' without a partner in the other file: 68 (68 in
water molecules).
Atoms of '01-1het-chainB.pdb' without a partner in the other file: 8 (8 other
atoms, in MRD B 404).
The 684 water molecules that the two files have in common were left out of the
comparison.
Superposition on the backbone atoms (1496 atoms): the second structure is
rotated by 179.8° and the centre of these atoms is shifted by 42.9 Å. This
superposition is used for the list of residues and for the superposed
structure.

RMSD between '01-1het-chainA.pdb' and '01-1het-chainB.pdb' (Å):
  Atoms                     Number   As they are   Superposed
  All atoms                   2839        56.733        0.557
  Non-hydrogen atoms          2839        56.733        0.557
  Backbone (N, CA, C, O)      1496        56.321        0.170
  CA atoms                     374        56.383        0.165
'As they are' compares the coordinates of the two files directly, which is
meaningful only if the two structures are in the same frame. 'Superposed' is
the value after the second structure was moved onto the opened one by a
least-squares superposition on the atoms of that line, so every line has its
own superposition and shows the lowest RMSD of its atoms. The atoms have equal
weights.

Residues with the largest deviations (non-hydrogen atoms; 'Largest' is the
largest deviation of one atom of the residue; 'Superposed' and 'Largest' are
for the second structure superposed on the backbone atoms):
  Residue       Atoms   As they are   Superposed   Largest  (atom)
  LYS A 330         9        44.416        3.132     6.449  NZ
  GLU A 357         9        77.614        3.015     6.010  OE2
  GLU A 366         9        68.749        2.495     5.522  OE2
  GLU A 256         9        47.357        2.349     4.744  OE2
  [6 more rows]

Enter the name of the file for the deviations of all 378 residues
(default: rmsd.txt, 0 = do not save):
The deviations have been written to 'rmsd.txt'.
Write '01-1het-chainB.pdb' superposed on '01-1het-chainA.pdb' to a PDB file
(superposition on the backbone atoms)? (n) y
Enter the name of the output file (default: 01-1het-chainB-superposed.pdb):
The superposed structure has been written to '01-1het-chainB-superposed.pdb'.
The records that describe the crystal frame (CRYST1, SCALE, ORIGX, MTRIX,
ANISOU, REMARK 290 and REMARK 350) were left out of it. The program still
operates on '01-1het-chainA.pdb'.
```

- Matching of the atoms. If the two files hold the same atoms in the same order, the atoms are compared one by one. Otherwise the residues of the two files are paired, and the atoms of each pair of residues are compared by their names. The files may therefore differ in the order and in the number of their atoms, for example a structure with and without hydrogen atoms, water molecules or ligands. The residues are paired by chain identifier and residue number; if the chain identifiers differ, by residue number alone; and if the residue numbers differ as well (tleap, for example, numbers the residues from 1), by their order in the files. Pairing by order requires the same number of residues in both files, with the same names in at least 90% of them; it is tried for all residues, then without the water molecules, and then for the amino-acid residues only. The way that pairs the most atoms of residues with the same name is used. The command says which way was used, how many atoms were matched, and which atoms of each file have no partner in the other.
- Residue and atom names. Protonation variants count as the same residue (for example HIS, HID, HIE and HIP, also under their CHARMM and GROMACS names). Residues that have different names in the two files, for example at a mutation, are named, and only their atoms with the same names are compared. If more than half of the paired residues have different names, the two files are not compared, and the command says so. Atom names of other conventions are recognised: 1HD2 for HD21, CD for CD1 of isoleucine, OT1 and OT2 for O and OXT, and OW, OH2, HW1 and HW2 for the atoms of water.
- Water molecules. Water molecules correspond to each other only if the two files describe the same system; in two different crystal structures they are numbered independently. If both files hold water molecules, the command therefore asks whether to compare them. The default answer is yes if the two files hold the same atoms in the same order, and no otherwise.
- Superposition (the choice of the atoms since version 01.50). Two structures are often not in the same frame: one of them is shifted or rotated as a whole, for example another crystal form, another chain, or a structure that was moved by a program. The second structure is therefore superposed on the opened one before the RMSD is calculated: it is rotated and shifted as a rigid body until the RMSD of the chosen atoms is as low as possible (a least-squares superposition by the quaternion method of Horn; the structure itself is not changed). The command asks on which atoms: e, every line of the table on its own atoms (the default); b, the backbone atoms; c, the CA atoms; h, the non-hydrogen atoms; a, all atoms; or n, no superposition. Only the choices with three atoms or more are offered. With e, every line of the table shows the lowest RMSD that a rotation and a shift can give for its atoms. With b, c, h or a, all lines are given in the frame of that one superposition; superposing on the backbone, for example, shows how much the side chains or a ligand deviate when the backbones coincide. The command reports the rigid-body motion: the angle of the rotation and the shift of the centre of the superposed atoms.
- No superposition (n). Only the coordinates as they are are compared. This is the right choice if the two structures are in the same frame and a shift of the whole structure is to count, for example before and after an energy minimisation. If the structures do not seem to be in the same frame (a superposition on the backbone atoms would lower the RMSD by more than 0.5 Å and to less than half; program defaults), a note says so and gives the RMSD that the superposition would give.
- The table gives the RMSD for all compared atoms, for the non-hydrogen atoms, for the backbone atoms (N, CA, C and O of the residues that have the atoms N, CA and C) and for the CA atoms. As they are: the coordinates of the two files are compared directly; it is the value that earlier versions printed, now with three decimals. Superposed: the value after the superposition that was chosen. All atoms have equal weights. With e, a line with fewer than three atoms shows a dash.
- Deviations of the residues. Below the table, the ten residues with the largest deviations are listed, for their non-hydrogen atoms: the RMSD as they are, the RMSD after the superposition, and the largest deviation of one atom of the residue, with its name. The superposition is the one that was chosen; with e, it is the superposition on the backbone atoms (on the non-hydrogen atoms or on all atoms, if the structures have fewer than three backbone atoms in common, for example a nucleic acid). The deviations of all residues are written to a file, together with the table and the notes on the matching and the superposition (default rmsd.txt; answer 0 to skip it).
- Superposed structure. Unless no superposition was chosen, the second structure can be written to a PDB file in the frame of the opened one (default: no), with the superposition used for the list of residues. The suggested name ends in -superposed.pdb. All models of the file are moved. The records that describe the crystal frame (CRYST1, SCALE, ORIGX, MTRIX, ANISOU, REMARK 290 and REMARK 350) are left out, because they do not apply to the moved coordinates. Such a file brings, for example, the ligand or the water molecules of another structure into the frame of the opened one.
- Limits. Of each file, the first model and the first alternate location of every atom are used, and the command says so. Atoms that are equivalent by symmetry (for example OD1 and OD2 of Asp, or CD1 and CD2 of Phe) are compared by their names, so a group that is turned by 180° counts as a deviation. The residues are not aligned by sequence: files whose residue numbers differ are matched only if they hold the same residues in the same order. In a file with more than 9999 residues the residue numbers start again from a low number; a drop of the residue number by more than 5000 inside one chain is taken as such a new start, so that these residues are kept apart. Only PDB files are read.

The command was checked against an independent calculation (singular-value decomposition with NumPy) on 15 pairs of files made from PDB entries 1UBQ, 1D3Z, 1HET, 4E43, 1BNA and 1WCG: copies with random displacements, rotated and shifted copies, files without chain identifiers, with other residue numbers, without water and with another atom order, an X-ray structure against an NMR structure with hydrogen atoms, and a system of 54384 atoms. Every pair was run with every choice of the superposition (88 runs). All values of the tables agree to the three decimals shown, and the angles of rotation and the shifts agree to the one decimal shown; copies that were rotated by 0.9, 1.3 and 0.7 rad are reported as rotated by 51.6°, 74.5° and 40.1°. A rotated and shifted copy gives 0.001 Å after superposition (the precision of the coordinates). For two files with the same atoms in the same frame, the value for all atoms as they are is that of version 01.48 (0.527 against 0.53 Å in the test), and the second structure written by the command gives, as it is, the RMSD of the superposition that was used. The translation of atom names was tested on constructed files only, not on files written by tleap, GROMACS or CHARMM.

charge — Sums the partial charges stored in columns 55–64 of the PDB file (the occupancy/temperature-factor field, as written by some charge-assignment tools). A warning is printed if no numeric charges are found there.

chain — Lists the chains of the opened structure, with the number of residues and their numbering range, the hetero groups, and the water molecules of each chain, and then extracts the chain or chains you select into a new PDB file. To select several chains, enter their identifiers separated by spaces or commas (for example A C or A,C); pressing Enter selects the first chain. If a chain you enter does not exist, the program lists the available chains and asks again. The output contains the ATOM/HETATM records of the selected chains in their original order, together with the TER records that terminate those chains. The header of the file (the REMARK, SSBOND, LINK, CRYST1 and other records before the coordinates) is kept, so that the missing, cys and shortcon commands can read it later without asking for the original PDB file. Header records that belong to a removed chain (its SEQRES, HET, HELIX, SHEET, SITE, CISPEP and MODRES records and its lines in REMARK 465 and REMARK 470) are left out; an SSBOND or LINK record is kept if one of its two chains is selected, so that cys still sees a partner that is no longer in the structure. The ANISOU and CONECT records are left out. Remove the header with the tidy command at the end of the set-up. The suggested output name carries the selected chains (for example 02-1ubq-chainA.pdb or 01-4JSV-chainAC.pdb).

```text
Enter a command: chain
Chains in '4JSV.pdb':
    Chain B: 1058 residues (1385-2549), 4 hetero groups
    Chain D: 317 residues (8-324)
    Chain A: 1058 residues (1385-2549), 4 hetero groups
    Chain C: 317 residues (8-324)
Enter the chain(s) to extract, for example B or B D (default: B): A C
Suggested output file name: '01-4JSV-chainAC.pdb'
```

occ — Lists the residues and atoms that carry alternate-location indicators, and can resolve them. Each residue is identified by its chain and residue number, so the same residue in two chains is treated separately. If you choose to remove the other conformations, the atoms of each affected residue are shown with their serial number, name, alternate-location label, occupancy, and temperature factor, followed by the conformations ranked by average occupancy (the example is from PDB entry 4E43):

```text
Residue: ILE B 84
  1428 CA    A   0.60  10.22
  1432 CB    A   0.60  10.50
  1434 CG1   A   0.60  10.58
  1436 CG2   A   0.60  10.68
  1438 CD1   A   0.60  12.02
  1429 CA    B   0.40  10.33
  1433 CB    B   0.40  10.20
  1435 CG1   B   0.40  11.17
  1437 CG2   B   0.40  10.76
  1439 CD1   B   0.40  12.18

Conformation 1 (A), average occ =     0.60
Conformation 2 (B), average occ =     0.40
Keep conformation 1? (y)
```

- With two conformations, press Enter (or y) to keep the first, or answer n to keep the second. With three or more, enter the number of the conformation to keep; the default is the one with the highest average occupancy.
- If the conformations of a position are different residues (for example GLY as conformation A and SER as conformation B), they are shown together, with the residue name of each conformation, and only the selected residue is kept.
- If the selected conformation lacks atoms that another conformation of the same residue has (for example a third side-chain conformation that shares the backbone of the second), these atoms are taken from that conformation, and the command says so.
- A residue that is present in one conformation only is kept.
- In the cleaned file the alternate-location column is blank, the ANISOU records of removed atoms are removed, and CONECT records no longer refer to removed atoms. The occupancies of the kept atoms are not changed, and the atoms are not renumbered.

shortcon — Shows the short contacts of the opened structure and removes the water molecules involved in them. Short contacts are atoms that are too close to each other. The command uses three criteria (distances in Å; H is a hydrogen atom and X any other atom):

- Overlapping atoms: H–H closer than 1.40, X–H closer than 0.95, or X–X closer than 1.15. These distances are shorter than a chemical bond, so the two atoms lie almost on top of each other. Every pair of atoms is tested. These are the original limits of the program; no published origin is known for them.
- Close contacts: two non-hydrogen atoms closer than 2.20, or two atoms of which one or both are hydrogens closer than 1.60. These are the limits of the wwPDB (REMARK 500 of the PDB format and the symmetry clashes of the wwPDB validation reports). They apply to atoms of different residues that are not bonded to each other: peptide, nucleotide and disulfide links, the bonds given in LINK and CONECT records, and the atoms next to such a bond are left out. Hydrogen bonds (a hydrogen on N or O that points at an N or O atom) are not counted either, because they can be as short as about 1.5 Å in a structure with hydrogens.
- Metal – water: a water closer to a metal ion than the usual metal–water distance minus 0.40. The usual distances are those of Harding (2006): Na 2.41, Mg 2.07, K 2.81, Ca 2.39, Mn 2.19, Fe 2.09, Co 2.09, Cu 2.13 and Zn 2.09 Å; 2.09 Å is used for other metals. All other contacts of metal ions are coordination bonds and are not counted.

Short contacts are best examined after the alternate locations have been resolved, because most short contacts of a crystal structure arise from them. If the opened structure still has alternate locations, shortcon therefore starts with a warning and asks whether to continue (default: no); resolve them first with the occ command:

```text
Warning: the structure still has alternate locations (68 atoms in 7 residues).
Most short contacts arise from alternate locations, so it is better to resolve
them first with the 'occ' command and to look for short contacts afterwards.
Continue with the short contacts anyway? (n)
```

The command first asks whether stricter limits are to be applied for water molecules (default: no). This is useful after docking or after placing waters. With the stricter limits, a water closer than 2.5 Å to a carbon atom is also a close contact, and waters closer than 2.4 Å to N, O or another water, or closer than 2.8 Å to C or S, are listed for inspection; nothing is removed for the latter. The example shows a structure to which overlapping waters were added for the test (the table of symmetry contacts is shortened here):

```text
Enter a command: shortcon

Short contacts are atoms that are too close to each other.
Criteria (distances in Å; H = hydrogen atom, X = any other atom):
  Overlapping atoms  H-H < 1.40,  X-H < 0.95,  X-X < 1.15
                     Closer than a chemical bond; any two atoms.
  Close contacts     X-X < 2.20,  X-H and H-H < 1.60
                     The wwPDB limits; non-bonded atoms of different residues.
                     Hydrogen bonds (N-H or O-H to N or O) are not counted.
  Metal - water      A water closer to a metal ion than the usual distance
                     minus 0.40 (for example 1.67 for Mg). Other contacts of
                     metal ions are coordination bonds and are not counted.

Stricter limits can be added for water molecules, which is useful after docking
or after placing waters. A water closer than 2.5 Å to a carbon atom is then also
in close contact, and waters closer than 2.4 Å to N, O or another water, or
closer than 2.8 Å to C or S, are listed for inspection.
Apply the stricter limits for water molecules? (n)
Short contacts in 'w1.pdb':
    Water - water: 5 | Water - other atoms: 8 | Other contacts: 1

Water - water: 5
Atom 1                    Atom 2                    Distance (Å)  Kind
  9002 O    HOH A   902    9003 O    HOH A   903     1.000      overlap
  9004 O    HOH A   904    9005 O    HOH A   905     1.000      overlap
  9004 O    HOH A   904    9006 O    HOH A   906     2.000      close
  9005 O    HOH A   905    9006 O    HOH A   906     1.000      overlap
  9010 O    HOH A   909    9011 O    HOH A   910     1.200      close

Water - other atoms: 8
Atom 1                    Atom 2                    Distance (Å)  Kind
    23 CG   LEU A     4    9001 O    HOH A   901     1.350      close
    24 CD1  LEU A     4    9001 O    HOH A   901     0.800      overlap
  1531 N    FOL A   187    9007 O    HOH A   907     1.595      close
  1532 CA   FOL A   187    9007 O    HOH A   907     0.635      overlap
  1533 CB   FOL A   187    9007 O    HOH A   907     1.613      close
  1538 CT   FOL A   187    9007 O    HOH A   907     0.911      overlap
  1539 O1   FOL A   187    9007 O    HOH A   907     1.910      close
  1540 O2   FOL A   187    9007 O    HOH A   907     1.900      close

Other contacts: 1
Atom 1                    Atom 2                    Distance (Å)  Kind
  9012 O    HOH A   911    9013 H1   HOH A   911     0.600      overlap

Contacts with symmetry copies of the structure: 18
Atom 1                    Symmetry copy of          Distance (Å)  Kind
   569 C    LEU A    73    9002 O    HOH A   902     1.156      symmetry
   569 C    LEU A    73    9003 O    HOH A   903     1.633      symmetry
   570 O    LEU A    73    9002 O    HOH A   902     0.523      symmetry
   570 O    LEU A    73    9003 O    HOH A   903     0.504      symmetry
[14 more rows]

The contacts with symmetry copies involve the neighbouring molecules of the
crystal, which are absent from a model of the structure on its own. Nothing is
removed for them.

Enter the name of the report file (default: shortcon.txt, 0 = do not save):
The short-contact report has been written to 'shortcon.txt'.

Other contacts: 1. These cannot be solved by removing a water molecule.
Inspect them: overlapping atoms of the protein or of a ligand usually need a
corrected model or an energy minimisation. A covalent bond between two residues
that is not given in a LINK or CONECT record (for example a glycosidic bond) is
also listed here and needs no treatment.

Water molecules in short contact: 9. Removing 6 of them clears these contacts
(of two waters in contact with each other, only one is removed):
    HOH A 901
    HOH A 903
    HOH A 905
    HOH A 906
    HOH A 907
    HOH A 910

The waters are shown one by one with their short contacts. For each, answer y to
remove it, n to keep it, or a to remove it and all the waters that follow.

HOH A 901 (occupancy 1.00, temperature factor 30.00)
    O    -     23 CG   LEU A     4   1.350 Å  close
    O    -     24 CD1  LEU A     4   0.800 Å  overlap
Remove HOH A 901? [y = yes, n = no, a = yes to all that follow] (y)
HOH A 903 (occupancy 0.50, temperature factor 30.00)
    O    -   9002 O    HOH A   902   1.000 Å  overlap
Remove HOH A 903? [y = yes, n = no, a = yes to all that follow] (y)
HOH A 905 (occupancy 1.00, temperature factor 30.00)
    O    -   9004 O    HOH A   904   1.000 Å  overlap
    O    -   9006 O    HOH A   906   1.000 Å  overlap
Remove HOH A 905? [y = yes, n = no, a = yes to all that follow] (y) n
HOH A 906 (occupancy 1.00, temperature factor 30.00)
    O    -   9004 O    HOH A   904   2.000 Å  close
    O    -   9005 O    HOH A   905   1.000 Å  overlap
Remove HOH A 906? [y = yes, n = no, a = yes to all that follow] (y) a
Water molecules to be removed: 6
    HOH A 901
    HOH A 903
    HOH A 904
    HOH A 906
    HOH A 907
    HOH A 910
Suggested output file name: '01-w1-NoShortContacts.pdb'
Press Enter to accept it, type 'o' to overwrite 'w1.pdb', or enter another name:
Removed 6 water molecules (6 atoms). Short contacts left: 1.
The structure has been written to '01-w1-NoShortContacts.pdb'.
The program now operates on '01-w1-NoShortContacts.pdb' (1795 atoms).
```

- The contacts are shown in three groups: water–water, water–other atoms, and other contacts. The column Kind tells which criterion was met: overlap, close or metal. On screen each group is limited to 40 lines; the report file (default shortcon.txt; answer 0 to skip it) contains all of them, together with the criteria.
- Every water in short contact with a protein or ligand atom is proposed for removal. Of two waters in contact with each other only one is removed: the one with more water contacts, and among equals the one with the lower occupancy, then the higher temperature factor.
- The proposed waters are listed and then shown one by one, each with its occupancy, its temperature factor and the short contacts it is involved in (partner atom, distance and kind). For each water, answer y (or press Enter) to remove it, n to keep it, or a to remove it and all the waters that follow without further questions. If you keep a water that is in contact with another water, that other water is offered for removal instead. The waters you accepted are listed again and removed; their ANISOU records are removed too, and CONECT records no longer refer to them. If you keep all of them, no file is written. The suggested output name has the label NoShortContacts, and the program continues with that file.
- Other contacts, including a contact inside one residue, cannot be solved by removing a water. They are reported so that you can inspect them; overlapping protein or ligand atoms usually need a corrected model or an energy minimisation. A covalent bond between two residues that is not given in a LINK or CONECT record (for example a glycosidic bond, or any such bond in a tidied file, which has no LINK records) is also listed here and needs no treatment.
- Possible metal ions modelled as water: a water that has two or more oxygen atoms between 1.8 and 2.2 Å, and no other contact, is probably a metal ion (for example Mg, Na or Zn). Its contacts are listed in a separate group, and neither this “water” nor its neighbours are removed for them. Compare such a site with the crystallographic article.
- Water contacts to inspect: with the stricter limits, the waters inside the 2.4 and 2.8 Å limits are listed in a separate group with the kind inspect.
- Contacts with symmetry copies of the structure: if the file has a unit cell (CRYST1) and symmetry operators (REMARK 290), the close contacts between the structure and the neighbouring molecules of the crystal are listed as well (wwPDB limits; metal ions and atoms closer than 0.15 Å to their own copy, which lie on a special position, are left out). The second atom of each line belongs to the symmetry copy. These neighbours are absent from a model of the structure on its own, so nothing is removed for them. A tidied file has no REMARK records; run shortcon on the original file to see these contacts.
- Short distances between atoms of different alternate locations are counted separately and are not treated as contacts, because such atoms are never present at the same time; use the occ command to keep one conformation. The same holds for two partially occupied atoms whose occupancies add up to less than 1.
- In a file with several models only the first model is examined, and no waters are removed.
- The former name of the command, short con, is still accepted.

Sources of the limits: wwPDB, PDB File Format version 3.2 (REMARK 500) and the user guide to the wwPDB X-ray validation reports (close contacts 2.2 and 1.6 Å; special positions 0.15 Å); M. M. Harding, Acta Cryst. D62 (2006) 678 (metal–water distances); P. Emsley and K. Cowtan, Acta Cryst. D60 (2004) 2126, and J. Lee and S.-H. Kim, Protein Sci. 18 (2009) 1370 (2.4 Å as the shortest distance from a water to N, O or another water); WHAT IF bump check, R. W. W. Hooft et al., Nature 381 (1996) 272, with the radii of A. Bondi, J. Phys. Chem. 68 (1964) 441 (2.8 Å for water to C or S, derived here from the rule; not a published value); M. G. Prisant et al., Protein Sci. 29 (2020) 315 (waters that are probably ions). The 2.5 Å limit for water to carbon and the 1.8 Å lower limit for a possible ion are choices of this program.

### 📏 Geometric calculations

dist, ang, tor — Report the distance between two atoms, the bond angle defined by three atoms, or the torsion (dihedral) angle defined by four atoms. Atoms are identified by the serial numbers in the PDB file.

### 🎯 Cap centre

Solvated systems prepared for QM/MM or MD calculations are often enclosed in a spherical solvent cap (a water droplet). The cap centre command locates the centre of this cap and can move it — that is, translate the whole structure — to a chosen position, which is convenient when a subsequent program expects the cap to be centred at the origin.

The cap centre is defined as the centre of the smallest axis-aligned box enclosing all ATOM/HETATM atoms (the midpoint of the coordinate extents along each axis), which estimates the centre of the enclosing solvent cap. The command reports:

- the Cartesian coordinates of the cap centre;
- Largest distance — the largest distance from the cap centre to any atom, i.e. the effective cap radius;
- the atom closest to the cap centre, with its serial number, atom name, residue name and number, coordinates, and distance from the centre.

Example:

```text
Enter a command: cap centre

The cap centre is:     31.435  -34.851   -4.280
Largest distance:      29.948

The closest atom is  748N6
DA     24    31.574  -34.967   -5.513
Distance from the cap centre: 1.246

Do you want to move the cap centre to a new position? (n) y
Enter the new cap centre coordinates as x y z (default: 0.000 0.000 0.000):
Enter the name of the output PDB file (press Enter to overwrite the opened file): centred.pdb
The cap centre has been moved to    0.000    0.000    0.000
The translated structure has been written to 'centred.pdb'.
```

If you choose to move the cap centre, the default destination is the origin, 0.000 0.000 0.000; alternatively, enter any x y z coordinates (invalid input is rejected and the prompt is repeated). The command is also accepted with the spelling cap center. Every atom of the structure is translated so that the cap centre coincides with the chosen point, the translated structure is written to the output file, and the program continues to operate on the translated structure, so subsequent commands use the updated coordinates.

### ⚙️ Stereochemical modifications

ile, thr — Invert the configuration of the Cβ atom of isoleucine (3S → 3R) or threonine (3R → 3S) residues: L-Ile becomes L-allo-Ile and L-Thr becomes L-allo-Thr, and the reverse. The configuration of Cα is not changed. You can convert all residues of the type or a comma-separated list of residue numbers. For every residue the command reports the configuration before and after, what was moved, and the shortest contact of the moved atoms; it checks that the configuration has really changed. The residue names are not changed. Two kinds of method are offered.

Exchange of two groups (the default). Two of the groups bonded to CB change places. Each group (an atom bonded to CB with everything attached to it, for example CG1 with CD1 and their hydrogens) is rotated as a rigid body about CB into the direction of the other, so that all bond lengths and the angles at CB keep their values, and is then turned about its new bond to CB into the orientation with the longest shortest contact to the surrounding atoms. The structure has an ideal geometry at once.

- g — the two γ groups: CG1 and CG2 in Ile, OG1 and CG2 in Thr. HB stays in place, so this also works for a structure without hydrogens. Both positions were occupied by a non-hydrogen atom before, so this exchange usually gives the fewest short contacts; in Ile only CD1 takes a new place.
- m — HB and the methyl group CG2; o — HB and the other γ group. A group that takes the place of a hydrogen needs room that may not be there. These need the hydrogen on CB.
- a — automatic (the default): the possible exchanges are tried and the one with the fewest short contacts is used.

Moving CB (c). CB and HB are mirrored in the plane of the three other atoms bonded to CB (CA and the two γ atoms); CB moves by about 1 Å. No group changes place, so no new contacts arise and the side chain keeps its packing, but the angles at CA and at the γ atoms are distorted (N–CA–CB and C–CA–CB between about 80° and 130°) until the energy is minimised with all atoms free.

In the reported contacts, a distance is marked as short if it is below 3.0 Å for two non-hydrogen atoms, 2.4 Å if one atom is a hydrogen and 1.8 Å between two hydrogens. Atoms within three bonds of the moved group are not counted. An energy minimisation is recommended after either method. Example (ubiquitin with hydrogens added):

```text
Enter a command: ile

The configuration of CB is inverted by exchanging two of the groups
bonded to it: L-Ile becomes L-allo-Ile, and the reverse. The configuration
of CA and all other atoms stay as they are. The exchanged groups are moved
as rigid bodies, so that the bond lengths and the angles at CB keep their
values, and each group is turned about its new bond to avoid short contacts.

The groups that can be exchanged are:
    g   the two gamma groups, CG1 and CG2 (with the atoms bonded to
        them). HB stays in place, so the structure needs no hydrogens.
    m   HB and the methyl group CG2
    o   HB and the other gamma group (CG1)
    a   the pair that gives the fewest short contacts (the default)
A group that takes the place of another may come into short contact with
neighbouring atoms; the shortest contact is reported for every residue.

Alternatively, no group changes place:
    c   CB and HB are moved through the plane of CA, CG1 and CG2.
        All other atoms stay where they are, so no new contacts arise,
        but the angles at CA, CG1 and CG2 are distorted (by up to about
        40 degrees) until the energy is minimised with all atoms free.
An energy minimisation is recommended after either method.

The ILE residues of 'ubq_h.pdb' have hydrogen atoms: all methods can be used,
and the hydrogens are moved with their groups.
Which method? [a, g, m, o or c] (a)
Do you want to convert all ILE residues? (y/n): n
Enter the residue numbers to modify (comma-separated): 3,13,44
ILE A 3: L-Ile -> L-allo-Ile; exchanged CG1 and CG2; shortest contact 2.37 Å, CD1 - HB3 of SER A 65  <-- short
ILE A 13: L-Ile -> L-allo-Ile; exchanged CG1 and CG2; shortest contact 2.37 Å, HD13 - CD of GLU A 34  <-- short
ILE A 44: L-Ile -> L-allo-Ile; exchanged CG1 and CG2; shortest contact 2.60 Å, HG13 - N of PHE A 45

Converted 3 ILE residues. The residue names are not changed.
A contact is marked as short if it is below 3.0 Å for two non-hydrogen atoms
(2.4 Å with one hydrogen, 1.8 Å between two hydrogens). Minimise the energy of the
structure before using it.
Suggested output file name: '01-ubq_h-CBinv-ILE3_13_44.pdb'
Press Enter to accept it, type 'o' to overwrite 'ubq_h.pdb', or enter another name:
The structure with the inverted ILE C-beta stereochemistry has been written to '01-ubq_h-CBinv-ILE3_13_44.pdb'.
```

Output name and hydrogens. The suggested output name is step-numbered, like those of the other set-up commands, and its label tells what was inverted: CBinv- and the residue type, for example 09-ubq-CBinv-ILE.pdb when all Ile residues were converted, or 09-ubq-CBinv-ILE3\_13\_44.pdb for residues 3, 13 and 44 (more than five residues are given as a number, for example ILE6of7). If thr is then run on that file, its part is added: 10-ubq-CBinv-ILE-THR.pdb. Before asking for the method, the command tells you whether the residues have hydrogen atoms. A protonated structure is preferable, because the contacts of the hydrogens are then taken into account and the hydrogens stay consistent with the new configuration; without hydrogens, only methods g and c (and a, which then uses g) can be used.

Background. Earlier versions moved only the hydrogen on CB to the opposite side of the atom. This inverts the configuration formally, but the hydrogen ends up among the three other substituents, with H–CB–X angles of about 72° and 1.6 Å from each of them, and the correct geometry appears only when a minimisation moves CB through the plane of its neighbours. In a test with the Amber ff14SB force field on ubiquitin (all seven Ile residues), a minimisation with all atoms free did complete the inversion from that starting point, but a minimisation of the hydrogens alone, with the other atoms fixed, left the centres distorted (H–CB–X of 63°), and the backbone was displaced more than after an exchange of the γ groups (Cα of the Ile residues by 0.34 Å on average, compared with 0.14 Å). Method c gives the same final structure as the earlier method (0.13 Å r.m.s. after minimisation) but puts the non-hydrogen atoms in the inverted configuration from the start; the exchange methods need no minimisation to be correct and gave the lowest energy after minimisation in this test.

Residue names for different MD programs. The protonation states are stored in the PDB file as residue names, and these names depend on the MD program. The cys and ps commands therefore first ask which naming convention to use (the answer is remembered for the session); the program works with the AMBER names internally and writes the names of the chosen convention. It also reads all of these names, so a file written in one convention can be opened again.

```text
State                 AMBER   CHARMM              GROMACS
Asp, protonated       ASH     ASP + patch ASPP    ASPH
Glu, protonated       GLH     GLU + patch GLUP    GLUH
His, H on ND1         HID     HSD                 HISD
His, H on NE2         HIE     HSE                 HISE
His, H on both        HIP     HSP                 HISH
Lys, neutral          LYN     LYS + patch LSN     LYSN
Arg, neutral          (none)  (none)              ARGN (GROMOS, OPLS-AA)
Cys, disulfide        CYX     CYS + patch DISU    CYS2
Cys, deprotonated     CYM     CYM                 CYM (AMBER force fields)
```

- 1, AMBER: the names of tleap; also for OpenMM, NAMD or GROMACS with AMBER force fields. For every disulfide bond, a bond command for the two SG atoms must be added to the tleap input.
- 2, CHARMM: for CHARMM, NAMD (psfgen) and CHARMM-GUI. HSD, HSE, HSP and CYM are residue names, but ASPP, GLUP, LSN and DISU are patches: such residues keep the names ASP, GLU, LYS and CYS in the file, and the program lists the patches to apply in psfgen format (ps writes them to a file named after the output, for example 08-1ubq-protonated-patches.txt; replace the chain letter by your segment name). In CHARMM-GUI, select the same states in the PDB reader.
- 3, GROMACS: the general names of pdb2gmx, which translates them for the force field you select (AMBER, CHARMM, GROMOS or OPLS-AA), so do not use its -his, -asp, -glu, -lys and -arg options. Names of four letters occupy columns 18–21 of the PDB line. pdb2gmx makes the disulfide bonds itself from the S–S distances. ARGN exists only in the GROMOS and OPLS-AA force fields, and CYM only in the AMBER force fields.

The charged Asp, Glu, Lys and Arg and the protonated Cys have their usual names in all conventions. In all of them, a protonated Asp or Glu carries the hydrogen on OD2 or OE2, so the exchange of the two oxygens for a protonation on OD1 or OE1 is the same everywhere. The names were taken from the residue libraries of AMBER, of CHARMM36 and of the force fields distributed with GROMACS (aminoacids.rtp and aminoacids.r2b).

flip — Checks the orientation of the side-chain amide group of every Asn and Gln residue and flips the groups that are modelled the wrong way round. X-ray diffraction does not distinguish the N and O atoms of an amide group, so the orientation in a crystal structure is the crystallographer's choice, and about one amide in five of the PDB is wrong (Word et al.; Weichenberger and Sippl). A wrong orientation turns two hydrogen-bond donors into an acceptor and the reverse, and it does not correct itself in a simulation. The command compares the deposited orientation with the flipped one (the group rotated by 180°) and counts the evidence for each:

- +2 for a hydrogen bond of 3.2 Å or less, +1 for a longer one (up to 3.5 Å): the O atom next to a donor (for example a backbone N, Arg or Lys), or the NH2 group next to an acceptor (for example a backbone O or a carboxylate). For the NH2 group, the two hydrogen atoms are built (N–H 1.02 Å) and one of them must point at the acceptor (H···acceptor 2.5 Å or less, angle at H 90° or more; Baker and Hubbard). For the O atom, the angle C–O···donor must be 90° or more.
- +3 if the O atom coordinates a metal ion (within 3.0 Å; 3.2 Å for potassium), −3 if the N atom points at it: metal ions bind the amide oxygen.
- −1 if the O atom lies within 3.2 Å of an acceptor, or the NH2 group within 3.2 Å of a donor.
- −2 if a hydrogen of the NH2 group clashes with an atom that cannot accept a hydrogen bond: closer than the sum of the radii minus 0.4 Å (radii of MolProbity: H 1.00, C 1.70, N 1.55, O 1.40, S 1.80 Å; Williams et al.).

Waters, hydroxyl groups (Ser, Thr, Tyr) and histidine rings without an assigned state can donate or accept a hydrogen bond, so they fit both orientations and do not count; they are listed with 0 points. Amide groups in contact with each other are treated together: a group whose orientation is clear is used, in that orientation, as donor and acceptor for its neighbours. Of the residue's own atoms, only the backbone N counts as a partner. The backbone O of the same residue does not count (since version 01.36): in the neutron structures listed under ps, the amide oxygen of Asn lies next to it far more often than the amide nitrogen does (23 of 29 residues with either atom within 3.5 Å), so this contact follows from the side-chain conformation and gives no information on the orientation of the group. Asn residues whose nitrogen is bonded to a sugar are not examined.

A flip is proposed only if the flipped orientation is better by 2 points or more. The deposited orientation is thus favoured in doubtful cases, as in the program Reduce (Word et al.). Residues are marked check if the flipped orientation is better by 1 point only (the proposal is then keep), if a proposed flip rests on the margin of exactly 2 points, or if the flipped orientation also has an unfavourable contact. Most exposed amide groups have no decisive contacts (only partners that can donate or accept, or none) and are kept. After the table, you can review the marked residues or all residues one by one (Enter accepts the proposal, k keeps and f flips the group), accept the table, or cancel.

A flip is made by rotating the O and N atoms (and the amide hydrogens, if the file has them) by 180° about the CB–CG bond of Asn or the CG–CD bond of Gln. Bond lengths and angles are therefore kept; exchanging the names of the two atoms would distort them (Williams et al.). The suggested output name has the label flipped, for example 03-1wcg-flipped.pdb, and a report of the step can be written.

Run flip after occ and shortcon and before ps, because ps uses the amide groups as donors and acceptors when it chooses the histidine tautomers. Histidine rings are not treated by this command: ps examines them together with the protonation states and proposes ring flips (see there). Crystal neighbours are not considered. The weights and the margin of 2 points are defaults of the program; no published values exist for such a count of contacts. In a test on PDB entries 1HET and 1WCG (114 amide groups), the command proposed 9 flips. Of these, 7 are also made by the hydrogen-bond optimisation of the Schrödinger Protein Preparation Workflow (release 2026-4) and 5 by Reduce 4.10 (reduce -FLIP); the two that neither program makes (Asn185 in both chains of 1WCG) are the ones this command marks check. Schrödinger flips 20 groups in total and Reduce 17, but the two programs agree with each other on only 7 of them; most of their other flips are exposed groups with small score differences, for which this command finds no decisive contacts and keeps the deposited orientation. The example shows part of the output for chain A of 1WCG:

```text
Enter a command: flip
...
Asn and Gln residues of '02-1wcg-occ.pdb': 41
  Residue       Deposited  Flipped  Proposal  Reason
  GLN A 19              2       -2  keep      NE2 donates a hydrogen bond to O of PHE A 422 (2.82 Å)
  ASN A 72              0        0  keep      no decisive contacts
  ASN A 185             1        3  flip check ND2 donates a hydrogen bond to O of SER A 176 (3.19 Å)
  ASN A 248            -4        4  flip      ND2 donates a hydrogen bond to O of PHE A 230 (3.06 Å)
  ASN A 321             4      -10  keep      OD1 accepts a hydrogen bond from N of ASN A 323 (2.91 Å)
  ...
  ASN A 323            -4        4  flip      ND2 donates a hydrogen bond to OD1 of ASN A 321 (2.80 Å)
Proposed flips: 5. Residues to check (marked 'check'): 1.
Review the proposals? [d = the residues marked 'check', a = all residues,
y = accept the table as it is, n = cancel] (d)

Residue: ASN A 185
    Deposited orientation (score 1):
        +1  OD1 accepts a hydrogen bond from NZ of LYS A 187 (3.40 Å)
        +0  ND2 is near O of HOH A 2401 (3.18 Å), which can donate or accept
        +0  ND2 is near O of HOH A 2407 (3.06 Å), which can donate or accept
        +0  OD1 is near O of HOH A 2389 (2.89 Å), which can donate or accept
        +0  OD1 is near O of HOH A 2404 (2.85 Å), which can donate or accept
    Flipped orientation (score 3):
        +2  ND2 donates a hydrogen bond to O of SER A 176 (3.19 Å)
        +1  OD1 accepts a hydrogen bond from NZ of LYS A 187 (3.40 Å)
        +0  ND2 is near O of HOH A 2389 (2.83 Å), which can donate or accept
        +0  ND2 is near O of HOH A 2404 (2.86 Å), which can donate or accept
        +0  OD1 is near O of HOH A 2401 (3.32 Å), which can donate or accept
        +0  OD1 is near O of HOH A 2407 (3.05 Å), which can donate or accept
    Proposal: flip (ND2 donates a hydrogen bond to O of SER A 176 (3.19 Å))
    Accept? [Enter = yes, k = keep, f = flip]
...
Suggested output file name: '03-1wcg-flipped.pdb'
Flipped 5 amide groups by a rotation of 180 degrees about the CB-CG bond (Asn)
or the CG-CD bond (Gln): ASN A 185, ASN A 248, ASN A 323, ASN A 342, ASN A 375.
The structure has been written to '03-1wcg-flipped.pdb'.
Bond lengths and angles are kept by the rotation. Relax the structure by energy
minimisation before the simulation, as usual.
```

- In a file with several models (NMR), the orientations are decided from the first model, and the group is rotated in every model about the bond of that model. Deuterium atoms of the amide group (neutron structures) are rotated with it.

```text
The program now operates on '03-1wcg-flipped.pdb' (4578 atoms).
```

Sources: J. M. Word et al., J. Mol. Biol. 285 (1999) 1735 (frequency of wrong orientations; bias towards the deposited orientation); S. C. Lovell et al., Proc. Natl. Acad. Sci. USA 96 (1999) 400; C. X. Weichenberger and M. J. Sippl, Structure 14 (2006) 967, and Nucleic Acids Res. 35 (2007) W403 (NQ-Flipper; rotation instead of an exchange of names); E. N. Baker and R. E. Hubbard, Prog. Biophys. Mol. Biol. 44 (1984) 97 (hydrogen-bond criteria); C. J. Williams et al., Protein Sci. 27 (2018) 293 (N–H bond length, radii, clash overlap of 0.4 Å); M. M. Harding, Acta Cryst. D62 (2006) 678 (metal–oxygen distances); G. M. Sastry et al., J. Comput.-Aided Mol. Des. 27 (2013) 221 (Schrödinger protein preparation).

cys — Assigns the protonation state of every cysteine residue and renames the residues accordingly, in the naming convention of your MD program (see Residue names for different MD programs below; the names used here are the AMBER names). Crystal structures contain no hydrogen atoms, so the states must be assigned before an MD simulation or a QM/MM calculation; assigning proper protonation states of the active-site residues can be more important than the size of the QM region (S. Jafari, U. Ryde, M. Irani, J. Chem. Theory Comput. 17 (2021) 1822–1841, https://doi.org/10.1021/acs.jctc.0c01121). The states are:

- CYX — the sulfur atom (SG) is in a disulfide bond: it is closer than 2.5 Å to the SG atom of another cysteine.
- CYM — deprotonated cysteine bound to a metal ion: SG is closer than 3.0 Å to a metal atom.
- CYS — protonated cysteine; the default for every other cysteine.

The command lists all cysteine residues with their current name, the proposed state and the reason, and asks for confirmation (the example is PDB entry 1RMD, a zinc-finger protein):

```text
Enter a command: cys

The protonation states are written as residue names, and these names
depend on the MD program:
                      1 AMBER   2 CHARMM          3 GROMACS
  Asp, protonated     ASH       ASP + patch ASPP  ASPH
  Glu, protonated     GLH       GLU + patch GLUP  GLUH
  His, H on ND1       HID       HSD               HISD
  His, H on NE2       HIE       HSE               HISE
  His, H on both      HIP       HSP               HISH
  Lys, neutral        LYN       LYS + patch LSN   LYSN
  Cys, disulfide      CYX       CYS + patch DISU  CYS2
  Cys, deprotonated   CYM       CYM               CYM (AMBER force fields)
The charged Asp, Glu, Lys and Arg and the protonated Cys have their usual
names (ASP, GLU, LYS, ARG, CYS) everywhere. In all three conventions, a
protonated Asp or Glu carries the hydrogen on OD2 or OE2.
  1  AMBER: tleap; also OpenMM, NAMD or GROMACS with AMBER force fields
  2  CHARMM: CHARMM, NAMD (psfgen) and CHARMM-GUI
  3  GROMACS: pdb2gmx with any force field (AMBER, CHARMM, GROMOS, OPLS-AA)
Which naming convention do you use? [1, 2 or 3] (1)
Protonation states of the cysteine residues (AMBER names):
    CYS       protonated cysteine (the default)
    CYX       cysteine in a disulfide bond (S-S distance below 2.5 Å)
    CYM       deprotonated cysteine bound to a metal ion (S-metal below 3.0 Å)

Cysteine residues in '1rmd.pdb': 12
  No.  Residue      Now       Proposed  Reason
    1  CYS A 2      CYS       CYM       bound to ZN A 117 (2.31 Å)
    2  CYS A 26     CYS       CYM       bound to ZN A 118 (2.33 Å)
    3  CYS A 29     CYS       CYM       bound to ZN A 117 (2.35 Å) and ZN A 118 (2.32 Å)
    4  CYS A 41     CYS       CYM       bound to ZN A 119 (2.37 Å)
    5  CYS A 46     CYS       CYM       bound to ZN A 118 (2.24 Å)
    6  CYS A 49     CYS       CYM       bound to ZN A 118 (2.26 Å)
    7  CYS A 53     CYS       CYS       free; protonated by default
    8  CYS A 61     CYS       CYM       bound to ZN A 119 (2.27 Å)
    9  CYS A 64     CYS       CYM       bound to ZN A 119 (2.25 Å)
   10  CYS A 68     CYS       CYS       free; protonated by default
   11  CYS A 91     CYS       CYM       bound to ZN A 120 (2.31 Å)
   12  CYS A 96     CYS       CYM       bound to ZN A 120 (2.39 Å)
  CYS: 2, CYX: 0, CYM: 10

Accept these protonation states? [y = yes, e = edit, n = cancel] (y)
Suggested output file name: '01-1rmd-cys.pdb'
Press Enter to accept it, type 'o' to overwrite '1rmd.pdb', or enter another name:
Renamed 10 cysteine residues.
The structure has been written to '01-1rmd-cys.pdb'.
AMBER: tleap reads these residue names and adds the hydrogen atoms. For every
disulfide bond, add a 'bond' command for the two SG atoms to the tleap input.
The program now operates on '01-1rmd-cys.pdb' (967 atoms).
```

- Answer y (or press Enter) to accept the proposal, n to leave the file unchanged, or e to edit. When editing, the cysteine residues are shown one by one with the proposed state and the reason. Press Enter to agree, or enter s for CYS, x for CYX or m for CYM; the program then shows the next cysteine. After the last one, the updated table is shown again for confirmation. For example:

```text
1/8  CYS A 22: disulfide bond with CYS A 63 (2.03 Å)
    Proposed: CYX. Do you agree? [Enter = yes, s = CYS, x = CYX, m = CYM]

2/8  CYS A 25: S bonded to C44 of NFT A 283 (1.73 Å)
    Proposed: CYS. Do you agree? [Enter = yes, s = CYS, x = CYX, m = CYM] m
```

- The bonds are found from the coordinates of the first model, so the command also works for files without SSBOND and LINK records. The records are used as a check: if an SSBOND or LINK record gives a bond that the coordinates do not show, a note says so.
- If the opened file has no header records (for example after tidy), the command asks for the original PDB file; press Enter to skip. With the original file, the command notices a cysteine that was bound to a metal ion or to a cysteine of a chain that is no longer in the opened file. Such a cysteine is proposed as CYS, because the bond cannot be counted without its partner, and a note names the missing partner so that you can decide. The original file must have the same chain identifiers and residue numbers as the opened file.
- A cysteine whose sulfur is covalently bound to another group (for example a covalent inhibitor; S closer than 2.0 Å to a non-hydrogen atom of another residue) keeps the name CYS, and a note explains that none of the three states describes it: it needs its own residue name and parameters.
- The residue name is changed in the ATOM, HETATM, ANISOU and TER records; SSBOND, LINK and SEQRES records are not changed. If the structure has hydrogen atoms, the thiol hydrogen (HG) of every CYX and CYM residue is removed, together with its references in CONECT records.
- In a file with several models, the states are decided from the first model and applied to all models. A histidine ring is rotated in every model about the CB–CG bond of that model.
- Rings that are clearly better flipped are flipped in a working copy of the structure before the residues are analysed (since version 01.37). The ion pairs shown for such a histidine and the hydrogen-bond partners of its neighbours therefore belong to the ring as it will be written. If you switch a ring by hand in the review (f), the ion pairs of that residue and the proposals for its neighbours are not recalculated, and the program says so.
- The suggested output name has the label cys (for example 01-1rmd-cys.pdb), and the program continues with that file. If all cysteines already have the proposed names, no file is written.
- CYX and CYM are counted as amino acids in the structure summary. In the CHARMM convention, a disulfide bond is a patch (DISU): the residues keep the name CYS, and the command prints the patch commands for the pairs of cysteines.

ps — Assigns the protonation states of the titratable residues Asp, Glu, His, Lys and Arg and renames the residues accordingly, in the naming convention of your MD program (AMBER names: ASP/ASH, GLU/GLH, HID/HIE/HIP, LYS/LYN, ARG; see Residue names for different MD programs above). The guiding principles are that charged residues should generally lie on the protein surface, and that a buried charge is acceptable only if the residue coordinates a metal ion, forms an ion pair with an oppositely charged group, or has a catalytic role. For every residue the command collects the following information:

- pKa: read from one or more pKa files (answer 0 to continue without pKa values, and press Enter when there are no more files). The first default is the file that PROPKA 3 writes for the opened structure, when that file is already in the directory, and propka.out otherwise (since version 01.63), so that a calculation run on the current structure is picked up by pressing Enter. A link can be given in place of a file name (since version 01.64): the servers put their output on a page of their own and end it with a link to the file, and that link is fetched and saved in the working directory as the name of the structure followed by -propka and the ending of the link, so that it does not have to be saved by hand. Only http and https links are fetched, the name of the file comes from the structure and never from the link, and more than 20 MB is refused, which no pKa file reaches. The links of these servers expire after a while; when one has, the calculation has to be run again. The kind of each file is recognised automatically: the output of PROPKA 2 (for example from https://www.ddl.unimi.it/vegaol/propka.htm) or PROPKA 3; the log file of the PDB2PQR server (https://server.poissonboltzmann.org), which contains the PROPKA 3 output; the csv file of the PypKa server (https://pypka.org; columns Chain;Type;Number;pKa); and other tables with a header line that names the chain, residue-name, residue-number and pKa columns (separated by semicolons, commas or tabs). Only the PROPKA and PypKa files have been tested. The values are matched to the residues by residue name, number and chain, so make the files from the structure you are setting up and not from the entry as it was downloaded: the command says so, and names the file it is working on, before it asks for the pKa file (since version 01.63). PROPKA 3 can also be installed and run on your own computer, which needs no upload: pip install propka, then propka3 followed by the name of the file, which writes the values beside the structure. On the PROPKA 2 server, choose Molecule file and upload the file; the PDB ID box runs the calculation on the deposited entry instead of on your structure. (PypKa gives no values for Arg.) With several files, the values are shown side by side, and a pKa is taken as decisive only if all sources agree: the value nearest to the pH is used for the proposal, and if the sources lie on opposite sides of the pH (marked ! in the table), the pKa does not decide. A residue is also marked decide if any single source would mark it or would lead to another state; the review then shows which source says what. The pKa is compared with a pH that the command asks for (default 7.0). This is the pH of the system you are going to simulate, that is, the conditions of the experiment you model (for example pH 7 for physiological conditions, or the pH of the kinetic measurements). It is not the pH at which the crystals were grown: the protonation states must be those of the simulated system. If the file gives the crystallisation pH (REMARK 200), the command shows it for comparison, because hydrogen bonds seen in a crystal grown at a very different pH may belong to other protonation states. Because the predictions are accurate to about 1 pH unit (root-mean-square deviations from experiment of 0.8 to 0.9 for Asp and Glu, 0.7 for Lys and 1.0 to 1.4 for His, for PROPKA 3 and PROPKA 2; Olsson et al.), a pKa within 1.0 unit of the pH (1.5 for buried residues) is not taken as decisive.
- Surface or buried: two conditions must hold for a buried residue. The first is the rule of PROPKA 2: 400 or more non-hydrogen protein atoms (equation 6 of Li et al.) of other residues lie within 15.5 Å of the charge centre; hetero groups and water molecules are not counted, and the numbers of atoms are identical to those of PROPKA 2 (the command reports the agreement). This count is a coarse measure: a group in a groove at the surface of a large protein can have more than 400 atoms around it and still be in contact with the solvent. The second condition is therefore that the charged atoms (the atoms listed under Hydrogen-bond partners below) are less than 20% accessible to the solvent. The accessible area is computed by the method of Shrake and Rupley (probe radius 1.4 Å; radii of Bondi: C 1.70, N 1.55, O 1.52, S 1.80 Å; water molecules left out) and divided by the area of the same atoms in the residue on its own. The limit of 20% is a default of the program. Residues that have 400 or more atoms around them but exposed charged atoms are listed below the table, and the review of a residue shows both numbers, for example surface (420 atoms; charged atoms 66% exposed).
- Ion pairs and metal ions: an oppositely charged group within 4.0 Å (nitrogen to oxygen) or a metal ion within 3.0 Å of a charged atom. For Asp and Glu the partners are Arg, Lys and His; for Arg, Lys and His they are Asp, Glu and the carboxylate, phosphate and sulfate groups of hetero groups (for example the propionate groups of haem).
- Hydrogen-bond partners: the N and O atoms of other residues within 3.5 Å of each charged atom (OD1 and OD2 of Asp, OE1 and OE2 of Glu, ND1 and NE2 of His, NZ of Lys, NE, NH1 and NH2 of Arg), each classified as donor, acceptor, or donor or acceptor (see the table of donors and acceptors below). Only distances are used, because the structure has no hydrogen atoms: 3.5 Å is the limit of Baker and Hubbard for donor–acceptor distances when the hydrogen positions are not available, and their angle criteria are not tested.

From this information the command proposes a state for every residue, by the following rules. A proposal that the rules cannot make with confidence is marked decide.

- Arg: always ARG. Buried arginines remain charged in experiments (pKa 13.8), and Amber has no neutral arginine. A buried Arg without a counter-ion and with a predicted pKa below the pH is marked decide, with the advice to look for a missing ligand, ion or water; you can choose ARN, for which you must supply your own library.
- Lys: LYS if it has an ion pair, or if its pKa is not more than the margin below the pH. LYN is proposed (decide) for a buried Lys with a pKa below the pH minus the margin and no hydrogen-bond acceptor near NZ. A surface Lys with such a pKa stays LYS and is marked decide.
- Asp and Glu: charged (ASP, GLU) if bound to a metal ion, in an ion pair, or on the surface. If two carboxylate oxygens of different groups are within 2.7 Å, the two groups share a proton: the residue with the higher pKa is proposed as ASH or GLH (decide). A buried residue without an ion pair is charged if its pKa is below the pH minus the margin and it has two or more possible hydrogen-bond donors nearby; ASH or GLH is proposed (decide) if its pKa is above the pH plus the margin or if it has only acceptors nearby; otherwise it stays charged and is marked decide, because the answer depends on its role (charged for a nucleophile or a general base, neutral for a general acid in the state you model).
- Protonated oxygen of ASH and GLH: Amber puts the hydrogen on OD2 (ASH) or OE2 (GLH). The command proposes the oxygen that faces a hydrogen-bond acceptor and avoids one that faces a donor; without a preference it is OD2 or OE2. If OD1 or OE1 is chosen, the coordinates of the two oxygens are exchanged in the output file.
- His: HIE if ND1 is bound to a metal ion and HID if NE2 is; a His with both nitrogens bound to metal ions (a bridging imidazolate) is marked decide. Otherwise the nearest hydrogen-bond partner of each ring nitrogen decides: a nitrogen that faces an acceptor carries the hydrogen, one that faces a donor does not. Both nitrogens facing acceptors gives HIP; one gives HID (ND1) or HIE (NE2). An ion pair alone does not make a His HIP. Without decisive hydrogen bonds, the proposal is HIP if the pKa is above the pH plus the margin (decide), HIE if it is below the pH minus the margin, and HIE marked decide in between. HIE is chosen because the NE2-H tautomer is favoured 4:1 in free histidine (Reynolds et al.); in proteins, the tautomer depends on the environment of the ring (Vila et al.), so inspect such residues if they are important. A His whose single acceptor is a carboxylate group is also marked decide unless its pKa is clearly below the pH (or if no pKa is known): a hydrogen bond to a carboxylate raises the pKa of the ring, so HIP cannot be excluded (since version 01.38; the proposed state itself is unchanged).
- In the review of a His, the program prints the estimated net charge of the system twice: with the residue in the proposed state and with the alternative (HIP against HID or HIE). The sum always contains the states proposed for the residues that have not been reviewed yet, so it changes only when you choose a state that differs from the proposal.

Ring flips: X-ray data do not distinguish the ring nitrogens ND1 and NE2 from the ring carbons CD2 and CE1, so the ring of a histidine may have to be rotated by 180° (Word et al.). ps therefore examines both orientations of every ring. For each, it takes the best of the three states (HID, HIE, HIP) and counts, as in the flip command, +2 for a hydrogen bond of 3.2 Å or less and +1 for a longer one (a nitrogen with hydrogen next to an acceptor, or without hydrogen next to a donor), +3 for a metal ion on a nitrogen without hydrogen (−3 with hydrogen), and −1 for a close partner of the wrong kind alone. Unlike for the amide groups, waters and hydroxyl groups count as partners here, because the alternative is a ring carbon, which cannot form the hydrogen bond at all. In this comparison a partner counts only if it lies within 50° of the direction in which the nitrogen points out of the ring (from the midpoint of its two ring neighbours through the nitrogen, the direction of its hydrogen or lone pair): a nitrogen of a ring that is the wrong way round is still within 3.5 Å of the partner of the neighbouring carbon, but well off this direction. The lists of partners shown in the review and the proposal of the state are not restricted in this way. In addition, the flipped ring receives +1 if the temperature factors of ND1 and NE2 are more than 15% higher than those of CD2 and CE1 (mean of the two nitrogens against mean of the two carbons, relative to the mean of the four): a carbon refined as nitrogen, and the reverse, is compensated in the refinement by the temperature factors, so this difference indicates a ring that is the wrong way round. The term is skipped if a ring atom is missing, a temperature factor is zero, the four values are equal or the occupancies differ; on its own, it never leads to a flip. A flip is proposed only if the flipped ring scores better by 2 or more, so the deposited ring is kept in doubtful cases. Such a residue is shown as, for example, HIE/flip in the table and is always marked decide; the review shows the scores of both orientations, and f switches between the flipped and the deposited ring (the state is then proposed again for that orientation). Accepted flips are made by rotating the ring atoms by 180° about the CB–CG bond, which keeps the bond lengths and angles, and the report names the flipped rings. The weights, the 50° and 15% limits and the margin are defaults of the program. They were tested in two ways. (1) In 13 neutron structures (1CQ2, 1IU6, 1L2K, 1VCX, 2GVE, 2MB5, 3KCL, 3X2O, 4AR3, 4NY6, 5RSA, 6L46 and 7AZ3), the hydrogen or deuterium atoms of 81 histidine rings are modelled, so their orientation is known; with the hydrogens removed, ps proposes a flip for one of them (His64 of 3X2O). When all 81 rings are turned the wrong way round, ps turns 56 of them back (40 without the 50° limit); the others have no decisive contacts and are left as they are. On the same files, MolProbity flips 3 of the correct rings and turns 66 back, Reduce 2 and 62, and the Schrödinger Protein Preparation Wizard 7 and 66. For the amide groups of the same structures (144 Asn and Gln), the flip command flips 1 correct group and turns 91 reversed ones back; MolProbity 22 and 96, Reduce 12 and 99, the Protein Preparation Wizard 15 and 106. The program thus makes the fewest wrong flips and leaves more doubtful groups as deposited. (2) In the X-ray structures 1HET, 1WCG, 1RA9, 1MC2, 1DAD and 1GK8, MolProbity, Reduce and the Schrödinger Protein Preparation Wizard (not available for 1GK8) agree on 26 ring flips and on 63 rings to keep; ps proposes 24 of the 26 flips (18 without the temperature-factor term and the 50° limit) and none for the 63. For chain A of 1WCG, these are His59, His191, His202 and His257:

```text
Histidine rings proposed to be flipped by 180° (marked /flip): 4 (HIS A 59,
HIS A 191, HIS A 202, HIS A 257). X-ray data do not distinguish the ring
nitrogens from the ring carbons; for these residues, the flipped ring has
clearly better hydrogen bonds or metal contacts. They are shown for your
decision.
...

[5/6] HIS A 202   buried (745 atoms; charged atoms 0% exposed)   pH 7.0
    pKa: PROPKA 3 3.17, PypKa 4.65
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      ND1: OG1 of THR A 164 (2.55 Å, donor or acceptor)
      NE2: O of THR A 300 (2.84 Å, acceptor); OG1 of THR A 300 (3.43 Å, donor or acceptor)
    Ring orientation: FLIPPED by 180° (ND1 and NE2 are listed in their new places)
        score of the deposited ring: 0; of the flipped ring: 5
        (the flipped ring includes 1 for the temperature factors: those of ND1 and NE2 are 56% higher than those of CD2 and CE1)
    Proposed: HIE/flip
        the flipped ring has better hydrogen bonds than the deposited one; in the flipped ring:
        NE2 faces a hydrogen-bond acceptor
    Net charge of the system: -5 with this residue as HIE, -4 as HIP
        (all other residues in their proposed or chosen states)
    Accept HIE/flip? [Enter = yes, d = HID, e = HIE, p = HIP, f = use the deposited ring]
...
Flipped the rings of 4 histidine residues by a rotation of 180 degrees about the CB-CG
bond: HIS A 59, HIS A 191, HIS A 202, HIS A 257.
```

- A residue with missing side-chain atoms keeps its name and is marked decide; rebuild it first with the missing command. Amber has no terminal ASH, GLH or LYN, so a chain terminus in one of these states is marked with a note.

The command prints one table with all residues and their proposed states, listed by residue type and then by chain and residue number. The types come in the order Arg, Lys, Asp, Glu, His: the two that are positively charged, then the two that are negatively charged, then histidine, which needs the most decisions. Each type is a block of its own, headed by the number of residues it holds and the number of them that need a decision. Since version 01.62 the review is asked for one type at a time, in that same order, each with the same four options: d goes through the residues of that type that need a decision (the default when there are any), a goes through all residues of the type, y accepts them as they are, and n cancels the command. A type whose residues all have a decisive proposal is offered without d, because there would be nothing for it to show. In the review, each residue is shown with its location, pKa, ion pairs, hydrogen-bond partners, the proposed state and the reason. Press Enter to accept the proposal, enter one of the letters shown to choose another state (for Asp and Glu: c for the charged state, 1 or 2 for the neutral state protonated on the first or second oxygen), or enter a to accept this and all following proposals. When every type has been dealt with, the table and the net charge are shown again, and a last question asks whether to accept the states as they now stand, to go through the types once more, or to cancel.

Net charge: below the table, the command prints an estimate of the net charge of the protein with the proposed states: +1 for every Arg, Lys and doubly protonated His, −1 for every Asp, Glu and deprotonated Cys (CYM); the N- and C-terminus of a chain cancel. The charge with the metal ions is given as well (alkali metals and silver +1, aluminium +3, all other metals +2; iron and copper can differ), and the hetero groups that are not included (ligands, cofactors) are named. If the charge with the metal ions is −3 or lower, the command lists the His residues that have no decisive hydrogen bonds and no metal ion; these can be made doubly protonated to reduce the charge, if their surroundings allow it. The estimate is printed again after every review, and the present charge is shown for each His in the review. The charge is a secondary consideration, because counter-ions neutralise the system in the simulation; the limit of −3 is a default of the program.

Then the residues are renamed in the ATOM, HETATM, ANISOU and TER records. The suggested output name has the label ProtonationAssigned (since version 01.62; it was protonated before, which said more than the command does, since it proposes the states and renames the residues but does not add the hydrogen atoms), and the program continues with that file. A file that an earlier version wrote with the old label is still recognised, so the label is replaced and not added to at the next step. If the structure has hydrogen atoms, those that the new state does not have (for example HD1 of HIE) are removed. A state other than the default that is already in the file (for example ASH from an earlier run) is kept as the proposal when the rules cannot decide, so that running ps again does not undo your decisions.

The example is PDB entry 3TBG (chain A, with its haem group and zinc ions) at pH 7 with the output of PROPKA 2 (the tables are shortened here):

```text
Enter a command: ps

Protonation states of the titratable residues Asp, Glu, His, Lys and Arg. The
proposals are based on:
  pKa       Read from one or more pKa files (PROPKA or PypKa; see below) and
            compared with the pH.
            Within 1.0 pH unit of the pH (1.5 for buried residues), a pKa is not
            decisive.
  Buried    400 or more non-hydrogen protein atoms of other residues within
            15.5 Å of the charge centre (the PROPKA 2 rule), and charged atoms
            that are less than 20% accessible to the solvent.
  Ion pair  An oppositely charged group within 4.0 Å (N to O), or a metal ion
            within 3.0 Å.
  H-bonds   N and O atoms of other residues within 3.5 Å of the charged atoms,
            as donors, acceptors or both.

The protonation states are written as residue names, and these names
depend on the MD program:
                      1 AMBER   2 CHARMM          3 GROMACS
  Asp, protonated     ASH       ASP + patch ASPP  ASPH
  Glu, protonated     GLH       GLU + patch GLUP  GLUH
  His, H on ND1       HID       HSD               HISD
  His, H on NE2       HIE       HSE               HISE
  His, H on both      HIP       HSP               HISH
  Lys, neutral        LYN       LYS + patch LSN   LYSN
  Cys, disulfide      CYX       CYS + patch DISU  CYS2
  Cys, deprotonated   CYM       CYM               CYM (AMBER force fields)
The charged Asp, Glu, Lys and Arg and the protonated Cys have their usual
names (ASP, GLU, LYS, ARG, CYS) everywhere. In all three conventions, a
protonated Asp or Glu carries the hydrogen on OD2 or OE2.
  1  AMBER: tleap; also OpenMM, NAMD or GROMACS with AMBER force fields
  2  CHARMM: CHARMM, NAMD (psfgen) and CHARMM-GUI
  3  GROMACS: pdb2gmx with any force field (AMBER, CHARMM, GROMOS, OPLS-AA)
Which naming convention do you use? [1, 2 or 3] (1) The residue names of the AMBER convention are used below.

The pH to enter is the pH of the system you are going to simulate (the conditions
of the experiment you model, for example pH 7 for physiological conditions). It
is not the pH at which the crystals were grown: the protonation states must be
those of the simulated system, and the pKa values are compared with this pH.
pKa files that can be read: the output of PROPKA 2 or PROPKA 3 (also the log file of
the PDB2PQR server, which contains it) and the csv file of the PypKa server
(https://pypka.org). You can give several files; their values are shown side by side.

Run the pKa calculation on 'tbg.pdb', the file the program is working
on now, and not on the entry as it was downloaded. The states proposed
below are those of this structure, with the chains, the hetero groups,
the cysteines and the ring flips it now holds, and a pKa value that
belongs to another structure is matched to the wrong residues or to none.

Where the values come from:
  PROPKA 3   On your own computer, which needs no upload:
             pip install propka
             propka3 tbg.pdb
             The values are then in 'tbg.pka'.
  PROPKA 2   https://www.ddl.unimi.it/vegaol/propka.htm
             Choose 'Molecule file' and upload 'tbg.pdb'. Do not use the
             'PDB ID' box: it runs on the deposited entry, not on your
             file. The page of the result ends in a link to the output;
             that link can be given below and is downloaded for you.
  PDB2PQR    https://server.poissonboltzmann.org (tick PROPKA; the log
             file holds the values)
  PypKa      https://pypka.org (save the csv file)
Enter the pH of the system to be simulated (default: 7.0): Enter the name of the PROPKA output file (default: propka.out, 0 = continue
without pKa values): pKa values read: 124; matched to titratable residues of the structure: 113 of 114.
Read 124 pKa values from 'propka.out' (PROPKA 2).
Enter the name of another pKa file (press Enter if there is none):
Residues without a pKa value in the PROPKA file: LYS A 32

Titratable residues of 'tbg.pdb': 114 (pH 7.0)
Residue        pKa  Location Ion pairs and metal ions       Proposed
ARG (35 residues, none to decide)
ARG A 62     13.29  surface  ASP A 59                       ARG
ARG A 63     11.94  surface  -                              ARG
ARG A 101     7.37  buried   carboxylate of HEM A 800       ARG

LYS (13 residues, none to decide)
LYS A 32            surface  -                              LYS
LYS A 404     9.26  surface  ASP A 368                      LYS

ASP (22 residues, none to decide)
ASP A 50      3.65  surface  -                              ASP
ASP A 67      4.07  surface  -                              ASP

GLU (29 residues, 1 to decide)
GLU A 452     7.85  buried   -                              GLU        decide

HIS (15 residues, 4 to decide)
HIS A 48      6.50  surface  -                              HIP        decide
HIS A 258    11.57  buried   metal ion ZN A 600; GLU A 2... HID
HIS A 376     1.31  buried   carboxylate of HEM A 800       HIP
[103 more rows]

Residues to be renamed: 15. Residues that need your decision (marked 'decide'): 5.

Estimated net charge of the protein with these states: +0 (35 Arg, 13 Lys and
3 doubly protonated His; 22 Asp and 29 Glu, and the deprotonated Cys residues;
the two termini of a chain cancel).
With the metal ions: +6 (metal ions: 3 Zn(+2); not included: the hetero groups
HEM, RTZ).
Residues with 400 or more atoms around them that are treated as surface
residues, because their charged atoms are 20% or more exposed to the solvent:
20 (ARG A 62, ARG A 123, ARG A 132, ARG A 269, ARG A 296, LYS A 404, LYS A
429, ASP A 59, ASP A 67, ASP A 179, ...).
Atom count compared with PROPKA for 113 residues: 113 agree, 0 differ.

Review the ARG proposals? [a = all 35 residues,
y = accept them as they are, n = cancel] (y)

[the same question for LYS, ASP and GLU]

Review the HIS proposals? [d = the 4 that need a decision, a = all 15,
y = accept them as they are, n = cancel] (d)
The residues are shown one by one. Press Enter to accept the proposal, enter one
of the letters shown to change it, or enter a to accept all that follow.

[1/5] GLU A 452   buried (682 atoms; charged atoms 0% exposed)   pKa 7.85 (pH 7.0)
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      OE1: O of HOH A 518 (3.10 Å, donor or acceptor)
      OE2: O of HOH A 518 (2.58 Å, donor or acceptor)
    Proposed: GLU
        buried without an ion pair; charged if it is a nucleophile or a general base,
        neutral if it is a general acid in the state you model
    Accept GLU? [Enter = yes, c = GLU, 1 = GLH on OE1, 2 = GLH on OE2] 1
[2/5] HIS A 48   surface (284 atoms; charged atoms 28% exposed)   pKa 6.50 (pH 7.0)
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      ND1: O of LEU A 47 (3.42 Å, acceptor)
      NE2: O of LEU A 38 (3.14 Å, acceptor)
    Proposed: HIP
        both ring nitrogens face hydrogen-bond acceptors
    Net charge of the system: +7 with this residue as HIP, +6 as HID or HIE
        (all other residues in their proposed or chosen states)
    Accept HIP? [Enter = yes, d = HID, e = HIE, p = HIP]
[3/5] HIS A 167   surface (354 atoms; charged atoms 42% exposed)   pKa 6.22 (pH 7.0)
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      ND1: none
      NE2: O of HOH A 571 (2.82 Å, donor or acceptor)
    Proposed: HIE
        no decisive hydrogen bonds and the pKa is close to the pH; HIE or HIP
    Net charge of the system: +7 with this residue as HIE, +8 as HIP
        (all other residues in their proposed or chosen states)
    Accept HIE? [Enter = yes, d = HID, e = HIE, p = HIP]
[4/5] HIS A 477   surface (357 atoms; charged atoms 67% exposed)   pKa 6.50 (pH 7.0)
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      ND1: none
      NE2: none
    Proposed: HIE
        no decisive hydrogen bonds and the pKa is close to the pH; HIE or HIP
    Net charge of the system: +7 with this residue as HIE, +8 as HIP
        (all other residues in their proposed or chosen states)
    Accept HIE? [Enter = yes, d = HID, e = HIE, p = HIP]
[5/5] HIS A 478   surface (336 atoms; charged atoms 55% exposed)   pKa 6.50 (pH 7.0)
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      ND1: none
      NE2: none
    Proposed: HIE
        no decisive hydrogen bonds and the pKa is close to the pH; HIE or HIP
    Net charge of the system: +7 with this residue as HIE, +8 as HIP
        (all other residues in their proposed or chosen states)
    Accept HIE? [Enter = yes, d = HID, e = HIE, p = HIP]
Titratable residues of 'tbg.pdb': 114 (pH 7.0)
Residue        pKa  Location Ion pairs and metal ions       Proposed
[114 rows]

Residues to be renamed: 16. Residues that need your decision (marked 'decide'): 0.

Estimated net charge of the protein with these states: +1 (35 Arg, 13 Lys and
3 doubly protonated His; 22 Asp and 28 Glu, and the deprotonated Cys residues;
the two termini of a chain cancel).
With the metal ions: +7 (metal ions: 3 Zn(+2); not included: the hetero groups
HEM, RTZ).

Accept these states? [y = write the file, r = review the groups again, n = cancel] (y)
Suggested output file name: '01-tbg-ProtonationAssigned.pdb'
Press Enter to accept it, type 'o' to overwrite 'tbg.pdb', or enter another name:
States: ARG 35, ASP 22, GLH 1, GLU 28, HID 5, HIE 7, HIP 3, LYS 13.
Renamed 16 residues.
Exchanged the carboxylate oxygens of 1 residue (protonation on OD1 or OE1).
The structure has been written to '01-tbg-ProtonationAssigned.pdb'.
AMBER: tleap reads these residue names and adds the hydrogen atoms. For every
disulfide bond, add a 'bond' command for the two SG atoms to the tleap input.
The program now operates on '01-tbg-ProtonationAssigned.pdb' (3932 atoms).

Write a report of this step, with text for a manuscript? (y)
Enter the name of the report file (default: ps.txt):
The report has been written to 'ps.txt'.
```

With two pKa files, here the PROPKA 3 output in the log file of the PDB2PQR server and the csv file of the PypKa server for PDB entry 1WCG, the table has one pKa column for each source (shortened):

```text
Titratable residues of '03-1wcg-flipped.pdb': 119 (pH 7.0)
Residue     PROPKA 3    PypKa    Location Ion pairs and metal ions       Proposed
ARG A 36       13.82             surface  GLU A 31                       ARG
LYS A 388      10.30    14.07    buried   ASP A 385; ASP A 379           LYS
GLU A 167       5.67     1.29    surface  -                              GLU
GLU A 374       7.51     2.82 !  buried   ARG A 77                       GLU
HIS A 59        7.03     8.25    surface  ASP A 56; GLU A 26             HIP/flip   decide
HIS A 122       1.34     6.57    buried   -                              HID
HIS A 431       5.93     7.10 !  surface  -                              HID
[112 more rows]

The pKa columns are, in this order: PROPKA 3, PypKa. A pKa is taken as
decisive only if all sources agree, so the value nearest to the pH is used for
the proposals. For 2 residues (marked !), the sources lie on opposite sides of
the pH, so the pKa does not decide: GLU A 374, HIS A 431.
...

[3/6] HIS A 59   surface (392 atoms; charged atoms 17% exposed)   pH 7.0
    pKa: PROPKA 3 7.03, PypKa 8.25
    Ion pairs and metal ions: ASP A 56 (2.53 Å); GLU A 26 (2.87 Å)
    Hydrogen-bond partners (within 3.5 Å):
      ND1: OD1 of ASP A 56 (2.53 Å, acceptor); O of HOH A 2147 (3.27 Å, donor or acceptor); OD2 of ASP A 56 (3.38 Å, acceptor)
      NE2: OE2 of GLU A 26 (2.87 Å, acceptor); OE1 of GLU A 26 (3.00 Å, acceptor); O of HOH A 2156 (3.29 Å, donor or acceptor); O of HOH A 2055 (3.32 Å, donor or acceptor)
    Ring orientation: FLIPPED by 180° (ND1 and NE2 are listed in their new places)
        score of the deposited ring: 2; of the flipped ring: 5
        (the flipped ring includes 1 for the temperature factors: those of ND1 and NE2 are 20% higher than those of CD2 and CE1)
    Proposed: HIP/flip
        the flipped ring has better hydrogen bonds than the deposited one; in the flipped ring:
        both ring nitrogens face hydrogen-bond acceptors
    Net charge of the system: -5 with this residue as HIP, -6 as HID or HIE
        (all other residues in their proposed or chosen states)
    Accept HIP/flip? [Enter = yes, d = HID, e = HIE, p = HIP, f = use the deposited ring]
```

After the step, the program asks whether to write a report of it (default: yes; file name ps.txt). The report is meant as a record and as material for a manuscript. It contains a summary in sentences that can be adapted for a methods section, the numbered references with their DOIs, the list of residues in every state, the sum of their charges, the criteria that were applied, and the details of every residue (location, pKa, ion pairs, hydrogen-bond partners and the reason for its state). In the summary the residues are named as in a paper (His232, 258 and 352); the chain is added if the structure has several chains. The report is offered also when no residue had to be renamed. For the 3TBG example with all proposals accepted, it begins like this:

```text
REPORT OF THE STEP 'PS'
Written by ProteinSetup, version 01.23 (2026-11-30)

SUMMARY (text that can be adapted for a manuscript)

The protonation states of the titratable residues (Arg, Lys, Asp, Glu and His)
were assigned with the ProteinSetup program [1] for pH 7.0, by considering the
solvent exposure of each residue (on the surface or buried [2]), the possible
formation of ion pairs [3], the coordination to metal ions and the
hydrogen-bond pattern around the titratable atoms [4] and with the pKa values
predicted by PROPKA [2,5]. Arg, Lys, Asp and Glu residues were taken as
charged if they are solvent-exposed, bound to a metal ion or involved in an
ion pair with a group of the opposite charge; buried residues without such a
partner were examined individually, because the protonation states of such
residues can be decisive for the results [6]. With these rules, all Arg, Lys,
Asp and Glu residues were found to be charged. His232, 258, 352, 361 and 419
were protonated on ND1; His94, 167, 324, 426, 463, 477 and 478 were protonated
on NE2; and His48, 376 and 416 were doubly protonated on both ND1 and NE2.

[the references and the details of the step follow: the assigned states, the
criteria, and the location, pKa, ion pairs and hydrogen-bond partners of every residue]
```

Donors and acceptors used for the hydrogen-bond partners. Donor: backbone N (not of proline), Asn ND2, Gln NE2, Trp NE1, Arg NE, NH1 and NH2, Lys NZ. Acceptor: backbone O and OXT, Asn OD1, Gln OE1, Asp OD1 and OD2, Glu OE1 and OE2. Donor or acceptor: Ser OG, Thr OG1, Tyr OH, water O, the ring nitrogens of a His whose state is not yet set, and the oxygens of ASH and GLH; in HID, HIE and HIP the protonated nitrogen is a donor and the other an acceptor. In hetero groups, an oxygen of a carboxylate, phosphate or sulfate group, a carbonyl oxygen (C–O shorter than 1.30 Å) and an oxygen bonded to two atoms are acceptors, and other oxygens (hydroxyl groups) are donors or acceptors; a nitrogen bonded to one atom or none is a donor, one bonded to two atoms is a donor or acceptor, and one bonded to three atoms is not counted; halide ions are acceptors. Sulfur atoms are not included.

Limits: the hydrogen bonds are judged from distances only, without angles; the amide groups of Asn and Gln are taken as they are in the file, so run the flip command first; and coupled residues, catalytic residues and residues with a pKa near the pH always need your judgement. For the active site, compare the proposals with the crystallographic article, and consider testing alternative states.

Sources: H. Li, A. D. Robertson and J. H. Jensen, Proteins 61 (2005) 704, and M. H. M. Olsson et al., J. Chem. Theory Comput. 7 (2011) 525 (PROPKA, buried residues, accuracy); D. J. Barlow and J. M. Thornton, J. Mol. Biol. 168 (1983) 867 (ion pairs); E. N. Baker and R. E. Hubbard, Prog. Biophys. Mol. Biol. 44 (1984) 97 (hydrogen-bond distance); M. J. Harms et al., PNAS 108 (2011) 18954, and A. Shrake and J. A. Rupley, J. Mol. Biol. 79 (1973) 351 (solvent-accessible area); P. B. P. S. Reis et al., Nucleic Acids Res. 52 (2024) W294 (PypKa server); C. A. Fitch et al., Protein Sci. 24 (2015) 752 (arginine); W. F. Reynolds et al., J. Am. Chem. Soc. 95 (1973) 328, and J. A. Vila et al., PNAS 108 (2011) 5602 (histidine tautomers); D. G. Isom et al., PNAS 108 (2011) 5260 (buried lysines); G. R. Grimsley, J. M. Scholtz and C. N. Pace, Protein Sci. 18 (2009) 247 (measured pKa values); J. M. Word et al., J. Mol. Biol. 285 (1999) 1735 (ring and amide flips); S. Jafari, U. Ryde and M. Irani, J. Chem. Theory Comput. 17 (2021) 1822 (importance of the protonation states); the Amber reference manual (residue names; ASH and GLH carry the hydrogen on OD2 and OE2; HIS is read as HIE).

report — Writes an overall report of the set-up steps of the session, with text that can be adapted for the methods section of a manuscript. The program keeps a record of every step that writes a structure, from the file that was opened to the file it operates on now, so that the steps of a session always follow one another. The steps chain, missing, occ, het, shortcon, flip, cys and ps are described in sentences; the other steps (for example tidy or rename) are only listed. The report contains:

- Steps: the commands in the order in which they were run, with the input and output file of each.
- Summary: one paragraph on the structure and its preparation, and one on the protonation states. The first paragraph starts with the structure that was opened: its PDB code, the experimental method and the resolution, and the literature reference of the entry, which is taken from the JRNL records of the PDB file (check its capital letters before use). It then describes the chains that were kept, the unresolved residues and whether they were rebuilt, the rebuilt side-chain atoms, the alternate conformations, the hetero groups and water molecules that were removed or kept, the waters removed because of short contacts, and the states of the cysteines. The ProteinSetup program is cited once.
- References: numbered in the order in which they are cited, with their DOIs.
- Details of every step, for example the kept conformation of every residue with alternate locations, or the criteria and the residue table of the ps step.

The file name is asked for (default setup.txt). If two or more described steps have been carried out and the overall report has not been written since the last of them, the program also offers to write it when you quit (q).

Reports of single steps. After each of the steps chain, missing, occ, het, shortcon, cys and ps, the program asks whether to write a report of that step alone (file names chain.txt, missing.txt, occ.txt, het.txt, shortcon.txt, cys.txt and ps.txt). The default answer is no, except for ps, where it is yes. The cys report gives the cysteines in disulfide bonds (CYX), those bound to metal ions (CYM) and the number of protonated ones (CYS); the shortcon report gives the water molecules that were removed. Note that the shortcon command also has its own file with the list of contacts, whose default name is shortcon.txt as well: give one of the two another name if you want both. A step report has the same parts as the overall report, for one step. The missing step is reported also when nothing is rebuilt, because the statement that the unresolved residues were not modelled belongs in a manuscript.

The example is the overall report for PDB entry 1HET after the commands chain, missing, occ, het, shortcon, cys and ps:

```text
REPORT OF THE PROTEIN SET-UP
Written by ProteinSetup, version 01.23 (2026-11-30)

STEPS

  1. chain     1het.pdb -> 01-1het-chainA.pdb
  2. missing   01-1het-chainA.pdb
  3. occ       01-1het-chainA.pdb
  4. het       01-1het-chainA.pdb -> 02-1het-HetRemoved.pdb
  5. shortcon  02-1het-HetRemoved.pdb -> 03-1het-NoShortContacts.pdb
  6. cys       03-1het-NoShortContacts.pdb -> 04-1het-cys.pdb
  7. ps        04-1het-cys.pdb -> 05-1het-protonated.pdb

SUMMARY (text that can be adapted for a manuscript)

The calculations were based on the structure with the PDB code 1HET [1] (X-ray
diffraction, 1.15 Å resolution). The structure was prepared for the
calculations with the ProteinSetup program [2] as follows. The structure
consists of two chains (A and B, with 374 and 374 resolved residues). Only
chain A was used in the calculations. No residues are missing in the
structure. Alternate conformations are present for 64 residues. For each of
them, one conformation was kept: the one with the highest occupancy. The
hetero group MRD was removed (the names are the residue names of the PDB
file). The hetero groups NAD and ZN (2 copies) were kept. All 752 crystal
water molecules were kept. Two crystal water molecules in short contact with
other atoms (closer than 2.2 Å) were removed. Cys46, 97, 100, 103, 111 and 174
coordinate a metal ion and were deprotonated (CYM). The other 8 Cys residues
were protonated (CYS).

The protonation states of the titratable residues (Arg, Lys, Asp, Glu and His)
were assigned for pH 7.0, by considering the solvent exposure of each residue
(on the surface or buried [3]), the possible formation of ion pairs [4], the
coordination to metal ions and the hydrogen-bond pattern around the titratable
atoms [5] and with the pKa values predicted by PROPKA [6,7]. Arg, Lys, Asp and
Glu residues were taken as charged if they are solvent-exposed, bound to a
metal ion or involved in an ion pair with a group of the opposite charge;
buried residues without such a partner were examined individually, because the
protonation states of such residues can be decisive for the results [8]. With
these rules, all Arg, Lys, Asp and Glu residues were found to be charged.
His67, 138 and 139 were protonated on ND1 and His34, 51, 105 and 348 were
protonated on NE2.

REFERENCES

[1] R. Meijers, R.J. Morris, H.W. Adolph, A. Merli, V.S. Lamzin, E.S.
     Cedergen-Zeppezauer, On the enzymatic activation of nadh, J. Biol. Chem.
     276 (2001) 9316. https://doi.org/10.1074/jbc.m010870200 (taken from the
     JRNL records of the PDB file; check the capital letters)
[the other references and the details of every step follow]
```

The text is a draft: read it against what you did and why. The program cannot know the reasons for your choices (for example why one chain was used), and the description of the active site, of catalytic residues and of states decided by other calculations has to be added by you. The reference for ProteinSetup gives the author and the version of the program; replace it with the publication of the program when there is one.

The former his command, which set the histidine states one by one, has been merged into ps, which assigns the states of the histidines together with those of the other titratable residues; typing his shows a message that says so.

### 🧲 Receptor and ligand files for docking (dock)

The dock command writes a structure in the PDBQT format that AutoDock and AutoDock Vina read, for the receptor or for the ligand that is docked into it. The opened PDB file is not changed, and the command does not start a new step of the numbered series. Since version 01.61 the command first works out which of the two the opened structure is, and says so with the counts the reading rests on: the number of atoms, the number of groups once the water is left out, and how many of those groups are residues of a protein or of a nucleic acid. A structure that holds such residues is read as a receptor; one that holds a single group, or at most three groups none of which is such a residue, is read as a ligand. The reading is only a proposal: the next question takes r or l, so a structure read wrongly, or one that is to be treated as the other kind, is put right with one letter. A ligand goes straight to the conversion described under the ligand of the configuration file below and is asked nothing about a box, a configuration file or a grid, because those belong to the receptor; everything else in this section is about a receptor. Answering r for a structure that was read as a ligand is allowed, because a small molecule can be the receptor of a docking, but the command then says what such a file is and is not (since version 01.69): a receptor file is a plain list of atoms with no torsion tree, and AutoDock and AutoDock Vina refuse it where a ligand is wanted, stopping at the first atom with the message that an inappropriate tag was found. A ligand is written by answering l, which since version 01.67 takes the charges of a force field as well. The command then asks where the receptor comes from: press Enter to use the opened PDB file, or enter the name of the file of an MD program that holds the charges (an AMBER topology, a GROMACS topology, a CHARMM or NAMD structure file, or a PQR file; the kind is recognised from the content of the file). The files of the working directory that hold charges are listed first, each with the kind it was recognised as, and any of them can be chosen by its number (since version 01.68); when the directory holds none, the command says so. The list is made by putting every file of the directory to the same test that reads the name typed, so a topology called prmtop, with no ending at all, is listed as surely as one called system.parm7, and a PDB file or a trajectory is not listed at all. It then works on one of the following kinds of input and says which one it found: When the receptor has been written, the command can also write the input files of the docking run (see the end of this section).

- AMBER topology and coordinate files (since version 01.41). Enter the name of the topology file (prmtop or parm7, in the format with %FLAG sections) and then that of the coordinate file (inpcrd, rst7 or restart in text form; a file with the same name and one of these endings is proposed, and for a topology called prmtop.\* the file prmcrd.\* or inpcrd.\* with the same ending). The atom names, residue names, charges and elements are read from the topology (the charges are divided by 18.2223; the element is taken from the atomic number or, in older files, from the mass) and the coordinates from the coordinate file; velocities and box lengths are ignored. The hydrogens and charges are therefore exactly those that tleap made, including your own parameters for cofactors, ligands and metal sites, and no other program is needed to combine the two files. If the system holds more than 50 water molecules, the command offers to leave out the water and the Na+, K+ and Cl- ions (this holds for all MD programs). On request it also writes a PDB file with the charges in columns 55-64 (name of the topology with -charges.pdb). If the topology has a general name (prmtop, parm7, parm, top, topol or topology, with any ending), the two output files are called receptor.pdbqt and receptor-charges.pdb. Residues are numbered as in the topology and have no chain identifier. tleap numbers the residues from 1, so these numbers differ from those of the structure you started from. If the opened PDB file holds the same residues in the same order as the topology (which is the case for the file that tleap loaded; protonation variants such as HIS and HID and the names of water count as the same), the command says so and offers to take the chain identifiers and residue numbers from it (since version 01.42; the default answer is no). This offer is made for the files of all MD programs. A binary (NetCDF) restart file is refused with a hint how to convert it. Topologies made by chamber (CHARMM force field in AMBER format) are read as well. Particles with the mass 0 (the fourth site of TIP4P water and other extra points) are left out, and their charge is added to the first heavy atom of their residue, so that the residue keeps its total charge (since version 01.45; this holds for all MD programs). The atomic number is not used to recognise such particles, because tleap also writes 0 or -1 for an atom type without element, such as that of a metal ion with parameters of one's own.
- GROMACS topology and coordinate files (since version 01.44). Enter the name of the topology (.top) and then that of the coordinate file (.gro, of which the coordinates are converted from nm to Å, or PDB; a .gro file with the name of the topology, or conf.gro, is proposed). The charges are read from the [ atoms ] sections of the molecule types, and the molecules are taken in the order of the [ molecules ] section. The directives #include, #define, #ifdef, #ifndef, #else and #endif are followed; included files are searched in the folder of the topology, in the working folder, in \$GMXLIB, in \$GMXDATA/top and in the usual installation folders. An included file that is not found is skipped and named. A molecule type whose definition was not found is left out and named; this is normally the case for water and ions, which are defined in the files of the force field, and it is assumed that each such molecule is one residue. If such a molecule belongs to the receptor, copy its .itp file next to the topology. The residue numbers are those of the coordinate file (pdb2gmx keeps the numbers of the PDB file). The element is taken from the mass, unless the mass points to an element that does not start with the first letter of the atom name (the united CH2 group of the GROMOS force fields has the mass of nitrogen); the name then decides. Particles with the mass 0 (virtual sites) are left out as described for AMBER. If an [ atoms ] line gives no charge or mass, the values of the atom type in [ atomtypes ] are used, as GROMACS does. The binary run input file (.tpr) cannot be read: give the .top file.
- CHARMM or NAMD structure file and coordinates (since version 01.44). Enter the name of the structure file (.psf; the normal, extended and X-PLOR forms are read) and then that of the coordinate file: a PDB file with the same atoms in the same order, from which the chain identifiers and residue numbers are then taken, or a CHARMM coordinate file (.crd or .cor, normal or extended). The charges and masses are read from the !NATOM section. Particles with the mass 0 (lone pairs) are left out as described for AMBER, and this is reported. A line with an empty segment name is recognised.
- PQR file (since version 01.44). A PQR file holds the coordinates and, after them, the charge and the radius of every atom, separated by blanks; it is written, for example, by PDB2PQR and can be made by several other programs. No coordinate file is asked for, and the radii are not used. This is the route for a program that is not named above: any file with the columns name, residue name, optional chain, residue number, x, y, z, charge and radius can be read. Coordinates that touch each other, such as -61.710-104.919, are separated.
- A PDB file with partial charges in columns 55-64, directly after the coordinates (the format that the charge command reads; such a file is obtained, for example, from an AMBER topology), and with all hydrogen atoms. The charges are kept, so the result suits AutoDock 4, AutoDock-GPU and AutoDock Vina.
- A standard PDB file without charges (since version 01.40), for example the output of ps. Once the hydrogens are settled, the command asks for the charges (since version 01.46): g for Gasteiger charges, k for Kollman charges (since version 01.47), or n (the default) for none. With n, all charges are written as 0.000. AutoDock Vina and the programs derived from it (smina, gnina, QuickVina, Vinardo) do not use the charges, so the file suits them; it does not suit AutoDock 4, AutoDock-GPU or vina --scoring ad4, which use the charges and would give meaningless results. If the file has hydrogen atoms, they are used as they are; the PDB file that the tleap command savepdb writes is such a file, as is the PDB file of gmx pdb2gmx or of CHARMM-GUI. If the file has no hydrogen atoms, the command can add the polar hydrogens of the standard residues (see below), but the receptor is then a rough one, and since version 01.43 the command warns about it: the hydrogens are placed in standard positions and are not optimised, hetero groups receive none, nothing is completed, and the last residue of a chain that has no OXT atom is named (the atom is not built). It then asks for the name of a structure file with all hydrogens from the program that builds the system for the simulation: the PDB file of the tleap command savepdb (AMBER), the .gro or PDB file of gmx pdb2gmx (GROMACS), or the PDB or .crd file of CHARMM, CHARMM-GUI or psfgen (since version 01.44; version 01.43 named only tleap). Press Enter to continue with the opened file, or enter 0 to stop. If you give such a file, the receptor is taken from it, and if the opened file holds the same residues in the same order, the command offers to take the chain identifiers and residue numbers from the opened file (tleap numbers the residues from 1; the default answer is no). For force-field charges, enter the file with the charges at the first question instead. Gasteiger charges are computed as AutoDockTools computes them: the command contains a port of the PyBabel code that AutoDockTools uses (the atom types of Babel 1.6, assigned from the number of bonds, the bond angles and the bond lengths, and six cycles of partial equalisation of orbital electronegativity). The charges are computed on the atoms as they are, that is with the polar hydrogens only if the command added them, or with all hydrogens if the file had them; the hydrogens on carbon are then removed and their charges added to the carbons. The method has no parameters for metal ions and gives a lone atom the charge 0 (this is why AutoDockTools writes 0.000 for Zn, Fe and a lone oxide), so the command asks for the charge of every group that consists of one atom. It proposes +2 for Zn, Mg, Ca and Mn, +1 for Na, K and Li and -1 for the halide ions (program defaults) and 0 for everything else, for example Fe, of which you enter the charge. A note lists the residues whose Gasteiger charges do not add up to the charge that the residue name gives: the method gives no net charge to protonated histidine (HIP) or to deprotonated cysteine (CYM), and it decides from the bond lengths whether a carboxylate is charged. AutoDockTools gives the same values; they are a property of the method. For charges that follow the protonation states, use the force-field route. Kollman united-atom charges are taken from the table of AutoDockTools (qkollua.py, G. M. Morris, 1992, from the united-atom force field of Weiner et al., 1984) with the rules of AutoDockTools: every atom takes the charge of its residue name and atom name; a residue with two or three hydrogens on its backbone nitrogen is an N-terminus (N +0.257, CA +0.055, each of these hydrogens 0.312; for proline N +0.274, CA +0.030, CD +0.029 and 0.333) and a residue with OXT a C-terminus (OXT -0.706, CA -0.006, C -0.082, O -0.206). The names of the MD programs are mapped onto the table: HIE and HSE to HIS (hydrogen on NE2), HID and HSD to HISD, HIP and HSP to HIS+, CYX to CYS (half-cystine), a CYS with HG to CYSH, and the names of water to HOH; a residue called HIS is assigned from the hydrogens that it carries. The table holds the amino acids, the caps ACE, N-M and NH2, water and, since version 01.51, the nucleic acids (DNA and RNA, with their terminal forms); the phosphate oxygens are found whether the file names them OP1 and OP2 or O1P and O2P, and the sugar atoms whether their names carry a prime or a star. A group that the table cannot charge keeps the charge 0.000 on all its atoms, as in AutoDockTools. Two kinds of group are affected: one that the table does not hold at all, for example a haem or another cofactor, and a nucleic acid whose hydrogen atoms are not in the file, because the entries of the nucleotides, unlike those of the amino acids, are all-atom entries that need the hydrogens of the sugar. Since version 01.51 the command names these groups and offers to compute Gasteiger charges for them, so that the Kollman charges of the protein are kept and the cofactor or the ligand is charged as well; before, a haem went into the file with 0.000 on all its 42 atoms and was invisible to the electrostatic term of AutoDock 4. The two sets of charges were not derived together, so the charges at a covalent bond between such a group and the protein do not add up to a whole number, and a note says so. The charge of every single-atom group is asked for as for Gasteiger charges. The table has no entry for deprotonated cysteine (CYM), protonated Asp and Glu (ASH, GLH) or neutral lysine (LYN); these take the charges of the parent residue and are listed in a note, because their total charge is then not that of their protonation state. In contrast to Gasteiger charges, Kollman charges give every other residue the whole charge of its state (HIP +1, Asp and Glu -1).

In both cases the command does the following:

- Hydrogen atoms bonded to carbon are removed, and the charge of each is added to its carbon atom (united atoms). All other hydrogen atoms are kept. Bonds are found from the distances: two atoms are bonded if their distance is below the sum of their covalent radii plus 0.45 Å, and a hydrogen belongs to its nearest bonded heavy atom.
- Each atom receives its AutoDock type: C for carbon, or A for a ring carbon of Phe, Tyr, Trp and His (by name, as AutoDockTools does) and for a carbon in a planar ring of five or six atoms of any other group (all ring torsion angles below 7.5°, the planarity test of AutoDockTools); N for nitrogen, or NA (acceptor) for a nitrogen with at most two bonds, such as the unprotonated ring nitrogen of histidine; OA for oxygen; SA for sulfur, or S for a sulfur with three or four bonds of which at least one goes to an oxygen bonded to nothing else (sulfate, sulfonate, sulfone, sulfoxide); HD for every hydrogen that is kept; and the element symbol for other atoms (for example Zn or Fe). The element is taken from the atom name. These rules follow the source code of AutoDockTools (atomTypeTools.py; version 01.45 corrected the rules for nitrogen, sulfur and hydrogen, which changes nothing for a protein with all its hydrogens). The symbols of the elements are written with a capital and a small letter (Zn, Fe, Cl), as AutoDock Vina requires. Two warnings concern the types: one lists types that AutoDock Vina reads but that are not in the standard parameter file of AutoDock 4 (Cu, Na, K, Co, Ni, Cd, Hg, Se, Si), the other lists types that neither program knows (for example Mo); AutoDock Vina refuses a receptor that holds such a type.
- The charges are written with three decimals, the precision of the format. They are rounded residue by residue so that every residue keeps its total charge, and with Gasteiger charges, whose residue totals are not whole numbers, a last correction keeps the total charge of the file; rounding each atom on its own would shift the total charge (by 0.17 e in the test structure of 470 residues). A warning is given if the total charge of the file is not a whole number, which AutoDock 4 also reports. AutoDock Vina with its own scoring function and Vinardo do not use the charges; AutoDock 4, AutoDock-GPU and vina --scoring ad4 do. AutoDock 4 was calibrated with Gasteiger charges, so force-field charges on the receptor are a different, though widely used, charge model. AutoDockTools gives metal ions the charge 0 unless told otherwise, whereas this command keeps the charges of the force field.
- Every line is written as an ATOM record with occupancy and temperature factor 0.00, the charge in columns 71-76 and the atom type in columns 78-79. Atom names, residue names and numbers, and serial numbers are kept as they are, and TER records are copied. If an atom has no whole number in columns 7-11 (a file with more than 99999 atoms), all atoms are numbered anew, because AutoDock Vina reads these columns as a number. MODEL and ENDMDL records are not copied (only the first model is written), because AutoDock Vina refuses a receptor that holds them (since version 01.45).

Everything in the file is written, including water molecules, ions and ligands, so remove first what does not belong to the receptor. The default name of the output is that of the PDB file with the extension .pdbqt. Example:

```text
Enter a command: dock
...
Atoms read: 7456 (3719 hydrogens). Hydrogens on carbon removed: 2921.
Atoms written: 4535 (polar hydrogens: 798).
Atom types: A 331, C 2070, Fe 1, HD 798, N 644, NA 14, OA 662, SA 14, Zn 1
Total charge: +1.000 in the input, +1.000 in the PDBQT file.

The PDBQT file will be written to 'receptor.pdbqt'.
Press Enter to accept this name, or enter another file name (0 = do not write):
The receptor was written to 'receptor.pdbqt'.
```

Polar hydrogens added to a file without hydrogens. The residues are taken with the protonation states that their names give, so run cys and ps first; a histidine still named HIS receives the hydrogen on NE2, with a note. Added are: the backbone N-H (three hydrogens on the first residue of a chain, none on Pro), and the hydrogens of Arg, Asn, Gln, Trp, His (HID, HIE or HIP), Lys (three, or two for LYN), Ser, Thr, Tyr, Cys (not CYX or CYM), ASH, GLH and water. Hydrogens with a fixed position lie in the plane of their group (N-H 1.01 Å; amide and guanidinium N-H 1.02 Å). Hydrogens that can rotate (hydroxyl and thiol groups, ammonium groups, water) are placed in one position and are not optimised: Vina uses the polar hydrogens only to recognise hydrogen-bond donors, not their positions. No hydrogens are added to hetero groups; their N and O atoms are written as acceptors only, and the command lists these groups. The atoms are renumbered in this case.

The input files of the docking run (since version 01.48). When the receptor has been written, the command offers to write three more files: the configuration file of AutoDock Vina (conf.txt by default), the search box as a PDB file for viewing, and a grid parameter file (GPF) for AutoGrid 4; when the receptor carries charges, a second configuration file for the AutoDock 4 force field is written as well. It first asks for the file of the ligand that will be docked (PDBQT, PDB, MOL2 or SDF). The radius of gyration of its heavy atoms gives the size of the box: the edge is 2.857 times the radius of gyration, the ratio at which Feinstein and Brylinski (J. Cheminform. 2015, 7, 18) found the lowest deviation from the crystal pose for AutoDock Vina over 3659 complexes. A PDBQT file also gives the atom types for the grid parameter file. Without a ligand file the size is asked for, with the usual 22.5 A as the proposal.

The centre of the box is set in one of six ways. l: at a ligand in another structure file, a crystal structure with an inhibitor for example. The command lists the groups of that file, matches its amino acids to those of the receptor, superposes it on the receptor and reports the deviation, so that a file whose coordinates or residue numbers differ from those of the receptor (as after tleap, which renumbers from 1) can be used; the centre is the geometric centre of the chosen group. s: at the residues of a SITE record of a crystal structure file (since version 01.51). The Protein Data Bank lists in these records the residues that surround a ligand, a metal site or another binding site, and a REMARK 800 record gives the description of each site. The file is the entry as it was deposited, which is seldom the file the program is working on, so the command lists the PDB files of the working directory and takes any of three answers (since version 01.65): the name of a file, its number in that list, or a PDB ID, which is downloaded from the Protein Data Bank as the first prompt of the program does, and used at once. An entry that is already in the directory is offered before it is downloaded again, and a file of the directory is never passed over for a download: a name that exists is taken as that file. The command reads the file, lists its sites with their descriptions and the number of residues, and takes the geometric centre of the residues of the site that you choose. The residues are matched to the receptor as for the l option, that is by the sequence and not by the residue number, so the SITE records of a crystal structure can be used with a receptor that tleap has renumbered; a residue of the site that the receptor does not hold, a crystal water or a glycerol for example, is named and left out. The box is that of these residues and 5 A on each side, at least 22.5 A. r: at residues or groups of the receptor that you name, for example 'A 376, FE4', whose geometric centre is taken; this is the way a metal site is given, and a residue can be named by its number, by its chain and number or by its name. p: at the centre in the predictions.csv file of P2Rank or in a pocket file of fpocket. c: at coordinates that you enter. w: around the whole receptor, for blind docking, which is much less accurate.

Before the files are written, the command reports the centre, the volume and the residues and groups of the receptor that lie inside the box, and how many atoms of the site itself the box holds. It warns when the box holds no atom of the receptor, and then asks whether to write the files at all; when the site spreads over more than the box holds, which happens when residues far apart are named; when the volume is above 27000 A^3, the value above which AutoDock Vina prints a warning of its own; and when the grid would have more than 128 points in one direction, which many builds of AutoGrid refuse. Since version 01.56 it also names the groups of water, buffer ions and crystallisation additives that lie inside the box, because the receptor is written with everything the file holds and those groups fill part of the pocket, so that the ligand cannot go there; the het command removes them.

Flexible side chains (since version 01.51). Once the box is settled, the command offers to treat the side chains of residues that you name as flexible, which is what the --flex option of AutoDock Vina and the flexible residues of AutoDock 4 take. It first lists the residues inside the box whose side chain holds a rotatable bond, and the residues are named as for the r option. The side chain of each of them is taken out of the receptor and written to a file of its own, the name of the receptor with -flex.pdbqt, in which the rotatable bonds are marked with the ROOT, ENDROOT, BRANCH and ENDBRANCH records of a torsion tree and each residue lies between a BEGIN\_RES and an END\_RES record; the rest of the receptor goes to a file with -rigid.pdbqt. The root of every tree is the CA atom, and the backbone atoms stay in the rigid file. A bond is rotatable if it is a single bond, lies in no ring, has a heavy atom on both sides and is neither the C-N bond of the amide group of Asn and Gln nor a C-N bond of the guanidinium group of Arg, which are the conventions of AutoDockTools; Ala, Gly and Pro therefore have no rotatable side chain, Arg has four torsions, Lys five, Gln, Glu, Met and Tyr three, and the others two or one. The command warns, since version 01.56, when a residue that was named lies outside the box, because the maps of AutoGrid cover the box alone and the ligand cannot reach it there. It reports the torsions of every residue and warns when their number is above 16, beyond which the search of AutoDock Vina becomes unreliable.

A report of the docking step (since version 01.51). After the files have been written, the command offers to write a report of the step, as the ps, cys, flip, het, missing, occ, chain and shortcon commands do (dock.txt by default, and the step joins the overall report of the report command). The report holds a summary in sentences that can be adapted for a manuscript, with the numbered references of AutoDock 4, AutoDock Vina, AutoDockTools and the two charge models, and after it the details of the step: the receptor and the file it came from, the atoms read, written and merged, the atom types, the charge model and the total charge, the centre and the size of the box and where it came from, the flexible side chains with their torsions, and the files written.

The ligand of the configuration file, and the move line of the docking parameter file, name a PDBQT file: that is the only format in which AutoDock reads a ligand. A ligand file in another format (PDB, MOL2 or SDF) gives the size of the box, as it always did, and the files then name that file with the ending pdbqt in place of its own. Since version 01.54 the command offers to write that file itself, from a ligand in any of the formats it reads: the Gasteiger charges are computed as for a receptor and rounded so that the molecule keeps the whole charge of its state, the hydrogen atoms on carbon are merged into their carbon atoms and the polar ones kept, every atom is given its AutoDock type, and the rotatable bonds are written as a torsion tree of ROOT, BRANCH and TORSDOF records, with the root at the largest part of the molecule once those bonds are cut. A bond turns under the same rules as a flexible side chain: a single bond, in no ring, with a heavy atom on both sides, and neither the C-N bond of an amide nor a C-N bond of a guanidinium group. The atom types of that file, its number of torsions and the centre of its atoms then fill the ligand\_types line of the grid parameter file, which since version 01.55 holds the polar hydrogens (HD) of the ligand as well as its heavy atoms, because AutoDock needs a map for every type and stops with "Affinity map for atom type HD is not present" without it and the torsdof and about lines of the docking parameter file, so that no line has to be set by hand. What the command cannot do is add hydrogen atoms that the file does not hold: the Gasteiger method needs them, so a ligand without hydrogens is converted but a warning says that its charges are not those of the molecule. If the offer is declined, the command names Meeko (mk\_prepare\_ligand.py) and prepare\_ligand4.py of AutoDockTools instead. The configuration file holds the names of the receptor, the ligand and the output file, the centre and the size of the box, exhaustiveness 8, cpu 4 and seed 42. The seed is written because a run can be repeated exactly only with it. The box file holds the eight corners and the twelve edges of the box and can be opened together with the receptor in PyMOL or Chimera to see where the box lies. The grid parameter file holds the keywords of AutoGrid 4 in the order that it expects, with the number of grid points even in every direction, as AutoGrid adds a central point, and the spacing 0.375 A; the atom types of the receptor are those of the file just written and those of the ligand come from its PDBQT file. When side chains are flexible, the configuration file names the rigid part as the receptor and the flexible file after flex, and the grid parameter file is made for the rigid part, as AutoGrid requires. It then also holds exhaustiveness 32 in place of the usual 8, because every torsion of a side chain makes the search harder: in the test below, exhaustiveness 8 with five such torsions missed the crystal pose that the rigid receptor found, and 32 found it again. The command says so when it writes the files. When the receptor carries charges, the second configuration file (conf-ad4.txt beside conf.txt) holds scoring = ad4 and names the affinity maps in place of the receptor file, as that force field requires, and no box, because the maps hold it; the maps are made from the grid parameter file with autogrid4. A docking parameter file (DPF) is written beside it, since version 01.52, so that the AutoDock 4 program itself can be run after the same maps: it holds the maps, the ligand after move, the flexible file after flexres when side chains turn, the number of torsions of the ligand, the point about which its coordinates are given, and the parameters of the Lamarckian genetic algorithm with ten runs and a ranked cluster analysis. The torsions and that point are read from the ligand file; when no ligand file was given, they are written as 0 and the centre of the box, and the command says that both lines must be set. The grid parameter file holds the atom types of the flexible side chains as well as those of the ligand, because AutoDock reads a map for every type that moves and ends in a buffer overflow without one, and the docking parameter file holds 25000000 energy evaluations, the number of the long run of AutoDock, in place of the usual 2500000 when side chains turn. The command then prints the commands that run the docking, for AutoDock Vina 1.2, which has no option --log, and for the AutoDock 4 force field. With that force field it also says what the maps need: an atom type that is not in AD4\_parameters.dat needs a parameter\_file line in the GPF. The ligand types of the grid parameter file are those of the ligand file, or the usual types of an organic ligand when no such file was given, so a ligand with a halogen or a phosphorus atom needs its type added and the maps made again. The command also says, naming the groups, that AutoGrid will report an oxygen or nitrogen atom with no bonded atoms, and a division by zero that it prevented, for a single ion of those elements: AutoGrid works out from the bonds of such an atom the direction in which it accepts a hydrogen bond, an ion on its own has none, and the maps are still written with the ion as an acceptor in every direction, which is what it is.

When the opened structure is itself the ligand (since version 01.61), the command writes that one file and nothing else. It proposes the name of the opened file with the ending pdbqt and then reports what it did: the atoms read and how many of them are hydrogens, the hydrogens on carbon that were removed, the atoms written with their AutoDock types, the total charge and the number of active torsions. The warnings of the conversion are the same as above, and one more is added when the molecule has more than 32 torsions, which AutoDock 4 refuses and the search of AutoDock Vina cannot cover. A structure that does not look like one molecule is named as such, with its counts, and is written as a ligand only after that is confirmed, because the torsion tree of a protein, or of several molecules at once, means nothing for a docking. The charges are the Gasteiger charges of AutoDockTools unless the files of an MD program are given (since version 01.67): the command asks for the file that holds them, which may be an AMBER topology (prmtop, parm7), a GROMACS topology (.top), a CHARMM or NAMD structure file (.psf) or a PQR file, and presses them into the charge column in place of the Gasteiger ones. Here too the files of the working directory that hold charges are listed with their kinds and can be chosen by number (since version 01.68). Only the charges are read, in the order of the atoms, because the coordinates come from the structure that is open; a GROMACS topology is the one kind that needs its coordinate file as well, because the molecules of the system are counted there. The two files must hold the same atoms in the same order, and the command refuses them when the number of atoms differs or when an atom is a different element in the two, which is what a wrong or a reordered file looks like. Particles without mass (lone pairs, virtual sites) are left out and their charge is added to the first heavy atom, so that the molecule keeps its total charge. The same choice is offered where the l option of the binding site writes a ligand file (since version 01.67). Which charges to use depends on the program: AutoDock 4 scores an electrostatic term and its result changes with them, while AutoDock Vina scores no such term and gives the same result either way. The atoms of a converted ligand are renamed after their elements, C1, C2 and so on, so that the element can be read back from the name; past the 999th atom of a one-letter element the count is written in base 36 from CA00 upwards, because a fifth character would not fit the four columns of an atom name and would push every column of the line to the right.

The command was tested on one structure (a haem protein with a zinc site, 7456 atoms): the atoms kept and all 4535 atom types agree with a PDBQT file of the same structure prepared independently. The charges differ from that file by up to 0.01 e per atom, because that file holds only two decimals and a total charge of -0.85 instead of +1.00. For the route without charges, the hydrogens and charges were removed from the same structure and the command was run on the result: it added 798 polar hydrogens, with the same names in every residue as tleap had placed; the 696 hydrogens with a fixed position lie within 0.11 Å of the tleap positions (mean 0.03 Å), and all atom types are the same as with the charged file. Neither kind of output was run in a docking program. The reading of AMBER files was tested on two published pairs of topology and coordinate files from the test set of the ParmEd program (a capped ASH residue, 25 atoms, and thioredoxin, 1654 atoms, a topology without atomic numbers): the total charges are 0.000 and -4.000 before and after the conversion, and the charges of individual atoms agree with the force field (for example 0.1849 for N of the N-terminal Ser). The ring carbons of Phe, Tyr, Trp and His are given the type A from their names, because in a snapshot of a simulation the rings can be too distorted for the planarity test (in the thioredoxin snapshot, the test alone found 23 of 55). Version 01.42 was checked on the files of the same system as made by tleap (7456 atoms in 472 residues, with a haem group, an Fe ion with the charge +4, an oxo ligand with -2 and a Zn ion with +2): the PDB file with charges that the command writes has the same charges and coordinates for all 7456 atoms as the one made by the separate program (largest difference 0), the PDBQT file has the same 4535 atoms and atom types as the reference file, and the metal charges are kept (Fe 4.000, Zn 2.000). On the PDB file that tleap had loaded (no hydrogens), the route without charges gives the same atom types for all heavy atoms and the same 798 polar hydrogens; the only difference is the OXT atom of the last residue, which tleap adds and which is not built by this command. Version 01.43 was checked with the PDB file that savepdb wrote for this system (7456 atoms, no charges): entered at the new question, or opened directly, it gives the same 4535 atoms, names, coordinates and atom types as the route through the topology, with all charges 0.000; with the numbering taken from the opened file, residue 1 becomes Gly A 31. The readers of version 01.44 were tested on published files from the test sets of the ParmEd and MDAnalysis programs. GROMACS: lysozyme (1AKI, 1960 atoms) with the CHARMM27 topology and a solvated .gro file, and with the AMBER99SB-ILDN topology; the charges of all 1960 atoms and the coordinates agree with the two source files, the total charge is +8.000 before and after the conversion, and the 87 ring carbons of Phe, Tyr, Trp and His have the type A. The files of the force field were not available, so the 1000 water molecules were left out as described above; with these files in place the route was not tested. (The second topology lists water that its coordinate file does not contain; the command refuses this pair, and the test used a copy without that line.) CHARMM: a tripeptide (33 atoms) and adenylate kinase (3341 atoms) with PDB coordinates, and solvated dihydrofolate reductase (56057 atoms, of which 53568 of water were left out) with an extended .crd file; total charges 0.000, -4.000 and -11.000. PQR: adenylate kinase from PDB2PQR, which gives the same atom types and total charge (-4.000) as the route through the structure file of the same protein. All routes of the earlier versions give unchanged files. Not tested: a GROMOS (united-atom) topology, a topology with virtual sites or lone pairs, and files written by NAMD or OpenMM tools. For version 01.45 the rules were compared with the source code of AutoDockTools (atomTypeTools.py and the PyBabel atom typing), of AutoDock Vina (atom\_constants.h and parse\_pdbqt.cpp) and with the parameter file of AutoDock 4. All files of the tests above are unchanged by the corrections. New tests: a chamber topology of a tripeptide gives the same types and charges as the structure file of the same molecule, and that of solvated dihydrofolate reductase the total charge -11.000; boxes of TIP4P and TIP5P water (216 molecules each) lose their 216 and 432 extra points and keep a total charge of 0.000; a constructed file confirmed the type S for sulfate, NA for a nitrogen with two bonds, the two warnings about types, the new numbering and the omission of MODEL records. Not tested: a GROMACS topology that leaves out charges, and a structure file with empty segment names. Version 01.46: the Gasteiger method was checked against a PDBQT file that AutoDockTools wrote for the same structure (4537 atoms). Computed on the atoms of that file, the charges of the command agree with those of AutoDockTools for every atom to within the last decimal (largest difference 0.001; 3874 atoms identical, 663 differ by 0.001 through rounding). On the raw PDB file, with the hydrogens that the command adds, all 4162 compared atoms of the residues that carry the same hydrogens in both files agree to within 0.0015; the differences are confined to the residues where AutoDockTools placed other hydrogens (it protonated both ring nitrogens of every histidine, gave cysteine no thiol hydrogen and water one hydrogen) and to the ions. With Zn +2, Fe +4 and the oxide -2 entered, the total charge is +2.000 before and after the conversion. Not tested: Gasteiger charges for nucleic acids or for ligands kept in the receptor. Version 01.47: on the raw PDB file with the hydrogens that the command adds, all 4482 atoms of the residues that the Kollman table holds (apart from the N-terminal residue) have exactly the charge of the table, checked by a separate reading of the table file of AutoDockTools; all residue totals are whole numbers (Arg, Lys and HIP +1, Asp and Glu -1, the N-terminal Gly +1, the others 0); the haem has 0.000 on all atoms and CYM is listed in the note. With Zn +2, Fe +4 and the oxide -2 the total charge is +7.000; on the all-hydrogen file of tleap, which has the OXT atom, it is +6.000. No PDBQT file with Kollman charges written by AutoDockTools itself was available for comparison (the two reference files held the same Gasteiger charges). Version 01.48 was checked on the same structure. The receptor files of every route above are unchanged. A box at the iron and the oxo ligand has its centre at the mean of those two atoms and holds 352 atoms of the receptor in 56 residues and groups; a box at the haem taken from another structure file has the same centre whether that file is in the frame of the receptor or rotated by 0.9 rad and moved by 43 A (467 CA atoms matched, deviation 32.93 A before and 0.00 A after superposition). A ligand of 30 heavy atoms with a radius of gyration of 6.47 A gives an edge of 18.5 A, read alike from its PDBQT, SDF and MOL2 file. The box around the whole receptor is 70.3 x 67.0 x 72.8 A and raises the two warnings about the volume and the grid; a centre 200 A from the protein is reported as holding no atom of the receptor; two residues 40 A apart are reported as lying outside the box. The grid parameter file of the box at the iron has npts 50 50 50 and the receptor types A C Fe HD N NA OA SA Zn. Not tested: a file written by P2Rank or fpocket itself (only a constructed one), and no docking program was run. Version 01.51 was checked on the same structure, prepared by tleap (7456 atoms, 4535 written). The Gasteiger charges of the command were compared atom by atom with a PDBQT file that AutoDockTools wrote for the same protein: of the 3736 atoms that both files hold at the same coordinates, 88 per cent agree to within 0.02 e and 99 per cent to within 0.05 e (median 0.010 e). Every larger difference comes from the input and not from the method: the metal ions and the oxide, whose charges are entered here and are 0.000 in that file; the OXT atom of the last residue, which tleap adds and the other file does not hold; the thiol hydrogen of the free cysteines, which that file does not hold either; and the ring nitrogens of the histidines, because AutoDockTools had added a hydrogen to the unprotonated ring nitrogen of every histidine, which loses the difference between HID and HIE that this command keeps. The two reference files, named for Gasteiger and for Kollman charges, are byte for byte the same file, so no PDBQT file with Kollman charges from AutoDockTools was available for comparison here either. With the Kollman table and Gasteiger charges for the haem, the total charge is +4.000 before and after the conversion, and 40 of the 42 atoms of the haem now carry a charge. The option s was tested on the crystal structure that the receptor came from: of the 11 sites of that file, the site of the ligand matched 10 of its 12 residues to the receptor (the other two are a crystal water and a glycerol), and the centre of those residues lies 1.5 A from the centre of the ligand itself, which the file holds but the receptor does not. The torsion trees were checked for every residue type against the numbers above. For five flexible side chains with 12 torsions, the 4535 atoms of the receptor are divided into 4501 in the rigid file and 34 in the flexible one, with no atom in both and none lost, the serial numbers run from 1 in each file, and every BRANCH record names an atom of its own file and is closed in the right order. The bonds for the Gasteiger charges no longer join a hydrogen to a metal ion (the zinc of this structure was bonded to a hydrogen of a water molecule); this changes no charge and no atom type of the structures tested, because the method has no parameters for metals, and it was corrected because the bond is wrong. The report of the step was checked against the files written. The files were then given to AutoDock Vina 1.2.7 itself. The ligand of the crystal structure (thioridazine, 25 heavy atoms, four rotatable bonds) was written as a PDBQT file by a script of the test, taken out of the structure and docked back into the receptor, which comes from the same protein after tleap and holds no ligand. Vina read the receptor that the command writes without complaint and gave the pose of the crystal -9.079 kcal/mol; the receptors written with Gasteiger charges, with Kollman charges and with none give that same number, as they must, because the scoring function of Vina does not use the charges. With the configuration file of the command unchanged, the rigid receptor in the box that the option s had chosen from the SITE records of the crystal structure, the best of nine poses lies 0.30 A from the pose of the crystal (-9.952 kcal/mol, 36 s on two cores). With the side chains of Phe 82 and Glu 186 flexible (five torsions), the pair of files that the command writes was read as well, the side chains moved (the OE2 atom of Glu 186 by 2.95 A in the best pose), and at exhaustiveness 32 the best pose lies 0.40 A from the crystal pose with the lowest energy of all the runs (-10.06 kcal/mol, 5 min); at exhaustiveness 8 the same run found that pose only in third place and gave a pose 5.45 A away as its best, which is why the command now writes exhaustiveness 32 whenever side chains are flexible. The AutoDock 4 route was then tested as well, with AutoGrid 4.2.6 and AutoDock 4.2.6. AutoGrid read the grid parameter file that the command writes as it stands, the receptor types Fe and Zn included, and needed no parameter\_file line for them; it wrote all nine maps in 16 s, and its only two warnings are the ones about the single oxide ion that the command now announces before they appear. The docking then ran with the second configuration file unchanged, both with the rigid receptor and with the flexible pair. Two findings confirm that this route really does use the charges of the receptor, which is its purpose. AutoGrid refuses a receptor that carries none, with the message that no partial atomic charges were found in it, as the command says it will. And the same pose of the ligand, scored against maps of the same protein, gives -6.113 kcal/mol with the receptor that holds Kollman charges and Gasteiger charges for the haem and -8.856 kcal/mol with the receptor that holds Gasteiger charges throughout, a difference of 2.74 kcal/mol, where AutoDock Vina gives -9.079 kcal/mol for both: the charge model matters to this force field and not to that one, which is why a haem left at 0.000 mattered. For this route the ligand was prepared with its hydrogen atoms, which the crystal structure does not hold: they were added from the structure of thioridazine by a script of the test, and the dock command itself then typed the atoms, merged the hydrogens on carbon and computed the charges. The AutoDock 4 run finds the pose of the crystal, 1.60 A away, but puts it third and prefers a pose 6.6 A away by about 0.3 kcal/mol; raising the effort does not change that, so it is the energy model and not the search, and the same receptor and the same ligand under AutoDock Vina still give 0.30 A. Note that the aliphatic amine of this ligand is typed N3+ and carries the charge +1 although no proton sits on it in the file, which is what AutoDockTools does too. The AutoDock 4 program itself was then run on the docking parameter file that the command writes, unchanged, after the same maps. With the rigid receptor it finished in 85 s and its ranked cluster analysis put all ten runs in one cluster at -6.45 kcal/mol, whose pose lies 0.77 A from the pose of the crystal: that is a closer pose than the AutoDock 4 force field reached through the search of AutoDock Vina, which had ranked a pose 6.6 A away first, so the two searches rank differently on the same energies. This run also found the two faults that the command now avoids. With flexible side chains and the maps made for the ligand types alone, AutoDock ended in a buffer overflow, because it reads a map for every atom type that moves and the side chains hold a type that the ligand does not; the grid parameter file now holds the types of both. And with the usual 2500000 energy evaluations the ten runs of the flexible docking fell into four clusters with their best pose 7.54 A away, where 25000000, the number of the long run of AutoDock, gives three runs in the first cluster at -5.75 kcal/mol and a pose 1.77 A from that of the crystal, in 26 min; the command now writes that number whenever side chains turn. A second ligand was then docked into the same receptor, to test the command on a case it had not seen: tamoxifen, from the SDF file of the Protein Data Bank's chemical neighbour PubChem (C26H29NO, 28 heavy atoms, nine torsions), into the site of the RTZ ligand of the crystal structure. The SDF file was read for the size of the box (radius of gyration 4.28 A, largest distance 13.24 A, no atom types, so the usual types of an organic ligand went into the grid parameter file), and the ligand itself was prepared by the dock command: 29 hydrogen atoms on carbon merged, the types A 18, C 8, N 1 and OA 1, and the total charge +1.000, because the dimethylamino group is typed N3+ as in AutoDockTools. The three options that find the site all found this one pocket: the l option, given the crystal structure and its RTZ ligand, reported the two files to be in the same frame (the matched CA atoms 0.000 A apart) and put the centre of the box exactly at the centre of that ligand, with all 25 of its atoms inside the box; the s option put it 1.50 A away from that point, from the SITE records alone; and the p option, given a pocket file in the format of P2Rank, returned to the same centre. The r, c and w options and the warning for a box smaller than the ligand were tested on this case as well. AutoDock Vina then put tamoxifen into that pocket: -8.998 kcal/mol, the centre of the best pose 1.35 A from the centre of RTZ and every one of its 28 atoms within 4 A of an atom of RTZ. The box of 13.3 A that the command proposes from the ligand is wide enough: a box of 22 A about the same centre gives -9.035 kcal/mol and the same pose. With the side chains of Phe 90, Glu 186 and Ser 274 flexible (seven torsions, and the 4535 atoms divided into 4517 and 18 with none lost) the energy improves to -9.667 kcal/mol and the pose lies 1.19 A from RTZ. The AutoDock 4 force field agrees: -6.424 kcal/mol through AutoDock Vina, and AutoDock 4 itself, run on the docking parameter file with its torsdof line set as the command says, finished in 2 min 11 s with four of its ten runs in the first cluster at -6.28 kcal/mol and that pose 1.50 A from RTZ, 25 of its 28 atoms within 4 A of an atom of RTZ. This test found the fault that version 01.53 corrects: the configuration file had named the SDF file itself as the ligand, and AutoDock Vina stopped at it with a parsing error. The writing of the ligand, new in version 01.54, was tested on the same two ligands. From the SDF file of tamoxifen it writes 28 atoms with the types A 18, C 8, N 1 and OA 1, the total charge +1.000 and nine torsions, which is atom for atom the file that had been prepared by hand for the tests above, with the same coordinates, charges and types; AutoDock Vina gives -8.998 kcal/mol with it, as before, and the AutoDock 4 force field -6.424 kcal/mol through AutoDock Vina. AutoDock 4 itself, on the docking parameter file whose torsdof and about lines the command now fills from that file, finished in 2 min 29 s with five of its ten runs in the first cluster at -5.83 kcal/mol and a pose 2.00 A from that of RTZ, 25 of its 28 atoms within 4 A of an atom of RTZ. From the thioridazine of the crystal structure, which holds no hydrogen atoms, it writes 25 atoms with four torsions and warns that the charges are not those of the molecule. The same molecule written as a MOL2 file gave a PDBQT file identical to the one from the SDF file, so all three of the formats it reads were tested. Two differences from the files prepared by hand are improvements of the command: it rounds the charges so that the total is the whole charge of the state (+1.000 against +0.998), and it types the five carbon atoms of the piperidine ring of thioridazine C and not A, which is right, because that ring is not aromatic. The docking parameter file now also holds a fixed pair of seeds, as the configuration file of AutoDock Vina holds one, so that a run can be repeated; the default of AutoDock, pid and time, gives a different answer every time. Version 01.55 was then checked against files prepared by other programs, rather than against the command itself. The receptor of the imatinib example of the AutoDock Vina repository (PDB 1IEP, prepared with Meeko) holds 2702 atoms; the command writes 2702 atoms with the same coordinates, the same numbers of every type (A 236, C 1199, HD 473, N 362, OA 414) and charges that agree to a median of 0.003 e. The five atoms that differ are the sulfur atoms of the cysteines, which Meeko types S and charges -0.788 as a thiolate, where this command types SA and charges -0.095; the same difference appears at the guanidinium group of arginine, which Meeko leaves neutral (CZ +0.339) and this command charges +0.665. A PDBQT file of a third structure written by AutoDockTools itself settles which convention this command follows: AutoDockTools gives CZ +0.666 against this command's +0.665 and types the sulfur of cysteine SA, as the command does. The two preparation programs therefore differ from each other, and this command follows AutoDockTools, which is what it sets out to do. The Gasteiger charges were then checked against the source of PyBabel itself (gasteiger.py and atomTypes.py of MGLTools): the loop of this command reproduces calc\_sigma\_charges step by step, and all 19 of its parameter triples match the table that PyBabel builds, including the values it recomputes from ionisation energies (C2 8.785, 9.33, 1.52; O3 14.185, 12.933, 1.413; S3 10.135, 9.13, 1.38). The elements for which PyBabel holds parameters that this command does not (magnesium, silicon, aluminium, beryllium) are given no charge by AutoDockTools either, because its own lookup tests the two-letter symbol against a table that holds only Mg1, Mg2 and Mg3, so the two agree there as well. That source also settles a question the charges raise: PyBabel counts an oxygen with one heavy neighbour as free whether or not it carries a hydrogen, so a carboxylic acid is typed as a carboxylate and the molecule carries -1; since version 01.55 the command says so when a converted ligand does not come out neutral. The flexible side chain of the other example of that repository (PDB 1FPU, Thr 315) is reproduced exactly: the same ROOT and the same two nested BRANCH records over the same five atoms, the same types C, C, C, OA and HD, and charges within 0.005 e. Its rigid file holds 161 atoms fewer than the command writes, because Meeko deletes residues whose side chain is incomplete and the command keeps them, which the missing command reports. Running the files of the command on 1IEP reproduces the numbers that repository documents: -13.25 kcal/mol against -13.23 with the scoring function of AutoDock Vina, -14.98 against -14.72 with that of AutoDock 4, which the documentation calls seed-dependent, and the best pose 0.88 A from the crystal pose of the ligand. Every atom type that the command can write was checked against the table built into AutoGrid 4.2.6, and each one has parameters there. This comparison found the fault that version 01.55 corrects: the grid parameter file left the polar hydrogens of the ligand out of its ligand\_types line, because the reader of the ligand file skipped the hydrogen atoms, and AutoDock then stopped with "Affinity map for atom type HD is not present". Not tested: Kollman charges for a nucleic acid with all its hydrogens (the entries of the table were read from the file of AutoDockTools, and a DNA structure without hydrogens is reported as a group that the table cannot charge). Version 01.56 was put through a sweep of awkward input, to see that every answer is a message and not a traceback: a file of one atom, a file with alternate locations, insertion codes and a negative residue number, a file with no element columns, a PDBQT file read back as the receptor, serial numbers past 99999, a ligand file that is empty, that is not a structure file and that does not exist, a SITE file with no SITE records, a box of 0 and of 1000 A, letters where numbers belong at the box, the coordinates and the menus, and residues named as flexible that do not exist, that are named twice, and that are a water molecule or an ion. None of them gave a traceback, and two of them showed faults that this version corrects. A structure that holds no nitrogen, oxygen or sulfur atom was refused for having no polar hydrogen, although it has no atom that could carry one and is a receptor that AutoDock Vina reads; it is now written with a note, while a structure that does hold those atoms and still has no hydrogen is refused as before. And a residue named as flexible that lies far outside the box was accepted without a word, where the maps of AutoGrid do not reach it.

### ⚛️ Coordinates for a quantum-chemical program (xyz)

The xyz command writes the structure, or the residues and groups of it that you name, as an xyz file: the number of atoms, a line of free text, and then the element symbol and the three coordinates of every atom. That is what ORCA, Gaussian, Turbomole and PDBtoORCA read, and what a quantum-chemical calculation of a part of a structure starts from. The format holds nothing else: no residue names, no charges and no bonds.

Press Enter at the first question to write the whole structure, or name the residues and groups as the dock command takes them, by number, by chain and number, or by name and number (HEM 469, FE4 470, O2X 471, WAT 472), which is how a quantum system is usually chosen. The command then offers to leave the hydrogen atoms out, and suggests the name of the opened file with the ending xyz.

The element symbol is written as a chemist writes it (Fe, not FE), taken from columns 77-78 where the file holds them and worked out from the atom name otherwise, by the same rules as the dock command. A two-letter name is read as an element only where the atom is alone in its group, which makes it an ion, and a residue of a protein or a nucleic acid is never read that way, so the lone CA atom of a C-alpha trace stays a backbone carbon and does not become calcium. The command reports the number of atoms written and how many of each element. An atom whose name gives no element symbol, or gives one that belongs to no element, is written with the symbol X, which no quantum-chemical program reads, and the command says so and names those atoms, since the file would otherwise look sound and fail later. When the file holds partial charges in columns 55-64, their sum over the atoms written is reported and put in the second line of the file, because that is the charge to give the quantum-chemical program; it is a whole number only when every group written is complete. Where hydrogen atoms were left out, the sum over the whole groups is given as well, because that is the charge once the hydrogens are put back. A file that holds several models of the same structure, as an NMR entry does, is reported, because every model goes into the file and a quantum-chemical program reads one structure. The step can be written to a report like the others.

### ✂️ Cluster model (cut)

The cut command keeps what lies within a radius of a point and throws the rest away, which is how a cluster model for a quantum-chemical calculation is made. The centre is given as an atom number, as a residue or group (a name and a number), as three coordinates, or as the letter c for the cap centre of the structure; the command reports which it understood and where the centre lies. The radius is 10 A unless another is given, as in changepdb. A file that holds several models of the same structure is reported, because the cut takes every model of that part of it.

By default a residue is kept whole as soon as one of its atoms lies inside the sphere, so that no residue is broken; answering a, or n, instead cuts through the residues and keeps the atoms alone, which the command warns about, because such a file needs its bonds capped before a quantum-chemical calculation and no force field will read it. The command reports how many atoms and groups stay and go, which of the groups kept reach outside the sphere, and which residues lost a neighbour in the chain: those last are the backbone bonds that the model has to cap. The new file holds the atoms that were kept, the cell, which has not changed, and two or three REMARK records that say what was cut and from where. Everything else the file said is left out and the command names what it dropped, because those records describe the whole structure and not this piece of it: the TER records would fall between residues that the cut has separated, and CONECT, SSBOND, LINK, SITE, HELIX, SHEET, SEQRES and the rest name atoms, residues and chains that are gone. The ter command inserts TER records where the cut structure needs them. The atom numbers are kept as they were, as in changepdb, so that every atom of the cluster can still be found in the structure it came from. The file is a PDB file and the session continues with it, so that xyz can write it out next.

In changepdb the same thing is done in two steps, because its cut reads a typed position only: Move with the answer p subtracts the cap centre from every coordinate, putting it at the origin, and CUt is then given the position 0 0 0. This command takes the cap centre directly, which leaves the coordinates where they were, so that the cluster still superposes on the structure it came from and on any map or model built from it. On the same structure and the same radius about the same iron atom, the two programs keep the same 44 residues and the same 716 atoms.

## Requirements

- Python 3.8 or newer.
- Only the Python standard library is used (math, os, re, sys, urllib, collections, datetime); no external packages are required.

## Installation

No installation is required for the Python script:

```text
python3 proteinsetup.py
```

Stand-alone executables can be used without a Python installation. On Linux:

```text
chmod +x proteinsetup
./proteinsetup
```

On Windows, double-click proteinsetup.exe or run it from the Command Prompt. Run the program from a directory where you have write permission, as output files are created in the current working directory.

## Intended Applications

- Molecular dynamics preparation
- QM/MM model preparation
- Protein structural analysis
- PDB cleanup and validation
- Stereochemical editing
- Education in structural biology and computational chemistry

## Licence

Free for academic use. Citation is requested when this software is used in published work.

## Author

Developed by Dr. Mehdi Irani.

## Future Development

Planned future capabilities may include automatic protonation-state assignment, metal-coordination analysis, PDB repair utilities, QM/MM region preparation, ORCA and AMBER integration, advanced geometric analysis, and hydrogen-bond network analysis.
