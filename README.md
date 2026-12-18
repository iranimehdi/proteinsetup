 
Protein Setup: PDB Analysis Suite
Version 01.35 (2026-12-11)
Overview
Protein Setup: PDB Analysis Suite is a Python-based, interactive command-line toolkit for preprocessing, analysing, and manipulating Protein Data Bank (PDB) files. It is designed for computational chemists, structural biologists, and molecular modellers who require a lightweight environment for structural analysis and PDB preparation.
The suite provides utilities for:
•	Loading a local PDB file or downloading a structure from the Protein Data Bank
•	Cleaning and organising PDB files
•	Structural and geometric analysis
•	Cap-centre location and repositioning
•	Stereochemical modifications
•	Chain and residue manipulation
•	Protonation-state editing
•	Detection of structural inconsistencies
The program is particularly useful for preparing biomolecular systems for molecular dynamics (MD), QM/MM calculations, docking studies, and general structural analysis workflows. It is a companion tool to PDBtoORCA, which sets up multiscale QM/MM calculations for ORCA.
Getting Started
Start the program and enter the name of your PDB file; alternatively, press Enter without typing a name to download a structure from the Protein Data Bank (see below). The program loads the structure and prints a summary of its contents (the example shows PDB entry 1A8O):
$ proteinsetup
Enter the name of your PDB file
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

The structure summary
The summary printed after loading reports:
•	Counts: the numbers of atoms, amino acids, water molecules, and hetero groups.
•	Hetero groups (non-standard molecules): each group with its chains and number of occurrences, and its chemical name when the file contains HETNAM records. The numbers of HET records and HETNAM names in the file are also shown.
•	Chains: the number of chains and, for each chain, the number of residues with their numbering range, hetero groups, and water molecules. Modified residues inside a chain (for example MSE) are counted as residues of that chain.
•	Missing residues and atoms: the residues listed in REMARK 465 (grouped by chain) and the residues with missing atoms listed in REMARK 470.
•	Chain breaks: gaps found in the coordinates themselves, where the C atom of one amino acid and the N atom of the next are more than 2.0 Å apart. This check also works for files without header records.
•	Completeness: the structure is reported as incomplete if any residues or atoms are missing or a chain break is found, and as apparently complete otherwise.
•	Metal centres: every metal atom, with its element, residue, chain, and residue number, including metals inside larger groups (for example the Fe atom of a haem group).
•	Disulfide bonds: Cys–Cys pairs whose SG atoms are closer than 2.5 Å, with the S–S distance, together with the number of SSBOND records in the file.
•	Experimental details: the method (EXPDTA), resolution, pH and temperature (REMARK 200, or the corresponding remark for NMR entries), R-work and R-free, space group, and unit cell (CRYST1).
•	Alternate locations: the numbers of atoms and residues with alternate locations; use the occ command to inspect or resolve them.
Lists are limited to ten lines, followed by the number of omitted items. For entries with several models (NMR), the number of models is shown and the chain, metal, and disulfide analysis uses the first model.
For files without header records, such as files written by tidy or by other programs, the summary reports what can be derived from the coordinates (chains, chain breaks, metal centres, disulfide bonds, alternate locations) and states that missing residues, missing atoms, and experimental details are not available in the file.
Downloading a structure from the Protein Data Bank
If you press Enter at the file-name prompt, the program asks for a PDB ID (four characters, starting with a digit, for example 1UBQ; upper or lower case). The entry is downloaded from the RCSB Protein Data Bank, saved in the current working directory as <id>.pdb in lower case (for example 1ubq.pdb), and loaded exactly as a local file would be:
Enter the name of your PDB file
(or press Enter to download a structure from the Protein Data Bank):
Enter the PDB ID (e.g. 1UBQ; press Enter to cancel): 1ubq
Downloading 1UBQ from the Protein Data Bank ...
The structure has been saved as '1ubq.pdb'.

•	An invalid PDB ID is rejected and the prompt is repeated; pressing Enter at the PDB ID prompt cancels the download and returns to the file-name prompt.
•	If a file with that name already exists, the program asks whether to download it again and overwrite it; by default the existing file is used.
•	If the entry does not exist, is not available in PDB format (very large entries are distributed in mmCIF format only), or the Protein Data Bank cannot be reached, an error message is shown and the program returns to the file-name prompt.
•	An internet connection is needed only for this option.
Entering commands
Commands are then entered interactively. Press Enter at the command prompt to list the available commands. Where a prompt shows a default in parentheses, pressing Enter accepts it. Commands that write a PDB file ask for an output file name. All commands that belong to a protein set-up (tidy, chain, het, occ, missing, shortcon, flip, cys, ps, ter, renumber, ile and thr) suggest a step-numbered name (see below); only the cap centre command overwrites the opened file when the name is left blank.
Working through a set-up in one session
Whenever a command writes a PDB file, that file becomes the opened structure, and the next command is applied to it. A complete set-up can therefore be carried out in one session, without restarting the program to open the output of the previous step. The tidy, chain, and het commands suggest an output name that continues the step numbering of the opened file and says what the step did, so that every stage is kept (the example uses PDB entry 4E43, and every suggestion is accepted by pressing Enter):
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
Removed: 1 buffer ion, 6 irrelevant molecules, 86 crystal waters (122 atoms).
The structure has been written to '03-4E43-HetRemoved.pdb'.
The removed crystal waters have been saved in 'HOH.pdb'.
The program now operates on '03-4E43-HetRemoved.pdb' (786 atoms).

•	This applies to tidy, chain, het, missing, shortcon, flip, cys, ps, renumber, occ, ile, thr, ter, and cap centre. The program reports the new file name and its number of atoms.
•	Suggested names have the form NN-name-step.pdb. NN is the two-digit prefix of the opened file plus one (01 if the file has no prefix), name is the structure name, and step is tidied, chainA (with the chain or chains you selected, for example chainAC), HetRemoved, rebuilt (after the missing command), NoShortContacts (after the shortcon command), cys (after the cys command), flipped (after the flip command), protonated (after the ps command), occ (after the occ command), ter (after the ter command), renumbered (after the renumber command), or CBinv-ILE and CBinv-THR (after the ile and thr commands; see there); the label of the previous step is replaced. For example: 1ubq.pdb or 00-1ubq.pdb → 01-1ubq-tidied.pdb → 02-1ubq-chainA.pdb → 03-1ubq-HetRemoved.pdb.
•	At the prompt, press Enter to accept the suggestion, type o to overwrite the opened file, or enter any other file name.
•	If the output overwrites the opened file, the file name stays the same and the structure is reloaded.
•	If a command writes nothing (for example, the requested chain does not exist, or nothing was selected for removal), the opened file does not change.
•	The original file is not modified unless you choose to overwrite it. To return to an earlier stage, restart the program and open that file.
Available Commands
Command	Description
tidy (t)	Clean the PDB file: keep only ATOM, HETATM, and TER records
het	List the hetero groups and crystal waters, and keep or remove them
missing (miss)	Show missing residues and atoms; rebuild missing residues and side-chain atoms
rmsd	Calculate the RMSD between the loaded PDB file and a second one
charge (cc)	Sum the partial charges stored in columns 55–64 of the file
chain (ch)	List the chains and extract one or more of them
cap centre (cap)	Report the cap centre and, optionally, move it to a new position
dist (d)	Distance between two atoms
ang	Bond angle defined by three atoms
tor	Torsion (dihedral) angle defined by four atoms
ter	Insert TER records, for a protein or for a mixture of molecules
renumber (re)	Renumber residues with a uniform shift or a custom mapping
rename (rn)	Rename the opened PDB file (proposes the prefix 00-)
ile	Invert the Cβ stereochemistry of isoleucine residues (S → R)
thr	Invert the Cβ stereochemistry of threonine residues (R → S)
flip (fl)	Check the orientation of the side-chain amide groups of Asn and Gln and flip those modelled the wrong way round
cys (cy)	Set cysteine protonation states (free, disulfide, metal-bound)
ps	Set protonation states of Asp, Glu, His, Lys and Arg (pKa, burial, ion pairs, hydrogen bonds)
report (rep)	Write an overall report of the set-up steps, with text for a manuscript
occ (oc)	Identify and optionally resolve alternate atom locations
shortcon (shc)	Show short contacts and remove water molecules in short contact
q	Quit the program

The short forms shown in parentheses can be used instead of the full command names.
Command Reference
🧹 File preparation
tidy — Cleans the PDB file by retaining only ATOM, HETATM, and TER records. Useful for preparing structures from downloaded or poorly formatted PDB files. The other set-up commands keep the header of the file, because some of them read it (missing: REMARK 465 and 470; cys: SSBOND and LINK; shortcon: CRYST1 and REMARK 290), so run tidy as the last step, before the simulation system is built. If tidy is run earlier, these commands ask for the original PDB file.
ter — Inserts TER records. A TER record marks the end of a chain or molecule; programs that build the simulation system, such as tleap, start a new molecule after each of them. The command asks where the records are needed:
•	p — protein structure (the default): after every protein chain (at a change of chain identifier, after a C-terminal OXT atom, and where residues are missing inside a chain), between the protein and the hetero groups, and after every ligand, ion and water molecule. Only the ATOM and HETATM lines are kept.
•	m — mixture of molecules, for example a solute in a box of solvent made with Packmol: after every residue, that is, after every molecule. Do not use this mode for a protein, because it would separate all its residues.
The command reports the number of TER records in the result. The former command terp is still accepted and selects the protein mode.
renumber — Renumbers residues. A simple mode applies a uniform shift (you give the original and the new first residue numbers), and a mapping mode applies different shifts to different residue ranges, for example 1-52:696, 53-291:752.
rename — Renames the opened PDB file on disk. By default the program proposes adding the prefix 00- to the file name (for example, 1ubq.pdb becomes 00-1ubq.pdb); you can accept this, enter a different name, or keep the current name. This follows a common convention when preparing a structure for MD simulations: the starting structure is named 00-<name>.pdb, and the file written at each later step is saved with the prefix 01-, 02-, and so on. After renaming, the program continues to operate on the renamed file. If the file name already starts with a two-digit prefix, no further prefix is proposed and you are asked for the new name directly; an existing file is overwritten only after confirmation.
Enter a command: rename
The opened PDB file is '1ubq.pdb'.
Do you want to rename it to '00-1ubq.pdb'? (y)
The file has been renamed to '00-1ubq.pdb'.
The program now operates on '00-1ubq.pdb'.

🧪 Hetero groups and crystal waters (het)
The het command first prints a one-line overview with the number of hetero groups in each of five categories. It then goes through the categories that are present, one at a time: for each it prints short guidance, lists the groups of that category found in the opened file, and asks whether to remove them. Pressing Enter accepts the default shown in parentheses.
•	(1) Buffer ions, for example sulfate (SO4), acetate (ACT), phosphate (PO4), or chloride (CL). They come from the crystallisation solution and are normally removed. Default: remove.
•	(2) Irrelevant molecules: cryoprotectants and additives, for example glycerol (GOL), ethylene glycol (EDO), polyethylene glycols, or DMSO (DMS). They are almost always removed. Default: remove.
•	(3) Metal ions. Metal ions in the active site that have catalytic importance must be kept. Zn or other metal ions at the edge of the protein chains can have structural importance, connecting two chains of the protein. This information must be taken from the crystallographic article. To help, each metal ion is listed with the residues bound to it (atoms within 3.0 Å), and the program states when an ion bridges two chains. Default: keep.
•	(4) Other hetero groups: ligands, cofactors, and any group not recognised as belonging to categories 1 to 3. Default: keep.
•	(5) Crystal waters (residues named HOH, WAT or, in neutron structures, DOD). Removing them is optional and is useful before docking. After docking, the waters can be put back, except those in short contact with the docked ligand (the shortcon command finds and removes these). If you remove them, the program tells you that the waters will be saved in the file HOH.pdb in the working directory for later use; press Enter to accept this name or enter another file name. Default: keep.
For categories 1 to 4 you can answer y (remove all), n (keep all), or s (decide for each group individually); for the waters the answer is y or n. Any other answer is rejected and the question is repeated.
Enter a command: het

Hetero groups in '02-4E43-chainA.pdb':
    Buffer ions: 1 | Irrelevant molecules: 6 | Metal ions: none | Other hetero groups: none | Crystal waters: 86

(1) Buffer ions
    Buffer and salt ions (for example, sulfate, SO4) come from the
    crystallisation solution and are normally removed.
Buffer ions in '02-4E43-chainA.pdb':
    ACT | Chains: A | Count: 1
Remove the 1 buffer ion? [y/n/s] (y)

(2) Irrelevant molecules
    Cryoprotectants and additives (for example, glycerol, GOL) are
    almost always removed.
Irrelevant molecules in '02-4E43-chainA.pdb':
    DMS | Chains: A | Count: 2
    GOL | Chains: A | Count: 4
Remove the 6 irrelevant molecules? [y/n/s] (y)

(5) Crystal waters
    Removing the crystal waters is optional and is useful before docking.
    After docking, the waters can be put back, except those in short
    contact with the docked ligand (see the 'shortcon' command).
    Removed waters are saved in a separate file for later use.
Crystal waters in '02-4E43-chainA.pdb': 86
Remove the 86 crystal waters? [y/n] (n) y
The removed crystal waters will be saved in 'HOH.pdb'.
Press Enter to accept this name, or enter another file name:
Suggested output file name: '03-4E43-HetRemoved.pdb'
Press Enter to accept it, type 'o' to overwrite '02-4E43-chainA.pdb', or enter another name:
Removed: 1 buffer ion, 6 irrelevant molecules, 86 crystal waters (122 atoms).
The structure has been written to '03-4E43-HetRemoved.pdb'.
The removed crystal waters have been saved in 'HOH.pdb'.
The program now operates on '03-4E43-HetRemoved.pdb' (786 atoms).

Notes:
•	Modified residues that are part of a protein chain (for example selenomethionine, MSE) are listed separately and are never removed. They are recognised as HETATM residues located before the TER record of their chain or, in files without TER records, as residues that are peptide-bonded to the chain.
•	The selected groups are removed from every model of the file, together with their ANISOU records and the CONECT records that refer to them. All other records are written unchanged.
•	The suggested output file name has the next step prefix and the label HetRemoved (for example 03-1ubq-HetRemoved.pdb). The program continues with the file written, as after every command that writes a PDB file.
•	If the water file already exists, the program says that it will be overwritten before you confirm the name. The water file must be different from the opened file and from the output file.
•	If nothing is selected for removal, no file is written.
🧩 Missing residues and atoms (missing)
The missing command reports the residues and atoms that are missing from the structure, and rebuilds missing residues (on request) and missing side-chain atoms. The example shows PDB entry 2XHE, with the gaps inside the chains selected for rebuilding:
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

1. Report. The command lists the runs of missing residues (REMARK 465), numbered, with their length and position: at the N-terminus, at the C-terminus, or as a gap inside the chain, with the distance between the two ends of the gap. It also lists the residues with missing atoms (REMARK 470). If the opened file has no REMARK records, for example because it has been tidied, the command says so and asks for the name of the original PDB file that still contains them. Press Enter to skip this; the missing residues are then unknown and cannot be rebuilt, but missing side-chain atoms are still found from the coordinates.
2. Missing residues. Missing residues are normally left out, especially at the chain termini, so the default answer is n. The choices are:
•	n (default): rebuild no missing residues.
•	g: rebuild the gaps inside the chains.
•	a: rebuild all runs, including those at the chain termini.
•	s: decide for each run.
How missing residues are built:
•	A gap inside a chain is built as a loop with ideal backbone geometry. The loop is grown residue by residue from the residue before the gap, choosing backbone torsion angles from the common conformations that avoid short contacts, and is then closed exactly onto the residue after the gap by small rotations of its torsion angles (cyclic coordinate descent). Many loops are built in this way; the one with the fewest short contacts is kept and refined further.
•	A run at a chain terminus is built as a free tail in an extended conformation that avoids short contacts and points away from the structure.
•	The new residues get the residue names and numbers of REMARK 465. Their side chains are then added in step 3, like any other missing side chain.
•	For each run the command reports the closure error of the loop (the distance by which the loop misses the far end; normally below 0.1 Å) and the number of backbone atoms left in short contact.
•	The REMARK 465 and 470 entries of rebuilt residues are removed from the output file, and a TER record inside a rebuilt gap is removed.
A run is not rebuilt, and the reason is shown, if it is a gap of more than 30 residues, if its ends are too far apart for the number of missing residues, if it contains a non-standard residue, if a neighbouring residue has an incomplete backbone, or if the residue numbers next to it do not match the structure (for example after renumbering).
Reliability. The rebuilt residues have correct geometry and connectivity, but their conformation is not a prediction. In tests on real structures, loops of up to about 6 residues were usually within about 1 Å of the crystal structure, because the two ends leave little freedom; longer loops and tails often differed by several ångströms. Loops of more than 12 residues are marked as long. Treat rebuilt residues as a starting model and refine them by energy minimisation and equilibration; for long loops, a dedicated modelling program is the better choice.
3. Missing side-chain atoms. The command compares every amino-acid residue with the complete side chain of its residue type, lists the residues with missing side-chain atoms (including residues just built), and asks whether to rebuild them (default: yes).
•	Existing atoms are not moved. Each new atom is placed with ideal bond length, bond angle, and fixed torsion angles (median values from well-resolved crystal structures). The one exception: if an atom inside the side chain is missing while atoms beyond it are present (for example CG missing, CD present), the atoms beyond it are rebuilt as well, because they would not fit the new atom. If only CB is missing, the rest of the side chain is kept.
•	Free side-chain torsion angles (chi angles) that are already defined by existing atoms are kept. The others are sampled over their preferred values, and the conformation with the largest clearance from the surrounding atoms is chosen. If a short contact remains, the residue is built again on a finer torsion grid, with all other rebuilt atoms in place.
•	A short contact is a distance below 3.0 Å between two non-polar atoms, 2.8 Å between a polar (N, O) and a non-polar atom, and 2.4 Å between two polar atoms, which can form a hydrogen bond. These limits lie at the lower end of the distances found in crystal structures. The surroundings include all protein atoms, hetero groups, and waters.
•	Crystal waters are sometimes modelled in the space of a disordered side chain. If a rebuilt side chain cannot avoid such a water, the command names the water and asks whether to remove it (default: yes).
•	For each residue the command reports the rebuilt atoms and their tightest contact, and marks any residue that still has a short contact. If more than 30 residues are rebuilt, only the marked ones are listed.
•	The new atoms get an occupancy of 1.00 and the average temperature factor of the residue (for new residues, of the neighbouring residues). The atoms are renumbered consecutively, and CONECT records are updated.
Limitations:
•	Conformations are chosen only to avoid short contacts, not by an energy function. Refine all rebuilt atoms by energy minimisation before production calculations.
•	Residues with missing backbone atoms (N, CA, C, or O) are listed but not rebuilt.
•	Only the 20 standard amino acids and their protonation variants (HID, HIE, HIP, CYX, CYM, ASH, GLH, LYN) are handled; modified residues and hetero groups are not. The atom names CD (isoleucine) and OT1 (C-terminal oxygen) of other naming conventions are recognised.
•	Only heavy atoms are rebuilt. If the structure already contains hydrogen atoms, add the hydrogens of the rebuilt atoms afterwards.
•	Files with several models are reported but not rebuilt.
•	If a residue has alternate locations, the first one is used; resolve them with the occ command first.
📐 Structural analysis
rmsd — Calculates the root-mean-square deviation between the loaded PDB file and a second PDB file. The two files must contain the same number of atoms with matching atom names; no alignment is performed, so the structures must share the same coordinate frame.
charge — Sums the partial charges stored in columns 55–64 of the PDB file (the occupancy/temperature-factor field, as written by some charge-assignment tools). A warning is printed if no numeric charges are found there.
chain — Lists the chains of the opened structure, with the number of residues and their numbering range, the hetero groups, and the water molecules of each chain, and then extracts the chain or chains you select into a new PDB file. To select several chains, enter their identifiers separated by spaces or commas (for example A C or A,C); pressing Enter selects the first chain. If a chain you enter does not exist, the program lists the available chains and asks again. The output contains the ATOM/HETATM records of the selected chains in their original order, together with the TER records that terminate those chains. The header of the file (the REMARK, SSBOND, LINK, CRYST1 and other records before the coordinates) is kept, so that the missing, cys and shortcon commands can read it later without asking for the original PDB file. Header records that belong to a removed chain (its SEQRES, HET, HELIX, SHEET, SITE, CISPEP and MODRES records and its lines in REMARK 465 and REMARK 470) are left out; an SSBOND or LINK record is kept if one of its two chains is selected, so that cys still sees a partner that is no longer in the structure. The ANISOU and CONECT records are left out. Remove the header with the tidy command at the end of the set-up. The suggested output name carries the selected chains (for example 02-1ubq-chainA.pdb or 01-4JSV-chainAC.pdb).
Enter a command: chain
Chains in '4JSV.pdb':
    Chain B: 1058 residues (1385-2549), 4 hetero groups
    Chain D: 317 residues (8-324)
    Chain A: 1058 residues (1385-2549), 4 hetero groups
    Chain C: 317 residues (8-324)
Enter the chain(s) to extract, for example B or B D (default: B): A C
Suggested output file name: '01-4JSV-chainAC.pdb'

occ — Lists the residues and atoms that carry alternate-location indicators, and can resolve them. Each residue is identified by its chain and residue number, so the same residue in two chains is treated separately. If you choose to remove the other conformations, the atoms of each affected residue are shown with their serial number, name, alternate-location label, occupancy, and temperature factor, followed by the conformations ranked by average occupancy (the example is from PDB entry 4E43):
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

•	With two conformations, press Enter (or y) to keep the first, or answer n to keep the second. With three or more, enter the number of the conformation to keep; the default is the one with the highest average occupancy.
•	If the conformations of a position are different residues (for example GLY as conformation A and SER as conformation B), they are shown together, with the residue name of each conformation, and only the selected residue is kept.
•	If the selected conformation lacks atoms that another conformation of the same residue has (for example a third side-chain conformation that shares the backbone of the second), these atoms are taken from that conformation, and the command says so.
•	A residue that is present in one conformation only is kept.
•	In the cleaned file the alternate-location column is blank, the ANISOU records of removed atoms are removed, and CONECT records no longer refer to removed atoms. The occupancies of the kept atoms are not changed, and the atoms are not renumbered.
shortcon — Shows the short contacts of the opened structure and removes the water molecules involved in them. Short contacts are atoms that are too close to each other. The command uses three criteria (distances in Å; H is a hydrogen atom and X any other atom):
•	Overlapping atoms: H–H closer than 1.40, X–H closer than 0.95, or X–X closer than 1.15. These distances are shorter than a chemical bond, so the two atoms lie almost on top of each other. Every pair of atoms is tested. These are the original limits of the program; no published origin is known for them.
•	Close contacts: two non-hydrogen atoms closer than 2.20, or two atoms of which one or both are hydrogens closer than 1.60. These are the limits of the wwPDB (REMARK 500 of the PDB format and the symmetry clashes of the wwPDB validation reports). They apply to atoms of different residues that are not bonded to each other: peptide, nucleotide and disulfide links, the bonds given in LINK and CONECT records, and the atoms next to such a bond are left out. Hydrogen bonds (a hydrogen on N or O that points at an N or O atom) are not counted either, because they can be as short as about 1.5 Å in a structure with hydrogens.
•	Metal – water: a water closer to a metal ion than the usual metal–water distance minus 0.40. The usual distances are those of Harding (2006): Na 2.41, Mg 2.07, K 2.81, Ca 2.39, Mn 2.19, Fe 2.09, Co 2.09, Cu 2.13 and Zn 2.09 Å; 2.09 Å is used for other metals. All other contacts of metal ions are coordination bonds and are not counted.
Short contacts are best examined after the alternate locations have been resolved, because most short contacts of a crystal structure arise from them. If the opened structure still has alternate locations, shortcon therefore starts with a warning and asks whether to continue (default: no); resolve them first with the occ command:
Warning: the structure still has alternate locations (68 atoms in 7 residues).
Most short contacts arise from alternate locations, so it is better to resolve
them first with the 'occ' command and to look for short contacts afterwards.
Continue with the short contacts anyway? (n)

The command first asks whether stricter limits are to be applied for water molecules (default: no). This is useful after docking or after placing waters. With the stricter limits, a water closer than 2.5 Å to a carbon atom is also a close contact, and waters closer than 2.4 Å to N, O or another water, or closer than 2.8 Å to C or S, are listed for inspection; nothing is removed for the latter. The example shows a structure to which overlapping waters were added for the test (the table of symmetry contacts is shortened here):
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

•	The contacts are shown in three groups: water–water, water–other atoms, and other contacts. The column Kind tells which criterion was met: overlap, close or metal. On screen each group is limited to 40 lines; the report file (default shortcon.txt; answer 0 to skip it) contains all of them, together with the criteria.
•	Every water in short contact with a protein or ligand atom is proposed for removal. Of two waters in contact with each other only one is removed: the one with more water contacts, and among equals the one with the lower occupancy, then the higher temperature factor.
•	The proposed waters are listed and then shown one by one, each with its occupancy, its temperature factor and the short contacts it is involved in (partner atom, distance and kind). For each water, answer y (or press Enter) to remove it, n to keep it, or a to remove it and all the waters that follow without further questions. If you keep a water that is in contact with another water, that other water is offered for removal instead. The waters you accepted are listed again and removed; their ANISOU records are removed too, and CONECT records no longer refer to them. If you keep all of them, no file is written. The suggested output name has the label NoShortContacts, and the program continues with that file.
•	Other contacts, including a contact inside one residue, cannot be solved by removing a water. They are reported so that you can inspect them; overlapping protein or ligand atoms usually need a corrected model or an energy minimisation. A covalent bond between two residues that is not given in a LINK or CONECT record (for example a glycosidic bond, or any such bond in a tidied file, which has no LINK records) is also listed here and needs no treatment.
•	Possible metal ions modelled as water: a water that has two or more oxygen atoms between 1.8 and 2.2 Å, and no other contact, is probably a metal ion (for example Mg, Na or Zn). Its contacts are listed in a separate group, and neither this “water” nor its neighbours are removed for them. Compare such a site with the crystallographic article.
•	Water contacts to inspect: with the stricter limits, the waters inside the 2.4 and 2.8 Å limits are listed in a separate group with the kind inspect.
•	Contacts with symmetry copies of the structure: if the file has a unit cell (CRYST1) and symmetry operators (REMARK 290), the close contacts between the structure and the neighbouring molecules of the crystal are listed as well (wwPDB limits; metal ions and atoms closer than 0.15 Å to their own copy, which lie on a special position, are left out). The second atom of each line belongs to the symmetry copy. These neighbours are absent from a model of the structure on its own, so nothing is removed for them. A tidied file has no REMARK records; run shortcon on the original file to see these contacts.
•	Short distances between atoms of different alternate locations are counted separately and are not treated as contacts, because such atoms are never present at the same time; use the occ command to keep one conformation. The same holds for two partially occupied atoms whose occupancies add up to less than 1.
•	In a file with several models only the first model is examined, and no waters are removed.
•	The former name of the command, short con, is still accepted.
Sources of the limits: wwPDB, PDB File Format version 3.2 (REMARK 500) and the user guide to the wwPDB X-ray validation reports (close contacts 2.2 and 1.6 Å; special positions 0.15 Å); M. M. Harding, Acta Cryst. D62 (2006) 678 (metal–water distances); P. Emsley and K. Cowtan, Acta Cryst. D60 (2004) 2126, and J. Lee and S.-H. Kim, Protein Sci. 18 (2009) 1370 (2.4 Å as the shortest distance from a water to N, O or another water); WHAT IF bump check, R. W. W. Hooft et al., Nature 381 (1996) 272, with the radii of A. Bondi, J. Phys. Chem. 68 (1964) 441 (2.8 Å for water to C or S, derived here from the rule; not a published value); M. G. Prisant et al., Protein Sci. 29 (2020) 315 (waters that are probably ions). The 2.5 Å limit for water to carbon and the 1.8 Å lower limit for a possible ion are choices of this program.
📏 Geometric calculations
dist, ang, tor — Report the distance between two atoms, the bond angle defined by three atoms, or the torsion (dihedral) angle defined by four atoms. Atoms are identified by the serial numbers in the PDB file.
🎯 Cap centre
Solvated systems prepared for QM/MM or MD calculations are often enclosed in a spherical solvent cap (a water droplet). The cap centre command locates the centre of this cap and can move it — that is, translate the whole structure — to a chosen position, which is convenient when a subsequent program expects the cap to be centred at the origin.
The cap centre is defined as the centre of the smallest axis-aligned box enclosing all ATOM/HETATM atoms (the midpoint of the coordinate extents along each axis), which estimates the centre of the enclosing solvent cap. The command reports:
•	the Cartesian coordinates of the cap centre;
•	Largest distance — the largest distance from the cap centre to any atom, i.e. the effective cap radius;
•	the atom closest to the cap centre, with its serial number, atom name, residue name and number, coordinates, and distance from the centre.
Example:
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

If you choose to move the cap centre, the default destination is the origin, 0.000 0.000 0.000; alternatively, enter any x y z coordinates (invalid input is rejected and the prompt is repeated). The command is also accepted with the spelling cap center. Every atom of the structure is translated so that the cap centre coincides with the chosen point, the translated structure is written to the output file, and the program continues to operate on the translated structure, so subsequent commands use the updated coordinates.
⚙️ Stereochemical modifications
ile, thr — Invert the configuration of the Cβ atom of isoleucine (3S → 3R) or threonine (3R → 3S) residues: L-Ile becomes L-allo-Ile and L-Thr becomes L-allo-Thr, and the reverse. The configuration of Cα is not changed. You can convert all residues of the type or a comma-separated list of residue numbers. For every residue the command reports the configuration before and after, what was moved, and the shortest contact of the moved atoms; it checks that the configuration has really changed. The residue names are not changed. Two kinds of method are offered.
Exchange of two groups (the default). Two of the groups bonded to CB change places. Each group (an atom bonded to CB with everything attached to it, for example CG1 with CD1 and their hydrogens) is rotated as a rigid body about CB into the direction of the other, so that all bond lengths and the angles at CB keep their values, and is then turned about its new bond to CB into the orientation with the longest shortest contact to the surrounding atoms. The structure has an ideal geometry at once.
•	g — the two γ groups: CG1 and CG2 in Ile, OG1 and CG2 in Thr. HB stays in place, so this also works for a structure without hydrogens. Both positions were occupied by a non-hydrogen atom before, so this exchange usually gives the fewest short contacts; in Ile only CD1 takes a new place.
•	m — HB and the methyl group CG2; o — HB and the other γ group. A group that takes the place of a hydrogen needs room that may not be there. These need the hydrogen on CB.
•	a — automatic (the default): the possible exchanges are tried and the one with the fewest short contacts is used.
Moving CB (c). CB and HB are mirrored in the plane of the three other atoms bonded to CB (CA and the two γ atoms); CB moves by about 1 Å. No group changes place, so no new contacts arise and the side chain keeps its packing, but the angles at CA and at the γ atoms are distorted (N–CA–CB and C–CA–CB between about 80° and 130°) until the energy is minimised with all atoms free.
In the reported contacts, a distance is marked as short if it is below 3.0 Å for two non-hydrogen atoms, 2.4 Å if one atom is a hydrogen and 1.8 Å between two hydrogens. Atoms within three bonds of the moved group are not counted. An energy minimisation is recommended after either method. Example (ubiquitin with hydrogens added):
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

Output name and hydrogens. The suggested output name is step-numbered, like those of the other set-up commands, and its label tells what was inverted: CBinv- and the residue type, for example 09-ubq-CBinv-ILE.pdb when all Ile residues were converted, or 09-ubq-CBinv-ILE3_13_44.pdb for residues 3, 13 and 44 (more than five residues are given as a number, for example ILE6of7). If thr is then run on that file, its part is added: 10-ubq-CBinv-ILE-THR.pdb. Before asking for the method, the command tells you whether the residues have hydrogen atoms. A protonated structure is preferable, because the contacts of the hydrogens are then taken into account and the hydrogens stay consistent with the new configuration; without hydrogens, only methods g and c (and a, which then uses g) can be used.
Background. Earlier versions moved only the hydrogen on CB to the opposite side of the atom. This inverts the configuration formally, but the hydrogen ends up among the three other substituents, with H–CB–X angles of about 72° and 1.6 Å from each of them, and the correct geometry appears only when a minimisation moves CB through the plane of its neighbours. In a test with the Amber ff14SB force field on ubiquitin (all seven Ile residues), a minimisation with all atoms free did complete the inversion from that starting point, but a minimisation of the hydrogens alone, with the other atoms fixed, left the centres distorted (H–CB–X of 63°), and the backbone was displaced more than after an exchange of the γ groups (Cα of the Ile residues by 0.34 Å on average, compared with 0.14 Å). Method c gives the same final structure as the earlier method (0.13 Å r.m.s. after minimisation) but puts the non-hydrogen atoms in the inverted configuration from the start; the exchange methods need no minimisation to be correct and gave the lowest energy after minimisation in this test.
Residue names for different MD programs. The protonation states are stored in the PDB file as residue names, and these names depend on the MD program. The cys and ps commands therefore first ask which naming convention to use (the answer is remembered for the session); the program works with the AMBER names internally and writes the names of the chosen convention. It also reads all of these names, so a file written in one convention can be opened again.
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

•	1, AMBER: the names of tleap; also for OpenMM, NAMD or GROMACS with AMBER force fields. For every disulfide bond, a bond command for the two SG atoms must be added to the tleap input.
•	2, CHARMM: for CHARMM, NAMD (psfgen) and CHARMM-GUI. HSD, HSE, HSP and CYM are residue names, but ASPP, GLUP, LSN and DISU are patches: such residues keep the names ASP, GLU, LYS and CYS in the file, and the program lists the patches to apply in psfgen format (ps writes them to a file named after the output, for example 08-1ubq-protonated-patches.txt; replace the chain letter by your segment name). In CHARMM-GUI, select the same states in the PDB reader.
•	3, GROMACS: the general names of pdb2gmx, which translates them for the force field you select (AMBER, CHARMM, GROMOS or OPLS-AA), so do not use its -his, -asp, -glu, -lys and -arg options. Names of four letters occupy columns 18–21 of the PDB line. pdb2gmx makes the disulfide bonds itself from the S–S distances. ARGN exists only in the GROMOS and OPLS-AA force fields, and CYM only in the AMBER force fields.
The charged Asp, Glu, Lys and Arg and the protonated Cys have their usual names in all conventions. In all of them, a protonated Asp or Glu carries the hydrogen on OD2 or OE2, so the exchange of the two oxygens for a protonation on OD1 or OE1 is the same everywhere. The names were taken from the residue libraries of AMBER, of CHARMM36 and of the force fields distributed with GROMACS (aminoacids.rtp and aminoacids.r2b).
flip — Checks the orientation of the side-chain amide group of every Asn and Gln residue and flips the groups that are modelled the wrong way round. X-ray diffraction does not distinguish the N and O atoms of an amide group, so the orientation in a crystal structure is the crystallographer's choice, and about one amide in five of the PDB is wrong (Word et al.; Weichenberger and Sippl). A wrong orientation turns two hydrogen-bond donors into an acceptor and the reverse, and it does not correct itself in a simulation. The command compares the deposited orientation with the flipped one (the group rotated by 180°) and counts the evidence for each:
•	+2 for a hydrogen bond of 3.2 Å or less, +1 for a longer one (up to 3.5 Å): the O atom next to a donor (for example a backbone N, Arg or Lys), or the NH2 group next to an acceptor (for example a backbone O or a carboxylate). For the NH2 group, the two hydrogen atoms are built (N–H 1.02 Å) and one of them must point at the acceptor (H···acceptor 2.5 Å or less, angle at H 90° or more; Baker and Hubbard). For the O atom, the angle C–O···donor must be 90° or more.
•	+3 if the O atom coordinates a metal ion (within 3.0 Å; 3.2 Å for potassium), −3 if the N atom points at it: metal ions bind the amide oxygen.
•	−1 if the O atom lies within 3.2 Å of an acceptor, or the NH2 group within 3.2 Å of a donor.
•	−2 if a hydrogen of the NH2 group clashes with an atom that cannot accept a hydrogen bond: closer than the sum of the radii minus 0.4 Å (radii of MolProbity: H 1.00, C 1.70, N 1.55, O 1.40, S 1.80 Å; Williams et al.).
Waters, hydroxyl groups (Ser, Thr, Tyr) and histidine rings without an assigned state can donate or accept a hydrogen bond, so they fit both orientations and do not count; they are listed with 0 points. Amide groups in contact with each other are treated together: a group whose orientation is clear is used, in that orientation, as donor and acceptor for its neighbours. The residue's own backbone N and O atoms are included. Asn residues whose nitrogen is bonded to a sugar are not examined.
A flip is proposed only if the flipped orientation is better by 2 points or more. The deposited orientation is thus favoured in doubtful cases, as in the program Reduce (Word et al.). Residues are marked check if the flipped orientation is better by 1 point only (the proposal is then keep), if a proposed flip rests on the margin of exactly 2 points, or if the flipped orientation also has an unfavourable contact. Most exposed amide groups have no decisive contacts (only partners that can donate or accept, or none) and are kept. After the table, you can review the marked residues or all residues one by one (Enter accepts the proposal, k keeps and f flips the group), accept the table, or cancel.
A flip is made by rotating the O and N atoms (and the amide hydrogens, if the file has them) by 180° about the CB–CG bond of Asn or the CG–CD bond of Gln. Bond lengths and angles are therefore kept; exchanging the names of the two atoms would distort them (Williams et al.). The suggested output name has the label flipped, for example 03-1wcg-flipped.pdb, and a report of the step can be written.
Run flip after occ and shortcon and before ps, because ps uses the amide groups as donors and acceptors when it chooses the histidine tautomers. Histidine rings are not treated by this command: ps examines them together with the protonation states and proposes ring flips (see there). Crystal neighbours are not considered. The weights and the margin of 2 points are defaults of the program; no published values exist for such a count of contacts. In a test on PDB entries 1HET and 1WCG (114 amide groups), the command proposed 9 flips. Of these, 7 are also made by the hydrogen-bond optimisation of the Schrödinger Protein Preparation Workflow (release 2026-4) and 5 by Reduce 4.10 (reduce -FLIP); the two that neither program makes (Asn185 in both chains of 1WCG) are the ones this command marks check. Schrödinger flips 20 groups in total and Reduce 17, but the two programs agree with each other on only 7 of them; most of their other flips are exposed groups with small score differences, for which this command finds no decisive contacts and keeps the deposited orientation. The example shows part of the output for chain A of 1WCG:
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
The program now operates on '03-1wcg-flipped.pdb' (4578 atoms).

Sources: J. M. Word et al., J. Mol. Biol. 285 (1999) 1735 (frequency of wrong orientations; bias towards the deposited orientation); S. C. Lovell et al., Proc. Natl. Acad. Sci. USA 96 (1999) 400; C. X. Weichenberger and M. J. Sippl, Structure 14 (2006) 967, and Nucleic Acids Res. 35 (2007) W403 (NQ-Flipper; rotation instead of an exchange of names); E. N. Baker and R. E. Hubbard, Prog. Biophys. Mol. Biol. 44 (1984) 97 (hydrogen-bond criteria); C. J. Williams et al., Protein Sci. 27 (2018) 293 (N–H bond length, radii, clash overlap of 0.4 Å); M. M. Harding, Acta Cryst. D62 (2006) 678 (metal–oxygen distances); G. M. Sastry et al., J. Comput.-Aided Mol. Des. 27 (2013) 221 (Schrödinger protein preparation).
cys — Assigns the protonation state of every cysteine residue and renames the residues accordingly, in the naming convention of your MD program (see Residue names for different MD programs below; the names used here are the AMBER names). Crystal structures contain no hydrogen atoms, so the states must be assigned before an MD simulation or a QM/MM calculation; assigning proper protonation states of the active-site residues can be more important than the size of the QM region (S. Jafari, U. Ryde, M. Irani, J. Chem. Theory Comput. 17 (2021) 1822–1841, https://doi.org/10.1021/acs.jctc.0c01121). The states are:
•	CYX — the sulfur atom (SG) is in a disulfide bond: it is closer than 2.5 Å to the SG atom of another cysteine.
•	CYM — deprotonated cysteine bound to a metal ion: SG is closer than 3.0 Å to a metal atom.
•	CYS — protonated cysteine; the default for every other cysteine.
The command lists all cysteine residues with their current name, the proposed state and the reason, and asks for confirmation (the example is PDB entry 1RMD, a zinc-finger protein):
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

•	Answer y (or press Enter) to accept the proposal, n to leave the file unchanged, or e to edit. When editing, the cysteine residues are shown one by one with the proposed state and the reason. Press Enter to agree, or enter s for CYS, x for CYX or m for CYM; the program then shows the next cysteine. After the last one, the updated table is shown again for confirmation. For example:
1/8  CYS A 22: disulfide bond with CYS A 63 (2.03 Å)
    Proposed: CYX. Do you agree? [Enter = yes, s = CYS, x = CYX, m = CYM]

2/8  CYS A 25: S bonded to C44 of NFT A 283 (1.73 Å)
    Proposed: CYS. Do you agree? [Enter = yes, s = CYS, x = CYX, m = CYM] m

•	The bonds are found from the coordinates of the first model, so the command also works for files without SSBOND and LINK records. The records are used as a check: if an SSBOND or LINK record gives a bond that the coordinates do not show, a note says so.
•	If the opened file has no header records (for example after tidy), the command asks for the original PDB file; press Enter to skip. With the original file, the command notices a cysteine that was bound to a metal ion or to a cysteine of a chain that is no longer in the opened file. Such a cysteine is proposed as CYS, because the bond cannot be counted without its partner, and a note names the missing partner so that you can decide. The original file must have the same chain identifiers and residue numbers as the opened file.
•	A cysteine whose sulfur is covalently bound to another group (for example a covalent inhibitor; S closer than 2.0 Å to a non-hydrogen atom of another residue) keeps the name CYS, and a note explains that none of the three states describes it: it needs its own residue name and parameters.
•	The residue name is changed in the ATOM, HETATM, ANISOU and TER records; SSBOND, LINK and SEQRES records are not changed. If the structure has hydrogen atoms, the thiol hydrogen (HG) of every CYX and CYM residue is removed, together with its references in CONECT records.
•	In a file with several models, the states are decided from the first model and applied to all models.
•	The suggested output name has the label cys (for example 01-1rmd-cys.pdb), and the program continues with that file. If all cysteines already have the proposed names, no file is written.
•	CYX and CYM are counted as amino acids in the structure summary. In the CHARMM convention, a disulfide bond is a patch (DISU): the residues keep the name CYS, and the command prints the patch commands for the pairs of cysteines.
ps — Assigns the protonation states of the titratable residues Asp, Glu, His, Lys and Arg and renames the residues accordingly, in the naming convention of your MD program (AMBER names: ASP/ASH, GLU/GLH, HID/HIE/HIP, LYS/LYN, ARG; see Residue names for different MD programs above). The guiding principles are that charged residues should generally lie on the protein surface, and that a buried charge is acceptable only if the residue coordinates a metal ion, forms an ion pair with an oppositely charged group, or has a catalytic role. For every residue the command collects the following information:
•	pKa: read from one or more pKa files (the first default is propka.out; answer 0 to continue without pKa values, and press Enter when there are no more files). The kind of each file is recognised automatically: the output of PROPKA 2 (for example from https://www.ddl.unimi.it/vegaol/propka.htm) or PROPKA 3; the log file of the PDB2PQR server (https://server.poissonboltzmann.org), which contains the PROPKA 3 output; the csv file of the PypKa server (https://pypka.org; columns Chain;Type;Number;pKa); and other tables with a header line that names the chain, residue-name, residue-number and pKa columns (separated by semicolons, commas or tabs). Only the PROPKA and PypKa files have been tested. The values are matched to the residues by residue name, number and chain, so make the files from the structure you are setting up (PypKa gives no values for Arg). With several files, the values are shown side by side, and a pKa is taken as decisive only if all sources agree: the value nearest to the pH is used for the proposal, and if the sources lie on opposite sides of the pH (marked ! in the table), the pKa does not decide. A residue is also marked decide if any single source would mark it or would lead to another state; the review then shows which source says what. The pKa is compared with a pH that the command asks for (default 7.0). This is the pH of the system you are going to simulate, that is, the conditions of the experiment you model (for example pH 7 for physiological conditions, or the pH of the kinetic measurements). It is not the pH at which the crystals were grown: the protonation states must be those of the simulated system. If the file gives the crystallisation pH (REMARK 200), the command shows it for comparison, because hydrogen bonds seen in a crystal grown at a very different pH may belong to other protonation states. Because the predictions are accurate to about 1 pH unit (root-mean-square deviations from experiment of 0.8 to 0.9 for Asp and Glu, 0.7 for Lys and 1.0 to 1.4 for His, for PROPKA 3 and PROPKA 2; Olsson et al.), a pKa within 1.0 unit of the pH (1.5 for buried residues) is not taken as decisive.
•	Surface or buried: two conditions must hold for a buried residue. The first is the rule of PROPKA 2: 400 or more non-hydrogen protein atoms (equation 6 of Li et al.) of other residues lie within 15.5 Å of the charge centre; hetero groups and water molecules are not counted, and the numbers of atoms are identical to those of PROPKA 2 (the command reports the agreement). This count is a coarse measure: a group in a groove at the surface of a large protein can have more than 400 atoms around it and still be in contact with the solvent. The second condition is therefore that the charged atoms (the atoms listed under Hydrogen-bond partners below) are less than 20% accessible to the solvent. The accessible area is computed by the method of Shrake and Rupley (probe radius 1.4 Å; radii of Bondi: C 1.70, N 1.55, O 1.52, S 1.80 Å; water molecules left out) and divided by the area of the same atoms in the residue on its own. The limit of 20% is a default of the program. Residues that have 400 or more atoms around them but exposed charged atoms are listed below the table, and the review of a residue shows both numbers, for example surface (420 atoms; charged atoms 66% exposed).
•	Ion pairs and metal ions: an oppositely charged group within 4.0 Å (nitrogen to oxygen) or a metal ion within 3.0 Å of a charged atom. For Asp and Glu the partners are Arg, Lys and His; for Arg, Lys and His they are Asp, Glu and the carboxylate, phosphate and sulfate groups of hetero groups (for example the propionate groups of haem).
•	Hydrogen-bond partners: the N and O atoms of other residues within 3.5 Å of each charged atom (OD1 and OD2 of Asp, OE1 and OE2 of Glu, ND1 and NE2 of His, NZ of Lys, NE, NH1 and NH2 of Arg), each classified as donor, acceptor, or donor or acceptor (see the table of donors and acceptors below). Only distances are used, because the structure has no hydrogen atoms: 3.5 Å is the limit of Baker and Hubbard for donor–acceptor distances when the hydrogen positions are not available, and their angle criteria are not tested.
From this information the command proposes a state for every residue, by the following rules. A proposal that the rules cannot make with confidence is marked decide.
•	Arg: always ARG. Buried arginines remain charged in experiments (pKa 13.8), and Amber has no neutral arginine. A buried Arg without a counter-ion and with a predicted pKa below the pH is marked decide, with the advice to look for a missing ligand, ion or water; you can choose ARN, for which you must supply your own library.
•	Lys: LYS if it has an ion pair, or if its pKa is not more than the margin below the pH. LYN is proposed (decide) for a buried Lys with a pKa below the pH minus the margin and no hydrogen-bond acceptor near NZ. A surface Lys with such a pKa stays LYS and is marked decide.
•	Asp and Glu: charged (ASP, GLU) if bound to a metal ion, in an ion pair, or on the surface. If two carboxylate oxygens of different groups are within 2.7 Å, the two groups share a proton: the residue with the higher pKa is proposed as ASH or GLH (decide). A buried residue without an ion pair is charged if its pKa is below the pH minus the margin and it has two or more possible hydrogen-bond donors nearby; ASH or GLH is proposed (decide) if its pKa is above the pH plus the margin or if it has only acceptors nearby; otherwise it stays charged and is marked decide, because the answer depends on its role (charged for a nucleophile or a general base, neutral for a general acid in the state you model).
•	Protonated oxygen of ASH and GLH: Amber puts the hydrogen on OD2 (ASH) or OE2 (GLH). The command proposes the oxygen that faces a hydrogen-bond acceptor and avoids one that faces a donor; without a preference it is OD2 or OE2. If OD1 or OE1 is chosen, the coordinates of the two oxygens are exchanged in the output file.
•	His: HIE if ND1 is bound to a metal ion and HID if NE2 is; a His with both nitrogens bound to metal ions (a bridging imidazolate) is marked decide. Otherwise the nearest hydrogen-bond partner of each ring nitrogen decides: a nitrogen that faces an acceptor carries the hydrogen, one that faces a donor does not. Both nitrogens facing acceptors gives HIP; one gives HID (ND1) or HIE (NE2). An ion pair alone does not make a His HIP. Without decisive hydrogen bonds, the proposal is HIP if the pKa is above the pH plus the margin (decide), HIE if it is below the pH minus the margin, and HIE marked decide in between. HIE is chosen because the NE2-H tautomer is favoured 4:1 in free histidine (Reynolds et al.); in proteins, the tautomer depends on the environment of the ring (Vila et al.), so inspect such residues if they are important.
Ring flips: X-ray data do not distinguish the ring nitrogens ND1 and NE2 from the ring carbons CD2 and CE1, so the ring of a histidine may have to be rotated by 180° (Word et al.). ps therefore examines both orientations of every ring. For each, it takes the best of the three states (HID, HIE, HIP) and counts, as in the flip command, +2 for a hydrogen bond of 3.2 Å or less and +1 for a longer one (a nitrogen with hydrogen next to an acceptor, or without hydrogen next to a donor), +3 for a metal ion on a nitrogen without hydrogen (−3 with hydrogen), and −1 for a close partner of the wrong kind alone. Unlike for the amide groups, waters and hydroxyl groups count as partners here, because the alternative is a ring carbon, which cannot form the hydrogen bond at all. In this comparison a partner counts only if it lies within 50° of the direction in which the nitrogen points out of the ring (from the midpoint of its two ring neighbours through the nitrogen, the direction of its hydrogen or lone pair): a nitrogen of a ring that is the wrong way round is still within 3.5 Å of the partner of the neighbouring carbon, but well off this direction. The lists of partners shown in the review and the proposal of the state are not restricted in this way. In addition, the flipped ring receives +1 if the temperature factors of ND1 and NE2 are more than 15% higher than those of CD2 and CE1 (mean of the two nitrogens against mean of the two carbons, relative to the mean of the four): a carbon refined as nitrogen, and the reverse, is compensated in the refinement by the temperature factors, so this difference indicates a ring that is the wrong way round. The term is skipped if a ring atom is missing, a temperature factor is zero, the four values are equal or the occupancies differ; on its own, it never leads to a flip. A flip is proposed only if the flipped ring scores better by 2 or more, so the deposited ring is kept in doubtful cases. Such a residue is shown as, for example, HIE/flip in the table and is always marked decide; the review shows the scores of both orientations, and f switches between the flipped and the deposited ring (the state is then proposed again for that orientation). Accepted flips are made by rotating the ring atoms by 180° about the CB–CG bond, which keeps the bond lengths and angles, and the report names the flipped rings. The weights, the 50° and 15% limits and the margin are defaults of the program. They were tested in two ways. (1) In 13 neutron structures (1CQ2, 1IU6, 1L2K, 1VCX, 2GVE, 2MB5, 3KCL, 3X2O, 4AR3, 4NY6, 5RSA, 6L46 and 7AZ3), the hydrogen or deuterium atoms of 81 histidine rings are modelled, so their orientation is known; with the hydrogens removed, ps proposes a flip for one of them (His64 of 3X2O). When all 81 rings are turned the wrong way round, ps turns 56 of them back (40 without the 50° limit); the others have no decisive contacts and are left as they are. On the same files, MolProbity flips 3 of the correct rings and turns 66 back, Reduce 2 and 62, and the Schrödinger Protein Preparation Wizard 7 and 66. For the amide groups of the same structures (144 Asn and Gln), the flip command flips 1 correct group and turns 90 reversed ones back; MolProbity 22 and 96, Reduce 12 and 99, the Protein Preparation Wizard 15 and 106. The program thus makes the fewest wrong flips and leaves more doubtful groups as deposited. (2) In the X-ray structures 1HET, 1WCG, 1RA9, 1MC2, 1DAD and 1GK8, MolProbity, Reduce and the Schrödinger Protein Preparation Wizard (not available for 1GK8) agree on 26 ring flips and on 63 rings to keep; ps proposes 24 of the 26 flips (18 without the temperature-factor term and the 50° limit) and none for the 63. For chain A of 1WCG, these are His59, His191, His202 and His257:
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
    Net charge of the system with the present states: -5
    Accept HIE/flip? [Enter = yes, d = HID, e = HIE, p = HIP, f = use the deposited ring]
...
Flipped the rings of 4 histidine residues by a rotation of 180 degrees about the CB-CG
bond: HIS A 59, HIS A 191, HIS A 202, HIS A 257.

•	A residue with missing side-chain atoms keeps its name and is marked decide; rebuild it first with the missing command. Amber has no terminal ASH, GLH or LYN, so a chain terminus in one of these states is marked with a note.
The command prints one table with all residues and their proposed states, listed by residue type (Arg, Lys, Asp, Glu, His) and then by chain and residue number, and asks how to review them: d goes through the residues that need a decision (the default when there are any), a goes through all residues, y accepts the table as it is, and n cancels. In the review, each residue is shown with its location, pKa, ion pairs, hydrogen-bond partners, the proposed state and the reason. Press Enter to accept the proposal, enter one of the letters shown to choose another state (for Asp and Glu: c for the charged state, 1 or 2 for the neutral state protonated on the first or second oxygen), or enter a to accept this and all following proposals. The table is then shown again, and you can review once more or accept it.
Net charge: below the table, the command prints an estimate of the net charge of the protein with the proposed states: +1 for every Arg, Lys and doubly protonated His, −1 for every Asp, Glu and deprotonated Cys (CYM); the N- and C-terminus of a chain cancel. The charge with the metal ions is given as well (alkali metals and silver +1, aluminium +3, all other metals +2; iron and copper can differ), and the hetero groups that are not included (ligands, cofactors) are named. If the charge with the metal ions is −3 or lower, the command lists the His residues that have no decisive hydrogen bonds and no metal ion; these can be made doubly protonated to reduce the charge, if their surroundings allow it. The estimate is printed again after every review, and the present charge is shown for each His in the review. The charge is a secondary consideration, because counter-ions neutralise the system in the simulation; the limit of −3 is a default of the program.
Then the residues are renamed in the ATOM, HETATM, ANISOU and TER records. The suggested output name has the label protonated, and the program continues with that file. If the structure has hydrogen atoms, those that the new state does not have (for example HD1 of HIE) are removed. A state other than the default that is already in the file (for example ASH from an earlier run) is kept as the proposal when the rules cannot decide, so that running ps again does not undo your decisions.
The example is PDB entry 3TBG (chain A, with its haem group and zinc ions) at pH 7 with the output of PROPKA 2 (the tables are shortened here):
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
Enter the pH of the system to be simulated (default: 7.0): Enter the name of the PROPKA output file (default: propka.out, 0 = continue
without pKa values): pKa values read: 124; matched to titratable residues of the structure: 113 of 114.
Read 124 pKa values from 'propka.out' (PROPKA 2).
Enter the name of another pKa file (press Enter if there is none):
Residues without a pKa value in the PROPKA file: LYS A 32

Titratable residues of 'tbg.pdb': 114 (pH 7.0)
Residue        pKa  Location Ion pairs and metal ions       Proposed
ARG A 62     13.29  surface  ASP A 59                       ARG       
ARG A 63     11.94  surface  -                              ARG       
ARG A 101     7.37  buried   carboxylate of HEM A 800       ARG       
LYS A 32            surface  -                              LYS       
LYS A 404     9.26  surface  ASP A 368                      LYS       
ASP A 50      3.65  surface  -                              ASP       
ASP A 67      4.07  surface  -                              ASP       
GLU A 452     7.85  buried   -                              GLU        decide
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

Review the proposals? [d = the 5 residues that need a decision, a = all residues,
y = accept the table as it is, n = cancel] (d)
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
    Net charge of the system with the present states: +7
    Accept HIP? [Enter = yes, d = HID, e = HIE, p = HIP]
[3/5] HIS A 167   surface (354 atoms; charged atoms 42% exposed)   pKa 6.22 (pH 7.0)
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      ND1: none
      NE2: O of HOH A 571 (2.82 Å, donor or acceptor)
    Proposed: HIE
        no decisive hydrogen bonds and the pKa is close to the pH; HIE or HIP
    Net charge of the system with the present states: +7
    Accept HIE? [Enter = yes, d = HID, e = HIE, p = HIP]
[4/5] HIS A 477   surface (357 atoms; charged atoms 67% exposed)   pKa 6.50 (pH 7.0)
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      ND1: none
      NE2: none
    Proposed: HIE
        no decisive hydrogen bonds and the pKa is close to the pH; HIE or HIP
    Net charge of the system with the present states: +7
    Accept HIE? [Enter = yes, d = HID, e = HIE, p = HIP]
[5/5] HIS A 478   surface (336 atoms; charged atoms 55% exposed)   pKa 6.50 (pH 7.0)
    Ion pairs and metal ions: none
    Hydrogen-bond partners (within 3.5 Å):
      ND1: none
      NE2: none
    Proposed: HIE
        no decisive hydrogen bonds and the pKa is close to the pH; HIE or HIP
    Net charge of the system with the present states: +7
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

Review the proposals? [a = all residues, y = accept the table as it is, n = cancel] (y)
Suggested output file name: '01-tbg-protonated.pdb'
Press Enter to accept it, type 'o' to overwrite 'tbg.pdb', or enter another name:
States: ARG 35, ASP 22, GLH 1, GLU 28, HID 5, HIE 7, HIP 3, LYS 13.
Renamed 16 residues.
Exchanged the carboxylate oxygens of 1 residue (protonation on OD1 or OE1).
The structure has been written to '01-tbg-protonated.pdb'.
AMBER: tleap reads these residue names and adds the hydrogen atoms. For every
disulfide bond, add a 'bond' command for the two SG atoms to the tleap input.
The program now operates on '01-tbg-protonated.pdb' (3932 atoms).

Write a report of this step, with text for a manuscript? (y)
Enter the name of the report file (default: ps.txt):
The report has been written to 'ps.txt'.

With two pKa files, here the PROPKA 3 output in the log file of the PDB2PQR server and the csv file of the PypKa server for PDB entry 1WCG, the table has one pKa column for each source (shortened):
Titratable residues of '03-1wcg-flipped.pdb': 119 (pH 7.0)
Residue     PROPKA 3    PypKa    Location Ion pairs and metal ions       Proposed
ARG A 36       13.82             surface  GLU A 31                       ARG       
LYS A 388      10.30    14.07    buried   ASP A 385; ASP A 379           LYS       
GLU A 167       5.67     1.29    buried   -                              GLU        decide
GLU A 374       7.51     2.82 !  buried   ARG A 77                       GLU       
HIS A 59        7.03     8.25    surface  GLU A 26; ASP A 56             HIE        decide
HIS A 122       1.34     6.57    buried   -                              HIE        decide
HIS A 431       5.93     7.10 !  surface  -                              HID       
[112 more rows]

The pKa columns are, in this order: PROPKA 3, PypKa. A pKa is taken as
decisive only if all sources agree, so the value nearest to the pH is used for
the proposals. For 2 residues (marked !), the sources lie on opposite sides of
the pH, so the pKa does not decide: GLU A 374, HIS A 431.
...

[5/8] HIS A 59   surface (391 atoms; charged atoms 59% exposed)   pH 7.0
    pKa: PROPKA 3 7.03, PypKa 8.25
    Ion pairs and metal ions: GLU A 26 (2.92 Å); ASP A 56 (3.73 Å)
    Hydrogen-bond partners (within 3.5 Å):
      ND1: none
      NE2: OE1 of GLU A 26 (2.92 Å, acceptor); O of HOH A 2156 (3.41 Å, donor or acceptor); OE2 of GLU A 26 (3.45 Å, acceptor); O of HOH A 2055 (3.49 Å, donor or acceptor)
    Proposed: HIE
        NE2 faces a hydrogen-bond acceptor
        marked because of the pKa of PypKa: NE2 faces a hydrogen-bond acceptor; the predicted pKa is above the pH, so HIP is also possible
    Net charge of the system with the present states: -6
    Accept HIE? [Enter = yes, d = HID, e = HIE, p = HIP] 

After the step, the program asks whether to write a report of it (default: yes; file name ps.txt). The report is meant as a record and as material for a manuscript. It contains a summary in sentences that can be adapted for a methods section, the numbered references with their DOIs, the list of residues in every state, the sum of their charges, the criteria that were applied, and the details of every residue (location, pKa, ion pairs, hydrogen-bond partners and the reason for its state). In the summary the residues are named as in a paper (His232, 258 and 352); the chain is added if the structure has several chains. The report is offered also when no residue had to be renamed. For the 3TBG example with all proposals accepted, it begins like this:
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

Donors and acceptors used for the hydrogen-bond partners. Donor: backbone N (not of proline), Asn ND2, Gln NE2, Trp NE1, Arg NE, NH1 and NH2, Lys NZ. Acceptor: backbone O and OXT, Asn OD1, Gln OE1, Asp OD1 and OD2, Glu OE1 and OE2. Donor or acceptor: Ser OG, Thr OG1, Tyr OH, water O, the ring nitrogens of a His whose state is not yet set, and the oxygens of ASH and GLH; in HID, HIE and HIP the protonated nitrogen is a donor and the other an acceptor. In hetero groups, an oxygen of a carboxylate, phosphate or sulfate group, a carbonyl oxygen (C–O shorter than 1.30 Å) and an oxygen bonded to two atoms are acceptors, and other oxygens (hydroxyl groups) are donors or acceptors; a nitrogen bonded to one atom or none is a donor, one bonded to two atoms is a donor or acceptor, and one bonded to three atoms is not counted; halide ions are acceptors. Sulfur atoms are not included.
Limits: the hydrogen bonds are judged from distances only, without angles; the amide groups of Asn and Gln are taken as they are in the file, so run the flip command first; and coupled residues, catalytic residues and residues with a pKa near the pH always need your judgement. For the active site, compare the proposals with the crystallographic article, and consider testing alternative states.
Sources: H. Li, A. D. Robertson and J. H. Jensen, Proteins 61 (2005) 704, and M. H. M. Olsson et al., J. Chem. Theory Comput. 7 (2011) 525 (PROPKA, buried residues, accuracy); D. J. Barlow and J. M. Thornton, J. Mol. Biol. 168 (1983) 867 (ion pairs); E. N. Baker and R. E. Hubbard, Prog. Biophys. Mol. Biol. 44 (1984) 97 (hydrogen-bond distance); M. J. Harms et al., PNAS 108 (2011) 18954, and A. Shrake and J. A. Rupley, J. Mol. Biol. 79 (1973) 351 (solvent-accessible area); P. B. P. S. Reis et al., Nucleic Acids Res. 52 (2024) W294 (PypKa server); C. A. Fitch et al., Protein Sci. 24 (2015) 752 (arginine); W. F. Reynolds et al., J. Am. Chem. Soc. 95 (1973) 328, and J. A. Vila et al., PNAS 108 (2011) 5602 (histidine tautomers); D. G. Isom et al., PNAS 108 (2011) 5260 (buried lysines); G. R. Grimsley, J. M. Scholtz and C. N. Pace, Protein Sci. 18 (2009) 247 (measured pKa values); J. M. Word et al., J. Mol. Biol. 285 (1999) 1735 (ring and amide flips); S. Jafari, U. Ryde and M. Irani, J. Chem. Theory Comput. 17 (2021) 1822 (importance of the protonation states); the Amber reference manual (residue names; ASH and GLH carry the hydrogen on OD2 and OE2; HIS is read as HIE).
report — Writes an overall report of the set-up steps of the session, with text that can be adapted for the methods section of a manuscript. The program keeps a record of every step that writes a structure, from the file that was opened to the file it operates on now, so that the steps of a session always follow one another. The steps chain, missing, occ, het, shortcon, flip, cys and ps are described in sentences; the other steps (for example tidy or rename) are only listed. The report contains:
•	Steps: the commands in the order in which they were run, with the input and output file of each.
•	Summary: one paragraph on the structure and its preparation, and one on the protonation states. The first paragraph starts with the structure that was opened: its PDB code, the experimental method and the resolution, and the literature reference of the entry, which is taken from the JRNL records of the PDB file (check its capital letters before use). It then describes the chains that were kept, the unresolved residues and whether they were rebuilt, the rebuilt side-chain atoms, the alternate conformations, the hetero groups and water molecules that were removed or kept, the waters removed because of short contacts, and the states of the cysteines. The ProteinSetup program is cited once.
•	References: numbered in the order in which they are cited, with their DOIs.
•	Details of every step, for example the kept conformation of every residue with alternate locations, or the criteria and the residue table of the ps step.
The file name is asked for (default setup.txt). If two or more described steps have been carried out and the overall report has not been written since the last of them, the program also offers to write it when you quit (q).
Reports of single steps. After each of the steps chain, missing, occ, het, shortcon, cys and ps, the program asks whether to write a report of that step alone (file names chain.txt, missing.txt, occ.txt, het.txt, shortcon.txt, cys.txt and ps.txt). The default answer is no, except for ps, where it is yes. The cys report gives the cysteines in disulfide bonds (CYX), those bound to metal ions (CYM) and the number of protonated ones (CYS); the shortcon report gives the water molecules that were removed. Note that the shortcon command also has its own file with the list of contacts, whose default name is shortcon.txt as well: give one of the two another name if you want both. A step report has the same parts as the overall report, for one step. The missing step is reported also when nothing is rebuilt, because the statement that the unresolved residues were not modelled belongs in a manuscript.
The example is the overall report for PDB entry 1HET after the commands chain, missing, occ, het, shortcon, cys and ps:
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

The text is a draft: read it against what you did and why. The program cannot know the reasons for your choices (for example why one chain was used), and the description of the active site, of catalytic residues and of states decided by other calculations has to be added by you. The reference for ProteinSetup gives the authors and the version of the program; replace it with the publication of the program when there is one.
The former his command, which set the histidine states one by one, has been merged into ps, which assigns the states of the histidines together with those of the other titratable residues; typing his shows a message that says so.
Requirements
•	Python 3.8 or newer.
•	Only the Python standard library is used (math, os, re, sys, urllib, collections, datetime); no external packages are required.
Installation
No installation is required for the Python script:
python3 proteinsetup.py

Stand-alone executables can be used without a Python installation. On Linux:
chmod +x proteinsetup
./proteinsetup

On Windows, double-click proteinsetup.exe or run it from the Command Prompt. Run the program from a directory where you have write permission, as output files are created in the current working directory.
Intended Applications
•	Molecular dynamics preparation
•	QM/MM model preparation
•	Protein structural analysis
•	PDB cleanup and validation
•	Stereochemical editing
•	Education in structural biology and computational chemistry
Licence
Free for academic use. Citation is requested when this software is used in published work.
Authors
Developed by Dr. Mehdi Irani and Dr. Maryam Haji Dehabadi.
Future Development
Planned future capabilities may include automatic protonation-state assignment, metal-coordination analysis, PDB repair utilities, QM/MM region preparation, ORCA and AMBER integration, advanced geometric analysis, and hydrogen-bond network analysis.
