#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""proteinsetup - Protein Setup: PDB Analysis Suite.

An interactive command-line tool for preprocessing, analysing, and
manipulating PDB files: cleanup, hetero-group removal, TER insertion,
renumbering, RMSD, charge summation, chain extraction,
alternate-location resolution,
short-contact detection, geometric measurements, cap-centre analysis,
and stereochemical modifications.

The structure can be read from a local PDB file or downloaded from
the Protein Data Bank by its PDB ID.

Only the Python standard library is required.
"""

import math
import os
import random
import re
import sys
import urllib.error
import urllib.request
from collections import defaultdict
from datetime import datetime

VERSION = "01.35 (2026-12-11)"

# Address of a PDB-format entry in the Protein Data Bank (RCSB).
PDB_DOWNLOAD_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
DOWNLOAD_TIMEOUT = 60  # seconds

# Amino acid residue names recognised as standard (including common
# protonation-state variants used by force fields).
STANDARD_AMINO_ACIDS = {
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY',
    'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER',
    'THR', 'TRP', 'TYR', 'VAL',
    'HIP', 'HIE', 'HID', 'GLH', 'ASH', 'LYN', 'ARN', 'CYX', 'CYM',
    'HSD', 'HSE', 'HSP', 'LSN',
}

# Residue names of the protonation states in the conventions of the MD
# programs.  The program works with the AMBER names; RESIDUE_NAMES gives
# the name that is written for each of them, and CANONICAL_NAMES the
# AMBER name of every name that may be read (names of four letters
# occupy columns 18-21 of a PDB line).  The names were taken from the
# residue libraries of AMBER (amino12.lib), CHARMM36 (top_all36_prot)
# and GROMACS (aminoacids.rtp and aminoacids.r2b of its AMBER, CHARMM,
# GROMOS and OPLS-AA force fields).
RESIDUE_NAMES = {
    'amber': {},                # the AMBER names themselves
    'charmm': {'HID': 'HSD', 'HIE': 'HSE', 'HIP': 'HSP',
               # The following states are patches in CHARMM, not residue
               # names: the residue keeps its usual name.
               'ASH': 'ASP', 'GLH': 'GLU', 'LYN': 'LYS', 'CYX': 'CYS',
               'ARN': 'ARG'},
    'gromacs': {'ASH': 'ASPH', 'GLH': 'GLUH', 'HID': 'HISD', 'HIE': 'HISE',
                'HIP': 'HISH', 'LYN': 'LYSN', 'ARN': 'ARGN', 'CYX': 'CYS2'},
}
CHARMM_PATCHES = {'ASH': 'ASPP', 'GLH': 'GLUP', 'LYN': 'LSN', 'CYX': 'DISU'}
CANONICAL_NAMES = {
    'HSD': 'HID', 'HSE': 'HIE', 'HSP': 'HIP', 'LSN': 'LYN',
    'ASPP': 'ASH', 'GLUP': 'GLH',
    'ASPH': 'ASH', 'GLUH': 'GLH', 'HISD': 'HID', 'HISE': 'HIE',
    'HISH': 'HIP', 'HISA': 'HID', 'HISB': 'HIE', 'LYSN': 'LYN',
    'LYSH': 'LYS', 'ARGN': 'ARN', 'CYS2': 'CYX', 'CYSH': 'CYS',
}
CONVENTIONS = {'1': 'amber', '2': 'charmm', '3': 'gromacs'}
CONVENTION_TITLES = {'amber': "AMBER", 'charmm': "CHARMM", 'gromacs':
                     "GROMACS"}
# The convention chosen in this session (asked for by cys and ps).
SETTINGS = {'convention': 'amber'}


def shown_name(state, convention=None):
    """The name under which a state is shown in the chosen convention.

    For a state that is a patch in CHARMM, the name of the patch is
    shown (for example ASPP), although the residue keeps its name.
    """
    convention = convention or SETTINGS['convention']
    if convention == 'charmm' and state in CHARMM_PATCHES:
        return CHARMM_PATCHES[state] if state != 'CYX' else "CYS+DISU"
    return RESIDUE_NAMES[convention].get(state, state)


def written_name(state, convention=None):
    """The residue name written to the file for a state."""
    return RESIDUE_NAMES[convention or SETTINGS['convention']].get(state,
                                                                   state)


def canonical_name(line):
    """AMBER name of the residue of an ATOM line, whatever its convention."""
    return CANONICAL_NAMES.get(line[17:21].strip().upper(),
                               CANONICAL_NAMES.get(line[17:20].upper(),
                                                   line[17:20].strip()))


def with_residue_name(line, name):
    """An ATOM, ANISOU or TER line with another residue name.

    A name of four letters uses column 21, which is otherwise blank.
    """
    if len(name) > 3 or line[17:21].strip().upper() in CANONICAL_NAMES:
        return line[:17] + f"{name:<4}" + line[21:]
    return line[:17] + f"{name:<3}" + line[20:]


def choose_convention():
    """Ask for which MD program the residue names are written."""
    print("""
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
  3  GROMACS: pdb2gmx with any force field (AMBER, CHARMM, GROMOS, OPLS-AA)""")
    default = next(key for key, value in CONVENTIONS.items()
                   if value == SETTINGS['convention'])
    while True:
        answer = ask(f"Which naming convention do you use? [1, 2 or 3] "
                     f"({default}) ", default)
        if answer in CONVENTIONS:
            break
        print("Please answer 1, 2 or 3.")
    SETTINGS['convention'] = CONVENTIONS[answer]
    return SETTINGS['convention']


def convention_notes(convention, patches_file=""):
    """What the MD program needs beyond the residue names."""
    if convention == 'amber':
        return ("AMBER: tleap reads these residue names and adds the "
                "hydrogen atoms. For every\ndisulfide bond, add a 'bond' "
                "command for the two SG atoms to the tleap input.")
    if convention == 'gromacs':
        return ("GROMACS: pdb2gmx reads these residue names and translates "
                "them for the force field\nyou select, so do not use its "
                "-his, -asp, -glu, -lys and -arg options. It makes the\n"
                "disulfide bonds itself from the S-S distances. ARGN "
                "exists only in the GROMOS and\nOPLS-AA force fields, and "
                "CYM only in the AMBER force fields.")
    return ("CHARMM: HSD, HSE, HSP and CYM are residue names, but ASPP, "
            "GLUP, LSN and DISU are\npatches: these residues keep the "
            "names ASP, GLU, LYS and CYS in the file"
            + ". In CHARMM-GUI,\nselect the same states in the PDB "
            "reader."
            + (f" The patches to apply are listed (in psfgen\nformat) in "
               f"'{patches_file}'." if patches_file else ""))


# DOD is heavy water, as deposited in neutron structures.
WATER_RESIDUES = {'HOH', 'WAT', 'DOD'}

HELP_TEXT = """Available commands:
        tidy       - Clean up the PDB file (keep only ATOM, HETATM, TER)
        het        - List hetero groups and waters; keep or remove them
        missing    - Show and rebuild missing residues and side-chain atoms
        rmsd       - Calculate the RMSD between two PDB files
        charge     - Sum the partial charges stored in the PDB file
        chain      - List the chains and extract one or more of them
        cap centre - Report (and optionally move) the cap centre
        dist       - Distance between two atoms
        ang        - Angle between three atoms
        tor        - Torsion angle between four atoms
        ter        - Insert TER records (for a protein or a mixture)
        renumber   - Renumber residues (single shift or mapping)
        rename     - Rename the opened PDB file (default prefix: 00-)
        ile        - Invert the C-beta stereochemistry of Ile residues
        thr        - Invert the C-beta stereochemistry of Thr residues
        flip       - Check and flip the side-chain amide groups of Asn and Gln
        cys        - Set cysteine protonation states (free, disulfide, metal)
        ps         - Set protonation states of Asp, Glu, His, Lys and Arg
        report     - Write an overall report of the set-up steps
        occ        - Identify and optionally resolve alternate atom locations
        shortcon   - Show short contacts; remove waters in short contact
        q          - Quit the program

A command that writes a PDB file continues with that file, so the next
command is applied to the result of the previous one.
"""


# ----------------------------------------------------------------------
# Small input and geometry helpers
# ----------------------------------------------------------------------

def ask(prompt, default=""):
    """Prompt for a string; return the stripped answer or the default."""
    answer = input(prompt).strip()
    return answer if answer else default


# Labels that the suggested output names give to the set-up steps.
STEP_LABELS = (r"-(tidied|chain[A-Za-z0-9]+|HetRemoved|rebuilt|"
               r"NoShortContacts|cys|protonated|occ|renumbered|ter|flipped|"
               r"CBinv-[A-Za-z0-9_-]+)$")


def suggest_output_name(pdb_file, label):
    """Propose a step-numbered output name, e.g. '02-1ubq-chainA.pdb'.

    The step number continues from the two-digit prefix of the opened
    file ('01-...' -> '02-...'; no prefix -> '01-...'), and the label
    of the previous step is replaced by the new one.
    """
    directory, name = os.path.split(pdb_file)
    stem, extension = os.path.splitext(name)
    step = 1
    match = re.match(r"([0-9]{2})-(.+)", stem)
    if match:
        step = int(match.group(1)) + 1
        stem = match.group(2)
    stem = re.sub(STEP_LABELS, "", stem) or stem
    return os.path.join(directory,
                        f"{step:02d}-{stem}-{label}{extension or '.pdb'}")


def ask_output_name(pdb_file, label):
    """Ask for the output file name, proposing a step-numbered name.

    Pressing Enter accepts the suggestion, 'o' overwrites the opened
    file, and any other answer is used as the file name.
    """
    suggestion = suggest_output_name(pdb_file, label)
    print(f"Suggested output file name: '{suggestion}'")
    answer = ask("Press Enter to accept it, type 'o' to overwrite "
                 f"'{pdb_file}', or enter another name: ")
    if not answer:
        return suggestion
    if answer.lower() == 'o':
        return pdb_file
    return answer


def is_atom_record(line):
    """Return True for ATOM and HETATM records."""
    return line.startswith(("ATOM", "HETATM"))


def distance(p1, p2):
    """Euclidean distance between two (x, y, z) points."""
    return math.sqrt((p1[0] - p2[0]) ** 2
                     + (p1[1] - p2[1]) ** 2
                     + (p1[2] - p2[2]) ** 2)


def parse_coordinates(text):
    """Map atom serial number -> (x, y, z) for all ATOM/HETATM records."""
    coords = {}
    for line in text.splitlines():
        if is_atom_record(line):
            try:
                serial = int(line[6:11])
                coords[serial] = (float(line[30:38]),
                                  float(line[38:46]),
                                  float(line[46:54]))
            except ValueError:
                continue
    return coords


# ----------------------------------------------------------------------
# Startup: banner and structure summary
# ----------------------------------------------------------------------

def print_banner():
    print("""
===============================================================
              Protein Setup: PDB Analysis Suite
===============================================================
A computational chemistry tool for preprocessing, analysis, and
manipulation of PDB files: structural analysis, geometric
calculations, and stereochemical modifications.
""")
    print("""CORE FUNCTIONALITIES:
---------------------------------------------------------------
🔎 Structure summary on loading:
   - Chains, completeness, missing residues and atoms
   - Metal centres, disulfide bonds, and hetero groups
   - Experimental details and alternate locations
🧹 File preparation:
   - Read a local PDB file or download one from the Protein Data Bank
   - Rename the opened file (00- prefix for step-numbered workflows)
   - Clean PDB files (retain only ATOM/HETATM/TER records)
   - Keep or remove hetero groups and crystal waters
   - Show and rebuild missing residues and side-chain atoms
   - Insert TER records at chain boundaries and group boundaries
   - Renumber residues (uniform shift or custom mapping)
📐 Structural analysis:
   - Calculate the RMSD between two structures
   - Sum the partial atomic charges stored in the file
   - Extract specific chains
   - Identify and optionally resolve alternate atom locations
   - Show short contacts; remove waters in short contact
📏 Geometric calculations:
   - Interatomic distances, bond angles, and torsion angles
   - Locate (and optionally move) the cap centre of the system
⚙️ Stereochemical modifications:
   - Invert the C-beta stereochemistry of Ile and Thr residues
   - Set cysteine protonation states (CYS/CYX/CYM)
   - Set protonation states of titratable residues (pKa, H-bonds)
📝 Reports:
   - Text for a manuscript on each set-up step and on all steps
""")
    # Raw string: the backslashes of the ASCII art are printed literally.
    logo = r"""################################################################
             ____  ____  ____ _____ _____ _  _
            /  __\/  __\/  _ Y__ __Y  __// \/ \  /|
            |  \/||  \/|| / \| / \ |  \  | || |\ ||
            |  __/|    /| \_/| | | |  /_ | || | \||
            \_/   \_/\_\\____/ \_/ \____\\_/\_/  \|
                  ____  _____ _____ _     ____
                 / ___\/  __//__ __Y \ /\/  __\
                 |    \|  \    / \ | | |||  \/|
                 \___ ||  /_   | | | \_/||  __/
                 \____/\____\  \_/ \____/\_/
                    PDB File Analysis Suite
"""
    print(logo + f"{'Version ' + VERSION:^64}".rstrip() + "\n"
          + "#" * 64 + "\n")
    print("""ACKNOWLEDGEMENTS:
---------------------------------------------------------------
Developed by: Dr. Mehdi Irani & Dr. Maryam Haji Dehabadi
Licence: Free for academic use (citation required)
Available at: https://github.com/iranimehdi/proteinsetup

ProteinSetup extends PDBtoORCA, our set-up program for multiscale
ORCA calculations. If you use ProteinSetup, please cite:
  M. Haji Dehabadi, H. Saidi, F. Zafari, M. Irani, Assessing the
  accuracy and efficacy of multiscale computational methods in
  predicting reaction mechanisms and kinetics of SN2 reactions and
  Claisen rearrangement, Sci. Rep. 14 (2024) 16791.
  https://doi.org/10.1038/s41598-024-67468-x
""")


# Elements reported as metal centres.
METAL_ELEMENTS = {
    'LI', 'NA', 'K', 'RB', 'CS', 'MG', 'CA', 'SR', 'BA', 'AL', 'GA',
    'V', 'CR', 'MN', 'FE', 'CO', 'NI', 'CU', 'ZN', 'MO', 'W', 'RU',
    'RH', 'PD', 'AG', 'CD', 'IR', 'PT', 'AU', 'HG', 'PB', 'TL',
}
CYSTEINE_RESIDUES = {'CYS', 'CYX', 'CYM'}     # CYS2 and CYSH begin with CYS
DISULFIDE_MAX_DISTANCE = 2.5    # angstroms, S-S
PEPTIDE_MAX_DISTANCE = 2.0      # angstroms, C-N of consecutive residues
MAX_LISTED = 10                 # longest list printed in the summary


def number_ranges(numbers):
    """Compress integers into a string such as '1-3, 76-77'."""
    numbers = sorted(set(numbers))
    parts = []
    start = previous = None
    for number in numbers:
        if start is None:
            start = previous = number
        elif number == previous + 1:
            previous = number
        else:
            parts.append(str(start) if start == previous
                         else f"{start}-{previous}")
            start = previous = number
    if start is not None:
        parts.append(str(start) if start == previous
                     else f"{start}-{previous}")
    return ", ".join(parts)


def print_limited(items):
    """Print the first MAX_LISTED items and say how many were omitted."""
    for item in items[:MAX_LISTED]:
        print(f"    {item}")
    if len(items) > MAX_LISTED:
        print(f"    ... and {len(items) - MAX_LISTED} more")


def residue_number(field):
    """Integer part of a residue-number field (None if not numeric)."""
    match = re.match(r"\s*(-?\d+)", field)
    return int(match.group(1)) if match else None


def describe_chains(model_lines):
    """Describe the contents of each chain of one model.

    Returns a dictionary, in file order, that maps each chain ID to a
    text such as '70 residues (151-220), 1 hetero group, 88 water
    molecules'.  A HETATM residue located before the TER record of its
    chain is a modified residue of the polymer (e.g. MSE), not a
    separate hetero group.
    """
    has_ter = any(line.startswith("TER") for line in model_lines)
    chains = {}
    terminated = set()           # chains whose TER record has been read
    last_chain = None
    for line in model_lines:
        if line.startswith("ENDMDL"):
            break
        if line.startswith("TER"):
            terminated.add(last_chain)
        elif is_atom_record(line) and len(line) >= 27:
            last_chain = line[21]
            info = chains.setdefault(line[21], {'residues': set(),
                                               'numbers': [],
                                               'hetero': set(),
                                               'waters': set()})
            residue = line[22:27]
            resname = line[17:20].strip().upper()
            if resname in WATER_RESIDUES:
                info['waters'].add(residue)
            elif line.startswith("HETATM") and (line[21] in terminated
                                                or not has_ter):
                info['hetero'].add(residue)
            else:
                info['residues'].add(residue)
                number = residue_number(line[22:26])
                if number is not None:
                    info['numbers'].append(number)

    descriptions = {}
    for chain, info in chains.items():
        parts = []
        if info['residues']:
            span = (f" ({min(info['numbers'])}-{max(info['numbers'])})"
                    if info['numbers'] else "")
            parts.append(f"{len(info['residues'])} residues{span}")
        if info['hetero']:
            parts.append(f"{len(info['hetero'])} hetero group"
                         + ("s" if len(info['hetero']) != 1 else ""))
        if info['waters']:
            parts.append(f"{len(info['waters'])} water molecule"
                         + ("s" if len(info['waters']) != 1 else ""))
        descriptions[chain] = ", ".join(parts)
    return descriptions


def print_chain_summary(lines, model_lines):
    """Chains, missing residues/atoms (REMARK 465/470), and chain breaks."""
    chains = describe_chains(model_lines)

    print("\nChains and completeness:")
    names = [chain if chain.strip() else "(blank)" for chain in chains]
    print(f"  Number of chains: {len(chains)}"
          + (f" ({', '.join(names)})" if chains else ""))
    print_limited([f"Chain {chain if chain.strip() else '(blank)'}: "
                   f"{description}"
                   for chain, description in chains.items()])

    has_remarks, missing_residues, missing_atoms = read_missing_remarks(lines)

    count = sum(len(numbers) for numbers in missing_residues.values())
    if count:
        print(f"  Missing residues (REMARK 465): {count}")
        print_limited([f"Chain {chain}: {number_ranges(numbers)}"
                       for chain, numbers in missing_residues.items()])
    elif has_remarks:
        print("  Missing residues (REMARK 465): none")
    else:
        print("  Missing residues: unknown (the file has no REMARK records)")

    if missing_atoms:
        print(f"  Residues with missing atoms (REMARK 470): "
              f"{len(missing_atoms)}")
        print_limited([f"{key}: {atoms}"
                       for key, atoms in missing_atoms.items()])
    elif has_remarks:
        print("  Residues with missing atoms (REMARK 470): none")
    else:
        print("  Missing atoms: unknown (the file has no REMARK records)")

    # Chain breaks from the geometry: the C atom of one amino acid and
    # the N atom of the next must be bonded.  This also works for files
    # without header records.
    backbone = {}                # residue id -> {atom name: coordinates}
    order = []                   # residue ids in file order
    segment = 0                  # incremented at each TER record
    for line in model_lines:
        if line.startswith("TER"):
            segment += 1
        elif is_atom_record(line) and len(line) >= 54:
            name = line[12:16].strip()
            if name in ("N", "CA", "C"):
                key = (segment, line[21], line[22:27])
                if key not in backbone:
                    backbone[key] = {'resname': line[17:20]}
                    order.append(key)
                try:
                    backbone[key].setdefault(
                        name, (float(line[30:38]), float(line[38:46]),
                               float(line[46:54])))
                except ValueError:
                    continue
    order = [key for key in order if len(backbone[key]) == 4]
    breaks = []
    for first, second in zip(order, order[1:]):
        if first[:2] != second[:2]:
            continue             # different segment or chain
        gap = distance(backbone[first]["C"], backbone[second]["N"])
        if gap > PEPTIDE_MAX_DISTANCE:
            breaks.append(
                f"Chain {first[1]}: between {backbone[first]['resname']} "
                f"{first[2].strip()} and {backbone[second]['resname']} "
                f"{second[2].strip()} ({gap:.1f} Å)")
    if breaks:
        print(f"  Chain breaks found in the coordinates: {len(breaks)}")
        print_limited(breaks)
    else:
        print("  Chain breaks found in the coordinates: none")

    if count or missing_atoms or breaks:
        print("  => The structure is incomplete.")
    elif has_remarks:
        print("  => The structure appears complete.")
    else:
        print("  => No chain breaks were found. Residues missing at the "
              "chain ends and missing\n     atoms cannot be detected "
              "without the REMARK records.")


def print_metal_and_disulfide_summary(lines, model_lines):
    """Metal atoms and Cys-Cys disulfide bonds."""
    metals = []
    sulfurs = {}                 # cysteine residue -> SG coordinates
    for line in model_lines:
        if not (is_atom_record(line) and len(line) >= 54):
            continue
        name = line[12:16].strip().upper()
        resname = line[17:20].strip().upper()
        element = line[76:78].strip().upper()
        if not element and line.startswith("HETATM") and name == resname:
            # No element column: a single-atom hetero group (e.g. ZN).
            element = name
        if element in METAL_ELEMENTS:
            metals.append(f"{element:<2} in {resname:<3} {line[21]} "
                          f"{line[22:26].strip()} (atom {name})")
        if resname in CYSTEINE_RESIDUES and name == "SG":
            try:
                sulfurs.setdefault(
                    (line[21], line[22:27].strip(), resname),
                    (float(line[30:38]), float(line[38:46]),
                     float(line[46:54])))
            except ValueError:
                continue

    print(f"\nMetal centres: {len(metals) if metals else 'none'}")
    print_limited(metals)

    bonds = []
    residues = list(sulfurs)
    for i, first in enumerate(residues):
        for second in residues[i + 1:]:
            gap = distance(sulfurs[first], sulfurs[second])
            if gap < DISULFIDE_MAX_DISTANCE:
                bonds.append(f"{first[2]} {first[0]} {first[1]} - "
                             f"{second[2]} {second[0]} {second[1]} "
                             f"({gap:.2f} Å)")
    ssbond_records = sum(1 for line in lines if line.startswith("SSBOND"))
    print(f"Disulfide bonds (S-S distance below "
          f"{DISULFIDE_MAX_DISTANCE} Å): {len(bonds) if bonds else 'none'}"
          f"; SSBOND records in the file: {ssbond_records}")
    print_limited(bonds)


def print_experimental_summary(lines, model_count):
    """Experimental method, resolution, pH, and crystallographic data."""
    def first_match(pattern):
        for line in lines:
            match = re.match(pattern, line)
            if match and match.group(1).strip():
                return match.group(1).strip()
        return None

    method = "; ".join(line[10:79].strip() for line in lines
                       if line.startswith("EXPDTA")) or None
    resolution = first_match(r"REMARK   2 RESOLUTION\.\s*(.+)")
    ph = first_match(r"REMARK 2[0-9]0\s+PH\s*:\s*(.+)")
    temperature = first_match(
        r"REMARK 2[0-9]0\s+TEMPERATURE\s+\(KELVIN\)\s*:\s*(.+)")
    r_work = first_match(r"REMARK   3\s+R VALUE\s+\(WORKING SET\)\s*:\s*(.+)")
    r_free = first_match(r"REMARK   3\s+FREE R VALUE\s*:\s*(.+)")
    cryst1 = next((line for line in lines if line.startswith("CRYST1")),
                  None)

    print("\nExperimental details:")
    if not any((method, resolution, ph, temperature, cryst1)):
        print("  No experimental records (EXPDTA, REMARK 2/200, CRYST1) "
              "in the file.")
        return

    def shown(value, unit=""):
        if value is None:
            return "not given in the file"
        if value.upper() == "NULL":
            return "not reported (NULL)"
        return f"{value}{unit}"

    print(f"  Method:       {shown(method)}")
    if model_count > 1:
        print(f"  Models:       {model_count} (the chain, metal, and "
              "disulfide analysis uses the first model)")
    if resolution is not None:
        match = re.match(r"([0-9.]+)\s+ANGSTROMS", resolution)
        resolution = f"{match.group(1)} Å" if match else resolution
    print(f"  Resolution:   {shown(resolution)}")
    print(f"  pH:           {shown(ph)}")
    print(f"  Temperature:  {shown(temperature, ' K')}")
    if r_work or r_free:
        print(f"  R-work/R-free: {shown(r_work)} / {shown(r_free)}")
    if cryst1:
        cell = cryst1[6:54].split()
        # NMR entries carry a dummy unit cell of 1 x 1 x 1 angstroms.
        if len(cell) == 6 and cell[:3] != ["1.000"] * 3:
            z_value = cryst1[66:70].strip()
            print(f"  Space group:  {cryst1[55:66].strip()}"
                  + (f" (Z = {z_value})" if z_value else ""))
            print(f"  Unit cell:    a = {cell[0]}, b = {cell[1]}, "
                  f"c = {cell[2]} Å;")
            print(f"                alpha = {cell[3]}, beta = {cell[4]}, "
                  f"gamma = {cell[5]} degrees")


def hetero_group_names(lines):
    """Map hetero-group ID -> chemical name from the HETNAM records."""
    names = {}
    for line in lines:
        if line.startswith("HETNAM") and len(line) > 15:
            het_id = line[11:14].strip().upper()
            text = line[15:70].strip()
            if het_id in names:
                joiner = "" if names[het_id].endswith("-") else " "
                names[het_id] += joiner + text
            else:
                names[het_id] = text
    return names


def print_structure_summary(text):
    """Print the summary shown after a structure is loaded.

    Reports the atom, amino-acid, water, and hetero-group statistics,
    followed by the chains and completeness, metal centres and
    disulfide bonds, experimental details, and alternate locations.
    Returns the number of atoms.
    """
    lines = text.split('\n')
    atom_count = sum(1 for line in lines if is_atom_record(line))
    water_count = sum(1 for line in lines
                      if line[13:20] in ("O   WAT", "O   HOH", "O   DOD"))

    amino_acid_residues = set()
    for line in lines:
        if line.startswith("ATOM") and len(line) >= 26:
            resname = line[17:20].strip().upper()
            if resname in STANDARD_AMINO_ACIDS:
                amino_acid_residues.add((resname, line[21].strip(),
                                         line[22:26].strip()))

    hetero_occurrences = set()
    hetero_chains = defaultdict(set)
    for line in lines:
        if is_atom_record(line) and len(line) >= 26:
            resname = line[17:20].strip().upper()
            if resname not in STANDARD_AMINO_ACIDS \
                    and resname not in WATER_RESIDUES:
                hetero_occurrences.add((resname, line[21].strip(),
                                        line[22:26].strip()))
                hetero_chains[resname].add(line[21].strip())

    print(f'Number of atoms:            {atom_count:6}')
    print(f'Number of amino acids:      {len(amino_acid_residues):6}')
    print(f'Number of water molecules:  {water_count:6}')
    print(f'Number of hetero groups:    {len(hetero_occurrences):6}')
    print("Hetero group details:")
    names = hetero_group_names(lines)
    for resname in sorted(hetero_chains):
        count = sum(1 for key in hetero_occurrences if key[0] == resname)
        chains = ", ".join(sorted(hetero_chains[resname]))
        name = f" | {names[resname]}" if resname in names else ""
        print(f"  {resname:>3} | Chains: {chains} | Count: {count}{name}")
    het_records = sum(1 for line in lines if line.startswith("HET "))
    print(f"  HET records in the file: {het_records}; "
          f"HETNAM names: {len(names)}")

    # The remaining analysis uses the first model only (NMR entries
    # contain several models of the same structure).
    model_count = 0
    in_model = False
    model_lines = []
    for line in lines:
        if line.startswith("MODEL"):
            model_count += 1
            in_model = True
        elif line.startswith("ENDMDL"):
            in_model = False
        elif not (in_model and model_count > 1):
            model_lines.append(line)

    print_chain_summary(lines, model_lines)
    print_metal_and_disulfide_summary(lines, model_lines)
    print_experimental_summary(lines, model_count)

    alt_residues, alt_atoms = parse_alternate_locations(model_lines)
    if alt_atoms:
        print(f"\nAlternate locations: {len(alt_atoms)} atoms in "
              f"{len(alt_residues)} residues (use the 'occ' command to "
              "inspect or resolve them)")
    else:
        print("\nAlternate locations: none")
    return atom_count


# ----------------------------------------------------------------------
# shortcon: short contacts and their treatment
# ----------------------------------------------------------------------

# Overlapping atoms.  Two atoms closer than these distances (angstroms)
# lie almost on top of each other: the distances are shorter than a
# chemical bond between such atoms.  H is a hydrogen atom and X any
# other atom.  These are the original limits of the program; no
# published origin is known for them.
OVERLAP_THRESHOLDS = {
    ('H', 'H'): 1.40,
    ('X', 'H'): 0.95,
    ('H', 'X'): 0.95,
    ('X', 'X'): 1.15,
}
# Close contacts between atoms that are not bonded to each other: the
# limits of the wwPDB (PDB format, REMARK 500, and the symmetry clashes
# of the wwPDB validation reports).
CLOSE_CONTACT_HEAVY = 2.2       # neither atom is a hydrogen
CLOSE_CONTACT_HYDROGEN = 1.6    # one or both atoms are hydrogens
# Stricter, optional limits for water molecules.
WATER_POLAR_INSPECT = 2.4       # water to N, O or water; the minimum
                                # distance of Coot ("Find waters") and
                                # of Lee & Kim, Protein Sci. 18 (2009) 1370
WATER_NONPOLAR_INSPECT = 2.8    # water to C or S: sum of the Bondi radii
                                # minus 0.4 (the WHAT IF bump rule)
WATER_CARBON_REMOVE = 2.5       # water to C: treated as a close contact
# Target distances between a metal ion and a water oxygen, from
# Harding, Acta Cryst. D62 (2006) 678, Table 4.  A water closer to a
# metal than the target minus the tolerance is in short contact with it.
METAL_WATER_TARGETS = {
    'NA': 2.41, 'MG': 2.07, 'K': 2.81, 'CA': 2.39, 'MN': 2.19,
    'FE': 2.09, 'CO': 2.09, 'CU': 2.13, 'ZN': 2.09,
}
METAL_WATER_DEFAULT_TARGET = 2.09       # metals that are not in the table
METAL_WATER_TOLERANCE = 0.4
# A "water" with two or more oxygen neighbours between these distances,
# and no other contact, is probably a metal ion (compare UnDowser,
# Prisant et al., Protein Sci. 29 (2020) 315).
ION_CONTACT_MINIMUM = 1.8
ION_NEIGHBOURS = 2
# An atom closer than this to its own symmetry copy lies on a special
# position (wwPDB, REMARK 375) and is not in contact with it.
SPECIAL_POSITION_DISTANCE = 0.15
BONDED_DISTANCE = 2.0           # atoms of one residue closer than this
                                # are taken as bonded
NUCLEOTIDE_LINK_DISTANCE = 1.9  # O3'-P of consecutive nucleotides
CONTACT_SEARCH_DISTANCE = max(WATER_NONPOLAR_INSPECT, DISULFIDE_MAX_DISTANCE)
SHORT_CONTACT_REPORT = "shortcon.txt"
MAX_CONTACTS_SHOWN = 40         # rows of each group printed on screen


def get_element(atom_name):
    """Extract a one-letter element symbol from an atom or element name."""
    element = atom_name.strip()
    if len(element) > 1 and element[0].isdigit():
        element = element[1:]
    return element[0].upper() if element else ""


def parse_pdb_atoms(pdb_lines):
    """Parse the ATOM/HETATM lines of the first model into dictionaries."""
    atoms = []
    for line in pdb_lines:
        if line.startswith("ENDMDL"):
            break
        if is_atom_record(line):
            try:
                atom = {
                    'serial': int(line[6:11]),
                    'name': line[12:16].strip(),
                    'altloc': line[16].strip(),
                    'resname': canonical_name(line),
                    'resid': line[22:27].strip(),
                    'chain': line[21],
                    'x': float(line[30:38]),
                    'y': float(line[38:46]),
                    'z': float(line[46:54]),
                    'element': get_element(line[76:78].strip()
                                           or line[12:14].strip()),
                }
            except (ValueError, IndexError):
                continue
            atom['residue'] = (line[21], line[22:27], line[17:20])
            atom['water'] = atom['resname'].upper() in WATER_RESIDUES
            symbol = line[76:78].strip().upper()
            if not symbol and line.startswith("HETATM") \
                    and atom['name'].upper() == atom['resname'].upper():
                symbol = atom['name'].upper()
            atom['metal'] = symbol in METAL_ELEMENTS
            # The full element symbol; without an element column, the
            # one-letter element taken from the atom name.
            atom['symbol'] = symbol or atom['element']
            for key, columns in (('occupancy', slice(54, 60)),
                                 ('bfactor', slice(60, 66))):
                try:
                    atom[key] = float(line[columns])
                except ValueError:
                    atom[key] = 0.0
            atoms.append(atom)
    return atoms


def never_together(atom1, atom2):
    """Return 'alternate' or 'partial' if the atoms cannot both be present.

    Atoms of different alternate locations are never present at the
    same time.  The same holds for two partially occupied atoms whose
    occupancies add up to less than 1 (the rule of WHAT IF).  Returns
    an empty string for an ordinary pair of atoms.
    """
    if atom1['altloc'] and atom2['altloc'] \
            and atom1['altloc'] != atom2['altloc']:
        return "alternate"
    if atom1['occupancy'] > 0.0 and atom2['occupancy'] > 0.0 \
            and atom1['occupancy'] + atom2['occupancy'] < 0.995:
        return "partial"
    return ""


def metal_water_limit(metal):
    """Shortest acceptable distance between this metal ion and a water."""
    target = METAL_WATER_TARGETS.get(metal['symbol'],
                                     METAL_WATER_DEFAULT_TARGET)
    return target - METAL_WATER_TOLERANCE


def recorded_links(lines, atoms):
    """Pairs of atom indices bonded according to CONECT and LINK records."""
    by_serial = {str(atom['serial']): index
                 for index, atom in enumerate(atoms)}
    by_name = {}
    for index, atom in enumerate(atoms):
        by_name.setdefault((atom['chain'], atom['residue'][1], atom['name']),
                           []).append(index)
    links = set()
    for line in lines:
        if line.startswith("CONECT"):
            serials = [line[i:i + 5].strip()
                       for i in range(6, len(line.rstrip()), 5)]
            first = by_serial.get(serials[0]) if serials else None
            for serial in serials[1:]:
                second = by_serial.get(serial)
                if first is not None and second is not None:
                    links.add(frozenset((first, second)))
        elif line.startswith("LINK  ") and len(line) >= 57:
            firsts = by_name.get((line[21], line[22:27], line[12:16].strip()),
                                 ())
            seconds = by_name.get((line[51], line[52:57],
                                   line[42:46].strip()), ())
            for first in firsts:
                for second in seconds:
                    links.add(frozenset((first, second)))
    return links


def identify_short_contacts(lines, atoms, strict_water=False):
    """Find the short contacts between the atoms of the structure.

    Returns (contacts, excluded).  `contacts` lists (atom1, atom2,
    distance, kind) tuples in file order; `kind` is

        "overlap"  the atoms lie almost on top of each other,
        "close"    non-bonded atoms closer than the wwPDB limits,
        "metal"    a water too close to a metal ion,
        "inspect"  a water inside the stricter, optional water limits
                   (only with `strict_water`; reported, not treated).

    `excluded` counts the short distances between atoms that are never
    present at the same time ('alternate' and 'partial', see
    never_together).

    Overlaps are looked for between all atoms.  The other kinds concern
    atoms of different residues that are not bonded to each other:
    peptide, nucleotide and disulfide links, the bonds of CONECT and
    LINK records and the atoms next to such a bond are left out, as are
    the coordination of metal ions and hydrogen bonds (a hydrogen on N
    or O that points at an N or O atom is short in a strong hydrogen
    bond, down to about 1.5 angstroms).  A uniform cell grid limits the
    search to nearby pairs of atoms.
    """
    cell = CONTACT_SEARCH_DISTANCE
    limit2 = cell * cell
    grid = defaultdict(list)
    for index, atom in enumerate(atoms):
        grid[(int(atom['x'] // cell), int(atom['y'] // cell),
              int(atom['z'] // cell))].append(index)

    pairs = []
    for (cx, cy, cz), members in grid.items():
        neighbours = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neighbours.extend(grid.get((cx + dx, cy + dy, cz + dz),
                                               ()))
        for i in members:
            a1 = atoms[i]
            x, y, z = a1['x'], a1['y'], a1['z']
            for j in neighbours:
                if j <= i:
                    continue
                a2 = atoms[j]
                dist2 = (x - a2['x']) ** 2 + (y - a2['y']) ** 2 \
                    + (z - a2['z']) ** 2
                if dist2 < limit2:
                    pairs.append((i, j, math.sqrt(dist2)))
    pairs.sort()

    # Bonds between residues, and the bonded neighbours of every atom
    # inside its own residue.
    links = recorded_links(lines, atoms)
    bonded = defaultdict(set)
    parent = {}                 # hydrogen -> (distance, atom that carries it)
    for i, j, dist in pairs:
        a1, a2 = atoms[i], atoms[j]
        if a1['residue'] == a2['residue']:
            if dist < BONDED_DISTANCE:
                bonded[i].add(j)
                bonded[j].add(i)
                for hydrogen, heavy in ((i, j), (j, i)):
                    if atoms[hydrogen]['element'] == 'H' \
                            and atoms[heavy]['element'] != 'H' \
                            and dist < parent.get(hydrogen, (9.0,))[0]:
                        parent[hydrogen] = (dist, heavy)
            continue
        names = {a1['name'], a2['name']}
        if (names == {'C', 'N'} and dist < PEPTIDE_MAX_DISTANCE) \
                or (names == {"O3'", 'P'}
                    and dist < NUCLEOTIDE_LINK_DISTANCE) \
                or (a1['symbol'] == a2['symbol'] == 'S'
                    and dist < DISULFIDE_MAX_DISTANCE):
            links.add(frozenset((i, j)))
    linked = defaultdict(set)
    for link in links:
        if len(link) == 2:
            i, j = tuple(link)
            linked[i].add(j)
            linked[j].add(i)

    def bonded_or_next_to_bond(i, j):
        """True for a bond between residues and for the atoms around it."""
        return (j in linked[i]
                or any(k in bonded[i] or k in linked[i] for k in linked[j])
                or any(k in bonded[j] or k in linked[j] for k in linked[i]))

    def hydrogen_bond(i, j):
        """True for a hydrogen on N or O that points at an N or O atom."""
        for hydrogen, acceptor in ((i, j), (j, i)):
            if hydrogen in parent \
                    and atoms[parent[hydrogen][1]]['symbol'] in ('N', 'O') \
                    and atoms[acceptor]['symbol'] in ('N', 'O'):
                return True
        return False

    contacts = []
    excluded = {"alternate": 0, "partial": 0}
    for i, j, dist in pairs:
        a1, a2 = atoms[i], atoms[j]
        hydrogens = (a1['element'] == 'H') + (a2['element'] == 'H')
        label1 = 'H' if a1['element'] == 'H' else 'X'
        label2 = 'H' if a2['element'] == 'H' else 'X'
        kind = ""
        if dist < OVERLAP_THRESHOLDS[(label1, label2)]:
            kind = "overlap"
        elif a1['residue'] == a2['residue'] or bonded_or_next_to_bond(i, j):
            continue
        elif a1['metal'] or a2['metal']:
            metal, other = (a1, a2) if a1['metal'] else (a2, a1)
            if other['water'] and not other['metal'] and not hydrogens \
                    and dist < metal_water_limit(metal):
                kind = "metal"
        elif hydrogens:
            if dist < CLOSE_CONTACT_HYDROGEN and not hydrogen_bond(i, j):
                kind = "close"
        elif dist < CLOSE_CONTACT_HEAVY:
            kind = "close"
        elif strict_water and (a1['water'] or a2['water']):
            other = a2 if a1['water'] else a1
            if other['symbol'] in ('N', 'O'):
                if dist < WATER_POLAR_INSPECT:
                    kind = "inspect"
            elif other['symbol'] == 'C' and dist < WATER_CARBON_REMOVE:
                kind = "close"
            elif dist < WATER_NONPOLAR_INSPECT:
                kind = "inspect"
        if not kind:
            continue
        reason = never_together(a1, a2)
        if reason:
            excluded[reason] += 1
        else:
            contacts.append((a1, a2, dist, kind))
    return contacts, excluded


def possible_metal_ions(contacts):
    """Waters that are probably metal ions (see ION_NEIGHBOURS).

    Such a "water" has two or more oxygen atoms at the distance of a
    metal-oxygen bond and no other contact.  Returns the residue keys.
    """
    neighbours = defaultdict(list)
    for a1, a2, dist, kind in contacts:
        if kind == "inspect" or a1['residue'] == a2['residue']:
            continue
        for water, other in ((a1, a2), (a2, a1)):
            if water['water']:
                neighbours[water['residue']].append(
                    kind == "close" and water['symbol'] == 'O'
                    and other['symbol'] == 'O'
                    and dist >= ION_CONTACT_MINIMUM)
    return {key for key, flags in neighbours.items()
            if len(flags) >= ION_NEIGHBOURS and all(flags)}


def crystal_symmetry(lines):
    """Read the unit cell and the symmetry operators of a crystal structure.

    Returns (operators, cell_vectors, to_fractional), or None if the
    file has no usable CRYST1 record or no symmetry operators
    (REMARK 290 SMTRY records).  An operator is (rotation rows,
    translation) in Cartesian coordinates; `cell_vectors` are the three
    cell edges, and `to_fractional` converts Cartesian to fractional
    coordinates (standard PDB orientation of the cell).
    """
    cell = None
    rows = {}
    for line in lines:
        if line.startswith("CRYST1"):
            try:
                cell = [float(line[6:15]), float(line[15:24]),
                        float(line[24:33]), float(line[33:40]),
                        float(line[40:47]), float(line[47:54])]
            except ValueError:
                return None
        elif line.startswith("REMARK 290   SMTRY"):
            fields = line.split()
            try:
                rows[(int(fields[3]), int(fields[2][5:]))] = \
                    [float(value) for value in fields[4:8]]
            except (ValueError, IndexError):
                return None
        elif is_atom_record(line):
            break
    if cell is None or not rows or min(cell[:3]) <= 1.0:
        return None
    operators = []
    for number in sorted({key[0] for key in rows}):
        try:
            matrix = [rows[(number, row)] for row in (1, 2, 3)]
        except KeyError:
            return None
        if any(len(row) != 4 for row in matrix):
            return None
        operators.append(([row[:3] for row in matrix],
                          [row[3] for row in matrix]))

    a, b, c = cell[:3]
    cos_a, cos_b, cos_g = (math.cos(math.radians(angle))
                           for angle in cell[3:])
    sin_g = math.sin(math.radians(cell[5]))
    if abs(sin_g) < 1e-6:
        return None
    cy = c * (cos_a - cos_b * cos_g) / sin_g
    cz2 = c * c - (c * cos_b) ** 2 - cy * cy
    if cz2 <= 0.0:
        return None
    cz = math.sqrt(cz2)
    cell_vectors = [(a, 0.0, 0.0), (b * cos_g, b * sin_g, 0.0),
                    (c * cos_b, cy, cz)]

    def to_fractional(x, y, z):
        w = z / cz
        v = (y - w * cy) / (b * sin_g)
        u = (x - v * b * cos_g - w * c * cos_b) / a
        return u, v, w

    return operators, cell_vectors, to_fractional


def identify_symmetry_contacts(lines, atoms):
    """Close contacts between the structure and its symmetry copies.

    Returns a list of (atom, atom of the copy, distance, "symmetry")
    tuples, or None if the file has no crystal symmetry to apply.  The
    wwPDB limits are used (CLOSE_CONTACT_HEAVY, CLOSE_CONTACT_HYDROGEN);
    metal ions, atoms on special positions and atoms that are never
    present at the same time are left out.
    """
    symmetry = crystal_symmetry(lines)
    if symmetry is None or not atoms:
        return None
    operators, cell_vectors, to_fractional = symmetry
    limit = CLOSE_CONTACT_HEAVY
    grid = defaultdict(list)
    for index, atom in enumerate(atoms):
        grid[(int(atom['x'] // limit), int(atom['y'] // limit),
              int(atom['z'] // limit))].append(index)
    low = [min(atom[axis] for atom in atoms) - limit for axis in 'xyz']
    high = [max(atom[axis] for atom in atoms) + limit for axis in 'xyz']
    corners = [(x, y, z) for x in (low[0], high[0])
               for y in (low[1], high[1]) for z in (low[2], high[2])]
    own = [to_fractional(*corner) for corner in corners]
    own_low = [min(point[k] for point in own) for k in range(3)]
    own_high = [max(point[k] for point in own) for k in range(3)]

    found = {}
    for number, (rotation, translation) in enumerate(operators):
        copy = [tuple(rotation[k][0] * atom['x'] + rotation[k][1] * atom['y']
                      + rotation[k][2] * atom['z'] + translation[k]
                      for k in range(3)) for atom in atoms]
        fractional = [to_fractional(*point) for point in copy]
        shifts = []
        for k in range(3):
            copy_low = min(point[k] for point in fractional)
            copy_high = max(point[k] for point in fractional)
            shifts.append(range(math.ceil(own_low[k] - copy_high),
                                math.floor(own_high[k] - copy_low) + 1))
        identity = all(abs(rotation[r][c] - (r == c)) < 1e-6
                       for r in range(3) for c in range(3)) \
            and all(abs(value) < 1e-6 for value in translation)
        for na in shifts[0]:
            for nb in shifts[1]:
                for nc in shifts[2]:
                    if identity and na == nb == nc == 0:
                        continue
                    move = [na * cell_vectors[0][k] + nb * cell_vectors[1][k]
                            + nc * cell_vectors[2][k] for k in range(3)]
                    for j, point in enumerate(copy):
                        x = point[0] + move[0]
                        y = point[1] + move[1]
                        z = point[2] + move[2]
                        if not (low[0] < x < high[0] and low[1] < y < high[1]
                                and low[2] < z < high[2]):
                            continue
                        a2 = atoms[j]
                        gx, gy, gz = (int(x // limit), int(y // limit),
                                      int(z // limit))
                        for dx in (-1, 0, 1):
                            for dy in (-1, 0, 1):
                                for dz in (-1, 0, 1):
                                    for i in grid.get((gx + dx, gy + dy,
                                                       gz + dz), ()):
                                        a1 = atoms[i]
                                        dist = math.sqrt(
                                            (a1['x'] - x) ** 2
                                            + (a1['y'] - y) ** 2
                                            + (a1['z'] - z) ** 2)
                                        if a1['element'] == 'H' \
                                                or a2['element'] == 'H':
                                            if dist >= CLOSE_CONTACT_HYDROGEN:
                                                continue
                                        elif dist >= limit:
                                            continue
                                        if a1['metal'] or a2['metal'] \
                                                or never_together(a1, a2) \
                                                or (i == j and dist <
                                                    SPECIAL_POSITION_DISTANCE):
                                            continue
                                        key = (min(i, j), max(i, j),
                                               round(dist, 2))
                                        found.setdefault(key, (a1, a2, dist,
                                                               "symmetry"))
    return [found[key] for key in sorted(found)]


def remove_conect_references(lines, removed_serials):
    """Drop the references of CONECT records to removed atoms.

    `removed_serials` holds the serial numbers (as text) of the removed
    atoms.  A CONECT record of a removed atom, or one that is left
    without partners, is removed altogether.
    """
    cleaned = []
    for line in lines:
        if line.startswith("CONECT"):
            serials = [line[i:i + 5].strip()
                       for i in range(6, len(line.rstrip()), 5)]
            serials = [serial for serial in serials if serial]
            if not serials or serials[0] in removed_serials:
                continue
            partners = [serial for serial in serials[1:]
                        if serial not in removed_serials]
            if not partners:
                continue
            if len(partners) != len(serials) - 1:
                line = "CONECT" + "".join(f"{serial:>5}" for serial
                                          in [serials[0]] + partners)
        cleaned.append(line)
    return cleaned


def waters_to_remove(water_water, water_other):
    """Choose the water molecules whose removal clears the contacts.

    Every water in contact with a non-water atom is removed.  Of two
    waters in contact with each other only one is removed: repeatedly,
    the water with the most remaining water contacts goes, and among
    equals the one with the lower occupancy, then the higher
    temperature factor, then the later position in the file.
    Returns the residue keys in the order of removal.
    """
    removed = []
    for contact in water_other:
        water = contact[0] if contact[0]['water'] else contact[1]
        if water['residue'] not in removed:
            removed.append(water['residue'])

    info = {}                    # residue key -> a representative atom
    pairs = set()
    for contact in water_water:
        a1, a2 = contact[0], contact[1]
        if a1['residue'] in removed or a2['residue'] in removed:
            continue
        info.setdefault(a1['residue'], a1)
        info.setdefault(a2['residue'], a2)
        pairs.add(frozenset((a1['residue'], a2['residue'])))
    while pairs:
        count = defaultdict(int)
        for pair in pairs:
            for key in pair:
                count[key] += 1
        worst = max(count, key=lambda key: (count[key],
                                            -info[key]['occupancy'],
                                            info[key]['bfactor'],
                                            info[key]['serial']))
        removed.append(worst)
        pairs = {pair for pair in pairs if worst not in pair}
    return removed


def group_short_contacts(contacts):
    """Sort the contacts into the groups of the shortcon report.

    Returns a dictionary with the lists "water-water", "water-other",
    "other", "ions" (contacts of waters that are probably metal ions)
    and "inspect" (inside the stricter water limits only).  A contact
    inside one residue, for example within a distorted water molecule,
    cannot be solved by removing a water in favour of another atom, so
    it belongs to "other".
    """
    ions = possible_metal_ions(contacts)
    groups = {"water-water": [], "water-other": [], "other": [],
              "ions": [], "inspect": []}
    for contact in contacts:
        first, second, _, kind = contact
        if kind == "inspect":
            groups["inspect"].append(contact)
        elif first['residue'] == second['residue']:
            groups["other"].append(contact)
        elif first['residue'] in ions or second['residue'] in ions:
            groups["ions"].append(contact)
        elif first['water'] and second['water']:
            groups["water-water"].append(contact)
        elif first['water'] or second['water']:
            groups["water-other"].append(contact)
        else:
            groups["other"].append(contact)
    return groups


def cmd_shortcon(pdb_file, text):
    """Show the short contacts of the structure and treat them.

    Water molecules in short contact with each other or with other
    atoms can be removed; other contacts are reported with advice.
    Returns the name of the file written, or None.
    """
    lines = text.split("\n")
    several_models = sum(1 for line in lines
                         if line.startswith("MODEL")) > 1

    # Most short contacts of a crystal structure lie between alternate
    # locations, so these are better resolved first.
    alt_residues, alt_atoms = parse_alternate_locations(lines)
    if alt_atoms:
        print(f"\nWarning: the structure still has alternate locations "
              f"({len(alt_atoms)} atoms in {len(alt_residues)} residues).\n"
              "Most short contacts arise from alternate locations, so it "
              "is better to resolve\nthem first with the 'occ' command and "
              "to look for short contacts afterwards.")
        if ask("Continue with the short contacts anyway? (n) "
               ).lower() != 'y':
            print("No short contacts were examined; use the 'occ' command "
                  "first.")
            return None
    metal_example = METAL_WATER_TARGETS['MG'] - METAL_WATER_TOLERANCE
    criteria = [
        "Criteria (distances in Å; H = hydrogen atom, X = any other atom):",
        "  Overlapping atoms  H-H < "
        f"{OVERLAP_THRESHOLDS[('H', 'H')]:.2f},  X-H < "
        f"{OVERLAP_THRESHOLDS[('X', 'H')]:.2f},  X-X < "
        f"{OVERLAP_THRESHOLDS[('X', 'X')]:.2f}",
        "                     Closer than a chemical bond; any two atoms.",
        f"  Close contacts     X-X < {CLOSE_CONTACT_HEAVY:.2f},  "
        f"X-H and H-H < {CLOSE_CONTACT_HYDROGEN:.2f}",
        "                     The wwPDB limits; non-bonded atoms of different "
        "residues.",
        "                     Hydrogen bonds (N-H or O-H to N or O) are not "
        "counted.",
        "  Metal - water      A water closer to a metal ion than the usual "
        "distance",
        f"                     minus {METAL_WATER_TOLERANCE:.2f} (for "
        f"example {metal_example:.2f} for Mg). Other contacts of",
        "                     metal ions are coordination bonds and are "
        "not counted.",
    ]
    strict_criteria = [
        "  Stricter limits    Water - carbon < "
        f"{WATER_CARBON_REMOVE:.2f}: counted as a close contact.",
        "  for waters         Water - N, O or water < "
        f"{WATER_POLAR_INSPECT:.2f} and water - C or S < "
        f"{WATER_NONPOLAR_INSPECT:.2f}:",
        "                     listed for inspection only.",
    ]
    print("\nShort contacts are atoms that are too close to each other.")
    print("\n".join(criteria))
    print("\nStricter limits can be added for water molecules, which is "
          "useful after docking\nor after placing waters. A water closer "
          f"than {WATER_CARBON_REMOVE:.1f} Å to a carbon atom is then "
          "also\nin close contact, and waters closer than "
          f"{WATER_POLAR_INSPECT:.1f} Å to N, O or another water, or\n"
          f"closer than {WATER_NONPOLAR_INSPECT:.1f} Å to C or S, are "
          "listed for inspection.")
    strict = ask("Apply the stricter limits for water molecules? (n) "
                 ).lower() == 'y'

    atoms = parse_pdb_atoms(lines)
    contacts, excluded = identify_short_contacts(lines, atoms, strict)
    groups = group_short_contacts(contacts)
    symmetry = identify_symmetry_contacts(lines, atoms)
    sections = [
        ("Water - water", groups["water-water"]),
        ("Water - other atoms", groups["water-other"]),
        ("Other contacts", groups["other"]),
    ]
    extras = [
        ("Possible metal ions modelled as water", groups["ions"]),
        ("Water contacts to inspect (stricter limits)", groups["inspect"]),
        ("Contacts with symmetry copies of the structure", symmetry or []),
    ]

    def described(atom):
        return (f"{atom['serial']:>6} {atom['name']:<4} "
                f"{atom['resname']:<3} {atom['chain']} {atom['resid']:>5}")

    header = f"{'Atom 1':<24}  {'Atom 2':<24}  Distance (Å)  Kind"
    report = [f"Short contacts in '{pdb_file}'"] + criteria \
        + (strict_criteria if strict else [])
    print(f"\n{report[0]}:")
    if several_models:
        print("    (The file contains several models; only the first one "
              "is examined.)")
    print("    " + " | ".join(f"{title}: {len(members) or 'none'}"
                              for title, members in sections))
    for title, members in sections + extras:
        if not members and (title, members) in extras:
            continue
        report += ["", f"{title}: {len(members)}"]
        if not members:
            continue
        heading = header.replace(f"{'Atom 2':<24}",
                                 f"{'Symmetry copy of':<24}") \
            if members is symmetry else header
        report.append(heading)
        rows = [f"{described(a1)}  {described(a2)}  {dist:8.3f}      {kind}"
                for a1, a2, dist, kind in members]
        report += rows
        print(f"\n{title}: {len(members)}\n{heading}")
        for row in rows[:MAX_CONTACTS_SHOWN]:
            print(row)
        if len(rows) > MAX_CONTACTS_SHOWN:
            print(f"... and {len(rows) - MAX_CONTACTS_SHOWN} more (all of "
                  "them are in the report file)")

    notes = []
    if groups["ions"]:
        ions = sorted(possible_metal_ions(contacts), key=lambda key: key[:2])
        names = ", ".join(f"{key[2].strip()} {key[0]} {key[1].strip()}"
                          for key in ions[:MAX_LISTED])
        if len(ions) > MAX_LISTED:
            names += ", ..."
        notes.append(
            f"Possible metal ions: {names}.\nEach of these \"waters\" "
            "has two or more oxygen atoms at the distance of a\n"
            "metal-oxygen bond and is probably a metal ion (for example "
            "Mg, Na or Zn). They\nare not removed; compare them with the "
            "crystallographic article.")
    if groups["inspect"]:
        notes.append(
            "The contacts to inspect are short for a hydrogen bond or a "
            "non-polar contact,\nbut longer than the wwPDB limits. "
            "Nothing is removed for them.")
    if symmetry:
        notes.append(
            "The contacts with symmetry copies involve the neighbouring "
            "molecules of the\ncrystal, which are absent from a model of "
            "the structure on its own. Nothing is\nremoved for them.")
    elif symmetry is None and not several_models:
        notes.append(
            "Contacts with symmetry copies were not examined, because the "
            "file has no unit\ncell (CRYST1) or no symmetry operators "
            "(REMARK 290); the original PDB file of a\ncrystal structure "
            "has both.")
    if excluded["alternate"]:
        notes.append(
            "Short distances between atoms of different alternate "
            f"locations: {excluded['alternate']}. These are\nnot contacts; "
            "use the 'occ' command to keep one conformation.")
    if excluded["partial"]:
        notes.append(
            "Short distances between partially occupied atoms "
            "(occupancies adding up to less\nthan 1): "
            f"{excluded['partial']}. These are not contacts, because such "
            "atoms are not present at the\nsame time.")
    for note in notes:
        print(f"\n{note}")
        report += ["", note.replace("\n", " ")]

    treatable = sum(len(members) for _, members in sections)
    if not (treatable or any(members for _, members in extras)):
        print("\nNo short contacts were found.")
        return None

    logfile = ask(f"\nEnter the name of the report file (default: "
                  f"{SHORT_CONTACT_REPORT}, 0 = do not save): ",
                  SHORT_CONTACT_REPORT)
    if logfile != '0':
        try:
            with open(logfile, 'w') as out:
                out.write("\n".join(report) + "\n")
            print(f"The short-contact report has been written to "
                  f"'{logfile}'.")
        except OSError as error:
            print(f"Error: cannot write '{logfile}' ({error}).")

    # Contacts that the removal of a water cannot solve.
    if groups["other"]:
        print(f"\nOther contacts: {len(groups['other'])}. These cannot be "
              "solved by removing a water molecule.\nInspect them: "
              "overlapping atoms of the protein or of a ligand usually "
              "need a\ncorrected model or an energy minimisation. A "
              "covalent bond between two residues\nthat is not given in "
              "a LINK or CONECT record (for example a glycosidic bond) "
              "is\nalso listed here and needs no treatment.")

    water_water, water_other = groups["water-water"], groups["water-other"]
    if not (water_water or water_other):
        return None
    if several_models:
        print("\nThe file contains several models; waters can be removed "
              "only in a single-model\nstructure.")
        return None
    proposed = waters_to_remove(water_water, water_other)
    involved = {atom['residue'] for contact in water_water + water_other
                for atom in contact[:2] if atom['water']}
    order = {atom['residue']: index for index, atom in enumerate(atoms)}
    proposed.sort(key=order.get)

    def water_text(key):
        return f"{key[2].strip()} {key[0]} {key[1].strip()}"

    print(f"\nWater molecules in short contact: {len(involved)}. "
          f"Removing {len(proposed)} of them clears these contacts\n(of "
          "two waters in contact with each other, only one is removed):")
    print_limited([water_text(key) for key in proposed])
    print("\nThe waters are shown one by one with their short contacts. "
          "For each, answer y to\nremove it, n to keep it, or a to remove "
          "it and all the waters that follow.")

    # Ask for every water.  If a water in contact with another water is
    # kept, the other water of the pair is offered instead.
    removed = []
    queue = list(proposed)
    asked = set()
    remove_all = False
    while queue:
        key = queue.pop(0)
        if key in asked:
            continue
        asked.add(key)
        mine = [contact for contact in water_water + water_other
                if key in (contact[0]['residue'], contact[1]['residue'])]
        if key not in proposed and all(
                contact[0]['residue'] in removed
                or contact[1]['residue'] in removed for contact in mine):
            continue             # its contacts have been cleared already
        if remove_all:
            removed.append(key)
            continue
        water = next(atom for contact in mine for atom in contact[:2]
                     if atom['residue'] == key)
        print(f"\n{water_text(key)} (occupancy {water['occupancy']:.2f}, "
              f"temperature factor {water['bfactor']:.2f})"
              + ("" if key in proposed else
                 "\n    (the other water of a contact that you kept)"))
        for a1, a2, dist, kind in mine:
            own, other = (a1, a2) if a1['residue'] == key else (a2, a1)
            print(f"    {own['name']:<4} - {described(other)}  "
                  f"{dist:6.3f} Å  {kind}")
        while True:
            answer = ask(f"Remove {water_text(key)}? [y = yes, n = no, "
                         "a = yes to all that follow] (y) ", "y").lower()
            if answer in ('y', 'n', 'a'):
                break
            print("Please answer y, n or a.")
        if answer == 'n':
            for contact in mine:
                for atom in contact[:2]:
                    if atom['water'] and atom['residue'] != key \
                            and atom['residue'] not in asked \
                            and atom['residue'] not in queue:
                        queue.append(atom['residue'])
            continue
        removed.append(key)
        remove_all = answer == 'a'
    if not removed:
        print("\nNo water molecules were removed.")
        return None
    print(f"\nWater molecules to be removed: {len(removed)}")
    print_limited([water_text(key) for key in sorted(removed,
                                                     key=order.get)])

    removed_keys = set(removed)
    removed_serials = set()
    kept = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM", "ANISOU")) \
                and len(line) >= 27 \
                and (line[21], line[22:27], line[17:20]) in removed_keys:
            if is_atom_record(line):
                removed_serials.add(line[6:11].strip())
            continue
        kept.append(line)
    kept = remove_conect_references(kept, removed_serials)

    out_pdb = ask_output_name(pdb_file, "NoShortContacts")
    try:
        with open(out_pdb, "w") as handle:
            handle.write("\n".join(kept))
    except OSError as error:
        print(f"Error: cannot write the output file ({error}).")
        return None
    left = group_short_contacts(
        identify_short_contacts(kept, parse_pdb_atoms(kept), strict)[0])
    left = sum(len(left[name]) for name in ("water-water", "water-other",
                                            "other"))
    print(f"Removed {counted(len(removed), 'water molecules')} "
          f"({counted(len(removed_serials), 'atoms')}). Short contacts "
          "left: "
          f"{left or 'none'}.")
    print(f"The structure has been written to '{out_pdb}'.")
    return out_pdb


# ----------------------------------------------------------------------
# occ: alternate atom locations
# ----------------------------------------------------------------------

def parse_alternate_locations(pdb_lines):
    """Collect atoms that carry an alternate-location indicator.

    Returns (residues, alt_atoms).  `residues` maps a residue position
    (chain, residue number with insertion code) to the list of its
    atoms with alternate locations; the residue name is not part of the
    key, because the conformations of one position can be different
    residues.  `alt_atoms` lists all such atoms in file order.
    """
    alt_atoms = []
    residues = {}
    model = 0
    for index, line in enumerate(pdb_lines):
        if line.startswith("ENDMDL"):
            model += 1
        if not (is_atom_record(line) and len(line) > 26
                and line[16].strip()):
            continue
        try:
            occ = float(line[54:60])
        except ValueError:
            occ = 0.0
        try:
            bfactor = float(line[60:66])
        except ValueError:
            bfactor = 0.0
        atom = {
            "altloc": line[16],
            "occ": occ,
            "atomname": line[12:16].strip(),
            "serial": line[6:11].strip(),
            "bfactor": bfactor,
            "resname": line[17:20].strip(),
            "chain": line[21],
            "resnum": line[22:27].strip(),
            "index": index,
            "model": model,
        }
        alt_atoms.append(atom)
        residues.setdefault((line[21], line[22:27]), []).append(atom)
    return residues, alt_atoms


def altloc_residue_label(atoms):
    """Text such as 'ILE A 84' (or 'GLY/SER A 10') for a position."""
    names = []
    for atom in atoms:
        if atom["resname"] not in names:
            names.append(atom["resname"])
    return f"{'/'.join(names)} {atoms[0]['chain']} {atoms[0]['resnum']}"


def display_altloc_info(residues, alt_atoms):
    print("Residues with alternate locations (average occupancy of "
          "these atoms):")
    for atoms in residues.values():
        avg_occ = sum(a["occ"] for a in atoms) / len(atoms)
        print(f"{altloc_residue_label(atoms):<14}: {avg_occ:.2f}")

    print("\nAtoms with alternate locations:")
    for atom in alt_atoms:
        print(f"{atom['resname']:<4} {atom['chain']} {atom['resnum']:>4}: "
              f"{atom['serial']:>6} {atom['atomname']:<4} "
              f"{atom['altloc']:>2}")

    print(f"\n{len(alt_atoms):>5} atoms    with alternate locations")
    print(f"{len(residues):>5} residues with alternate locations")


def resolve_alternate_conformations(residues, pdb_lines):
    """Keep one conformation per residue and blank the altloc column.

    For each residue position the user selects the conformation to
    keep (default: the one with the highest average occupancy).  An
    atom that the selected conformation does not have, but another
    conformation of the same residue name has, is taken from that one,
    so that conformations which share atoms stay complete.  The other
    atoms are removed together with their ANISOU records, and CONECT
    records no longer refer to them.
    """
    kept = set()                 # indices of the altloc lines to keep
    for key, atoms in residues.items():
        conformations = {}
        for atom in atoms:
            conformations.setdefault(atom["altloc"], []).append(atom)
        avg_occ = {alt: sum(a["occ"] for a in members) / len(members)
                   for alt, members in conformations.items()}

        print(f"\nResidue: {altloc_residue_label(atoms)}")
        for alt, members in conformations.items():
            for atom in members:
                print(f"{atom['serial']:>6} {atom['atomname']:<4} {alt:>2} "
                      f"{atom['occ']:6.2f} {atom['bfactor']:6.2f}")

        # Highest occupancy first; equal occupancies keep the file order.
        ranked = sorted(avg_occ, key=avg_occ.get, reverse=True)
        if len(ranked) == 1:
            print(f"Only conformation {ranked[0]} is present; it will be "
                  "kept.")
            kept.update(atom["index"] for atom in atoms)
            continue
        print()
        for number, alt in enumerate(ranked, 1):
            names = {atom["resname"] for atom in conformations[alt]}
            print(f"Conformation {number} ({alt}"
                  + (f", {'/'.join(sorted(names))}"
                     if len({a['resname'] for a in atoms}) > 1 else "")
                  + f"), average occ = {avg_occ[alt]:8.2f}")
        while True:
            if len(ranked) == 2:
                choice = ask("Keep conformation 1? (y) ", "y").lower()
                choice = {"y": "1", "n": "2"}.get(choice, choice)
            else:
                choice = ask(f"Conformation to keep [1-{len(ranked)}] "
                             "(1): ", "1")
            if choice.isdigit() and 1 <= int(choice) <= len(ranked):
                break
            print("Please enter the number of a conformation"
                  + (", or y or n." if len(ranked) == 2 else "."))
        chosen = ranked[int(choice) - 1]
        kept.update(atom["index"] for atom in conformations[chosen])

        # Atoms that the chosen conformation shares with another one.
        names = {atom["resname"] for atom in conformations[chosen]}
        present = {(atom["model"], atom["atomname"])
                   for atom in conformations[chosen]}
        shared = {}
        for alt in ranked:
            for atom in conformations[alt]:
                where = (atom["model"], atom["atomname"])
                if alt != chosen and atom["resname"] in names \
                        and where not in present and where not in shared:
                    shared[where] = atom
        if shared:
            kept.update(atom["index"] for atom in shared.values())
            print("Atoms taken from "
                  + ", ".join(
                      f"conformation {alt}: "
                      + " ".join(dict.fromkeys(
                          atom["atomname"] for atom in shared.values()
                          if atom["altloc"] == alt))
                      for alt in dict.fromkeys(
                          atom["altloc"] for atom in shared.values()))
                  + f" (not present in conformation {chosen}).")

    cleaned_lines = []
    removed_serials = set()
    kept_serials = set()
    removed_last = False         # was the latest atom record removed?
    for index, line in enumerate(pdb_lines):
        if is_atom_record(line):
            removed_last = False
            if len(line) > 26 and line[16].strip():
                if index not in kept:
                    removed_serials.add(line[6:11].strip())
                    removed_last = True
                    continue
                line = line[:16] + " " + line[17:]
            kept_serials.add(line[6:11].strip())
        elif line.startswith("ANISOU"):
            # An ANISOU record follows the atom it belongs to.
            if removed_last:
                continue
            if len(line) > 16 and line[16].strip():
                line = line[:16] + " " + line[17:]
        cleaned_lines.append(line)

    # CONECT records must not refer to removed atoms.
    return remove_conect_references(cleaned_lines,
                                    removed_serials - kept_serials)


def cmd_occ(pdb_file, text):
    """Identify and optionally resolve alternate atom locations.

    Returns the name of the file written, or None.
    """
    pdb_lines = text.splitlines()
    residues, alt_atoms = parse_alternate_locations(pdb_lines)

    if not residues:
        print("No alternate locations found.")
        return None

    display_altloc_info(residues, alt_atoms)
    remove = ask("Keep one conformation of each residue and remove the "
                 "others? (n) ").lower()
    if remove != 'y':
        return None

    cleaned_lines = resolve_alternate_conformations(residues, pdb_lines)
    output_file = ask_output_name(pdb_file, "occ")
    with open(output_file, 'w') as handle:
        for line in cleaned_lines:
            handle.write(f"{line}\n")
    removed = sum(1 for line in pdb_lines if is_atom_record(line)) \
        - sum(1 for line in cleaned_lines if is_atom_record(line))
    print(f"Removed {removed} atoms of the other conformations.")
    print(f"The structure has been written to '{output_file}'.")
    return output_file


# ----------------------------------------------------------------------
# cys: cysteine protonation states
# ----------------------------------------------------------------------

# Residue names of the three states of a cysteine (Amber convention).
CYSTEINE_STATES = {
    'CYS': "protonated (thiol)",
    'CYX': "disulfide-bonded",
    'CYM': "deprotonated (thiolate)",
}
SG_BOND_DISTANCE = 2.0          # angstroms, S to a covalently bound atom
THIOL_HYDROGENS = ('HG', 'HG1')         # the hydrogen on SG
CYS_LABEL = "cys"               # step label of the suggested output name


def residue_text(resname, chain, resid):
    """Text such as 'CYS A 46' for a residue."""
    return " ".join(part for part in (resname, chain.strip(), resid.strip())
                    if part)


def cysteine_bonds(lines):
    """Find what the sulfur atom of every cysteine is bound to.

    Returns (cysteines, present).  `cysteines` maps a residue position
    (chain, residue number with insertion code) to a dictionary with
    the residue name and the list 'bonds'; a bond is a dictionary with

        'kind'      "disulfide", "metal" or "other",
        'partner'   the position of the partner residue,
        'label'     its description, for example 'ZN A 401',
        'distance'  the S-partner distance, or None if the bond is only
                    given in an SSBOND or LINK record,
        'source'    "coordinates", "SSBOND" or "LINK".

    `present` holds the positions of all residues of the file.  The
    coordinates of the first model are used; bonds of the SSBOND and
    LINK records that the coordinates do not show are added.
    """
    atoms = parse_pdb_atoms(lines)
    present = {atom['residue'][:2] for atom in atoms}
    cysteines = {}
    sulfurs = []
    for atom in atoms:
        if atom['resname'].upper() in CYSTEINE_RESIDUES:
            cysteines.setdefault(atom['residue'][:2],
                                 {'resname': atom['resname'].upper(),
                                  'bonds': []})
            if atom['name'] == 'SG':
                sulfurs.append(atom)

    def add(key, bond):
        known = cysteines[key]['bonds']
        for other in known:
            if other['partner'] == bond['partner'] \
                    and other['kind'] == bond['kind']:
                # Several alternate locations: keep the shortest.
                if bond['distance'] is not None \
                        and other['distance'] is not None \
                        and bond['distance'] < other['distance']:
                    other.update(bond)
                return
        known.append(bond)

    for sulfur in sulfurs:
        key = sulfur['residue'][:2]
        here = (sulfur['x'], sulfur['y'], sulfur['z'])
        for atom in atoms:
            if atom['residue'] == sulfur['residue'] \
                    or atom['element'] == 'H' \
                    or abs(atom['x'] - here[0]) > METAL_CONTACT_DISTANCE \
                    or never_together(sulfur, atom):
                continue
            gap = distance(here, (atom['x'], atom['y'], atom['z']))
            if atom['metal']:
                if gap >= METAL_CONTACT_DISTANCE:
                    continue
                kind = "metal"
            elif atom['name'] == 'SG' \
                    and atom['resname'].upper() in CYSTEINE_RESIDUES:
                if gap >= DISULFIDE_MAX_DISTANCE:
                    continue
                kind = "disulfide"
            elif gap < SG_BOND_DISTANCE and not atom['water']:
                kind = "other"
            else:
                continue
            label = residue_text(atom['resname'], atom['chain'],
                                 atom['resid'])
            if kind == "other":
                label = f"{atom['name']} of {label}"
            add(key, {'kind': kind, 'partner': atom['residue'][:2],
                      'label': label, 'distance': gap,
                      'source': "coordinates"})

    # Bonds that are given in the records of the file.
    for line in lines:
        ends = []
        if line.startswith("SSBOND") and len(line) >= 36:
            ends = [((line[15], line[17:22]), line[11:14], "SG"),
                    ((line[29], line[31:36]), line[25:28], "SG")]
            source = "SSBOND"
        elif line.startswith("LINK  ") and len(line) >= 57:
            ends = [((line[21], line[22:27]), line[17:20],
                     line[12:16].strip()),
                    ((line[51], line[52:57]), line[47:50],
                     line[42:46].strip())]
            source = "LINK"
        if not ends:
            continue
        for (key, _, name), (partner, resname, other) in (ends,
                                                           ends[::-1]):
            if key not in cysteines or name != 'SG' or key == partner:
                continue
            is_metal = other.upper() in METAL_ELEMENTS \
                or resname.strip().upper() in METAL_ELEMENTS
            kind = ("disulfide" if source == "SSBOND" or
                    (other == 'SG' and resname.strip().upper()
                     in CYSTEINE_RESIDUES)
                    else "metal" if is_metal else "other")
            label = residue_text(resname.strip(), partner[0], partner[1])
            if kind == "other":
                label = f"{other} of {label}"
            if not any(bond['partner'] == partner
                       for bond in cysteines[key]['bonds']):
                add(key, {'kind': kind, 'partner': partner, 'label': label,
                          'distance': None, 'source': source})
    return cysteines, present


def propose_cysteine_states(cysteines, present, original=None):
    """Decide the protonation state of every cysteine.

    Returns a list of [position, current name, proposed name, reason,
    warnings] in file order.  A disulfide bond gives CYX, a bond to a
    metal ion CYM, and every other cysteine is CYS.  Only bonds whose
    partner is in the opened file count; `original` (the cysteines of
    the original PDB file) reveals bonds to atoms that were removed.
    """
    proposals = []
    for key, cysteine in cysteines.items():
        bonds = [bond for bond in cysteine['bonds']
                 if bond['partner'] in present]
        warnings = []
        chosen = "CYS"
        reason = "free; protonated by default"
        for kind, state, text in (("disulfide", "CYX",
                                   "disulfide bond with"),
                                  ("metal", "CYM", "bound to"),
                                  ("other", "CYS", "S bonded to")):
            found = [bond for bond in bonds if bond['kind'] == kind
                     and bond['distance'] is not None]
            if not found:
                continue
            chosen = state
            reason = text + " " + " and ".join(
                f"{bond['label']} ({bond['distance']:.2f} Å)"
                for bond in found)
            if kind == "other":
                warnings.append(
                    "the sulfur is covalently bound to another group. "
                    "None of the\nthree states describes it; it needs "
                    "its own residue name and parameters.")
            break
        for bond in bonds:
            if bond['distance'] is None:
                warnings.append(
                    f"the {bond['source']} record gives a bond to "
                    f"{bond['label']}, but the atoms are\nnot within "
                    "bonding distance in the coordinates.")
        lost = [bond for bond in cysteine['bonds']
                if bond['partner'] not in present]
        if original and key in original:
            lost += [bond for bond in original[key]['bonds']
                     if bond['partner'] not in present
                     and not any(bond['partner'] == other['partner']
                                 for other in lost)]
        for bond in lost:
            warnings.append(
                f"bound to {bond['label']} according to the "
                + ("original file" if bond['source'] == "coordinates"
                   else f"{bond['source']} record")
                + ", but that\nresidue is not in the opened file. Without "
                "it the bond cannot be counted; decide\nwhether the "
                "residue was removed on purpose, or edit the state.")
        proposals.append([key, cysteine['resname'], chosen, reason,
                          warnings])
    return proposals


def print_cysteine_table(proposals):
    """Print the cysteines with their current and proposed names."""
    print(f"  {'No.':>3}  {'Residue':<12} {'Now':<9} {'Proposed':<9} "
          "Reason")
    for number, (key, current, chosen, reason, _) in enumerate(proposals,
                                                               1):
        print(f"  {number:>3}  {residue_text('CYS', *key):<12} "
              f"{shown_name(current):<9} {shown_name(chosen):<9} {reason}")


def cmd_cys(pdb_file, text):
    """Assign the protonation states of the cysteine residues.

    CYX is a cysteine in a disulfide bond, CYM a deprotonated cysteine
    bound to a metal ion, and CYS a protonated cysteine.  The residues
    are renamed after confirmation.  Returns the name of the file
    written, or None.
    """
    lines = text.split("\n")
    cysteines, present = cysteine_bonds(lines)
    if not cysteines:
        print("The structure has no cysteine residues.")
        return None

    convention = choose_convention()
    title = CONVENTION_TITLES[convention]

    def shown(state):
        return shown_name(state, convention)

    print(f"\nProtonation states of the cysteine residues ({title} "
          "names):")
    print(f"    {shown('CYS'):<9} protonated cysteine (the default)")
    print(f"    {shown('CYX'):<9} cysteine in a disulfide bond (S-S "
          f"distance below {DISULFIDE_MAX_DISTANCE} Å)")
    print(f"    {shown('CYM'):<9} deprotonated cysteine bound to a metal "
          f"ion (S-metal below {METAL_CONTACT_DISTANCE} Å)")

    # Without its header, the file may have lost chains, metal ions and
    # the SSBOND and LINK records that tell what a cysteine was bound to.
    original = None
    if not any(line.startswith(("HEADER", "REMARK", "SSBOND", "LINK  ",
                                "SEQRES")) for line in lines):
        print(f"\n'{pdb_file}' has no header records (for example, because "
              "it has been tidied),\nso its SSBOND and LINK records are "
              "lost. The original PDB file shows whether a\ncysteine was "
              "bound to a chain or a metal ion that is no longer in the "
              "structure.")
        while True:
            name = ask("Enter the name of the original PDB file (press "
                       "Enter to skip): ")
            if not name:
                break
            try:
                with open(name, "r") as handle:
                    original = cysteine_bonds(handle.read().split("\n"))[0]
            except OSError as error:
                print(f"Error: cannot read '{name}' ({error}).")
                continue
            if not any(key in original for key in cysteines):
                print(f"Warning: the cysteines of '{name}' do not have "
                      "the chain identifiers and residue\nnumbers of the "
                      "opened file; it cannot be compared.")
                original = None
            break

    proposals = propose_cysteine_states(cysteines, present, original)
    if sum(1 for line in lines if line.startswith("MODEL")) > 1:
        print("\nThe file contains several models; the states are decided "
              "from the first model and\napplied to all of them.")

    while True:
        print(f"\nCysteine residues in '{pdb_file}': {len(proposals)}")
        print_cysteine_table(proposals)
        counts = ", ".join(
            f"{shown(state)}: "
            f"{sum(1 for item in proposals if item[2] == state)}"
            for state in CYSTEINE_STATES)
        print(f"  {counts}")
        for key, _, _, _, warnings in proposals:
            for warning in warnings:
                print(f"\nNote: {residue_text('CYS', *key)} - {warning}")
        answer = ask("\nAccept these protonation states? [y = yes, e = "
                     "edit, n = cancel] (y) ", "y").lower()
        if answer in ('y', 'n'):
            break
        if answer != 'e':
            print("Please answer y, e or n.")
            continue
        print("\nThe cysteine residues are shown one by one. Press Enter "
              f"to keep the proposed\nstate, or enter s for {shown('CYS')}, "
              f"x for {shown('CYX')} or m for {shown('CYM')}.")
        letters = {'s': 'CYS', 'x': 'CYX', 'm': 'CYM'}
        for number, item in enumerate(proposals, 1):
            print(f"\n{number}/{len(proposals)}  "
                  f"{residue_text('CYS', *item[0])}: {item[3]}")
            while True:
                choice = ask(f"    Proposed: {shown(item[2])}. Do you "
                             f"agree? [Enter = yes, s = {shown('CYS')}, "
                             f"x = {shown('CYX')}, m = {shown('CYM')}] "
                             ).lower()
                if not choice or choice in ('y', 'yes') \
                        or choice in letters:
                    break
                print("    Please press Enter, or enter s, x or m.")
            if choice in letters and letters[choice] != item[2]:
                item[2] = letters[choice]
                item[3] = "chosen by the user"
    if answer == 'n':
        print("The cysteine residues have not been changed.")
        return None

    # Rename the residues.  A cysteine without a thiol hydrogen (in a
    # disulfide bond or deprotonated) loses the hydrogen on SG, if the
    # structure has hydrogens.
    states = {key: chosen for key, _, chosen, _, _ in proposals}
    STEP_INFO['cys'] = dict(states)
    renamed = set()
    removed_serials = set()
    new_lines = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM", "ANISOU", "TER")) \
                and len(line) >= 27 \
                and line[17:20].upper() in CYSTEINE_RESIDUES \
                and (line[21], line[22:27]) in states:
            state = states[(line[21], line[22:27])]
            if state != 'CYS' and not line.startswith("TER") \
                    and line[12:16].strip() in THIOL_HYDROGENS:
                if is_atom_record(line):
                    removed_serials.add(line[6:11].strip())
                continue
            name = written_name(state, convention)
            if line[17:21].strip() != name:
                renamed.add((line[21], line[22:27]))
                line = with_residue_name(line, name)
        new_lines.append(line)
    # The disulfide bonds, as pairs of residues.
    pairs = []
    for key, cysteine in cysteines.items():
        for bond in cysteine['bonds']:
            if bond['kind'] == "disulfide" and states.get(key) == 'CYX' \
                    and states.get(bond['partner']) == 'CYX' \
                    and (bond['partner'], key) not in pairs:
                pairs.append((key, bond['partner']))
    patch_lines = [f"patch DISU {a[0].strip() or 'SEG'}:{a[1].strip()} "
                   f"{b[0].strip() or 'SEG'}:{b[1].strip()}"
                   for a, b in pairs]
    if convention == 'charmm' and patch_lines:
        print("\nIn CHARMM, a disulfide bond is made with the patch DISU; "
              "the residues keep the name\nCYS. Patches to apply (psfgen "
              "format; replace the chain letter by your segment name):")
        print_limited(patch_lines)
    if not renamed and not removed_serials:
        print("All cysteine residues already have these names; the file "
              "has not been changed.")
        return None
    new_lines = remove_conect_references(new_lines, removed_serials)

    out_pdb = ask_output_name(pdb_file, CYS_LABEL)
    try:
        with open(out_pdb, "w") as handle:
            handle.write("\n".join(new_lines))
    except OSError as error:
        print(f"Error: cannot write the output file ({error}).")
        return None
    print(f"Renamed {counted(len(renamed), 'cysteine residues')}.")
    if removed_serials:
        print("Thiol hydrogen atoms (HG) removed from cysteines in "
              "disulfide bonds and deprotonated\ncysteines: "
              f"{len(removed_serials)}.")
    print(f"The structure has been written to '{out_pdb}'.")
    print(convention_notes(convention))
    return out_pdb


# ----------------------------------------------------------------------
# flip: orientation of the side-chain amide groups of Asn and Gln
# ----------------------------------------------------------------------

# X-ray diffraction does not distinguish the N and O atoms of a
# side-chain amide, and about one amide in five of the PDB is modelled
# the wrong way round (Word et al., J. Mol. Biol. 285 (1999) 1735;
# Weichenberger and Sippl, Structure 14 (2006) 967).  The command
# compares the two orientations of every amide by the hydrogen bonds
# they can form, by the contacts of the two amide hydrogens and by the
# coordination to metal ions.
AMIDE_ATOMS = {'ASN': ('CB', 'CG', 'OD1', 'ND2'),       # axis, axis, O, N
               'GLN': ('CG', 'CD', 'OE1', 'NE2')}
AMIDE_HYDROGENS = {'ASN': ('HD21', 'HD22', '1HD2', '2HD2'),
                   'GLN': ('HE21', 'HE22', '1HE2', '2HE2')}
FLIP_LABEL = "flipped"          # step label of the suggested output name
AMIDE_NH_BOND = 1.02            # angstroms, N-H of a planar NH2 group
                                # (nuclear position; Williams et al.,
                                # Protein Sci. 27 (2018) 293)
HYDROGEN_ACCEPTOR_DISTANCE = 2.5    # angstroms, H to acceptor, and
HBOND_MIN_ANGLE = 90.0              # degrees (Baker and Hubbard 1984)
# Radii and the overlap that counts as a clash: MolProbity (Williams
# et al. 2018, Table II; an overlap of 0.4 angstroms or more is a
# serious clash).
CLASH_RADII = {'H': 1.00, 'C': 1.70, 'N': 1.55, 'O': 1.40, 'S': 1.80}
CLASH_OVERLAP = 0.4
POTASSIUM_CONTACT_DISTANCE = 3.2    # angstroms; K-O is 2.8 (Harding 2006)
AMIDE_LINK_DISTANCE = 1.7       # angstroms, N bonded to a sugar (glycan)
# The weights of the evidence and the margin are defaults of the
# program (no published values exist for a count of contacts): a clear
# hydrogen bond (HBOND_STRONG or shorter) counts 2, a longer one 1, a
# metal ion 3 and a clash of an amide hydrogen 2.  As in Reduce, the
# deposited orientation is favoured: a flip is proposed only if the
# flipped orientation is better by FLIP_MARGIN or more.
FLIP_WEIGHT_STRONG = 2
FLIP_WEIGHT_WEAK = 1
FLIP_WEIGHT_METAL = 3
FLIP_WEIGHT_CLASH = 2
FLIP_MARGIN = 2
FLIP_SEARCH = 6.0               # angstroms, cell of the neighbour search
FLIP_ROUNDS = 10                # passes through coupled amide groups


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _unit(a):
    length = math.sqrt(_dot(a, a)) or 1.0
    return (a[0] / length, a[1] / length, a[2] / length)


def _angle(a, b, c):
    """Angle a-b-c in degrees."""
    u, v = _unit(_sub(a, b)), _unit(_sub(c, b))
    return math.degrees(math.acos(max(-1.0, min(1.0, _dot(u, v)))))


def half_turn(point, origin, axis):
    """Rotate a point by 180 degrees about the axis through origin."""
    relative = _sub(point, origin)
    along = _dot(relative, axis)
    return tuple(2 * (origin[i] + along * axis[i]) - point[i]
                 for i in range(3))


def amide_hydrogens(carbon, oxygen, nitrogen):
    """Positions of the two hydrogens of a planar amide NH2 group."""
    u = _unit(_sub(nitrogen, carbon))
    towards_o = _sub(oxygen, carbon)
    side = _unit(tuple(towards_o[i] - _dot(towards_o, u) * u[i]
                       for i in range(3)))
    half, rest = AMIDE_NH_BOND * 0.5, AMIDE_NH_BOND * math.sqrt(3) / 2
    return [tuple(nitrogen[i] + half * u[i] + sign * rest * side[i]
                  for i in range(3)) for sign in (1, -1)]


def line_xyz(line):
    """The coordinates of an ATOM or HETATM line."""
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def find_amides(lines):
    """The Asn and Gln side-chain amides and their surroundings.

    Returns (amides, atoms, roles, nearby): the amides in file order
    (dictionaries with 'position', 'label', 'kind', the indices of the
    four atoms under 'atoms', and 'skip', the reason why an amide cannot
    be examined, or None), the non-hydrogen atoms of the first model
    (first alternate location), their hydrogen-bond roles, and a
    function that yields the indices of the atoms near a point.
    """
    atoms = parse_pdb_atoms(lines)
    first_altloc = {}
    for atom in atoms:
        if atom['altloc']:
            first_altloc.setdefault(atom['residue'], atom['altloc'])
    atoms = [atom for atom in atoms if atom['element'] != 'H'
             and atom['altloc'] in ('', first_altloc.get(atom['residue']))]
    hetero_serials = {int(line[6:11]) for line in lines
                      if line.startswith("HETATM") and line[6:11].strip()
                      .lstrip('-').isdigit()}
    for atom in atoms:
        atom['hetero'] = atom['serial'] in hetero_serials \
            and atom['resname'].upper() not in STANDARD_AMINO_ACIDS
        atom['xyz'] = (atom['x'], atom['y'], atom['z'])
    roles = hydrogen_bond_roles(atoms)

    grid = defaultdict(list)
    for index, atom in enumerate(atoms):
        grid[tuple(int(value // FLIP_SEARCH) for value in atom['xyz'])
             ].append(index)

    def nearby(point):
        cx, cy, cz = (int(value // FLIP_SEARCH) for value in point)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for index in grid.get((cx + dx, cy + dy, cz + dz), ()):
                        yield index

    members = defaultdict(dict)
    order = []
    for index, atom in enumerate(atoms):
        kind = atom['resname'].upper()
        if kind in AMIDE_ATOMS and not atom['hetero']:
            if atom['residue'] not in members:
                order.append(atom['residue'])
            members[atom['residue']][atom['name']] = index
    amides = []
    for residue in order:
        kind = residue[2].upper()
        names = AMIDE_ATOMS[kind]
        amide = {'position': (residue[0], residue[1].strip()),
                 'residue': residue, 'kind': kind,
                 'label': residue_text(kind, residue[0], residue[1].strip()),
                 'skip': None, 'atoms': None}
        if any(name not in members[residue] for name in names):
            amide['skip'] = "side-chain atoms are missing"
        else:
            amide['atoms'] = [members[residue][name] for name in names]
            nitrogen = atoms[amide['atoms'][3]]
            for index in nearby(nitrogen['xyz']):
                other = atoms[index]
                if other['residue'] != residue and not other['metal'] \
                        and not other['water'] and atom_distance(
                            nitrogen, other) < AMIDE_LINK_DISTANCE:
                    amide['skip'] = ("the nitrogen is bonded to "
                                     + residue_text(other['resname'],
                                                    other['chain'],
                                                    other['resid'])
                                     + " (for example a glycan)")
                    break
        amides.append(amide)
    return amides, atoms, roles, nearby


def score_amide(amide, flipped, atoms, roles, nearby, amide_sites):
    """Evidence for one orientation of an amide.

    `amide_sites` maps the index of the O or N atom of every other
    amide to its present role ('A', 'D' or 'DA' while its orientation
    is undecided).  Returns (score, items); an item is (points, text).
    """
    axis1, axis2, o_index, n_index = amide['atoms']
    carbon = atoms[axis2]['xyz']
    oxygen, nitrogen = atoms[o_index]['xyz'], atoms[n_index]['xyz']
    o_name, n_name = atoms[o_index]['name'], atoms[n_index]['name']
    if flipped:
        axis = _unit(_sub(carbon, atoms[axis1]['xyz']))
        oxygen, nitrogen = (half_turn(oxygen, carbon, axis),
                            half_turn(nitrogen, carbon, axis))
    hydrogens = amide_hydrogens(carbon, oxygen, nitrogen)
    residue = amide['residue']
    items = []
    seen = set()
    for index in nearby(carbon):
        if index in seen:
            continue
        seen.add(index)
        other = atoms[index]
        if other['residue'] == residue and other['name'] not in ('N', 'C',
                                                                 'O', 'OXT'):
            continue
        point = other['xyz']
        to_o, to_n = distance(point, oxygen), distance(point, nitrogen)
        name = (f"{other['name']} of "
                + residue_text(other['resname'], other['chain'],
                               other['resid']))
        if other['metal']:
            limit = (POTASSIUM_CONTACT_DISTANCE if other['symbol'] == 'K'
                     else METAL_CONTACT_DISTANCE)
            if to_o <= limit and to_o <= to_n:
                items.append((FLIP_WEIGHT_METAL,
                              f"{o_name} coordinates the metal ion {name} "
                              f"({to_o:.2f} Å)"))
            elif to_n <= limit:
                items.append((-FLIP_WEIGHT_METAL,
                              f"{n_name} points at the metal ion {name} "
                              f"({to_n:.2f} Å)"))
            continue
        role = amide_sites.get(index, roles.get(index))
        # The oxygen as hydrogen-bond acceptor.
        if role and to_o <= HBOND_DISTANCE \
                and _angle(carbon, oxygen, point) >= HBOND_MIN_ANGLE:
            weight = (FLIP_WEIGHT_STRONG if to_o <= HBOND_STRONG
                      else FLIP_WEIGHT_WEAK)
            if role == 'D':
                items.append((weight, f"{o_name} accepts a hydrogen bond "
                              f"from {name} ({to_o:.2f} Å)"))
            elif role == 'A' and to_o <= HBOND_STRONG:
                items.append((-FLIP_WEIGHT_WEAK,
                              f"{o_name} faces the acceptor {name} "
                              f"({to_o:.2f} Å)"))
            elif role == 'DA' and to_o <= to_n:
                items.append((0, f"{o_name} is near {name} ({to_o:.2f} Å), "
                              "which can donate or accept"))
        # The nitrogen as hydrogen-bond donor.
        if role and to_n <= HBOND_DISTANCE:
            pointing = any(
                distance(hydrogen, point) <= HYDROGEN_ACCEPTOR_DISTANCE
                and _angle(nitrogen, hydrogen, point) >= HBOND_MIN_ANGLE
                for hydrogen in hydrogens)
            weight = (FLIP_WEIGHT_STRONG if to_n <= HBOND_STRONG
                      else FLIP_WEIGHT_WEAK)
            if role == 'A' and pointing:
                items.append((weight, f"{n_name} donates a hydrogen bond "
                              f"to {name} ({to_n:.2f} Å)"))
            elif role == 'D' and to_n <= HBOND_STRONG and pointing:
                items.append((-FLIP_WEIGHT_WEAK,
                              f"{n_name} faces the donor {name} "
                              f"({to_n:.2f} Å)"))
            elif role == 'DA' and pointing and to_n < to_o:
                items.append((0, f"{n_name} is near {name} ({to_n:.2f} Å), "
                              "which can donate or accept"))
        # Clashes of the amide hydrogens with atoms that cannot accept
        # a hydrogen bond.
        if role in ('A', 'DA') or other['symbol'] not in CLASH_RADII:
            continue
        limit = (CLASH_RADII['H'] + CLASH_RADII[other['symbol']]
                 - CLASH_OVERLAP)
        gap = min(distance(hydrogen, point) for hydrogen in hydrogens)
        if gap < limit:
            items.append((-FLIP_WEIGHT_CLASH,
                          f"a hydrogen of {n_name} clashes with {name} "
                          f"({gap:.2f} Å)"))
    items.sort(key=lambda item: (-abs(item[0]), item[1]))
    return sum(points for points, _ in items), items


def propose_flips(amides, atoms, roles, nearby):
    """Score both orientations of every amide and propose keep or flip.

    Amide groups in contact with each other are coupled: an amide whose
    orientation is clear is used, in that orientation, as donor and
    acceptor for its neighbours in the next pass.
    """
    usable = [amide for amide in amides if not amide['skip']]
    decided = {}                    # position -> True (flip) or False
    for _ in range(FLIP_ROUNDS):
        sites = {}
        for amide in usable:
            o_index, n_index = amide['atoms'][2], amide['atoms'][3]
            state = decided.get(amide['position'])
            if state is None:
                sites[o_index] = sites[n_index] = 'DA'
            elif state:
                sites[o_index], sites[n_index] = 'D', 'A'
            else:
                sites[o_index], sites[n_index] = 'A', 'D'
        changed = False
        for amide in usable:
            own = {index: role for index, role in sites.items()
                   if index not in amide['atoms']}
            for flipped in (False, True):
                score, items = score_amide(amide, flipped, atoms, roles,
                                           nearby, own)
                amide['flip_score' if flipped else 'keep_score'] = score
                amide['flip_items' if flipped else 'keep_items'] = items
            gain = amide['flip_score'] - amide['keep_score']
            state = (True if gain >= FLIP_MARGIN
                     else False if gain <= -FLIP_MARGIN else None)
            if decided.get(amide['position']) != state:
                if state is None:
                    decided.pop(amide['position'], None)
                else:
                    decided[amide['position']] = state
                changed = True
        if not changed:
            break
    for amide in usable:
        gain = amide['flip_score'] - amide['keep_score']
        evidence = any(points for points, _ in
                       amide['keep_items'] + amide['flip_items'])
        amide['gain'] = gain
        amide['flip'] = gain >= FLIP_MARGIN
        amide['check'] = False
        if amide['flip']:
            amide['reason'] = amide['flip_items'][0][1] if amide[
                'flip_items'] else "the deposited orientation is strained"
            worst = [text for points, text in amide['flip_items']
                     if points < 0]
            if worst:
                amide['check'] = True
                amide['reason'] += "; but " + worst[0]
            elif gain == FLIP_MARGIN:
                # Just at the margin: one hydrogen bond decides.
                amide['check'] = True
        elif gain > 0:
            amide['check'] = True
            better = ([text for points, text in amide['flip_items']
                       if points > 0]
                      or [text for points, text in amide['keep_items']
                          if points < 0])
            amide['reason'] = ("weak evidence for a flip (below the "
                               "margin): " + better[0])
        elif not evidence:
            amide['reason'] = "no decisive contacts"
        elif gain == 0:
            amide['check'] = amide['keep_score'] < 0
            amide['reason'] = ("both orientations are equally good"
                               if amide['keep_score'] >= 0 else
                               "both orientations have unfavourable "
                               "contacts")
        else:
            best = [text for points, text in amide['keep_items']
                    if points > 0]
            amide['reason'] = (best[0] if best else
                               "the flipped orientation is worse")
    return usable


def print_flip_table(amides):
    """The table of the proposals of the flip command."""
    print(f"\n  {'Residue':<13}{'Deposited':>10}{'Flipped':>9}  "
          f"{'Proposal':<9} Reason")
    for amide in amides:
        if amide['skip']:
            print(f"  {amide['label']:<13}{'-':>10}{'-':>9}  {'keep':<9} "
                  f"not examined: {amide['skip']}")
            continue
        proposal = "flip" if amide['flip'] else "keep"
        mark = " check" if amide['check'] else ""
        reason = amide['reason']
        if len(reason) > 62:
            reason = reason[:59] + "..."
        print(f"  {amide['label']:<13}{amide['keep_score']:>10}"
              f"{amide['flip_score']:>9}  {proposal + mark:<9} {reason}")


def describe_amide(amide):
    """The evidence for both orientations of one amide."""
    print(f"\nResidue: {amide['label']}")
    for title, key in (("Deposited orientation", 'keep'),
                       ("Flipped orientation", 'flip')):
        print(f"    {title} (score {amide[key + '_score']}):")
        if not amide[key + '_items']:
            print("        no hydrogen bonds, metal ions or clashes")
        for points, text in amide[key + '_items']:
            print(f"        {points:+d}  {text}")
    print(f"    Proposal: {'flip' if amide['flip'] else 'keep'} "
          f"({amide['reason']})")


def apply_flips(lines, amides):
    """Rotate the amide groups to be flipped by 180 degrees.

    The O and N atoms (and the amide hydrogens, if present) are rotated
    about the CB-CG bond of Asn or the CG-CD bond of Gln, so that bond
    lengths and angles are kept.  Returns the new lines.
    """
    targets = {}
    for amide in amides:
        if amide.get('flip') and not amide['skip']:
            targets[amide['residue'][:2]] = amide
    axes = {}
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if is_atom_record(line) and (line[21], line[22:27]) in targets:
            kind = canonical_name(line).upper()
            if kind in AMIDE_ATOMS and line[12:16].strip() in \
                    AMIDE_ATOMS[kind][:2] and line[16] in " A1":
                try:
                    axes.setdefault((line[21], line[22:27]), {})[
                        line[12:16].strip()] = line_xyz(line)
                except ValueError:
                    pass
    new_lines = []
    for line in lines:
        key = (line[21], line[22:27]) if is_atom_record(line) else None
        if key in targets and key in axes:
            kind = canonical_name(line).upper()
            name = line[12:16].strip()
            if kind in AMIDE_ATOMS and (
                    name in AMIDE_ATOMS[kind][2:]
                    or name in AMIDE_HYDROGENS[kind]) \
                    and len(axes[key]) == 2:
                first, second = (axes[key][atom] for atom
                                 in AMIDE_ATOMS[kind][:2])
                axis = _unit(_sub(second, first))
                try:
                    x, y, z = half_turn(line_xyz(line), second,
                                        axis)
                except ValueError:
                    new_lines.append(line)
                    continue
                line = f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"
        new_lines.append(line)
    return new_lines


def cmd_flip(pdb_file, text):
    """Examine and correct the orientation of Asn and Gln amide groups."""
    lines = text.split("\n")
    print("\nX-ray diffraction does not distinguish the N and O atoms of "
          "the side-chain amide\ngroup of Asn and Gln, and about one "
          "amide in five of the PDB is modelled the wrong\nway round. "
          "This command compares the deposited orientation of every "
          "amide with the\nflipped one (rotated by 180 degrees) and "
          "proposes a flip where the evidence is\nclear. The evidence "
          "is counted as follows:")
    print(f"    +{FLIP_WEIGHT_STRONG}  a hydrogen bond of "
          f"{HBOND_STRONG} Å or less (O with a donor, NH2 with an "
          "acceptor)")
    print(f"    +{FLIP_WEIGHT_WEAK}  a longer hydrogen bond (up to "
          f"{HBOND_DISTANCE} Å)")
    print(f"    +{FLIP_WEIGHT_METAL}  the O atom coordinates a metal "
          f"ion (-{FLIP_WEIGHT_METAL} if the N atom points at it)")
    print(f"    -{FLIP_WEIGHT_WEAK}  O next to an acceptor, or NH2 next "
          f"to a donor ({HBOND_STRONG} Å or less)")
    print(f"    -{FLIP_WEIGHT_CLASH}  a hydrogen of the NH2 group "
          "clashes with another atom")
    print("Waters, hydroxyl groups and histidine rings without an "
          "assigned state can donate\nor accept, so they do not count. "
          f"A flip is proposed only if the flipped\norientation is "
          f"better by {FLIP_MARGIN} or more, so the deposited "
          "orientation is kept in\ndoubtful cases. Crystal neighbours "
          "are not considered.")
    print("Run this command before 'ps', which uses the amide groups as "
          "donors and acceptors.\nHistidine rings are not treated here: 'ps' "
          "examines them together with the\nprotonation states and "
          "proposes ring flips.")

    alt_residues, alt_atoms = parse_alternate_locations(lines)
    if alt_atoms:
        print(f"\nWarning: the structure still has alternate locations "
              f"({len(alt_atoms)} atoms in {len(alt_residues)} residues). "
              "Only\nthe first conformation of each residue is "
              "examined; it is better to resolve them\nfirst with the "
              "'occ' command.")
        if ask("Continue anyway? (n) ").lower() != 'y':
            print("No amide groups were examined; use the 'occ' command "
                  "first.")
            return None

    amides, atoms, roles, nearby = find_amides(lines)
    if not amides:
        print("\nThe structure has no Asn or Gln residues.")
        return None
    usable = propose_flips(amides, atoms, roles, nearby)
    print(f"\nAsn and Gln residues of '{pdb_file}': {len(amides)}")
    print_flip_table(amides)
    flips = sum(1 for amide in usable if amide['flip'])
    checks = sum(1 for amide in usable if amide['check'])
    print(f"\nProposed flips: {flips}. Residues to check (marked "
          f"'check'): {checks}.")
    if not usable:
        return None

    while True:
        default = 'd' if checks else 'y'
        choice = ask("Review the proposals? [d = the residues marked "
                     "'check', a = all residues,\ny = accept the table "
                     f"as it is, n = cancel] ({default}) ",
                     default).lower()
        if choice in ('d', 'a', 'y', 'n'):
            break
        print("Please enter d, a, y or n.")
    if choice == 'n':
        print("Cancelled; the file has not been changed.")
        return None
    if choice in ('d', 'a'):
        for amide in usable:
            if choice == 'd' and not amide['check']:
                continue
            describe_amide(amide)
            while True:
                answer = ask("    Accept? [Enter = yes, k = keep, "
                             "f = flip] ").lower()
                if answer in ('', 'k', 'f'):
                    break
                print("    Please press Enter or enter k or f.")
            if answer:
                amide['flip'] = answer == 'f'
                amide['reason'] = "chosen by the user"
            amide['check'] = False
        print(f"\nAsn and Gln residues of '{pdb_file}': {len(amides)}")
        print_flip_table(amides)

    flipped = [amide for amide in usable if amide['flip']]
    STEP_INFO['flip'] = {
        'examined': len(usable),
        'skipped': [(amide['label'], amide['skip']) for amide in amides
                    if amide['skip']],
        'flipped': [(amide['kind'], amide['position'], amide['reason'])
                    for amide in flipped],
        'kept': len(usable) - len(flipped)}
    if not flipped:
        print("\nNo amide group is to be flipped; the file has not been "
              "changed.")
        return None
    new_lines = apply_flips(lines, amides)
    out_pdb = ask_output_name(pdb_file, FLIP_LABEL)
    try:
        with open(out_pdb, "w") as handle:
            handle.write("\n".join(new_lines))
    except OSError as error:
        print(f"Error: cannot write the output file ({error}).")
        return None
    print(f"Flipped {counted(len(flipped), 'amide groups')} by a rotation "
          "of 180 degrees about the CB-CG bond (Asn)\nor the CG-CD bond "
          "(Gln): " + ", ".join(amide['label'] for amide in flipped) + ".")
    print(f"The structure has been written to '{out_pdb}'.")
    print("Bond lengths and angles are kept by the rotation. Relax the "
          "structure by energy\nminimisation before the simulation, as "
          "usual.")
    return out_pdb


# ----------------------------------------------------------------------
# Reports of the set-up steps (for a manuscript)
# ----------------------------------------------------------------------

# The literature cited in the reports.  A reference is marked in the
# text as [@key] and numbered when a report is written.
REFERENCES = {
    'proteinsetup':
        "M. Irani, M. Haji Dehabadi, ProteinSetup: a program for the "
        f"preparation and analysis of PDB structures, version {VERSION}.",
    'propka2a':
        "H. Li, A. D. Robertson, J. H. Jensen, Very fast empirical "
        "prediction and rationalization of protein pKa values, Proteins "
        "61 (2005) 704-721. https://doi.org/10.1002/prot.20660",
    'propka2b':
        "D. C. Bas, D. M. Rogers, J. H. Jensen, Very fast prediction and "
        "rationalization of pKa values for protein-ligand complexes, "
        "Proteins 73 (2008) 765-783. https://doi.org/10.1002/prot.22102",
    'propka3a':
        "M. H. M. Olsson, C. R. Sondergaard, M. Rostkowski, J. H. Jensen, "
        "PROPKA3: consistent treatment of internal and surface residues "
        "in empirical pKa predictions, J. Chem. Theory Comput. 7 (2011) "
        "525-537. https://doi.org/10.1021/ct100578z",
    'propka3b':
        "C. R. Sondergaard, M. H. M. Olsson, M. Rostkowski, J. H. Jensen, "
        "Improved treatment of ligands and coupling effects in empirical "
        "calculation and rationalization of pKa values, J. Chem. Theory "
        "Comput. 7 (2011) 2284-2295. https://doi.org/10.1021/ct200133y",
    'ionpair':
        "D. J. Barlow, J. M. Thornton, Ion-pairs in proteins, J. Mol. "
        "Biol. 168 (1983) 867-885. "
        "https://doi.org/10.1016/S0022-2836(83)80079-5",
    'hbond':
        "E. N. Baker, R. E. Hubbard, Hydrogen bonding in globular "
        "proteins, Prog. Biophys. Mol. Biol. 44 (1984) 97-179. "
        "https://doi.org/10.1016/0079-6107(84)90007-5",
    'arg1':
        "M. J. Harms, J. L. Schlessman, G. R. Sue, B. Garcia-Moreno E., "
        "Arginine residues at internal positions in a protein are always "
        "charged, Proc. Natl. Acad. Sci. USA 108 (2011) 18954-18959. "
        "https://doi.org/10.1073/pnas.1104808108",
    'arg2':
        "C. A. Fitch, G. Platzer, M. Okon, B. Garcia-Moreno E., L. P. "
        "McIntosh, Arginine: its pKa value revisited, Protein Sci. 24 "
        "(2015) 752-761. https://doi.org/10.1002/pro.2647",
    'lys':
        "D. G. Isom, C. A. Castaneda, B. R. Cannon, B. Garcia-Moreno E., "
        "Large shifts in pKa values of lysine residues buried inside a "
        "protein, Proc. Natl. Acad. Sci. USA 108 (2011) 5260-5265. "
        "https://doi.org/10.1073/pnas.1010750108",
    'his':
        "J. A. Vila, Y. A. Arnautova, Y. Vorobjev, H. A. Scheraga, "
        "Assessing the fractions of tautomeric forms of the imidazole "
        "ring of histidine in proteins as a function of pH, Proc. Natl. "
        "Acad. Sci. USA 108 (2011) 5602-5607. "
        "https://doi.org/10.1073/pnas.1102373108",
    'his2':
        "W. F. Reynolds, I. R. Peat, M. H. Freedman, J. R. Lyerla Jr., "
        "Determination of the tautomeric form of the imidazole ring of "
        "L-histidine in basic solution by carbon-13 magnetic resonance "
        "spectroscopy, J. Am. Chem. Soc. 95 (1973) 328-331.",
    'molprobity':
        "C. J. Williams, J. J. Headd, N. W. Moriarty, M. G. Prisant, "
        "L. L. Videau, L. N. Deis, V. Verma, D. A. Keedy, B. J. Hintze, "
        "V. B. Chen, et al., MolProbity: more and better reference data "
        "for improved all-atom structure validation, Protein Sci. 27 "
        "(2018) 293-315. https://doi.org/10.1002/pro.3330",
    'sasa':
        "A. Shrake, J. A. Rupley, Environment and exposure to solvent of "
        "protein atoms. Lysozyme and insulin, J. Mol. Biol. 79 (1973) "
        "351-371. https://doi.org/10.1016/0022-2836(73)90011-9",
    'pypka':
        "P. B. P. S. Reis, D.-A. Clevert, M. Machuqueiro, PypKa server: "
        "online pKa predictions and biomolecular structure preparation "
        "with precomputed data from PDB and AlphaFold DB, Nucleic Acids "
        "Res. 52 (2024) W294-W298. https://doi.org/10.1093/nar/gkae255",
    'flip':
        "J. M. Word, S. C. Lovell, J. S. Richardson, D. C. Richardson, "
        "Asparagine and glutamine: using hydrogen atom contacts in the "
        "choice of side-chain amide orientation, J. Mol. Biol. 285 (1999) "
        "1735-1747. https://doi.org/10.1006/jmbi.1998.2401",
    'jafari':
        "S. Jafari, U. Ryde, M. Irani, QM/MM study of the catalytic "
        "reaction of myrosinase; importance of assigning proper "
        "protonation states of active-site residues, J. Chem. Theory "
        "Comput. 17 (2021) 1822-1841. "
        "https://doi.org/10.1021/acs.jctc.0c01121",
}
# Commands whose report can be written right after the step, with the
# default answer to the question.
STEP_REPORTS = {'chain': 'n', 'occ': 'n', 'het': 'n', 'missing': 'n',
                'shortcon': 'n', 'flip': 'n', 'cys': 'n', 'ps': 'y'}
OVERALL_REPORT = "setup.txt"
MAX_NAMED = 12                  # longest list of residues in a sentence
RESIDUE_WORDS = {'ARG': "Arg", 'LYS': "Lys", 'ASP': "Asp", 'GLU': "Glu",
                 'HIS': "His", 'CYS': "Cys"}
# Information that a command hands over for the report of its step.
STEP_INFO = {}
# The short forms of the commands that are described in the reports.
COMMAND_NAMES = {'ch': "chain", 'oc': "occ", 'miss': "missing",
                 'shc': "shortcon", 'short con': "shortcon", 'cy': "cys",
                 't': "tidy", 're': "renumber", 'terp': "ter",
                 'fl': "flip"}


def wrap_text(text, width=78, indent=0):
    """Break a paragraph into lines; later lines are indented."""
    lines = []
    line = ""
    for word in text.split():
        if line and len(line) + 1 + len(word) > width:
            lines.append(line)
            line = " " * indent + word
        else:
            line = f"{line} {word}" if line else word
    return lines + [line]


def number_word(number):
    """'two' for 2; numbers above twelve are written in figures."""
    words = ("zero", "one", "two", "three", "four", "five", "six", "seven",
             "eight", "nine", "ten", "eleven", "twelve")
    return words[number] if 0 <= number < len(words) else str(number)


def joined(items):
    """'a, b and c' for a list of texts."""
    items = list(items)
    if len(items) > 1:
        return ", ".join(items[:-1]) + " and " + items[-1]
    return items[0] if items else ""


def residue_numbers(word, positions, with_chain):
    """Text such as 'His31, 113 and 131' for residue positions.

    `positions` are (chain, residue number) pairs.  The chain is added
    ('His A31') if the structure has several chains.
    """
    names = [(chain.strip() if with_chain else "") + resid.strip()
             for chain, resid in positions]
    return word + joined(names)


def protein_residues(lines):
    """Residue positions of the first model: dictionaries of protein
    residues (position -> residue name), hetero groups and waters, and
    the atoms of every residue (position -> {(name, altloc): line})."""
    protein, hetero, waters, atoms = {}, {}, {}, defaultdict(dict)
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if not is_atom_record(line) or len(line) < 54:
            continue
        position = (line[21], line[22:27])
        resname = line[17:20].strip().upper()
        atoms[position + (resname,)][(line[12:16].strip(), line[16])] = line
        if resname in WATER_RESIDUES:
            waters[position] = resname
        elif line.startswith("HETATM") \
                and resname not in STANDARD_AMINO_ACIDS:
            hetero[position] = resname
        else:
            protein[position] = resname
    return protein, hetero, waters, atoms


def describe_structure(pdb_file, text):
    """Sentence on the starting structure and its literature reference.

    Returns (sentence, reference); the reference is an empty string if
    the file has no JRNL records.
    """
    def first(pattern):
        match = re.search(pattern, text, re.MULTILINE)
        return match.group(1).strip() if match else ""

    def journal(tag):
        return " ".join(line[19:79].strip() for line in text.split("\n")
                        if line.startswith(f"JRNL        {tag}"))

    code = first(r"^HEADER.{56}(\w{4})")
    method = first(r"^EXPDTA\s+(.+?)\s*$").lower()
    method = {"x-ray diffraction": "X-ray diffraction",
              "solution nmr": "solution NMR"}.get(method, method)
    resolution = first(r"^REMARK   2 RESOLUTION\.\s+([\d.]+)\s+ANGSTROM")
    authors = re.sub(r"\.(?=[A-Z][a-z])", ". ",
                     journal("AUTH").replace(",", ", ").title())
    reference = ""
    if authors:
        title = journal("TITL").capitalize()
        source = first(r"^JRNL        REF    (.+?)\s*$")
        parts = re.match(r"(.*?)\s+V\.\s*(\S+)\s+(\S+)\s+(\d{4})$", source)
        if parts:
            source = (f"{parts.group(1).title().replace('.', '. ')} "
                      f"{parts.group(2)} ({parts.group(4)}) "
                      f"{parts.group(3)}").replace("  ", " ")
        else:
            source = source.title()
        doi = first(r"^JRNL        DOI    (\S+)")
        reference = (f"{authors}, {title}, {source}."
                     + (f" https://doi.org/{doi.lower()}" if doi else "")
                     + " (taken from the JRNL records of the PDB file; "
                     "check the capital letters)")
    if code:
        details = ", ".join(part for part in (
            method, f"{resolution} Å resolution" if resolution else "")
            if part)
        sentence = (f"The calculations were based on the structure with "
                    f"the PDB code {code}"
                    + (" [@structure]" if reference else "")
                    + (f" ({details})" if details else "") + ".")
    else:
        sentence = f"The set-up started from the file '{pdb_file}'."
    return sentence, reference


def describe_step(command, before, after, info):
    """Sentences and details that describe one set-up step.

    `before` and `after` are the lines of the structure before and
    after the step (`after` is `before` if no file was written), and
    `info` is what the command handed over in STEP_INFO.  Returns
    (sentences, details); the sentences are meant for a manuscript.
    """
    tool = "{tool}"             # replaced when a report is written
    old_protein, old_hetero, old_waters, old_atoms = protein_residues(before)
    new_protein, new_hetero, new_waters, new_atoms = protein_residues(after)
    chains = sorted({chain for chain, _ in new_protein})
    several = len(chains) > 1

    def named(positions, residues):
        """'Lys A 45, Glu A 60' for some residue positions."""
        return joined(residue_text(residues[position].capitalize(),
                                   *position) for position in positions)

    sentences, details = [], []
    if command == 'chain':
        old_chains = sorted({chain for chain, _ in old_protein})
        sizes = [sum(1 for chain, _ in old_protein if chain == name)
                 for name in old_chains]
        if len(old_chains) > 1:
            sentences.append(
                f"The structure consists of {number_word(len(old_chains))} "
                "chains "
                f"({joined(old_chains)}, with "
                f"{joined(str(size) for size in sizes)} resolved "
                "residues).")
            if chains == old_chains:
                sentences.append("All chains were used in the "
                                 "calculations.")
            else:
                sentences.append(
                    f"Only chain{'s' if several else ''} {joined(chains)} "
                    f"{'were' if several else 'was'} used in the "
                    "calculations.")
        else:
            sentences.append("The structure consists of a single chain "
                             f"({joined(old_chains)}, {sizes[0]} resolved "
                             "residues)." if old_chains else
                             "The structure has no protein chain.")
        for name, size in zip(old_chains, sizes):
            details.append(f"Chain {name}: {size} residues"
                           + ("" if name in chains else " (removed)"))
    elif command == 'missing':
        missing_residues, missing_atoms = info.get(
            'missing', read_missing_remarks(before)[1:])
        kept_chains = sorted({chain for chain, _ in old_protein})
        unresolved = {chain: sorted(residues) for chain, residues
                      in missing_residues.items()
                      if residues and (chain in kept_chains
                                       or not kept_chains)}
        built = defaultdict(list)       # residues added by the step
        for chain, resid in new_protein:
            if (chain, resid) not in old_protein:
                built[chain].append(int(resid[:4]))
        def segments(chain, numbers):
            """'the N-terminal residues 1-8 and residues 40-45 of chain A'"""
            resolved = [int(resid[:4]) for name, resid in old_protein
                        if name == chain] or [0]
            groups = defaultdict(list)
            for number in numbers:
                groups["the N-terminal residues" if number < min(resolved)
                       else "the C-terminal residues"
                       if number > max(resolved) else "residues"
                       ].append(number)
            return joined(f"{label} {number_ranges(members)}"
                          for label, members in groups.items()) \
                + f" of chain {chain}"

        def sentence_start(text):
            return text[0].upper() + text[1:]

        if unresolved:
            parts = [segments(chain, numbers)
                     for chain, numbers in unresolved.items()]
            total = sum(len(numbers) for numbers in unresolved.values())
            sentences.append(
                f"{sentence_start(joined(parts))} ({number_word(total)} "
                f"residue{'' if total == 1 else 's'}) are not resolved "
                "in the crystal structure.")
            if built:
                parts = [f"residues {number_ranges(numbers)} of chain "
                         f"{chain}" for chain, numbers in built.items()]
                left = total - sum(len(n) for n in built.values())
                sentences.append(
                    f"{sentence_start(joined(parts))} were rebuilt{tool} "
                    "with ideal geometry and without short contacts (a "
                    "starting model, not a predicted conformation)"
                    + ("; the other unresolved residues were not modelled."
                       if left > 0 else "."))
            else:
                sentences.append("No attempt was made to model these "
                                 "residues.")
        else:
            sentences.append("No residues are missing in the structure.")
        repaired = [position for position in new_protein
                    if position in old_protein
                    and len(new_atoms[position + (new_protein[position],)])
                    > len(old_atoms[position + (old_protein[position],)])]
        if repaired:
            listed = (named(repaired, new_protein)
                      if len(repaired) <= MAX_NAMED
                      else f"{len(repaired)} residues")
            sentences.append(
                f"The missing side-chain atoms of {listed} were rebuilt"
                f"{tool} from standard bond lengths and angles, with the "
                "side-chain torsion angles chosen to avoid short contacts.")
        elif missing_atoms:
            sentences.append(
                f"Side-chain atoms are missing in {len(missing_atoms)} "
                "residues; they were not rebuilt in this step.")
        for chain, numbers in unresolved.items():
            details.append(f"Unresolved residues of chain {chain}: "
                           f"{number_ranges(numbers)}")
        for chain, numbers in built.items():
            details.append(f"Rebuilt residues of chain {chain}: "
                           f"{number_ranges(numbers)}")
        if repaired:
            details.append("Residues with rebuilt side-chain atoms: "
                           + named(repaired, new_protein))
    elif command == 'occ':
        alternates = {}         # position -> {altloc: [occupancies]}
        for (chain, resid, _), atoms in old_atoms.items():
            for (_, altloc), line in atoms.items():
                if altloc.strip():
                    try:
                        occupancy = float(line[54:60])
                    except ValueError:
                        occupancy = 0.0
                    alternates.setdefault((chain, resid), {}).setdefault(
                        altloc, []).append((occupancy, line[30:54]))
        kept, others = {}, []
        names = {**old_protein, **old_hetero, **old_waters}
        for position, conformations in alternates.items():
            present = {line[30:54] for key, atoms in new_atoms.items()
                       if key[:2] == position for line in atoms.values()}
            scores = {altloc: sum(1 for _, place in atoms
                                  if place in present) / len(atoms)
                      for altloc, atoms in conformations.items()}
            kept[position] = max(scores, key=scores.get)
            highest = max(conformations, key=lambda altloc: sum(
                occupancy for occupancy, _ in conformations[altloc])
                / len(conformations[altloc]))
            if kept[position] != highest:
                others.append(position)
        if alternates:
            listed = (f" ({named(alternates, names)})"
                      if len(alternates) <= MAX_NAMED else "")
            sentences.append(
                f"Alternate conformations are present for "
                f"{counted(len(alternates), 'residues')}{listed}. "
                "For each of them, one conformation was kept"
                f"{tool}: the one with the highest occupancy"
                + ("." if not others else
                   ", except for " + joined(
                       f"{named([position], names)} (conformation "
                       f"{kept[position]})" for position in others) + "."))
        for position, altloc in kept.items():
            details.append(f"{named([position], names)}: conformation "
                           f"{altloc} kept")
    elif command == 'het':
        def inventory(groups):
            count = defaultdict(int)
            for resname in groups.values():
                count[resname] += 1
            return count
        old_count, new_count = inventory(old_hetero), inventory(new_hetero)
        removed = {name: old_count[name] - new_count.get(name, 0)
                   for name in old_count
                   if old_count[name] > new_count.get(name, 0)}

        def listed(count):
            groups = joined(f"{name} ({number} copies)" if number > 1
                            else name for name, number
                            in sorted(count.items()))
            single = len(count) == 1 and sum(count.values()) == 1
            return (f"The hetero group{'' if single else 's'} {groups} "
                    f"{'was' if single else 'were'}")
        if removed:
            sentences.append(f"{listed(removed)} removed (the names are "
                             "the residue names of the PDB file).")
        if new_count:
            sentences.append(f"{listed(new_count)} kept.")
        if old_waters:
            if len(new_waters) == len(old_waters):
                sentences.append(f"All {len(old_waters)} crystal water "
                                 "molecules were kept.")
            elif not new_waters:
                sentences.append(f"The {len(old_waters)} crystal water "
                                 "molecules were removed.")
            else:
                sentences.append(
                    f"Of the {len(old_waters)} crystal water molecules, "
                    f"{len(new_waters)} were kept.")
        for name in sorted(old_count):
            left = new_count.get(name, 0)
            details.append(f"{name}: {old_count[name]} in the structure, "
                           f"{left} kept")
        details.append(f"Water molecules: {len(old_waters)} in the "
                       f"structure, {len(new_waters)} kept")
    elif command == 'shortcon':
        removed = len(old_waters) - len(new_waters)
        if removed > 0:
            sentences.append(
                f"{number_word(removed).capitalize()} crystal water "
                f"molecule{'' if removed == 1 else 's'} in short contact "
                f"with other atoms (closer than {CLOSE_CONTACT_HEAVY} Å) "
                f"{'was' if removed == 1 else 'were'} removed{tool}.")
            details.append("Removed water molecules: " + ", ".join(
                residue_text(old_waters[position], *position)
                for position in old_waters if position not in new_waters))
            details.append(f"Water molecules: {len(old_waters)} before "
                           f"the step, {len(new_waters)} after it")
    elif command == 'cys':
        states = info.get('cys', {})
        for state, text in (
                ('CYX', "form{s} disulfide bonds"),
                ('CYM', "coordinate{s} a metal ion and {was} deprotonated")):
            members = [position for position, value in states.items()
                       if value == state]
            if members:
                sentences.append(
                    residue_numbers("Cys", members, several) + " "
                    + text.format(s="s" if len(members) == 1 else "",
                                  was="was" if len(members) == 1
                                  else "were")
                    + f" ({shown_name(state)}).")
        free = sum(1 for value in states.values() if value == 'CYS')
        if free:
            sentences.append(
                ("The other " if sentences else "The ")
                + f"{number_word(free)} Cys residue{'' if free == 1 else 's'} "
                f"{'was' if free == 1 else 'were'} protonated (CYS).")
        if sentences:
            sentences.append("The states of the Cys residues were "
                             "assigned{tool} from the S-S and S-metal "
                             "distances in the structure.")
        for state in ('CYX', 'CYM', 'CYS'):
            members = [residue_text("", *position) for position, value
                       in states.items() if value == state]
            if members:
                details += wrap_text(f"{shown_name(state)} ({len(members)}): "
                                     + ", ".join(members), indent=4)
    elif command == 'flip':
        data = info.get('flip')
        if data:
            flipped = data['flipped']
            sentences.append(
                "The orientations of the side-chain amide groups of the "
                f"{data['examined']} Asn and Gln residues, which cannot be "
                "determined from the electron density [@flip], were "
                "examined{tool} by comparing the hydrogen bonds "
                "[@hbond], the contacts of the amide hydrogen atoms "
                "[@molprobity] and the coordination to metal ions in the "
                "deposited and the flipped orientation.")
            if flipped:
                parts = []
                for kind, word in (('ASN', "Asn"), ('GLN', "Gln")):
                    members = [position for name, position, _ in flipped
                               if name == kind]
                    if members:
                        parts.append(residue_numbers(word, members, several))
                sentences.append(
                    joined(parts) + (" was" if len(flipped) == 1 else " were")
                    + " flipped by a rotation of 180 degrees about the "
                    "CB-CG (Asn) or CG-CD (Gln) bond, because the flipped "
                    "orientation gives better hydrogen bonds or removes "
                    "clashes; the other amide groups were kept as "
                    "deposited.")
            else:
                sentences.append("No amide group needed to be flipped.")
            for kind, position, reason in flipped:
                details += wrap_text(
                    f"Flipped: {residue_text(kind, *position)} ({reason})",
                    indent=4)
            details.append(f"Amide groups kept as deposited: {data['kept']}")
            for label, reason in data['skipped']:
                details.append(f"Not examined: {label} ({reason})")
    elif command == 'ps':
        sentences = info.get('sentences', [])
        details = info.get('details', [])
    return sentences, details


def write_report(file_name, title, structure, steps, trail=True):
    """Write a report of one or more set-up steps.

    `structure` is (sentence, reference) of describe_structure or None;
    `steps` are the entries of the session log.  The [@key] marks of
    the text are replaced by numbers, and the references are listed in
    the order in which they are cited.
    """
    order = []

    def numbered(text):
        def number(match):
            keys = re.findall(r"@(\w+)", match.group(0))
            for key in keys:
                if key not in order:
                    order.append(key)
            return "[" + ",".join(str(order.index(key) + 1)
                                  for key in keys) + "]"
        return re.sub(r"\[@\w+\](?:\[@\w+\])*", number, text)

    report = [title.upper(),
              f"Written by ProteinSetup, version {VERSION}", ""]
    if trail:
        report.append("STEPS")
        report.append("")
        for number, step in enumerate(steps, 1):
            report.append(f"{number:>3}. {step['command']:<9} "
                          f"{step['source']}"
                          + (f" -> {step['output']}"
                             if step['output'] != step['source'] else ""))
        report.append("")
    report += ["SUMMARY (text that can be adapted for a manuscript)", ""]
    program = " with the ProteinSetup program [@proteinsetup]"
    if trail:
        # One paragraph for the structure and its preparation, in which
        # the program is cited once, and one for the protonation states.
        general = ([structure[0]] if structure else []) + [
            "The structure was prepared for the calculations" + program
            + " as follows."]
        general += [sentence for step in steps if step['command'] != 'ps'
                    for sentence in step['sentences']]
        paragraphs = [" ".join(general).replace("{tool}", "")]
        paragraphs += [" ".join(step['sentences']).replace("{tool}", "")
                       for step in steps
                       if step['command'] == 'ps' and step['sentences']]
    else:
        paragraphs = [" ".join(step['sentences']).replace("{tool}", program)
                      for step in steps if step['sentences']]
    for paragraph in paragraphs:
        report += wrap_text(numbered(paragraph)) + [""]
    body = []
    for step in steps:
        if step['details']:
            body += [f"DETAILS OF THE STEP '{step['command']}' "
                     f"({step['source']})", ""]
            body += [numbered(line) for line in step['details']] + [""]
    report += ["REFERENCES", ""]
    references = dict(REFERENCES)
    if structure and structure[1]:
        references['structure'] = structure[1]
    for number, key in enumerate(order, 1):
        report += wrap_text(f"[{number}] {references.get(key, key)}",
                            indent=5)
    if not order:
        report.append("(none)")
    report += [""] + body
    try:
        with open(file_name, "w", encoding="utf-8") as handle:
            handle.write("\n".join(report).rstrip("\n") + "\n")
        print(f"The report has been written to '{file_name}'.")
        return True
    except OSError as error:
        print(f"Error: cannot write '{file_name}' ({error}).")
        return False


def record_step(log, command, source, output, before_text, after_text):
    """Add a step to the session log and offer the report of the step.

    `log` is a dictionary with the keys 'structure' (description of the
    starting structure), 'steps' and 'reported' (True if the overall
    report is up to date).
    """
    info = dict(STEP_INFO)
    STEP_INFO.clear()
    if not log['steps']:
        log['structure'] = describe_structure(source, before_text)
    sentences, details = describe_step(
        command, before_text.split("\n"), after_text.split("\n"), info)
    log['steps'].append({'command': command, 'source': source,
                         'output': output, 'sentences': sentences,
                         'details': details})
    log['reported'] = False
    if command in STEP_REPORTS and sentences:
        default = STEP_REPORTS[command]
        if ask(f"\nWrite a report of this step, with text for a "
               f"manuscript? ({default}) ", default).lower() == 'y':
            name = ask(f"Enter the name of the report file (default: "
                       f"{command}.txt): ", f"{command}.txt")
            write_report(name, f"Report of the step '{command}'", None,
                         [log['steps'][-1]], trail=False)


def cmd_report(log):
    """Write the overall report of the set-up steps of this session."""
    if not log['steps']:
        print("No set-up steps have been carried out yet; there is "
              "nothing to report.")
        return
    print("\nSet-up steps of this session:")
    for number, step in enumerate(log['steps'], 1):
        print(f"  {number:>3}. {step['command']:<9} {step['source']}"
              + (f" -> {step['output']}"
                 if step['output'] != step['source'] else ""))
    name = ask(f"Enter the name of the overall report file (default: "
               f"{OVERALL_REPORT}): ", OVERALL_REPORT)
    if write_report(name, "Report of the protein set-up", log['structure'],
                    log['steps']):
        log['reported'] = True


# ----------------------------------------------------------------------
# ps: protonation states of the titratable residues
# ----------------------------------------------------------------------

# The titratable residues, under all their residue names.
TITRATABLE_RESIDUES = {
    'ASP': 'ASP', 'ASH': 'ASP', 'GLU': 'GLU', 'GLH': 'GLU',
    'HIS': 'HIS', 'HID': 'HIS', 'HIE': 'HIS', 'HIP': 'HIS',
    'LYS': 'LYS', 'LYN': 'LYS', 'ARG': 'ARG', 'ARN': 'ARG',
    'HSD': 'HIS', 'HSE': 'HIS', 'HSP': 'HIS', 'LSN': 'LYS',
}
ACIDIC_RESIDUES = ('ASP', 'GLU')
# The atoms that carry the charge of each residue.  Their centre is the
# charge centre of the residue.
CHARGED_ATOMS = {
    'ASP': ('OD1', 'OD2'),
    'GLU': ('OE1', 'OE2'),
    'HIS': ('ND1', 'NE2'),
    'LYS': ('NZ',),
    'ARG': ('NE', 'NH1', 'NH2'),
}
CHARGE_CENTRE_ATOMS = dict(CHARGED_ATOMS,
                           HIS=('CG', 'ND1', 'CD2', 'CE1', 'NE2'),
                           ARG=('CZ',))
# Burial, as defined by PROPKA 2.0 (Li, Robertson and Jensen, Proteins
# 61 (2005) 704, equation 6): a residue is buried if BURIED_ATOMS or
# more non-hydrogen protein atoms of other residues lie within
# BURIAL_RADIUS of its charge centre.  Hetero groups and water molecules are not
# counted; this reproduces the atom numbers of PROPKA 2 exactly.
BURIAL_RADIUS = 15.5            # angstroms
BURIED_ATOMS = 400
# The atom count is a coarse measure: a group in a groove at the surface
# of a large protein can have 400 atoms around it and still be in
# contact with the solvent.  The solvent-accessible area of the charged
# atoms is therefore computed as well (Shrake and Rupley, J. Mol. Biol.
# 79 (1973) 351; probe radius 1.4 angstroms, radii of Bondi, J. Phys.
# Chem. 68 (1964) 441), relative to the area of the same atoms in the
# residue on its own.  A group is buried only if the atom count says so
# and its charged atoms are less accessible than EXPOSED_FRACTION.  The
# fraction is a default of the program.
# The usual charges of metal ions, for the estimate of the net charge
# (other metals are counted as +2; iron and copper can differ).
METAL_CHARGES = {'LI': 1, 'NA': 1, 'K': 1, 'RB': 1, 'CS': 1, 'AG': 1,
                 'AL': 3, 'FE': 2, 'CU': 2}
HISTIDINE_CHARGE_NOTE = -3      # net charge at or below which doubly
                                # protonated histidines are suggested
PROBE_RADIUS = 1.4              # angstroms
SURFACE_RADII = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80}
SURFACE_RADIUS_OTHER = 1.80
SURFACE_POINTS = 96             # points on the sphere of every atom
EXPOSED_FRACTION = 0.20
# Two oppositely charged groups form an ion pair (salt bridge) if a
# nitrogen atom of the base and an oxygen atom of the acid are within
# this distance (Barlow and Thornton, J. Mol. Biol. 168 (1983) 867).
ION_PAIR_DISTANCE = 4.0         # angstroms
HETERO_BOND_DISTANCE = 1.75     # angstroms, bonded atoms of a hetero group
HBOND_DISTANCE = 3.5            # angstroms, donor to acceptor (Baker and
                                # Hubbard, Prog. Biophys. Mol. Biol. 44
                                # (1984) 97)
HBOND_STRONG = 3.2              # angstroms, a clear hydrogen bond
ACID_PAIR_DISTANCE = 2.7        # angstroms, O to O of two carboxylates
                                # that share a proton
CARBONYL_BOND = 1.30            # angstroms, a shorter C-O bond is C=O
DEFAULT_PH = 7.0
PKA_MARGIN = 1.0                # pH units: the accuracy of PROPKA
PKA_MARGIN_BURIED = 1.5         # the same, for buried residues
PS_LABEL = "protonated"         # step label of the suggested output name
PS_ORDER = ('ARG', 'LYS', 'ASP', 'GLU', 'HIS')  # order of the tables
PROPKA_FILE = "propka.out"


def sphere_points(number):
    """Points spread evenly over the unit sphere (golden spiral)."""
    points = []
    step = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(number):
        z = 1.0 - (2.0 * i + 1.0) / number
        ring = math.sqrt(max(0.0, 1.0 - z * z))
        points.append((ring * math.cos(i * step), ring * math.sin(i * step),
                       z))
    return points


SPHERE = sphere_points(SURFACE_POINTS)


def accessible_area(targets, surroundings):
    """Solvent-accessible area of some atoms (Shrake and Rupley 1973).

    `targets` and `surroundings` are lists of (x, y, z, radius); the
    targets must be among the surroundings.  Returns the summed area
    in square angstroms that the centre of a water-sized probe can
    reach on the target atoms.
    """
    total = 0.0
    for x, y, z, radius in targets:
        reach = radius + PROBE_RADIUS
        near = [(a, b, c, (r + PROBE_RADIUS) ** 2)
                for a, b, c, r in surroundings
                if (a, b, c) != (x, y, z)
                and (a - x) ** 2 + (b - y) ** 2 + (c - z) ** 2
                < (reach + r + PROBE_RADIUS) ** 2]
        free = 0
        for px, py, pz in SPHERE:
            qx, qy, qz = x + reach * px, y + reach * py, z + reach * pz
            if not any((qx - a) ** 2 + (qy - b) ** 2 + (qz - c) ** 2 < limit
                       for a, b, c, limit in near):
                free += 1
        total += 4.0 * math.pi * reach * reach * free / len(SPHERE)
    return total


def read_propka(file_name):
    """Read the pKa values of a PROPKA output file.

    Returns a dictionary that maps (residue name, residue number, chain)
    to (pKa, location); `location` is the text of PROPKA ('BURIED' or
    'SURFACE' in PROPKA 2, a percentage such as '48 %' in PROPKA 3), or
    an empty string.  Both file formats are read.  PROPKA 2 gives the
    chain identifier only in its summary, so the detailed lines, which
    carry the location, are matched to the summary lines in order.
    """
    detail = re.compile(r"^([A-Z]{3}) *(-?\d+) ?([A-Za-z])? +(-?\d+\.\d+)\*?"
                        r" +(BURIED|SUFACE|SURFACE|\d+ *%)")
    summary = re.compile(r"^ +([A-Z]{3}) *(-?\d+) ?([A-Za-z0-9])? +"
                         r"(-?\d+\.\d+) +(-?\d+\.\d+)")
    details = []
    summaries = []
    in_summary = False
    with open(file_name, "r") as handle:
        for line in handle:
            if line.startswith("SUMMARY OF THIS PREDICTION"):
                in_summary = True
            elif in_summary:
                match = summary.match(line)
                if match:
                    summaries.append((match.group(1), int(match.group(2)),
                                      match.group(3) or " ",
                                      float(match.group(4))))
                elif line.startswith("---") or line.startswith("Free"):
                    in_summary = False
            else:
                match = detail.match(line)
                if match:
                    location = match.group(5).replace("SUFACE", "SURFACE")
                    details.append((match.group(1), int(match.group(2)),
                                    match.group(3), float(match.group(4)),
                                    " ".join(location.split())))
    values = {(name, number, chain): (pka, "")
              for name, number, chain, pka in summaries}
    unused = defaultdict(list)          # summary lines, in order
    for name, number, chain, pka in summaries:
        unused[(name, number)].append((chain, pka))
    for name, number, chain, pka, location in details:
        if chain is None:
            candidates = unused.get((name, number), [])
            same = [item for item in candidates
                    if abs(item[1] - pka) < 0.006]
            if same:
                chain = same[0][0]
                candidates.remove(same[0])
            elif not summaries:
                chain = " "
            else:
                continue
        values[(name, number, chain)] = (pka, location)
    return values


def hetero_acid_groups(atoms):
    """Negatively charged oxygen atoms of the hetero groups.

    Returns a dictionary that maps the index of an oxygen atom to
    'carboxylate', 'phosphate' or 'sulfate'.  A carboxylate oxygen is
    bonded only to a carbon atom that carries two such oxygens (as in
    the propionate groups of haem); phosphate and sulfate oxygens are
    bonded only to a P or S atom.
    """
    by_residue = defaultdict(list)
    for index, atom in enumerate(atoms):
        if atom['hetero'] and not atom['water'] and not atom['metal'] \
                and atom['element'] != 'H':
            by_residue[atom['residue']].append(index)
    groups = {}
    for members in by_residue.values():
        bonded = defaultdict(list)
        for position, i in enumerate(members):
            for j in members[position + 1:]:
                if atom_distance(atoms[i], atoms[j]) < HETERO_BOND_DISTANCE:
                    bonded[i].append(j)
                    bonded[j].append(i)
        terminal = [i for i in members if atoms[i]['symbol'] == 'O'
                    and len(bonded[i]) == 1]
        for i in terminal:
            centre = bonded[i][0]
            symbol = atoms[centre]['symbol']
            if symbol == 'P':
                groups[i] = "phosphate"
            elif symbol == 'S':
                groups[i] = "sulfate"
            elif symbol == 'C' and sum(1 for j in bonded[centre]
                                       if j in terminal) == 2:
                groups[i] = "carboxylate"
    return groups


def atom_distance(atom1, atom2):
    """Distance between two atoms of parse_pdb_atoms."""
    return math.sqrt((atom1['x'] - atom2['x']) ** 2
                     + (atom1['y'] - atom2['y']) ** 2
                     + (atom1['z'] - atom2['z']) ** 2)


def hydrogen_bond_roles(atoms):
    """Classify the N and O atoms as hydrogen-bond donors and acceptors.

    Returns a dictionary that maps the index of an atom to 'D' (donor),
    'A' (acceptor) or 'DA' (both, or not known without hydrogens).
    Atoms that form no hydrogen bonds (proline N, metal ions, carbon)
    are left out.  Protein atoms are classified by residue and atom
    name; the N and O atoms of hetero groups by their number of bonded
    non-hydrogen atoms.
    """
    protein = {
        'SER': {'OG': 'DA'}, 'THR': {'OG1': 'DA'}, 'TYR': {'OH': 'DA'},
        'ASN': {'OD1': 'A', 'ND2': 'D'}, 'GLN': {'OE1': 'A', 'NE2': 'D'},
        'TRP': {'NE1': 'D'},
        'ARG': {'NE': 'D', 'NH1': 'D', 'NH2': 'D'},
        'LYS': {'NZ': 'D'}, 'LYN': {'NZ': 'DA'},
        'ASP': {'OD1': 'A', 'OD2': 'A'}, 'ASH': {'OD1': 'DA', 'OD2': 'DA'},
        'GLU': {'OE1': 'A', 'OE2': 'A'}, 'GLH': {'OE1': 'DA', 'OE2': 'DA'},
        'HIS': {'ND1': 'DA', 'NE2': 'DA'}, 'HIP': {'ND1': 'D', 'NE2': 'D'},
        'HID': {'ND1': 'D', 'NE2': 'A'}, 'HIE': {'ND1': 'A', 'NE2': 'D'},
    }
    roles = {}
    by_residue = defaultdict(list)
    acids = hetero_acid_groups(atoms)
    for index, atom in enumerate(atoms):
        symbol = atom['symbol']
        if atom['metal']:
            continue
        if atom['water']:
            if symbol == 'O':
                roles[index] = 'DA'
        elif atom['hetero']:
            by_residue[atom['residue']].append(index)
        elif atom['name'] == 'N':
            if atom['resname'].upper() != 'PRO':
                roles[index] = 'D'
        elif atom['name'] in ('O', 'OXT'):
            roles[index] = 'A'
        else:
            role = protein.get(atom['resname'].upper(), {}).get(atom['name'])
            if role:
                roles[index] = role
    for members in by_residue.values():
        if len(members) == 1:
            if atoms[members[0]]['symbol'] in ('F', 'CL', 'BR', 'I'):
                roles[members[0]] = 'A'         # halide ion
            elif atoms[members[0]]['symbol'] in ('N', 'O'):
                roles[members[0]] = 'DA'
            continue
        bonds = defaultdict(list)
        for position, i in enumerate(members):
            for j in members[position + 1:]:
                gap = atom_distance(atoms[i], atoms[j])
                if gap < HETERO_BOND_DISTANCE:
                    bonds[i].append((j, gap))
                    bonds[j].append((i, gap))
        for i in members:
            symbol = atoms[i]['symbol']
            partners = bonds[i]
            if symbol == 'O':
                if i in acids or len(partners) >= 2:
                    roles[i] = 'A'      # acid group, ether or ester
                elif len(partners) == 1 and partners[0][1] < CARBONYL_BOND:
                    roles[i] = 'A'      # carbonyl
                else:
                    roles[i] = 'DA'     # hydroxyl
            elif symbol == 'N':
                if len(partners) <= 1:
                    roles[i] = 'D'      # amine, ammonium or amide NH2
                elif len(partners) == 2:
                    roles[i] = 'DA'     # N-H or aromatic N: not known
    return roles


def analyse_titratable_residues(lines):
    """Burial, ion pairs and hydrogen bonds of Asp, Glu, His, Lys and Arg.

    Returns a list of dictionaries in file order with the keys

        'key'       (residue name, residue number, chain) as in PROPKA,
        'position'  (chain, residue number with insertion code),
        'label'     for example 'ASP A 50',
        'resname'   the residue name in the file,
        'kind'      ASP, GLU, HIS, LYS or ARG,
        'atoms'     the number of non-hydrogen protein atoms of other
                    residues within BURIAL_RADIUS of the charge centre
                    (hetero groups and waters are not counted), or None
                    if the charged atoms are missing,
        'buried'    True, False or None,
        'partners'  list of (description, distance) of the oppositely
                    charged groups within ION_PAIR_DISTANCE and the
                    metal ions within METAL_CONTACT_DISTANCE,
        'ion_pair'  True if an oppositely charged group is among them,
        'metals'    the names of the charged atoms bound to a metal ion,
        'hbonds'    for every charged atom, the list of (description,
                    distance, role) of the N and O atoms of other
                    residues within HBOND_DISTANCE, nearest first,
        'acid_pair' (description, distance, key) of a carboxylate oxygen
                    of another group within ACID_PAIR_DISTANCE of a
                    carboxylate oxygen of this Asp or Glu, or None,
        'flip'      True for a His whose ring carbons CD2 and CE1 have
                    closer polar neighbours than its nitrogens,
        'terminal'  True for the first or last residue of a chain.

    The first model is used, and of alternate locations the first one.
    """
    atoms = parse_pdb_atoms(lines)
    first_altloc = {}
    for atom in atoms:
        if atom['altloc']:
            first_altloc.setdefault(atom['residue'], atom['altloc'])
    atoms = [atom for atom in atoms if atom['element'] != 'H'
             and atom['altloc'] in ('', first_altloc.get(atom['residue']))]
    hetero_serials = {int(line[6:11]) for line in lines
                      if line.startswith("HETATM") and line[6:11].strip()
                      .lstrip('-').isdigit()}
    for atom in atoms:
        atom['hetero'] = atom['serial'] in hetero_serials \
            and atom['resname'].upper() not in STANDARD_AMINO_ACIDS

    cell = BURIAL_RADIUS
    grid = defaultdict(list)
    for index, atom in enumerate(atoms):
        grid[(int(atom['x'] // cell), int(atom['y'] // cell),
              int(atom['z'] // cell))].append(index)

    def nearby(point):
        cx, cy, cz = (int(value // cell) for value in point)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for index in grid.get((cx + dx, cy + dy, cz + dz), ()):
                        yield index

    def described(atom):
        return f"{atom['name']} of " + residue_text(
            atom['resname'], atom['chain'], atom['resid'])

    # The charged atoms of every kind of group.
    acid_atoms = {}             # atom index -> description of the group
    base_atoms = {}
    residues = {}
    chain_ends = {}             # chain -> [first residue, last residue]
    for index, atom in enumerate(atoms):
        if not atom['hetero'] and not atom['water']:
            ends = chain_ends.setdefault(atom['chain'], [atom['residue']] * 2)
            ends[1] = atom['residue']
        kind = TITRATABLE_RESIDUES.get(atom['resname'].upper())
        if kind and not atom['hetero']:
            residues.setdefault(atom['residue'], {})[atom['name']] = index
            if atom['name'] in CHARGED_ATOMS[kind]:
                label = residue_text(atom['resname'], atom['chain'],
                                     atom['resid'])
                (acid_atoms if kind in ACIDIC_RESIDUES
                 else base_atoms)[index] = label
    carboxylates = dict(acid_atoms)     # Asp, Glu and hetero carboxylates
    for index, group in hetero_acid_groups(atoms).items():
        atom = atoms[index]
        acid_atoms[index] = (f"{group} of " + residue_text(
            atom['resname'], atom['chain'], atom['resid']))
        if group == "carboxylate":
            carboxylates[index] = acid_atoms[index]
    roles = hydrogen_bond_roles(atoms)

    results = []
    for residue, names in residues.items():
        chain, resid, resname = residue
        kind = TITRATABLE_RESIDUES[resname.strip().upper()]
        try:
            number = int(resid[:4])
        except ValueError:
            continue
        current = atoms[next(iter(names.values()))]['resname'].upper()
        entry = {'key': (kind, number, chain), 'position': (chain, resid),
                 'label': residue_text(resname.strip(), chain, resid),
                 'resname': current, 'kind': kind,
                 'atoms': None, 'buried': None, 'area': None,
                 'exposure': None, 'partners': [],
                 'ion_pair': False, 'metals': [], 'hbonds': {},
                 'acid_pair': None, 'flip': False,
                 'terminal': any(residue in ends
                                 for ends in chain_ends.values())}
        results.append(entry)
        if not all(name in names for name in CHARGE_CENTRE_ATOMS[kind]):
            continue
        centre = [sum(atoms[names[name]][axis]
                      for name in CHARGE_CENTRE_ATOMS[kind])
                  / len(CHARGE_CENTRE_ATOMS[kind]) for axis in 'xyz']
        radius2 = BURIAL_RADIUS ** 2
        count = 0
        for index in nearby(centre):
            atom = atoms[index]
            if atom['residue'] != residue and not atom['hetero'] \
                    and not atom['water'] \
                    and (atom['x'] - centre[0]) ** 2 \
                    + (atom['y'] - centre[1]) ** 2 \
                    + (atom['z'] - centre[2]) ** 2 < radius2:
                count += 1
        entry['atoms'] = count
        # Accessible area of the charged atoms, in the structure (waters
        # left out) and in the residue on its own.
        def spheres(members):
            return [(atoms[i]['x'], atoms[i]['y'], atoms[i]['z'],
                     SURFACE_RADII.get(atoms[i]['symbol'],
                                       SURFACE_RADIUS_OTHER))
                    for i in members]
        charged = [names[name] for name in CHARGED_ATOMS[kind]
                   if name in names]
        reach = 2 * (max(SURFACE_RADII.values()) + PROBE_RADIUS) + 0.5
        around = set()
        for i in charged:
            for j in nearby([atoms[i][axis] for axis in 'xyz']):
                if not atoms[j]['water'] and atom_distance(
                        atoms[i], atoms[j]) < reach:
                    around.add(j)
        alone = accessible_area(spheres(charged), spheres(names.values()))
        inside = accessible_area(spheres(charged), spheres(sorted(around)))
        entry['area'] = inside
        entry['exposure'] = inside / alone if alone else 0.0
        entry['buried'] = (count >= BURIED_ATOMS
                           and entry['exposure'] < EXPOSED_FRACTION)

        # Oppositely charged groups, metal ions and hydrogen-bond
        # partners next to the charged atoms.
        opposite = base_atoms if kind in ACIDIC_RESIDUES else acid_atoms
        closest = {}
        polar_gap = {}          # shortest polar contact of every ring atom
        watched = CHARGED_ATOMS[kind] + (('CD2', 'CE1') if kind == 'HIS'
                                         else ())
        for name in watched:
            if name not in names:
                continue
            own = atoms[names[name]]
            bonds = []
            for index in nearby((own['x'], own['y'], own['z'])):
                other = atoms[index]
                if other['residue'] == residue:
                    continue
                gap = atom_distance(own, other)
                if index in roles and gap < HBOND_DISTANCE:
                    polar_gap[name] = min(gap, polar_gap.get(name, 99.0))
                if name not in CHARGED_ATOMS[kind]:
                    continue
                if index in roles and gap < HBOND_DISTANCE:
                    bonds.append((described(other), gap, roles[index]))
                    if kind == 'HIS':
                        entry.setdefault('angles', {}).setdefault(
                            name, {})[described(other)] = ring_angle(
                            name, {ring: (atoms[names[ring]]['x'],
                                          atoms[names[ring]]['y'],
                                          atoms[names[ring]]['z'])
                                   for ring in RING_ATOMS[1:6]
                                   if ring in names},
                            (other['x'], other['y'], other['z']))
                if kind in ACIDIC_RESIDUES and index in carboxylates \
                        and gap < ACID_PAIR_DISTANCE \
                        and (entry['acid_pair'] is None
                             or gap < entry['acid_pair'][1]):
                    entry['acid_pair'] = (
                        carboxylates[index], gap,
                        None if other['hetero'] else
                        (TITRATABLE_RESIDUES[other['resname'].upper()],
                         int(other['resid'][:4]), other['chain']), name)
                label = None
                if other['metal'] and gap < METAL_CONTACT_DISTANCE:
                    label = "metal ion " + residue_text(
                        other['resname'], other['chain'], other['resid'])
                    if name not in entry['metals']:
                        entry['metals'].append(name)
                elif index in opposite and gap < ION_PAIR_DISTANCE:
                    label = opposite[index]
                    entry['ion_pair'] = True
                if label and gap < closest.get(label, 99.0):
                    closest[label] = gap
            if name in CHARGED_ATOMS[kind]:
                entry['hbonds'][name] = sorted(bonds, key=lambda b: b[1])
        entry['partners'] = sorted(closest.items(), key=lambda item: item[1])
        if kind == 'HIS' and not entry['metals']:
            carbons = min(polar_gap.get('CD2', 99.0),
                          polar_gap.get('CE1', 99.0))
            nitrogens = min(polar_gap.get('ND1', 99.0),
                            polar_gap.get('NE2', 99.0))
            entry['flip'] = carbons < HBOND_STRONG < nitrogens
        if kind == 'HIS' and all(name in names for name in RING_ATOMS[:2]
                                 + CHARGED_ATOMS['HIS']):
            # The same data for the ring rotated by 180 degrees about
            # the CB-CG bond (ND1 then lies near the present CD2, and
            # NE2 near CE1).
            first, second = (tuple(atoms[names[name]][axis] for axis in 'xyz')
                             for name in RING_ATOMS[:2])
            axis = _unit(_sub(second, first))
            flipped = {'hbonds': {}, 'metals': [], 'angles': {}}
            turned = {ring: half_turn((atoms[names[ring]]['x'],
                                       atoms[names[ring]]['y'],
                                       atoms[names[ring]]['z']),
                                      second, axis)
                      for ring in RING_ATOMS[1:6] if ring in names}
            for name in CHARGED_ATOMS['HIS']:
                point = turned[name]
                bonds = []
                for index in nearby(point):
                    other = atoms[index]
                    if other['residue'] == residue:
                        continue
                    gap = distance(point, (other['x'], other['y'],
                                           other['z']))
                    if index in roles and gap < HBOND_DISTANCE:
                        bonds.append((described(other), gap, roles[index]))
                        flipped['angles'].setdefault(name, {})[
                            described(other)] = ring_angle(
                            name, turned,
                            (other['x'], other['y'], other['z']))
                    if other['metal'] and gap < METAL_CONTACT_DISTANCE \
                            and name not in flipped['metals']:
                        flipped['metals'].append(name)
                flipped['hbonds'][name] = sorted(bonds, key=lambda b: b[1])
            entry['flipped'] = flipped
            entry['flip'] = False       # replaced by the comparison
            entry['ring_bfactor'] = ring_bfactor_excess(
                [atoms[names[name]] for name in RING_ATOMS[2:6]
                 if name in names])
    return results


# The ring of histidine: the axis of a flip (CB, CG) and the atoms that
# move with it.  X-ray data do not distinguish ND1 from CD2 and NE2 from
# CE1, so the ring may have to be rotated by 180 degrees (Word et al.,
# J. Mol. Biol. 285 (1999) 1735).
RING_ATOMS = ('CB', 'CG', 'ND1', 'CD2', 'CE1', 'NE2',
              'HD1', 'HD2', 'HE1', 'HE2')
# A carbon atom refined as nitrogen (and the reverse) is compensated by
# the temperature factors: in a ring that is the wrong way round, ND1
# and NE2 have clearly higher temperature factors than CD2 and CE1.  If
# the mean of the two nitrogens exceeds the mean of the two carbons by
# more than RING_BFACTOR_EXCESS (relative to the mean of the four), the
# flipped ring receives FLIP_WEIGHT_BFACTOR.  Both values are defaults of
# the program, chosen on rings that MolProbity, Reduce and the Protein
# Preparation Wizard all flip or all keep and on neutron structures; on
# its own, the term never reaches FLIP_MARGIN.
RING_BFACTOR_EXCESS = 0.15
FLIP_WEIGHT_BFACTOR = 1
# A hydrogen bond of a ring nitrogen lies close to the direction in which
# the nitrogen points out of the ring (the direction of its hydrogen or
# lone pair).  A nitrogen of a ring that is the wrong way round still
# lies within HBOND_DISTANCE of the partner of the neighbouring carbon,
# but well off this direction.  When the two orientations of a ring are
# compared, a partner therefore counts only if the angle between this
# direction and the line from the nitrogen to the partner is at most
# RING_HBOND_ANGLE degrees.  The value is a default of the program,
# chosen on histidines of neutron structures.
RING_HBOND_ANGLE = 50.0
RING_NEIGHBOURS = {'ND1': ('CG', 'CE1'), 'NE2': ('CD2', 'CE1')}


def ring_angle(name, ring, partner):
    """Angle (degrees) between the outward direction of a ring nitrogen
    and the line from the nitrogen to `partner`.

    `ring` maps the names of the ring atoms to their coordinates; the
    outward direction runs from the midpoint of the two ring neighbours
    of the nitrogen through the nitrogen.  Returns None if a neighbour
    is missing.
    """
    try:
        first, second = (ring[other] for other in RING_NEIGHBOURS[name])
        own = ring[name]
    except KeyError:
        return None
    middle = tuple((a + b) / 2.0 for a, b in zip(first, second))
    try:
        cosine = _dot(_unit(_sub(own, middle)), _unit(_sub(partner, own)))
    except ZeroDivisionError:
        return None
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def ring_bfactor_excess(ring):
    """Relative excess of the temperature factors of the ring nitrogens.

    `ring` holds the atoms ND1, CD2, CE1 and NE2 (dictionaries with
    'name', 'bfactor' and 'occupancy').  Returns (mean of ND1 and NE2 -
    mean of CD2 and CE1) / mean of the four, or None if an atom is
    missing, a temperature factor is not positive, the four values are
    equal (not refined individually) or the occupancies differ.
    """
    values = {atom['name']: atom['bfactor'] for atom in ring}
    if len(values) != 4 or min(values.values()) <= 0.0 \
            or len(set(values.values())) == 1 \
            or len({atom['occupancy'] for atom in ring}) != 1:
        return None
    nitrogens = (values['ND1'] + values['NE2']) / 2.0
    carbons = (values['CD2'] + values['CE1']) / 2.0
    return (nitrogens - carbons) / ((nitrogens + carbons) / 2.0)


def ring_score(hbonds, metals, angles=None):
    """Evidence for one orientation of a histidine ring.

    `angles` maps each ring nitrogen to {partner: angle from
    ring_angle}; partners further than RING_HBOND_ANGLE from the
    outward direction of the nitrogen are left out.

    For each of the three states, a ring nitrogen scores as in the flip
    command: its best hydrogen bond counts FLIP_WEIGHT_STRONG or
    FLIP_WEIGHT_WEAK if the nitrogen has the matching role (a hydrogen
    for an acceptor, none for a donor); a close partner of the wrong
    kind alone counts -FLIP_WEIGHT_WEAK, and a metal ion counts
    FLIP_WEIGHT_METAL on a nitrogen without hydrogen.  Unlike for an
    amide group, a partner that can donate or accept (a water or a
    hydroxyl group) counts as well, because the alternative is a ring
    carbon, which cannot form the hydrogen bond at all.  Returns the
    score of the best state.
    """
    def in_line(name, partner):
        angle = (angles or {}).get(name, {}).get(partner)
        return angle is None or angle <= RING_HBOND_ANGLE

    best = None
    for protonated in (('ND1',), ('NE2',), ('ND1', 'NE2')):
        score = 0
        for name in CHARGED_ATOMS['HIS']:
            has_hydrogen = name in protonated
            if name in metals:
                score += (-FLIP_WEIGHT_METAL if has_hydrogen
                          else FLIP_WEIGHT_METAL)
                continue
            bonds = [bond for bond in hbonds.get(name, ())
                     if in_line(name, bond[0])]
            gains = [FLIP_WEIGHT_STRONG if gap <= HBOND_STRONG
                     else FLIP_WEIGHT_WEAK
                     for _, gap, role in bonds
                     if role == 'DA' or (role == 'A') == has_hydrogen]
            if gains:
                score += max(gains)
            elif any(gap <= HBOND_STRONG for _, gap, _ in bonds):
                score -= FLIP_WEIGHT_WEAK
        best = score if best is None else max(best, score)
    return best


def apply_ring_flips(lines, residues):
    """Rotate the rings of the histidines marked for a flip.

    The ring atoms (and their hydrogens, if present) are rotated by 180
    degrees about the CB-CG bond, which keeps the bond lengths and
    angles.  Returns (lines, number of rings rotated).
    """
    targets = {residue['position'] for residue in residues
               if residue.get('ring')}
    if not targets:
        return lines, 0
    axes = defaultdict(dict)
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if is_atom_record(line) and (line[21], line[22:27]) in targets \
                and line[12:16].strip() in RING_ATOMS[:2] \
                and line[16] in " A1":
            try:
                axes[(line[21], line[22:27])].setdefault(
                    line[12:16].strip(), line_xyz(line))
            except ValueError:
                pass
    new_lines = []
    rotated = set()
    for line in lines:
        key = (line[21], line[22:27]) if is_atom_record(line) \
            and len(line) >= 54 else None
        if key in targets and len(axes[key]) == 2 \
                and line[12:16].strip() in RING_ATOMS[2:]:
            first, second = axes[key]['CB'], axes[key]['CG']
            try:
                x, y, z = half_turn(line_xyz(line), second,
                                    _unit(_sub(second, first)))
            except ValueError:
                new_lines.append(line)
                continue
            line = f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"
            rotated.add(key)
        new_lines.append(line)
    return new_lines, len(rotated)


def propose_protonation_state(residue, ph, pka_of):
    """Propose the protonation state of one titratable residue.

    `residue` is an entry of analyse_titratable_residues with the key
    'pka' added (None if unknown); `pka_of` maps PROPKA keys to pKa
    values.  Sets residue['state'] (Amber residue name), 'oxygen' (the
    protonated oxygen of ASH or GLH, else ''), 'ask' (True if the user
    has to decide) and 'reason'.

    The rules follow the criteria reviewed for this program: the pKa is
    compared with the pH with a margin of PKA_MARGIN (PKA_MARGIN_BURIED
    for buried residues); metal coordination and ion pairs fix the
    charged state; buried residues without an ion pair are decided from
    the pKa and the hydrogen-bond partners and are left to the user.
    """
    kind = residue['kind']
    pka = residue['pka']
    buried = bool(residue['buried'])
    margin = PKA_MARGIN_BURIED if buried else PKA_MARGIN
    delta = None if pka is None else pka - ph
    above = delta is not None and delta > margin      # protonated
    below = delta is not None and delta < -margin     # deprotonated
    hbonds = residue['hbonds']
    nearest = {name: (bonds[0] if bonds else None)
               for name, bonds in hbonds.items()}
    all_bonds = [bond for bonds in hbonds.values() for bond in bonds]
    state, oxygen, ask, reason = kind, "", False, ""

    if residue['buried'] is None:
        state = residue['resname'] if residue['resname'] != 'HIS' else 'HIE'
        ask, reason = True, ("side-chain atoms are missing; rebuild them "
                             "with the 'missing' command first")
    elif kind == 'ARG':
        if residue['metals']:
            ask, reason = True, ("bound to a metal ion; a non-standard "
                                 "arginine needs its own parameters")
        elif buried and not residue['ion_pair'] and delta is not None \
                and delta < 0:
            ask, reason = True, (
                "buried without a counter-ion and predicted pKa below the "
                "pH, but buried\narginines stay charged in experiments "
                "(pKa 13.8); check for a missing ligand,\nion or water. "
                "AMBER and CHARMM have no standard neutral arginine")
        else:
            reason = "arginine is charged (pKa 13.8)"
    elif kind == 'LYS':
        acceptors = [bond for bond in all_bonds if bond[2] == 'A']
        if residue['metals']:
            ask, reason = True, ("NZ is bound to a metal ion; it needs "
                                 "special treatment")
        elif residue['ion_pair']:
            reason = "ion pair"
        elif not below:
            reason = ("pKa unknown; charged by default" if delta is None
                      else "pKa not below the pH")
        elif buried and not acceptors:
            state, ask = 'LYN', True
            reason = ("buried, predicted pKa more than "
                      f"{margin} below the pH, and no acceptor near NZ")
        else:
            ask, reason = True, (
                "predicted pKa below the pH, but "
                + ("NZ has acceptors nearby" if buried else
                   "on the surface (probably an artefact of the "
                   "prediction)"))
    elif kind in ACIDIC_RESIDUES:
        neutral = 'ASH' if kind == 'ASP' else 'GLH'
        default_oxygen = CHARGED_ATOMS[kind][1]         # OD2 or OE2
        donors = [bond for bond in all_bonds if 'D' in bond[2]]
        only_acceptors = bool(all_bonds) and all(bond[2] == 'A'
                                                 for bond in all_bonds)
        pair = residue['acid_pair']
        if residue['metals']:
            reason = "bound to a metal ion"
        elif residue['ion_pair']:
            reason = "ion pair"
            if above:
                ask, reason = True, ("ion pair, but the predicted pKa is "
                                     "above the pH; check")
        elif pair:
            other_pka = pka_of.get(pair[2]) if pair[2] else None
            ask = True
            if pka is not None and (other_pka is None or pka >= other_pka):
                state, oxygen = neutral, pair[3]
            reason = (f"carboxylate pair with {pair[0]} ({pair[1]:.2f} Å): "
                      "the two groups share a proton,\nso one of them is "
                      "protonated (usually the one with the higher pKa)")
        elif not buried:
            reason = "on the surface"
            if above:
                ask, reason = True, ("on the surface, but the predicted "
                                     "pKa is above the pH; unusual, check")
        elif below and len(donors) >= 2:
            reason = ("buried, but pKa below the pH and "
                      f"{len(donors)} possible hydrogen-bond donors nearby")
        elif above or only_acceptors:
            state, ask = neutral, True
            reason = ("buried without an ion pair; "
                      + ("predicted pKa above the pH" if above else
                         "only hydrogen-bond acceptors nearby"))
        else:
            ask = True
            reason = ("buried without an ion pair; charged if it is a "
                      "nucleophile or a general base,\nneutral if it is a "
                      "general acid in the state you model")
        if state == neutral and not oxygen:
            # Protonate the oxygen that faces an acceptor, not a donor.
            facing = [name for name in CHARGED_ATOMS[kind]
                      if nearest.get(name) and nearest[name][2] == 'A']
            free = [name for name in CHARGED_ATOMS[kind]
                    if not (nearest.get(name) and nearest[name][2] == 'D')]
            candidates = facing or free or [default_oxygen]
            oxygen = default_oxygen if default_oxygen in candidates \
                else candidates[0]
    else:                                               # histidine
        state = 'HIE'
        needs = {}              # 'H' needs a hydrogen, 'no' must not
        for name in ('ND1', 'NE2'):
            partner = nearest.get(name)
            needs[name] = ('H' if partner and partner[2] == 'A' else
                           'no' if partner and partner[2] == 'D' else '')
        acid_partner = any(
            nearest.get(name) and nearest[name][2] == 'A'
            and residue['ion_pair'] for name in ('ND1', 'NE2'))
        if len(residue['metals']) == 2:
            ask, reason = True, (
                "both ring nitrogens are bound to metal ions (a bridging "
                "imidazolate);\nthis needs its own residue and parameters")
        elif residue['metals'] == ['ND1']:
            state, reason = 'HIE', "ND1 is bound to a metal ion"
        elif residue['metals'] == ['NE2']:
            state, reason = 'HID', "NE2 is bound to a metal ion"
        elif needs['ND1'] == 'H' and needs['NE2'] == 'H':
            state = 'HIP'
            ask = not (acid_partner or (delta is not None and delta > 0))
            reason = "both ring nitrogens face hydrogen-bond acceptors"
        elif needs['ND1'] == 'H' or needs['NE2'] == 'H':
            first, second = (('ND1', 'NE2') if needs['ND1'] == 'H'
                             else ('NE2', 'ND1'))
            state = 'HID' if first == 'ND1' else 'HIE'
            reason = f"{first} faces a hydrogen-bond acceptor"
            if needs[second] == 'no':
                reason += f" and {second} a donor"
            elif above:
                ask = True
                reason += ("; the predicted pKa is above the pH, so HIP "
                           "is also possible")
        elif needs['ND1'] == 'no' and needs['NE2'] == 'no':
            ask, reason = True, ("both ring nitrogens face hydrogen-bond "
                                 "donors; check the ring orientation")
        elif needs['ND1'] == 'no' or needs['NE2'] == 'no':
            state = 'HIE' if needs['ND1'] == 'no' else 'HID'
            reason = (("ND1" if needs['ND1'] == 'no' else "NE2")
                      + " faces a hydrogen-bond donor")
            if above:
                ask = True
                reason += "; the predicted pKa is above the pH"
        elif above:
            state, ask = 'HIP', True
            reason = "no decisive hydrogen bonds; predicted pKa above the pH"
        elif below:
            reason = ("no decisive hydrogen bonds; pKa below the pH (HIE "
                      "is the favoured tautomer of free histidine)")
        else:
            ask = True
            reason = ("no decisive hydrogen bonds and "
                      + ("no pKa value" if delta is None else
                         "the pKa is close to the pH")
                      + "; HIE or HIP")
        if residue['flip']:
            ask = True
            reason += ("\nThe ring may be flipped: CD2 or CE1 has a closer "
                       "polar neighbour than ND1 and NE2")
    current = residue['resname']
    if ask and state != current and current in ('ASH', 'GLH', 'LYN', 'ARN',
                                                'HID', 'HIE', 'HIP'):
        # A state that was set earlier is kept until the user changes it.
        state = current
        oxygen = CHARGED_ATOMS[kind][1] if current in ('ASH', 'GLH') else ""
        reason = (f"{shown_name(current)} is kept as it is in the file. "
                  "The rules say: " + reason)
    if residue['terminal'] and state in ('ASH', 'GLH', 'LYN'):
        ask = True
        reason += ("\nNote: this is a chain terminus; AMBER has no "
                   f"terminal {state} residue (it would need its own "
                   "library)")
    residue.update(state=state, oxygen=oxygen, ask=ask, reason=reason)


def state_text(residue):
    """The proposed state in the chosen naming convention, with the
    protonated oxygen of a neutral Asp or Glu."""
    if residue['oxygen']:
        return f"{shown_name(residue['state'])} ({residue['oxygen']})"
    return shown_name(residue['state']) + ("/flip" if residue.get('ring')
                                           else "")


def read_pka_table(file_name):
    """Read pKa values from a delimited table with a header line.

    The table has one residue per line and columns for the chain, the
    residue name, the residue number and the pKa, separated by
    semicolons, commas or tabs; the columns are found by their names
    in the header (for example 'Chain;Type;Number;pKa' of the PypKa
    server).  Returns (label, values) with the values as in
    read_propka, or (None, {}) if the file is not such a table.
    """
    with open(file_name, "r") as handle:
        rows = [line.strip() for line in handle if line.strip()]
    if not rows:
        return None, {}
    delimiter = next((mark for mark in (';', ',', '\t')
                      if mark in rows[0]), None)
    if delimiter is None:
        return None, {}
    header = [cell.strip().strip('"').lower()
              for cell in rows[0].split(delimiter)]

    def column(*words):
        for index, cell in enumerate(header):
            compact = cell.replace(" ", "").replace("_", "")
            if any(compact == word or compact.startswith(word)
                   for word in words):
                return index
        return None

    pka = next((index for index, cell in enumerate(header)
                if "pka" in cell.replace(" ", "")), None)
    number = column("number", "resid", "residueid", "resnumb", "resnum")
    name = column("type", "resname", "residuename", "residue")
    chain = column("chain")
    if pka is None or number is None or name is None \
            or len({pka, number, name}) < 3:
        return None, {}
    values = {}
    for row in rows[1:]:
        cells = [cell.strip().strip('"') for cell in row.split(delimiter)]
        try:
            key = (canonical_resname(cells[name].upper()),
                   int(cells[number]),
                   (cells[chain] if chain is not None and cells[chain]
                    else " ")[0])
            values[key] = (float(cells[pka]), "")
        except (ValueError, IndexError):
            continue
    label = ("PypKa" if header == ['chain', 'type', 'number', 'pka']
             else os.path.splitext(os.path.basename(file_name))[0])
    return label, values


def canonical_resname(name):
    """The residue name under which a titratable residue is matched."""
    name = CANONICAL_NAMES.get(name, name)
    return TITRATABLE_RESIDUES.get(name, name)


def read_pka_file(file_name):
    """Read a pKa file of any supported kind.

    Supported are the output of PROPKA 2 and PROPKA 3 (also inside the
    log file of the PDB2PQR server) and delimited tables such as the
    csv file of the PypKa server.  Returns (label, values).
    """
    label, values = read_pka_table(file_name)
    if values:
        return label, values
    values = read_propka(file_name)
    if not values:
        return None, {}
    version = 3 if any(location.endswith('%')
                       for _, location in values.values()) else 2
    return f"PROPKA {version}", values


def combined_pka(values, ph):
    """One pKa from the values of several sources, for the decisions.

    A pKa is decisive only if all sources agree, so the value nearest
    to the pH is used; if the sources lie on opposite sides of the pH,
    the pH itself is returned (never decisive).  Returns (pKa, True if
    the sources lie on opposite sides).
    """
    known = [value for value in values if value is not None]
    if not known:
        return None, False
    if min(known) < ph < max(known):
        return ph, True
    return min(known, key=lambda value: abs(value - ph)), False


def net_charge(lines, residues):
    """Estimate of the net charge from the assigned states.

    Returns (protein, metals, notes): the charge of the protein
    residues (Arg, Lys and HIP +1; Asp, Glu and CYM -1; the two termini
    of a chain cancel), the summed charge of the metal ions with the
    charges of METAL_CHARGES, and remarks on what is not included.
    """
    protein = 0
    for residue in residues:
        state = residue['state']
        if state in ('ARG', 'LYS', 'HIP'):
            protein += 1
        elif state in ('ASP', 'GLU'):
            protein -= 1
    thiolates, metals, others = set(), defaultdict(int), set()
    seen = set()
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if not is_atom_record(line):
            continue
        name = canonical_name(line).upper()
        key = (line[21], line[22:27], name)
        if key in seen:
            continue
        seen.add(key)
        symbol = (line[76:78].strip() or line[12:16].strip()).upper()
        if name == 'CYM':
            thiolates.add(key)
        elif line.startswith("HETATM") and name not in WATER_RESIDUES \
                and name not in STANDARD_AMINO_ACIDS:
            if symbol in METAL_ELEMENTS and line[12:16].strip().upper() \
                    == name:
                metals[symbol] += 1
            else:
                others.add(name)
    protein -= len(thiolates)
    metal_charge = sum(METAL_CHARGES.get(symbol, 2) * number
                       for symbol, number in metals.items())
    notes = []
    if metals:
        notes.append("metal ions: " + ", ".join(
            f"{number} {symbol.capitalize()}"
            f"({METAL_CHARGES.get(symbol, 2):+d})"
            for symbol, number in sorted(metals.items())))
    if others:
        notes.append("not included: the hetero groups "
                     + ", ".join(sorted(others)))
    return protein, metal_charge, notes


def describe_titratable_residue(residue, ph):
    """Lines that describe one titratable residue for the user."""
    location = ("location unknown" if residue['buried'] is None else
                f"{'buried' if residue['buried'] else 'surface'} "
                f"({residue['atoms']} atoms; charged atoms "
                f"{residue['exposure']:.0%} exposed)")
    pka = ("no pKa value" if residue['pka'] is None else
           f"pKa {residue['pka']:.2f} (pH {ph:.1f})")
    lines = [f"{residue['label']}   {location}   {pka}"]
    if len(residue.get('pkas', ())) > 1:
        values = ", ".join(
            f"{label} " + ("-" if value is None else f"{value:.2f}")
            for label, value in residue['pkas'])
        lines[0] = f"{residue['label']}   {location}   pH {ph:.1f}"
        lines.append(f"    pKa: {values}"
                     + ("  (opposite sides of the pH: not decisive)"
                        if residue.get('split') else ""))
    partners = "; ".join(f"{label} ({gap:.2f} Å)"
                         for label, gap in residue['partners']) or "none"
    lines.append(f"    Ion pairs and metal ions: {partners}")
    lines.append(f"    Hydrogen-bond partners (within {HBOND_DISTANCE} Å):")
    roles = {'D': "donor", 'A': "acceptor", 'DA': "donor or acceptor"}
    for name, bonds in residue['hbonds'].items():
        text = "; ".join(f"{label} ({gap:.2f} Å, {roles[role]})"
                         for label, gap, role in bonds[:4]) or "none"
        lines.append(f"      {name:<3}: {text}")
    if not residue['hbonds']:
        lines.append("      (the charged atoms are missing)")
    if residue.get('ring_scores'):
        deposited, flipped = residue['ring_scores']
        lines.append(
            "    Ring orientation: "
            + ("FLIPPED by 180° (ND1 and NE2 are listed in their new "
               "places)" if residue.get('ring') else "as deposited")
            + f"\n        score of the deposited ring: "
            f"{deposited}; of the flipped ring: {flipped}"
            + (f"\n        (the flipped ring includes "
               f"{FLIP_WEIGHT_BFACTOR} for the temperature factors: "
               f"those of ND1 and NE2 are "
               f"{100 * residue['ring_bfactor']:.0f}% higher than "
               f"those of CD2 and CE1)"
               if residue.get('ring_bonus') else ""))
    reason = residue['reason'].replace("\n", "\n        ")
    lines.append(f"    Proposed: {state_text(residue)}\n        {reason}")
    return lines


def apply_protonation_states(lines, residues):
    """Rename the titratable residues and return the new lines.

    For ASH or GLH protonated on OD1 or OE1, the coordinates of the two
    carboxylate oxygens are exchanged, because Amber puts the hydrogen
    on OD2 or OE2.  Hydrogen atoms that the new state does not have are
    removed.  Returns (lines, number of residues renamed, number of
    oxygen pairs exchanged, number of hydrogen atoms removed).
    """
    absent = {'HID': ('HE2',), 'HIE': ('HD1',), 'ASP': ('HD1', 'HD2'),
              'GLU': ('HE1', 'HE2'), 'LYN': ('HZ1',), 'ASH': ('HD1',),
              'GLH': ('HE1',)}
    states = {residue['position']: residue for residue in residues}
    renamed = set()
    removed_serials = set()
    swaps = defaultdict(dict)   # (record, position, altloc) -> name: index
    new_lines = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM", "ANISOU", "TER")) \
                and len(line) >= 27 \
                and line[17:20].upper() in TITRATABLE_RESIDUES \
                and (line[21], line[22:27]) in states:
            residue = states[(line[21], line[22:27])]
            state = residue['state']
            name = line[12:16].strip()
            if not line.startswith("TER") and name in absent.get(state, ()):
                if is_atom_record(line):
                    removed_serials.add(line[6:11].strip())
                continue
            new_name = written_name(state)
            if line[17:21].strip() != new_name:
                renamed.add(residue['position'])
                line = with_residue_name(line, new_name)
            pair = CHARGED_ATOMS[residue['kind']]
            if residue['oxygen'] == pair[0] and name in pair:
                swaps[(line[:6], residue['position'],
                       line[16])][name] = len(new_lines)
        new_lines.append(line)
    exchanged = set()
    for (_, position, _), found in swaps.items():
        if len(found) == 2:
            first, second = found.values()
            new_lines[first], new_lines[second] = (
                new_lines[first][:27] + new_lines[second][27:],
                new_lines[second][:27] + new_lines[first][27:])
            exchanged.add(position)
    new_lines = remove_conect_references(new_lines, removed_serials)
    return new_lines, len(renamed), len(exchanged), len(removed_serials)


def protonation_summary(ph, residues, propka_version, others=()):
    """Manuscript text and report sections on the protonation states.

    `propka_version` is 2, 3 or 0 (no PROPKA file).  Returns
    (sentences, details): the sentences describe the assignment in
    words, and the details list the states and the criteria.
    """
    chains = {residue['position'][0] for residue in residues}
    several = len(chains) > 1
    by_state = defaultdict(list)
    for residue in residues:
        by_state[residue['state']].append(residue)
    total = {kind: sum(1 for residue in residues if residue['kind'] == kind)
             for kind in PS_ORDER}

    def listed(word, members):
        return residue_numbers(word, [residue['position']
                                      for residue in members], several)

    propka = {2: " and with the pKa values predicted by PROPKA "
                 "[@propka2a][@propka2b]",
              3: " and with the pKa values predicted by PROPKA "
                 "[@propka3a][@propka3b]"}.get(propka_version, "")
    if others:
        names = joined(label + (" [@pypka]" if label == "PypKa" else "")
                       for label in others)
        propka = (propka + " and " + names if propka else
                  " and with the pKa values predicted by " + names)
        propka += (" (a pKa was taken as decisive only if all sources "
                   "agreed)" if propka_version or len(others) > 1 else "")
    sentences = [
        "The protonation states of the titratable residues (Arg, Lys, "
        "Asp, Glu and His) were assigned{tool} "
        f"for pH {ph:.1f}, by considering the solvent "
        "exposure of each residue (on the surface or buried "
        "[@propka2a]), the possible formation of ion pairs [@ionpair], "
        "the coordination to metal ions and the hydrogen-bond pattern "
        "around the titratable atoms [@hbond]" + propka + ".",
        "Arg, Lys, Asp and Glu residues were taken as charged if they "
        "are solvent-exposed, bound to a metal ion or involved in an ion "
        "pair with a group of the opposite charge; buried residues "
        "without such a partner were examined individually, because the "
        "protonation states of such residues can be decisive for the "
        "results [@jafari]."]
    # Arg, Lys, Asp and Glu: the rule and the exceptions.
    exceptions = []
    for neutral, word, text in (('ARN', "Arg", "neutral"),
                                ('LYN', "Lys", "neutral"),
                                ('ASH', "Asp", "protonated"),
                                ('GLH', "Glu", "protonated")):
        members = by_state[neutral]
        if members:
            where = ""
            if neutral in ('ASH', 'GLH'):
                where = " on " + joined(
                    residue['oxygen'] for residue in members)
                if len({residue['oxygen'] for residue in members}) == 1:
                    where = f" on {members[0]['oxygen']}"
            exceptions.append(
                f"{listed(word, members)} "
                f"{'was' if len(members) == 1 else 'were'} {text}{where}")
    present = [word for kind, word in (('ARG', "Arg"), ('LYS', "Lys"),
                                       ('ASP', "Asp"), ('GLU', "Glu"))
               if total[kind]]
    if present:
        if exceptions:
            sentences.append(
                f"With these rules, the {joined(present)} residues were "
                f"charged, except that {joined(exceptions)}.")
        else:
            sentences.append(f"With these rules, all {joined(present)} "
                             "residues were found to be charged.")
    parts = []
    for state, text in (('HID', "protonated on ND1"),
                        ('HIE', "protonated on NE2"),
                        ('HIP', "doubly protonated on both ND1 and NE2")):
        members = by_state[state]
        if members:
            parts.append(f"{listed('His', members)} "
                         f"{'was' if len(members) == 1 else 'were'} {text}")
    if parts:
        sentences.append(("; ".join(parts[:-1]) + "; and " + parts[-1]
                          if len(parts) > 2 else joined(parts)) + ".")

    charge = sum({'ARG': 1, 'LYS': 1, 'HIP': 1, 'ASP': -1, 'GLU': -1}
                 .get(residue['state'], 0) for residue in residues)
    title = CONVENTION_TITLES[SETTINGS['convention']]
    details = [f"Assigned states ({title} residue names)", ""]
    for kind in PS_ORDER:
        for state in sorted({residue['state'] for residue in residues
                             if residue['kind'] == kind}):
            members = by_state[state]
            details += wrap_text(
                f"{shown_name(state)} ({len(members)}): "
                + ", ".join(residue_text("", *residue['position'])
                            + (f" ({residue['oxygen']})"
                               if residue['oxygen'] else "")
                            for residue in members), indent=4)
    details += ["", f"Sum of the charges of these residues: {charge:+d} "
                "(the chain termini, metal ions, other", "residues and "
                "hetero groups are not included).", "", "Criteria", ""]
    criteria = [
        "General principle: charged residues normally lie on the protein "
        "surface. A buried charge is accepted only if the residue is "
        "bound to a metal ion, forms an ion pair with an oppositely "
        "charged group, or has a catalytic role [@jafari].",
        "pKa and pH: the predicted pKa is compared with the pH of the "
        "simulated system. Because the predictions are accurate to about "
        "1 pH unit (root-mean-square deviations from experiment: 0.8 "
        "to 0.9 for Asp and Glu, 0.7 for Lys and 1.0 to 1.4 for His, "
        "for PROPKA 3 and PROPKA 2) "
        f"[@propka3a], a pKa within {PKA_MARGIN} unit of the pH "
        f"({PKA_MARGIN_BURIED} for buried residues) is not decisive, and "
        "the residue is decided by inspection.",
        f"Buried residue: {BURIED_ATOMS} or more non-hydrogen protein "
        f"atoms of other residues within {BURIAL_RADIUS} Å of the charge "
        "centre [@propka2a] and charged atoms that are less than "
        f"{EXPOSED_FRACTION:.0%} accessible to the solvent (accessible "
        "area relative to that in the residue on its own [@sasa]; water "
        "molecules left out).",
        f"Ion pair: an oppositely charged group within {ION_PAIR_DISTANCE} "
        "Å, nitrogen to oxygen [@ionpair]. Metal coordination: a metal "
        f"ion within {METAL_CONTACT_DISTANCE} Å of a charged atom.",
        "Hydrogen bonds: N and O atoms of other residues within "
        f"{HBOND_DISTANCE} Å of the titratable atoms (the distance "
        "criterion for structures without hydrogen atoms; angles are not "
        "tested), classified as donors or acceptors [@hbond].",
        "Arg: always protonated; buried arginines remain charged "
        "(pKa 13.8) [@arg1][@arg2].",
        "Lys: protonated, unless it is buried without an ion pair, has a "
        "pKa below the pH and has no hydrogen-bond acceptor near NZ "
        "(neutral, LYN) [@lys].",
        "Asp and Glu: deprotonated if bound to a metal ion, in an ion "
        "pair or on the surface. A buried residue without an ion pair is "
        "protonated (ASH, GLH) if its pKa is above the pH, if it has only "
        "hydrogen-bond acceptors nearby, if it shares a proton with "
        f"another carboxylate group (O-O below {ACID_PAIR_DISTANCE} Å), "
        "or if it is a general acid in the state that is modelled. The "
        "proton is placed on the oxygen that faces a hydrogen-bond "
        "acceptor.",
        "His: HIE if ND1 is bound to a metal ion and HID if NE2 is. "
        "Otherwise a ring nitrogen that faces a hydrogen-bond acceptor "
        "carries the hydrogen and one that faces a donor does not: HID "
        "(ND1), HIE (NE2) or HIP (both). Without decisive hydrogen bonds, "
        "HIP if the pKa is above the pH, and otherwise HIE, the tautomer "
        "that is favoured 4:1 in free histidine [@his2]; in proteins, the "
        "tautomer depends on the environment of the ring [@his]. The "
        "nitrogen and carbon atoms of the ring cannot be distinguished "
        "in the electron density [@flip], so the ring rotated by 180 "
        "degrees about the CB-CG bond was examined as well; a flip was "
        f"proposed only if it scored better by {FLIP_MARGIN} or more "
        "(hydrogen bonds and metal contacts of ND1 and NE2, counted as "
        "for the amide groups, with waters and hydroxyl groups counted "
        "as partners and only partners within "
        f"{RING_HBOND_ANGLE:.0f}° of the direction in which the nitrogen "
        f"points out of the ring; {FLIP_WEIGHT_BFACTOR} was added for the flipped "
        "ring if the temperature factors of ND1 and NE2 exceeded those "
        f"of CD2 and CE1 by more than {100 * RING_BFACTOR_EXCESS:.0f}%, "
        "as expected when nitrogen and carbon atoms are exchanged), and "
        "was left to the user to confirm.",
    ]
    for item in criteria:
        item = re.sub(r"\b(ASH|GLH|HID|HIE|HIP|LYN)\b",
                      lambda match: shown_name(match.group(1)), item)
        details += wrap_text("- " + item, indent=2)
    return sentences, details


def cmd_ps(pdb_file, text):
    """Assign the protonation states of the titratable residues.

    For Asp, Glu, His, Lys and Arg, the command collects the pKa (from
    a PROPKA output file), the location (surface or buried), the ion
    pairs, the metal ions and the hydrogen-bond partners, proposes an
    Amber residue name, lets the user review the proposals and renames
    the residues.  Returns the name of the file written, or None.
    """
    lines = text.split("\n")
    residues = analyse_titratable_residues(lines)
    if not residues:
        print("The structure has no Asp, Glu, His, Lys or Arg residues.")
        return None

    print("\nProtonation states of the titratable residues Asp, Glu, His, "
          "Lys and Arg. The\nproposals are based on:")
    print("  pKa       Read from one or more pKa files (PROPKA or PypKa; see "
          "below) and\n            compared with the pH.")
    print(f"            Within {PKA_MARGIN} pH unit of the pH "
          f"({PKA_MARGIN_BURIED} for buried residues), a pKa is not\n"
          "            decisive.")
    print(f"  Buried    {BURIED_ATOMS} or more non-hydrogen protein "
          f"atoms of other residues within\n            {BURIAL_RADIUS} Å "
          "of the charge centre (the PROPKA 2 rule), and charged atoms\n"
          f"            that are less than {EXPOSED_FRACTION:.0%} "
          "accessible to the solvent.")
    print(f"  Ion pair  An oppositely charged group within "
          f"{ION_PAIR_DISTANCE} Å (N to O), or a metal ion\n"
          f"            within {METAL_CONTACT_DISTANCE} Å.")
    print(f"  H-bonds   N and O atoms of other residues within "
          f"{HBOND_DISTANCE} Å of the charged atoms,\n            as "
          "donors, acceptors or both.")
    convention = choose_convention()
    print(f"The residue names of the {CONVENTION_TITLES[convention]} "
          "convention are used below.")

    print("\nThe pH to enter is the pH of the system you are going to "
          "simulate (the conditions\nof the experiment you model, for "
          "example pH 7 for physiological conditions). It\nis not the pH "
          "at which the crystals were grown: the protonation states must "
          "be\nthose of the simulated system, and the pKa values are "
          "compared with this pH.")
    crystal_ph = re.search(r"^REMARK 2[0-9]0\s+PH\s*:\s*(\S+)", text,
                           re.MULTILINE)
    crystal_ph = crystal_ph.group(1) if crystal_ph else ""
    if crystal_ph and crystal_ph.upper() != "NULL":
        print(f"For comparison, the crystals were grown at pH {crystal_ph}. "
              "If this is far from your pH,\nhydrogen bonds seen in the "
              "crystal may belong to other protonation states.")
    else:
        crystal_ph = ""
    while True:
        answer = ask(f"Enter the pH of the system to be simulated "
                     f"(default: {DEFAULT_PH}): ", str(DEFAULT_PH))
        try:
            ph = float(answer)
        except ValueError:
            ph = -1.0
        if 0.0 <= ph <= 14.0:
            break
        print("Please enter a pH between 0 and 14.")

    propka = {}
    sources = []                # (label, values) of every pKa file
    print("pKa files that can be read: the output of PROPKA 2 or PROPKA 3 "
          "(also the log file of\nthe PDB2PQR server, which contains it) "
          "and the csv file of the PypKa server\n(https://pypka.org). You "
          "can give several files; their values are shown side by side.")
    while True:
        if not sources:
            name = ask(f"Enter the name of the PROPKA output file (default: "
                       f"{PROPKA_FILE}, 0 = continue\nwithout pKa values): ",
                       PROPKA_FILE)
            if name == '0':
                break
        else:
            name = ask("Enter the name of another pKa file (press Enter if "
                       "there is none): ")
            if not name:
                break
        try:
            label, values = read_pka_file(name)
        except (OSError, UnicodeDecodeError) as error:
            print(f"Error: cannot read '{name}' ({error}).")
            continue
        if not values:
            print(f"Error: no pKa values were found in '{name}'. Is it a "
                  "PROPKA output file or a pKa table?")
            continue
        used = [other for other, _ in sources]
        if label in used:
            label = f"{label} ({sum(1 for o in used if o.startswith(label)) + 1})"
        sources.append((label, values))
        print(f"Read {len(values)} pKa values from '{name}' ({label}).")
    propka = next((values for label, values in sources
                   if label.startswith("PROPKA")), {})

    # Match the pKa values to the residues.  A structure without chain
    # identifiers is matched by residue name and number.
    for residue in residues:
        residue['pkas'] = []
        residue['propka'] = ""
    for label, values in sources:
        by_number = defaultdict(list)
        for key in values:
            by_number[key[:2]].append(key)
        matched = 0
        without = []
        # A source without any Arg value does not titrate arginine.
        no_arg = not any(key[0] == 'ARG' for key in values)
        expected = sum(1 for residue in residues
                       if not (no_arg and residue['kind'] == 'ARG'))
        for residue in residues:
            key = residue['key']
            if key not in values and len(by_number[key[:2]]) == 1:
                key = by_number[key[:2]][0]
            pka, location = values.get(key, (None, ""))
            residue['pkas'].append((label, pka))
            if values is propka:
                residue['propka'] = location
            matched += pka is not None
            if pka is None and not (no_arg and residue['kind'] == 'ARG'):
                without.append(residue['label'])
        name = "PROPKA" if len(sources) == 1 and values is propka else label
        if len(sources) == 1:
            print(f"pKa values read: {len(values)}; matched to titratable "
                  f"residues of the structure: {matched} of "
                  f"{len(residues)}.")
        else:
            print(f"{label}: matched to titratable residues of the "
                  f"structure: {matched} of {expected}"
                  + (" (this source gives no values for Arg)." if no_arg
                     else "."))
        if without:
            print(f"Residues without a pKa value in the {name} file: "
                  + ", ".join(without[:MAX_LISTED])
                  + (", ..." if len(without) > MAX_LISTED else ""))
        if matched < 0.9 * expected:
            print(f"Warning: many residues have no pKa value. Check that "
                  f"the {name} file was made\nfrom this structure (same "
                  "chain identifiers and residue numbers).")
    for residue in residues:
        residue['pka'], residue['split'] = combined_pka(
            [pka for _, pka in residue['pkas']], ph)
    pka_of = {}
    for key in {key for _, values in sources for key in values}:
        pka_of[key] = combined_pka(
            [values[key][0] for _, values in sources if key in values],
            ph)[0]
    # Listed by residue type, then by chain and residue number.
    residues.sort(key=lambda residue: PS_ORDER.index(residue['kind']))
    for residue in residues:
        propose_protonation_state(residue, ph, pka_of)
    if len(sources) > 1:
        # The proposal with each source on its own: a residue is also
        # marked if any single source marks it or leads to another state.
        for number, (label, values) in enumerate(sources):
            own = {key: value[0] for key, value in values.items()}
            for residue in residues:
                if residue['pkas'][number][1] is None:
                    continue
                trial = dict(residue, pka=residue['pkas'][number][1])
                propose_protonation_state(trial, ph, own)
                if trial['state'] != residue['state']:
                    residue['ask'] = True
                    residue['reason'] += (
                        f"\nwith the pKa of {label} alone: "
                        f"{shown_name(trial['state'])}")
                elif trial['ask'] and not residue['ask']:
                    residue['ask'] = True
                    residue['reason'] += (
                        f"\nmarked because of the pKa of {label}: "
                        + trial['reason'].split("\n")[0])

    def set_ring(residue, flip_it):
        """Use the deposited or the flipped ring of a histidine and
        propose its state again."""
        if bool(residue.get('ring')) != flip_it:
            other = residue['flipped']
            residue['flipped'] = {'hbonds': residue['hbonds'],
                                  'metals': residue['metals'],
                                  'angles': residue.get('angles', {})}
            residue['hbonds'], residue['metals'] = (other['hbonds'],
                                                    other['metals'])
            residue['angles'] = other.get('angles', {})
            residue['ring'] = flip_it
        propose_protonation_state(residue, ph, pka_of)
        residue['ask'] = True
        if flip_it:
            residue['reason'] = (
                "the flipped ring has better hydrogen bonds than the "
                "deposited one; in the flipped ring:\n" + residue['reason'])

    # Histidine rings: X-ray data do not distinguish the ring nitrogens
    # from the ring carbons.  As in the flip command, a flip is proposed
    # only if the flipped ring is better by FLIP_MARGIN or more, and it
    # is always shown to the user.
    for residue in residues:
        residue['ring'] = False
        if residue['kind'] == 'HIS' and residue.get('flipped'):
            excess = residue.get('ring_bfactor')
            residue['ring_bonus'] = FLIP_WEIGHT_BFACTOR \
                if excess is not None and excess > RING_BFACTOR_EXCESS \
                else 0
            residue['ring_scores'] = (
                ring_score(residue['hbonds'], residue['metals'],
                           residue.get('angles')),
                ring_score(residue['flipped']['hbonds'],
                           residue['flipped']['metals'],
                           residue['flipped'].get('angles'))
                + residue['ring_bonus'])
            if residue['ring_scores'][1] - residue['ring_scores'][0] \
                    >= FLIP_MARGIN:
                set_ring(residue, True)

    def location(residue):
        if residue['buried'] is None:
            return "unknown"
        return "buried" if residue['buried'] else "surface"

    several = len(sources) > 1

    def row(residue):
        pka = "" if residue['pka'] is None else f"{residue['pka']:.2f}"
        if several:
            pka = " ".join(f"{'' if value is None else format(value, '.2f'):>8}"
                           for _, value in residue['pkas'])
            pka += " !" if residue['split'] else "  "
        partners = "; ".join(label for label, _ in residue['partners']) \
            or "-"
        if len(partners) > 30:
            partners = partners[:27] + "..."
        return (f"{residue['label']:<11} {pka:>6}  {location(residue):<8} "
                f"{partners:<30} {state_text(residue):<10}"
                f"{' decide' if residue['ask'] else ''}")

    pka_header = f"{'pKa':>6}"
    if several:
        pka_header = " ".join(f"{label[:8]:>8}" for label, _ in sources) + "  "
    header = (f"{'Residue':<11} {pka_header}  {'Location':<8} "
              f"{'Ion pairs and metal ions':<30} Proposed")

    def print_table():
        print(f"\nTitratable residues of '{pdb_file}': {len(residues)} "
              f"(pH {ph:.1f})")
        print(header)
        for residue in residues:
            print(row(residue))
        changes = sum(1 for r in residues if r['state'] != r['resname'])
        print(f"\nResidues to be renamed: {changes}. Residues that need "
              f"your decision (marked 'decide'): "
              f"{sum(1 for r in residues if r['ask'])}.")

    def print_charge():
        protein, metal_charge, notes = net_charge(lines, residues)
        counts = {kind: sum(1 for r in residues if r['state'] == kind)
                  for kind in ('ARG', 'LYS', 'HIP', 'ASP', 'GLU')}
        print("\n" + "\n".join(wrap_text(
            f"Estimated net charge of the protein with these states: "
            f"{protein:+d} ({counts['ARG']} Arg, {counts['LYS']} Lys and "
            f"{counts['HIP']} doubly protonated His; {counts['ASP']} Asp "
            f"and {counts['GLU']} Glu, and the deprotonated Cys residues; "
            "the two termini of a chain cancel).")))
        if metal_charge:
            print("\n".join(wrap_text(
                f"With the metal ions: {protein + metal_charge:+d} ("
                + "; ".join(notes) + ").")))
        elif notes:
            print("\n".join(wrap_text("(" + "; ".join(notes) + ".)")))
        total = protein + metal_charge
        open_his = [r for r in residues if r['kind'] == 'HIS'
                    and r['state'] in ('HID', 'HIE') and not r['metals']
                    and (r['ask'] or "no decisive" in r['reason'])]
        if total <= HISTIDINE_CHARGE_NOTE and open_his:
            print("\n".join(wrap_text(
                "The system is negatively charged. If you want to reduce "
                "the charge, the following His residues have no decisive "
                "hydrogen bonds and no metal ion, so they can be made "
                f"doubly protonated ({shown_name('HIP')}) if their "
                "surroundings allow it: "
                + ", ".join(r['label'] for r in open_his) + ". Use 'a' "
                "below to go through the residues. The charge is a "
                "secondary consideration: counter-ions neutralise the "
                "system in the simulation.")))

    print_table()
    split = [r for r in residues if r.get('split')]
    if several:
        print("\n".join(wrap_text(
            "The pKa columns are, in this order: "
            + ", ".join(label for label, _ in sources) + ". A pKa is taken "
            "as decisive only if all sources agree, so the value nearest "
            "to the pH is used for the proposals."
            + (f" For {len(split)} residues (marked !), the sources lie "
               "on opposite sides of the pH, so the pKa does not decide: "
               + ", ".join(r['label'] for r in split[:MAX_LISTED])
               + (", ..." if len(split) > MAX_LISTED else "") + "."
               if split else " The sources lie on the same side of the "
               "pH for all residues."))))
    rings = [r for r in residues if r.get('ring')]
    if rings:
        print("\n".join(wrap_text(
            f"Histidine rings proposed to be flipped by 180° (marked "
            f"/flip): {len(rings)} ("
            + ", ".join(r['label'] for r in rings) + "). X-ray data do "
            "not distinguish the ring nitrogens from the ring carbons; "
            "for these residues, the flipped ring has clearly better "
            "hydrogen bonds or metal contacts. They are shown for your "
            "decision.")))
    print_charge()
    exposed = [r for r in residues if r['atoms'] is not None
               and r['atoms'] >= BURIED_ATOMS and not r['buried']]
    if exposed:
        print("\n".join(wrap_text(
            f"Residues with {BURIED_ATOMS} or more atoms around them "
            "that are treated as surface residues, because their "
            f"charged atoms are {EXPOSED_FRACTION:.0%} or more exposed "
            f"to the solvent: {len(exposed)} ("
            + ", ".join(r['label'] for r in exposed[:MAX_LISTED])
            + (", ..." if len(exposed) > MAX_LISTED else "") + ").")))
    compared = [r for r in residues if r['atoms'] is not None
                and r['propka'] in ("BURIED", "SURFACE")]
    if compared:
        # PROPKA 2 decides by the number of atoms alone.
        differ = [r for r in compared
                  if (r['atoms'] >= BURIED_ATOMS)
                  != (r['propka'] == "BURIED")]
        print(f"Atom count compared with PROPKA for {len(compared)} "
              f"residues: {len(compared) - len(differ)} agree, "
              f"{len(differ)} differ"
              + (": " + ", ".join(r['label'] for r in differ[:MAX_LISTED])
                 if differ else "") + ".")

    # The states that can be chosen in the review (AMBER names; they
    # are shown and written in the chosen convention).
    choices = {'ASP': {'c': ('ASP', ''), '1': ('ASH', 'OD1'),
                       '2': ('ASH', 'OD2')},
               'GLU': {'c': ('GLU', ''), '1': ('GLH', 'OE1'),
                       '2': ('GLH', 'OE2')},
               'HIS': {'d': ('HID', ''), 'e': ('HIE', ''),
                       'p': ('HIP', '')},
               'LYS': {'c': ('LYS', ''), 'n': ('LYN', '')},
               'ARG': {'c': ('ARG', ''), 'n': ('ARN', '')}}
    while True:
        waiting = [r for r in residues if r['ask']]
        if waiting:
            answer = ask(f"\nReview the proposals? [d = the {len(waiting)} "
                         "residues that need a decision, a = all residues,"
                         "\ny = accept the table as it is, n = cancel] "
                         "(d) ", 'd').lower()
        else:
            answer = ask("\nReview the proposals? [a = all residues, y = "
                         "accept the table as it is, n = cancel] (y) ",
                         'y').lower()
        if answer in ('y', 'n'):
            break
        if answer not in ('d', 'a'):
            print("Please answer d, a, y or n.")
            continue
        chosen = waiting if answer == 'd' else residues
        print("\nThe residues are shown one by one. Press Enter to accept "
              "the proposal, enter one\nof the letters shown to change it, "
              "or enter a to accept all that follow.")
        for number, residue in enumerate(chosen, 1):
            print(f"\n[{number}/{len(chosen)}] "
                  + "\n".join(describe_titratable_residue(residue, ph)))
            options = choices[residue['kind']]
            if residue['kind'] == 'HIS':
                protein, metal_charge, _ = net_charge(lines, residues)
                print(f"    Net charge of the system with the present "
                      f"states: {protein + metal_charge:+d}")
            menu = ", ".join(
                f"{letter} = {shown_name(state)}"
                + (f" on {oxygen}" if oxygen else "")
                for letter, (state, oxygen) in options.items())
            can_flip = residue['kind'] == 'HIS' and residue.get('flipped')
            while True:
                extra = ""
                if can_flip:
                    extra = (", f = use the deposited ring"
                             if residue['ring'] else ", f = flip the ring")
                reply = ask(f"    Accept {state_text(residue)}? [Enter = "
                            f"yes, {menu}{extra}] ").lower()
                if reply == 'f' and can_flip:
                    set_ring(residue, not residue['ring'])
                    print("\n" + "\n".join(
                        describe_titratable_residue(residue, ph)))
                    continue
                if reply in ('', 'y', 'a') or reply in options:
                    break
                print("    Please press Enter or enter one of the letters "
                      "shown.")
            if reply == 'a':
                for other in chosen[number - 1:]:
                    other['ask'] = False
                break
            if reply in options \
                    and options[reply] != (residue['state'],
                                           residue['oxygen']):
                residue['state'], residue['oxygen'] = options[reply]
                residue['reason'] = "chosen by the user"
                if residue['state'] == 'ARN':
                    print("    Note: AMBER and CHARMM have no standard "
                          "neutral arginine (you must supply your\n    "
                          "own residue); in GROMACS, ARGN exists in the "
                          "GROMOS and OPLS-AA force fields.")
            residue['ask'] = False
        print_table()
        print_charge()
    if answer == 'n':
        print("The residues have not been changed.")
        return None

    new_lines, renamed, exchanged, removed = apply_protonation_states(
        lines, residues)
    new_lines, rotated = apply_ring_flips(new_lines, residues)
    out_pdb = None
    if not (renamed or exchanged or removed or rotated):
        print("\nAll residues already have these names; the structure has "
              "not been changed.")
    else:
        if sum(1 for line in lines if line.startswith("MODEL")) > 1:
            print("The file contains several models; the states were "
                  "decided from the first model\nand are applied to all "
                  "of them.")
        out_pdb = ask_output_name(pdb_file, PS_LABEL)
        try:
            with open(out_pdb, "w") as handle:
                handle.write("\n".join(new_lines))
        except OSError as error:
            print(f"Error: cannot write the output file ({error}).")
            return None
    counts = defaultdict(int)
    for residue in residues:
        counts[shown_name(residue['state'])] += 1
    print("States: " + ", ".join(f"{state} {number}" for state, number
                                 in sorted(counts.items())) + ".")
    print(f"Renamed {counted(renamed, 'residues')}.")
    if rotated:
        print(f"Flipped the rings of {counted(rotated, 'histidine residues')} "
              "by a rotation of 180 degrees about the CB-CG\nbond: "
              + ", ".join(r['label'] for r in residues if r.get('ring'))
              + ".")
    if exchanged:
        print("Exchanged the carboxylate oxygens of "
              f"{counted(exchanged, 'residues')} (protonation on OD1 or "
              "OE1).")
    if removed:
        print(f"Hydrogen atoms that the new states do not have were "
              f"removed: {removed}.")
    patches_file = ""
    if convention == 'charmm':
        patch_lines = [
            f"patch {CHARMM_PATCHES[residue['state']]} "
            f"{residue['position'][0].strip() or 'SEG'}:"
            f"{residue['position'][1].strip()}"
            for residue in residues if residue['state'] in CHARMM_PATCHES]
        if patch_lines and out_pdb:
            patches_file = re.sub(r"\.pdb$", "", out_pdb) + "-patches.txt"
            try:
                with open(patches_file, "w") as handle:
                    handle.write(
                        "# CHARMM patches for the protonation states "
                        f"of {out_pdb} (psfgen format).\n# Replace the "
                        "chain letter by your segment name.\n"
                        + "\n".join(patch_lines) + "\n")
            except OSError as error:
                print(f"Error: cannot write '{patches_file}' ({error}).")
                patches_file = ""
    if out_pdb:
        print(f"The structure has been written to '{out_pdb}'.")
    print(convention_notes(convention, patches_file))

    # Hand the description of the step over for the reports.
    version = 0
    if propka:
        version = 3 if any(location.endswith('%')
                           for _, location in propka.values()) else 2
    others = [label for label, _ in sources
              if not label.startswith("PROPKA")]
    sentences, details = protonation_summary(ph, residues, version, others)
    flipped_rings = [r for r in residues if r.get('ring')]
    if flipped_rings:
        sentences.append(
            "The imidazole rings of "
            + residue_numbers("His", [r['position'] for r in flipped_rings],
                              len({r['position'][0] for r in residues}) > 1)
            + (" was" if len(flipped_rings) == 1 else " were")
            + " flipped by a rotation of 180 degrees about the CB-CG bond, "
            "because the nitrogen and carbon atoms of the ring cannot be "
            "distinguished in the electron density and the flipped "
            "orientation gives better hydrogen bonds [@flip].")
    details = [f"pH of the simulated system: {ph:.1f}"
               + (f" (the crystals were grown at pH {crystal_ph})"
                  if crystal_ph else ""), ""] + details
    details += ["", "Details of every residue", "", header]
    details += [row(residue).replace(" decide", "") for residue in residues]
    for residue in residues:
        details += [""] + describe_titratable_residue(residue, ph)
        if residue['propka']:
            details.append(f"    Location according to PROPKA: "
                           f"{residue['propka']}")
    STEP_INFO.update(sentences=sentences, details=details)
    return out_pdb


# ----------------------------------------------------------------------
# tidy, chain, renumber
# ----------------------------------------------------------------------

def cmd_tidy(pdb_file):
    """Keep only ATOM, HETATM, and TER records.

    Returns the name of the file written.
    """
    out_pdb = ask_output_name(pdb_file, "tidied")
    with open(pdb_file, "r") as handle:
        text = handle.read()
    with open(out_pdb, "w") as output:
        for line in text.split("\n"):
            if line.startswith(("ATOM", "HETATM", "TER")):
                output.write(line + "\n")
    print(f"The tidied structure has been written to '{out_pdb}'.")
    return out_pdb


# Header records that belong to one chain, with the columns (counted
# from 0) of the chain identifiers.  The chain command keeps the header
# of the file and leaves out the records of the chains it removes; a
# record that connects two chains (SSBOND, LINK) is kept if one of them
# is selected, so that the cys command still sees the lost partner.
CHAIN_RECORDS = {'SEQRES': (11,), 'HET   ': (12,), 'HELIX ': (19,),
                 'SHEET ': (21,), 'SITE  ': (22, 33, 44, 55),
                 'SSBOND': (15, 29), 'LINK  ': (21, 51),
                 'CISPEP': (15, 29), 'MODRES': (16,)}
CHAIN_REMARKS = ("REMARK 465", "REMARK 470")    # chain in column 19


def header_line_kept(line, selected):
    """True if the chain command copies this non-coordinate line."""
    record = line[:6].ljust(6)
    if record in ('ANISOU', 'CONECT', 'MASTER', 'SIGATM', 'SIGUIJ'):
        return False            # belong to atoms that may be gone
    if line.startswith(CHAIN_REMARKS):
        # Data lines look like 'REMARK 465     MET A     1'.
        if len(line) > 20 and line[15:18].strip().isalnum() \
                and len(line[15:18].strip()) == 3 and line[18] == ' ' \
                and line[19] != ' ' and line[20] == ' ' \
                and line[21:26].strip().lstrip('-').isdigit():
            return line[19] in selected
        return True
    columns = CHAIN_RECORDS.get(record)
    if columns:
        chains = [line[column] for column in columns
                  if len(line) > column and line[column].strip()]
        return not chains or any(chain in selected for chain in chains)
    return True


def cmd_chain(pdb_file):
    """List the chains and extract one or more of them.

    Writes the ATOM/HETATM records of the selected chains, in their
    original order, together with the TER records that terminate them.
    The header of the file (REMARK, SSBOND, LINK, CRYST1 and the other
    records before the coordinates) is kept, without the records of the
    chains that are removed, so that the later commands can read it.
    Returns the name of the file written, or None.
    """
    with open(pdb_file, "r") as handle:
        lines = handle.readlines()

    chains = describe_chains(lines)
    available = [chain for chain in chains if chain.strip()]
    print(f"Chains in '{pdb_file}':")
    for chain, description in chains.items():
        print(f"    Chain {chain if chain.strip() else '(blank)'}: "
              f"{description}")
    if not available:
        print("The structure has no chain identifiers; there is no chain "
              "to extract.")
        return None

    # One or more chain IDs, separated by spaces or commas (or typed
    # together, since a chain ID is a single character).
    while True:
        if len(available) == 1:
            prompt = "Enter the chain to extract"
        else:
            prompt = ("Enter the chain(s) to extract, for example "
                      f"{available[0]} or {' '.join(available[:2])}")
        answer = ask(f"{prompt} (default: {available[0]}): ", available[0])
        selected = []
        unknown = []
        for chain in answer.replace(",", " ").replace(" ", ""):
            # Accept the other letter case if only that one exists.
            for candidate in (chain, chain.upper(), chain.lower()):
                if candidate in available:
                    if candidate not in selected:
                        selected.append(candidate)
                    break
            else:
                unknown.append(chain)
        if selected and not unknown:
            break
        print(f"Chain {', '.join(unknown)} "
              f"{'is' if len(unknown) == 1 else 'are'} not in the "
              f"structure. Available chains: {', '.join(available)}.")
    # Keep the order in which the chains occur in the file.
    selected = [chain for chain in available if chain in selected]

    out_pdb = ask_output_name(pdb_file, f"chain{''.join(selected)}")

    lines_to_write = []
    last_kept = False            # was the latest atom record selected?
    for line in lines:
        if is_atom_record(line) and len(line) > 21:
            last_kept = line[21] in selected
            if last_kept:
                lines_to_write.append(line)
        elif line.startswith("TER"):
            # The TER record that terminates a selected chain.
            if last_kept:
                lines_to_write.append(line)
            last_kept = False
        elif not line.startswith(("MODEL", "ENDMDL", "END")) \
                and header_line_kept(line, selected):
            lines_to_write.append(line)

    with open(out_pdb, "w") as output:
        output.writelines(lines_to_write)
    label = (f"chain {selected[0]}" if len(selected) == 1 else
             f"chains {', '.join(selected[:-1])} and {selected[-1]}")
    print(f"The structure with {label} has been written to '{out_pdb}'.")
    print("The header of the file (REMARK, SSBOND, LINK, CRYST1 and other "
          "records) has been kept,\nwithout the records of the removed "
          "chains; the ANISOU and CONECT records have been\nleft out. Use "
          "the 'tidy' command at the end of the set-up to remove the "
          "header.")
    return out_pdb


def cmd_renumber(pdb_file):
    """Renumber residues with a uniform shift or a custom mapping.

    Returns the name of the file written, or None.
    """
    mode = ask("Type 's' for a simple shift or 'm' for a mapping "
               "(e.g. 1-52:696, 53-291:752): ").lower()

    if mode == 'm':
        try:
            print("Specify the residue mapping "
                  "(e.g. 1-52:696, 53-291:752, 292-310:1000)")
            mapping_input = ask("Enter the residue mapping: ")
            mapping = []
            for segment in mapping_input.split(','):
                start_end, new_start = segment.split(':')
                start, end = map(int, start_end.split('-'))
                mapping.append((start, end, int(new_start)))
            out_pdb = ask_output_name(pdb_file, "renumbered")

            with open(pdb_file, 'r') as handle:
                lines = handle.readlines()
            new_lines = []
            for line in lines:
                if is_atom_record(line):
                    old_resid = int(line[22:26])
                    for start, end, new_start in mapping:
                        if start <= old_resid <= end:
                            new_resid = new_start + (old_resid - start)
                            line = f"{line[:22]}{new_resid:4}{line[26:]}"
                            break
                new_lines.append(line)
            with open(out_pdb, 'w') as handle:
                handle.writelines(new_lines)
            print("The structure with renumbered residues has been "
                  f"written to '{out_pdb}'.")
            return out_pdb
        except (ValueError, OSError) as error:
            print(f"Error: {error}")

    elif mode == 's':
        try:
            i_number = int(ask("Enter the original first residue number "
                               "(default: 1): ", "1"))
            f_number = int(input("Enter the new first residue number: "))
            out_pdb = ask_output_name(pdb_file, "renumbered")

            with open(pdb_file, 'r') as handle:
                lines = handle.readlines()

            shift = f_number - i_number
            new_lines = []
            for line in lines:
                if line.startswith("ATOM"):
                    new_resid = int(line[22:26]) + shift
                    line = f"{line[:22]}{new_resid:4}{line[26:]}"
                new_lines.append(line)

            with open(out_pdb, 'w') as handle:
                handle.writelines(new_lines)
            print("The structure with renumbered residues has been "
                  f"written to '{out_pdb}'.")
            return out_pdb
        except (ValueError, OSError) as error:
            print(f"Error: {error}")
    else:
        print("Invalid mode. Please choose 'm' or 's'.")
    return None


# ----------------------------------------------------------------------
# ile / thr: C-beta stereochemistry inversion
# ----------------------------------------------------------------------

# Bonded atoms inside a residue, from their distance (angstroms).
BOND_LIMIT_HEAVY = 1.9
BOND_LIMIT_HYDROGEN = 1.3
INVERSION_SEARCH = 8.0          # angstroms around CB examined for contacts
HYDROGEN_ALLOWANCE = 0.6        # a hydrogen may come this much closer
INVERSION_WARNING = 3.0         # shortest acceptable contact (heavy atoms)
TORSION_STEPS = 12              # rotations tried for an exchanged group
MAX_NAMED_RESIDUES = 5          # residue numbers in a suggested file name


def chiral_volume(centre, first, second, third):
    """Signed volume of three substituents of a tetrahedral centre.

    The sign distinguishes the two configurations of the centre.
    """
    a, b, c = ([point[k] - centre[k] for k in range(3)]
               for point in (first, second, third))
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def exchange_groups(coords, elements, cb, root1, root2, surroundings):
    """Exchange two substituents of CB and return the new coordinates.

    `coords` maps the atom names of the residue to coordinates and
    `elements` to element symbols; `root1` and `root2` are the atoms
    bonded to CB whose groups are exchanged (a group is the root with
    everything attached to it, for example CG1 with CD1 and their
    hydrogens).  Each group is rotated as a rigid body about CB, so that
    its root lies in the direction of the other root: the bond lengths
    and the angles at CB keep their values.  The group is then turned
    about its new bond to CB into the orientation with the longest
    shortest contact to the other atoms (`surroundings`, a list of
    (coordinates, element, label) of atoms outside the residue).

    Returns (new coordinates of the moved atoms, score of the shortest
    contact, description of that contact).  In the score, a hydrogen
    counts as HYDROGEN_ALLOWANCE farther away than it is, so that
    contacts of hydrogens and of other atoms can be compared.
    """
    # Bonds inside the residue, and the group of each root.
    names = list(coords)
    bonded = defaultdict(set)
    for i, first in enumerate(names):
        for second in names[i + 1:]:
            limit = (BOND_LIMIT_HYDROGEN if 'H' in (elements[first],
                                                    elements[second])
                     else BOND_LIMIT_HEAVY)
            if distance(coords[first], coords[second]) < limit:
                bonded[first].add(second)
                bonded[second].add(first)

    def group_of(root):
        """The atoms of a group, with their number of bonds from the root."""
        members, queue = {root: 0}, [root]
        while queue:
            current = queue.pop(0)
            for name in bonded[current]:
                if name != cb and name not in members:
                    members[name] = members[current] + 1
                    queue.append(name)
        return members

    def effective(name, point, other_point, other_element):
        gap = distance(point, other_point)
        return gap + HYDROGEN_ALLOWANCE * ((elements[name] == 'H')
                                           + (other_element == 'H'))

    centre = coords[cb]
    groups = {root1: group_of(root1), root2: group_of(root2)}
    moved = {}
    for root, target in ((root1, root2), (root2, root1)):
        old = [coords[root][k] - centre[k] for k in range(3)]
        new = [coords[target][k] - centre[k] for k in range(3)]
        old_norm = math.sqrt(sum(x * x for x in old))
        new_norm = math.sqrt(sum(x * x for x in new))
        axis = [old[1] * new[2] - old[2] * new[1],
                old[2] * new[0] - old[0] * new[2],
                old[0] * new[1] - old[1] * new[0]]
        axis_norm = math.sqrt(sum(x * x for x in axis))
        cosine = sum(old[k] * new[k] for k in range(3)) / old_norm / new_norm
        sine = axis_norm / old_norm / new_norm
        axis = [x / axis_norm for x in axis]
        for name in groups[root]:
            moved[name] = list(rotate_point(coords[name], centre, axis,
                                            cosine, sine))

    # Each group is turned about its new bond to CB.  The orientation
    # is chosen with all other atoms (which staggers the group against
    # the other substituents of CB); the contact that is reported leaves
    # out the atoms that are one to three bonds away.
    fixed = [(coords[name], elements[name], name) for name in names
             if name not in moved and name != cb]
    worst = (99.0, "", 99.0)
    for root, members in groups.items():
        partner = groups[root2 if root == root1 else root1]
        others = fixed + surroundings + [
            (moved[name], elements[name], name) for name in partner]
        near = (bonded[cb] - {root}) | {root1, root2}
        bond = [moved[root][k] - centre[k] for k in range(3)]
        norm = math.sqrt(sum(x * x for x in bond))
        bond = [x / norm for x in bond]
        best = None
        for step in range(TORSION_STEPS if len(members) > 1 else 1):
            turn = 2.0 * math.pi * step / TORSION_STEPS
            trial = {name: (moved[name] if name == root else list(
                rotate_point(moved[name], centre, bond, math.cos(turn),
                             math.sin(turn)))) for name in members}
            stagger = 99.0
            contact = (99.0, "", 99.0)
            for name, point in trial.items():
                for other_point, other_element, label in others:
                    if name == root and label in near:
                        continue        # the angle at CB is not a contact
                    gap = effective(name, point, other_point,
                                    other_element)
                    stagger = min(stagger, gap)
                    # Atoms of the same residue are within three bonds
                    # of the root and its neighbours.
                    inside = label in coords and (
                        members[name] < 2 or label in near
                        or label in partner)
                    if not inside and gap < contact[0]:
                        contact = (gap, f"{name} - {label}",
                                   distance(point, other_point))
            if best is None or (stagger, contact[0]) > best[0]:
                best = ((stagger, contact[0]), contact, trial)
        moved.update(best[2])
        worst = min(worst, best[1])
    return moved, worst[0], f"{worst[2]:.2f} Å, {worst[1]}"


def cmd_invert_beta(pdb_file, residue_type):
    """Invert the C-beta configuration of ILE or THR residues.

    L-Ile becomes L-allo-Ile and L-Thr becomes L-allo-Thr (and the
    reverse) by exchanging two of the substituents of CB.  Returns the
    name of the file written, or None.
    """
    target = residue_type.upper()
    gamma = "CG1" if target == "ILE" else "OG1"
    allo = f"L-allo-{target.capitalize()}"
    normal = f"L-{target.capitalize()}"
    print(f"""
The configuration of CB is inverted by exchanging two of the groups
bonded to it: {normal} becomes {allo}, and the reverse. The configuration
of CA and all other atoms stay as they are. The exchanged groups are moved
as rigid bodies, so that the bond lengths and the angles at CB keep their
values, and each group is turned about its new bond to avoid short contacts.

The groups that can be exchanged are:
    g   the two gamma groups, {gamma} and CG2 (with the atoms bonded to
        them). HB stays in place, so the structure needs no hydrogens.
    m   HB and the methyl group CG2
    o   HB and the other gamma group ({gamma})
    a   the pair that gives the fewest short contacts (the default)
A group that takes the place of another may come into short contact with
neighbouring atoms; the shortest contact is reported for every residue.

Alternatively, no group changes place:
    c   CB and HB are moved through the plane of CA, {gamma} and CG2.
        All other atoms stay where they are, so no new contacts arise,
        but the angles at CA, {gamma} and CG2 are distorted (by up to about
        40 degrees) until the energy is minimised with all atoms free.
An energy minimisation is recommended after either method.
""")
    with open(pdb_file, 'r') as handle:
        all_lines = handle.readlines()
    hydrogens = sum(1 for line in all_lines if is_atom_record(line)
                    and line[17:20] == target and get_element(
                        line[76:78].strip() or line[12:14].strip()) == 'H')
    if hydrogens:
        print(f"The {target} residues of '{pdb_file}' have hydrogen "
              "atoms: all methods can be used,\nand the hydrogens are "
              "moved with their groups.")
    else:
        print(f"Note: the {target} residues of '{pdb_file}' have no "
              "hydrogen atoms. Methods g and c (and a,\nwhich then uses "
              "g) work without them; m and o need the hydrogen on CB. A "
              "protonated\nstructure is preferable, because the contacts "
              "of the hydrogens are then taken into\naccount and the "
              "hydrogens stay consistent with the new configuration.")
    while True:
        mode = ask("Which method? [a, g, m, o or c] (a) ", "a").lower()
        if mode in ('a', 'g', 'm', 'o', 'c'):
            break
        print("Please answer a, g, m, o or c.")

    convert_all = ask(f"Do you want to convert all {target} residues? "
                      f"(y/n): ").lower() == 'y'
    user_residues = set()
    if not convert_all:
        res_input = ask("Enter the residue numbers to modify "
                        "(comma-separated): ")
        user_residues = set(int(r.strip()) for r in res_input.split(",")
                            if r.strip().isdigit())
        if not user_residues:
            print("No valid residue numbers were entered.")
            return None

    # The atoms of the first model; alternate locations other than the
    # first are left as they are.
    residues = defaultdict(dict)        # key -> {atom name: line index}
    residue_names = {}
    atoms = []                          # (coordinates, element, label, key)
    for index, line in enumerate(all_lines):
        if line.startswith("ENDMDL"):
            break
        if not is_atom_record(line) or len(line) < 54:
            continue
        try:
            point = [float(line[30:38]), float(line[38:46]),
                     float(line[46:54])]
            key = (line[21], int(line[22:26]), line[26])
        except ValueError:
            continue
        name = line[12:16].strip()
        element = get_element(line[76:78].strip() or line[12:14].strip())
        resname = line[17:20].strip()
        residue_names[key] = resname
        atoms.append((point, element,
                      f"{name} of {residue_text(resname, *map(str, key[:2]))}",
                      key))
        if line.startswith("ATOM") and resname == target \
                and name not in residues[key]:
            residues[key][name] = index

    if not convert_all:
        for resnum in sorted(user_residues):
            names = {name for key, name in residue_names.items()
                     if key[1] == resnum}
            if not names:
                print(f"Error: residue {resnum} not found in the file.")
            elif target not in names:
                print(f"Error: residue {resnum} ({', '.join(sorted(names))}) "
                      f"is not {target}.")

    new_points = {}                     # line index -> new coordinates
    converted = 0
    done = []                           # the residues that were converted
    for key, members in residues.items():
        if not convert_all and key[1] not in user_residues:
            continue
        label = residue_text(target, key[0], f"{key[1]}{key[2]}")
        coords = {name: [float(all_lines[i][30:38]),
                         float(all_lines[i][38:46]),
                         float(all_lines[i][46:54])]
                  for name, i in members.items()}
        elements = {name: get_element(all_lines[i][76:78].strip()
                                      or all_lines[i][12:14].strip())
                    for name, i in members.items()}
        if not all(name in coords for name in ("CA", "CB", gamma, "CG2")):
            print(f"{label}: skipped, because CA, CB, {gamma} or CG2 is "
                  "missing.")
            continue
        # The hydrogen on CB, whatever its name.
        hb = [name for name in coords if elements[name] == 'H'
              and distance(coords[name], coords["CB"]) < BOND_LIMIT_HYDROGEN]
        before = chiral_volume(coords["CB"], coords["CA"], coords[gamma],
                               coords["CG2"])
        change = (f"{normal} -> {allo}" if before > 0
                  else f"{allo} -> {normal}")
        if mode == 'c':
            # Mirror CB and its hydrogen in the plane of the three
            # other atoms bonded to CB.
            first = [coords[gamma][k] - coords["CA"][k] for k in range(3)]
            second = [coords["CG2"][k] - coords["CA"][k] for k in range(3)]
            normal_vector = [first[1] * second[2] - first[2] * second[1],
                             first[2] * second[0] - first[0] * second[2],
                             first[0] * second[1] - first[1] * second[0]]
            length = math.sqrt(sum(x * x for x in normal_vector))
            if length < 1e-6:
                print(f"{label}: skipped (unusual geometry at CB).")
                continue
            normal_vector = [x / length for x in normal_vector]
            for name in ["CB"] + hb:
                height = sum((coords[name][k] - coords["CA"][k])
                             * normal_vector[k] for k in range(3))
                new_points[members[name]] = [
                    coords[name][k] - 2.0 * height * normal_vector[k]
                    for k in range(3)]
            shift = distance(coords["CB"], new_points[members["CB"]])
            converted += 1
            done.append(key)
            print(f"{label}: {change}; CB moved through the plane of CA, "
                  f"{gamma} and CG2 (by {shift:.2f} Å)")
            continue
        pairs = {'g': (gamma, "CG2")}
        if len(hb) == 1:
            pairs['m'] = (hb[0], "CG2")
            pairs['o'] = (hb[0], gamma)
        wanted = pairs if mode == 'a' else {mode: pairs.get(mode)}
        if None in wanted.values():
            print(f"{label}: skipped, because it has no hydrogen on CB; "
                  "only the two gamma groups (g) can be exchanged.")
            continue
        surroundings = [
            atom[:3] for atom in atoms if atom[3] != key
            and distance(atom[0], coords["CB"]) < INVERSION_SEARCH]
        best = None
        for letter, (root1, root2) in wanted.items():
            result = exchange_groups(coords, elements, "CB", root1, root2,
                                     surroundings)
            if best is None or result[1] > best[1][1] + 0.05:
                best = ((root1, root2), result)
        (root1, root2), (moved, shortest, contact) = best
        after_coords = dict(coords, **moved)
        after = chiral_volume(after_coords["CB"], after_coords["CA"],
                              after_coords[gamma], after_coords["CG2"])
        if before * after >= 0:
            print(f"{label}: skipped, because the configuration could not "
                  "be inverted (unusual geometry at CB).")
            continue
        for name, point in moved.items():
            new_points[members[name]] = point
        converted += 1
        done.append(key)
        print(f"{label}: {change}; exchanged {root1} and {root2}; shortest "
              f"contact {contact}"
              + ("  <-- short" if shortest < INVERSION_WARNING else ""))

    if not converted:
        print(f"No {target} residue was converted.")
        return None
    out_lines = []
    for index, line in enumerate(all_lines):
        if index in new_points:
            x, y, z = new_points[index]
            line = line[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
        out_lines.append(line)
    print(f"\nConverted {converted} {target} residue"
          f"{'' if converted == 1 else 's'}. The residue names are not "
          "changed.")
    if mode == 'c':
        print("The angles at CA and at the gamma atoms are distorted: "
              "minimise the energy with all\natoms free (not with fixed "
              "or restrained non-hydrogen atoms) before using the\n"
              "structure.")
    else:
        print(f"A contact is marked as short if it is below "
              f"{INVERSION_WARNING} Å for two non-hydrogen atoms\n"
              f"({INVERSION_WARNING - HYDROGEN_ALLOWANCE:.1f} Å with one "
              f"hydrogen, {INVERSION_WARNING - 2 * HYDROGEN_ALLOWANCE:.1f} "
              "Å between two hydrogens). Minimise the energy of the\n"
              "structure before using it.")

    # The suggested name is step-numbered and tells what was inverted:
    # '09-x-CBinv-ILE.pdb' if all Ile residues were converted,
    # '09-x-CBinv-ILE3_13.pdb' for some of them, and
    # '10-x-CBinv-ILE-THR.pdb' after a second run for Thr.
    part = target
    if len(done) < len(residues):
        numbers = [f"{key[1]}{key[2].strip()}" for key in done]
        part += ("_".join(numbers) if len(numbers) <= MAX_NAMED_RESIDUES
                 else f"{len(numbers)}of{len(residues)}")
    stem = os.path.splitext(os.path.basename(pdb_file))[0]
    previous = re.search(r"-CBinv-([A-Za-z0-9_-]+)$", stem)
    label = (f"CBinv-{previous.group(1)}-{part}" if previous
             else f"CBinv-{part}")
    out_pdb = ask_output_name(pdb_file, label)
    with open(out_pdb, "w") as handle:
        handle.writelines(out_lines)
    print(f"The structure with the inverted {target} C-beta "
          f"stereochemistry has been written to '{out_pdb}'.")
    return out_pdb


# ----------------------------------------------------------------------
# rmsd
# ----------------------------------------------------------------------

def cmd_rmsd(pdb_file, atom_count):
    """Calculate the RMSD between the loaded PDB file and a second one.

    Returns the refreshed in-memory text of the first file.
    """
    second_pdb = input("Enter the name of the second PDB file: ").strip()
    try:
        with open(second_pdb, "r") as handle:
            data_pdb2 = handle.read()
    except OSError as error:
        print(f"Error: cannot read '{second_pdb}' ({error}).")
        return None

    second_n_atoms = sum(1 for line in data_pdb2.split('\n')
                         if is_atom_record(line))

    if atom_count != second_n_atoms:
        print(f"The number of atoms in '{pdb_file}' and '{second_pdb}' "
              f"does not match.")
        return None
    print(f"The number of atoms in '{pdb_file}' and '{second_pdb}' "
          f"is the same.")
    print("Now checking whether the atom names in the two files match.")

    with open(pdb_file, "r") as handle:
        data_pdb1 = handle.read()

    lines_1 = [line for line in data_pdb1.split("\n") if is_atom_record(line)]
    lines_2 = [line for line in data_pdb2.split("\n") if is_atom_record(line)]

    for line_a, line_b in zip(lines_1, lines_2):
        if line_a[13:16] != line_b[13:16]:
            print(f"Some atoms do not match in the {pdb_file} and "
                  f"{second_pdb} PDB files.")
            return data_pdb1

    print(f"All atoms match in the {pdb_file} and {second_pdb} PDB files.")
    print("Now calculating the RMSD value.")

    squared_sum = 0.0
    for line_a, line_b in zip(lines_1, lines_2):
        xa, ya, za = (float(line_a[30:38]), float(line_a[38:46]),
                      float(line_a[46:54]))
        xb, yb, zb = (float(line_b[30:38]), float(line_b[38:46]),
                      float(line_b[46:54]))
        squared_sum += (xa - xb) ** 2 + (ya - yb) ** 2 + (za - zb) ** 2

    rmsd = round((squared_sum / atom_count) ** 0.5, 2)
    print(f"The RMSD value between the {pdb_file} and {second_pdb} "
          f"files is {rmsd} Å.")
    return data_pdb1


# ----------------------------------------------------------------------
# dist / ang / tor: geometric measurements
# ----------------------------------------------------------------------

def dihedral(p1, p2, p3, p4):
    """Torsion angle (degrees) defined by four points."""
    b0 = [p1[k] - p2[k] for k in range(3)]
    b1 = [p3[k] - p2[k] for k in range(3)]
    b2 = [p4[k] - p3[k] for k in range(3)]
    norm_b1 = math.sqrt(sum(c * c for c in b1))
    b1 = [c / norm_b1 for c in b1]
    dot_b0_b1 = sum(b0[k] * b1[k] for k in range(3))
    dot_b2_b1 = sum(b2[k] * b1[k] for k in range(3))
    v = [b0[k] - dot_b0_b1 * b1[k] for k in range(3)]
    w = [b2[k] - dot_b2_b1 * b1[k] for k in range(3)]
    x = sum(v[k] * w[k] for k in range(3))
    cross_b1_v = [b1[1] * v[2] - b1[2] * v[1],
                  b1[2] * v[0] - b1[0] * v[2],
                  b1[0] * v[1] - b1[1] * v[0]]
    y = sum(cross_b1_v[k] * w[k] for k in range(3))
    return math.degrees(math.atan2(y, x))


def cmd_geometry(command, text):
    """Distance, angle, or torsion between user-selected atoms."""
    try:
        atom_numbers = [int(i) for i in
                        input("Enter atom numbers (space-separated): "
                              ).strip().split()]
    except ValueError:
        print("Invalid input. Please enter space-separated integer "
              "atom numbers.")
        return

    coords = parse_coordinates(text)
    missing = [str(a) for a in atom_numbers if a not in coords]
    if missing:
        print(f"Error: atom(s) {', '.join(missing)} not found in the "
              f"PDB file.")
        return

    if command in ("dist", "d"):
        if len(atom_numbers) != 2:
            print("Error: the distance calculation requires exactly "
                  "2 atom numbers.")
            return
        dist = round(distance(coords[atom_numbers[0]],
                              coords[atom_numbers[1]]), 5)
        print(f"Distance between atoms {atom_numbers[0]} and "
              f"{atom_numbers[1]}: {dist:.5f} Å")

    elif command == "ang":
        if len(atom_numbers) != 3:
            print("Error: the angle calculation requires exactly "
                  "3 atom numbers.")
            return
        p1, p2, p3 = [coords[a] for a in atom_numbers]
        v1 = [p1[k] - p2[k] for k in range(3)]
        v2 = [p3[k] - p2[k] for k in range(3)]
        cosine = (sum(v1[k] * v2[k] for k in range(3))
                  / (math.sqrt(sum(c * c for c in v1))
                     * math.sqrt(sum(c * c for c in v2))))
        cosine = max(-1.0, min(1.0, cosine))
        angle = round(math.degrees(math.acos(cosine)), 5)
        print(f"Bond angle between atoms {atom_numbers[0]}-"
              f"{atom_numbers[1]}-{atom_numbers[2]}: {angle:.5f}°")

    elif command == "tor":
        if len(atom_numbers) != 4:
            print("Error: the torsion calculation requires exactly "
                  "4 atom numbers.")
            return
        points = [coords[a] for a in atom_numbers]
        torsion = round(dihedral(*points), 5)
        print(f"Torsion angle between atoms {atom_numbers[0]}-"
              f"{atom_numbers[1]}-{atom_numbers[2]}-{atom_numbers[3]}: "
              f"{torsion:.5f}°")


# ----------------------------------------------------------------------
# ter / terp: TER record insertion
# ----------------------------------------------------------------------

def ter_between_residues(lines):
    """TER after every residue (for mixtures of small molecules)."""
    output = []
    for index, line in enumerate(lines):
        output.append(line)
        if index < len(lines) - 1 \
                and (line[17:20] != lines[index + 1][17:20]
                     or line[17:26] != lines[index + 1][17:26]):
            output.append("TER\n")
    return output


def ter_for_protein(lines):
    """TER at the ends of protein chains and around hetero groups.

    Only the ATOM and HETATM lines are kept.  A TER record is put after
    a chain (change of chain identifier, C-terminal OXT atom, or a break
    in the residue numbering together with a change of residue name),
    between protein atoms and hetero groups, after every hetero group,
    and after every water molecule named WAT.
    """
    lines = [line for line in lines if is_atom_record(line)]
    output = []
    for i in range(len(lines) - 1):
        current_line = lines[i]
        next_line = lines[i + 1]
        output.append(current_line)

        should_add_ter = False
        if current_line[21] != next_line[21]:
            # Chain change.
            should_add_ter = True
        elif current_line.startswith("ATOM"):
            # Missing residue: non-consecutive numbering combined
            # with a residue-name change.
            try:
                current_res_num = int(current_line[22:26])
                next_res_num = int(next_line[22:26])
                if current_res_num + 1 != next_res_num \
                        and current_line[17:20].strip() \
                        != next_line[17:20].strip():
                    should_add_ter = True
            except ValueError:
                pass

        if "OXT" in current_line[13:16]:
            # C-terminal oxygen marks the end of a protein chain.
            should_add_ter = True

        if current_line[0:6] != next_line[0:6]:
            # Record type changes (ATOM <-> HETATM).
            should_add_ter = True
        elif current_line.startswith("HETATM"):
            if current_line[17:22] != next_line[17:22] \
                    or current_line[23:26] != next_line[23:26]:
                should_add_ter = True
        elif current_line.startswith("ATOM") \
                and current_line[17:20].strip() == "WAT":
            if current_line[17:22] == next_line[17:22] \
                    and current_line[23:26] != next_line[23:26]:
                should_add_ter = True

        if should_add_ter:
            output.append("TER   \n")

    if lines:
        output.append(lines[-1])
        if not output[-1].strip().startswith("TER"):
            output.append("TER   \n")
    return output


def cmd_ter(pdb_file, mode=""):
    """Insert TER records, for a protein or for a mixture of molecules.

    Returns the name of the file written, or None.
    """
    print("""
A TER record marks the end of a chain or molecule. Programs that build the
simulation system (for example tleap) start a new molecule after each TER,
so the atoms on either side of it are not bonded to each other.

Where are the TER records needed?
    p   Protein structure: after every protein chain (also where residues
        are missing inside a chain), between the protein and the hetero
        groups, and after every ligand, ion and water molecule. Only the
        ATOM and HETATM lines are kept.
    m   Mixture of molecules, for example a solute in a box of solvent
        made with Packmol: after every residue, that is, after every
        molecule. Do not use this for a protein; it would separate all
        its residues.""")
    while mode not in ('p', 'm'):
        mode = ask("Insert the TER records for a protein (p) or for a "
                   "mixture of molecules (m)? (p) ", "p").lower()
        if mode not in ('p', 'm'):
            print("Please answer p or m.")
    try:
        with open(pdb_file, "r") as handle:
            lines = handle.readlines()
    except OSError as error:
        print(f"Error: cannot read '{pdb_file}' ({error}).")
        return None
    if mode == 'p' and not any(is_atom_record(line) for line in lines):
        print(f"'{pdb_file}' contains no ATOM or HETATM records; no TER "
              "record was added.")
        return None
    try:
        output = (ter_for_protein(lines) if mode == 'p'
                  else ter_between_residues(lines))
    except IndexError as error:
        print(f"Error: a line of the PDB file is malformed ({error}).")
        print("Please check that all ATOM and HETATM lines have the "
              "expected length.")
        return None
    total = sum(1 for line in output if line.startswith("TER"))
    out_pdb = ask_output_name(pdb_file, "ter")
    with open(out_pdb, "w") as handle:
        handle.writelines(output)
    print(f"The structure now has {total} TER record"
          f"{'' if total == 1 else 's'}.")
    print("The structure with TER records has been written to "
          f"'{out_pdb}'.")
    return out_pdb


# ----------------------------------------------------------------------
# charge
# ----------------------------------------------------------------------

def cmd_charge(pdb_file):
    """Sum the partial charges stored in columns 55-64 of the PDB file."""
    with open(pdb_file, "r") as handle:
        lines = handle.readlines()

    total_charge = 0.0
    charge_found = False
    for line in lines:
        if is_atom_record(line):
            try:
                total_charge += float(line[54:64].strip())
                charge_found = True
            except ValueError:
                continue

    if not charge_found:
        print("Warning: no charge values found in your file "
              "(columns 55-64 are empty or non-numeric).")
    else:
        print(f"Total charge of the system: {total_charge:.6f}")


# ----------------------------------------------------------------------
# cap centre
# ----------------------------------------------------------------------

def cap_centre_of(coords):
    """Return the cap centre of a set of coordinates.

    The program treats the loaded structure as a solvent-capped
    (droplet) system.  The cap centre is defined as the centre of the
    smallest axis-aligned bounding box of all ATOM/HETATM atoms, i.e.
    the midpoint of the coordinate extents along each axis, which
    estimates the centre of the enclosing solvent cap.
    """
    xs = [p[0] for p in coords.values()]
    ys = [p[1] for p in coords.values()]
    zs = [p[2] for p in coords.values()]
    return ((min(xs) + max(xs)) / 2,
            (min(ys) + max(ys)) / 2,
            (min(zs) + max(zs)) / 2)


def ask_coordinates(prompt, default):
    """Prompt for x y z coordinates until three valid numbers are given."""
    while True:
        answer = input(prompt).strip()
        if not answer:
            return default
        parts = answer.replace(",", " ").split()
        if len(parts) == 3:
            try:
                return tuple(float(p) for p in parts)
            except ValueError:
                pass
        print("Invalid coordinates. Please enter three numbers, "
              "e.g. 0.000 0.000 0.000")


def translate_structure(text, shift):
    """Shift the coordinates of every ATOM/HETATM record by `shift`."""
    dx, dy, dz = shift
    new_lines = []
    for line in text.split("\n"):
        if is_atom_record(line) and len(line) >= 54:
            try:
                x = float(line[30:38]) + dx
                y = float(line[38:46]) + dy
                z = float(line[46:54]) + dz
                line = line[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
            except ValueError:
                pass
        new_lines.append(line)
    return "\n".join(new_lines)


def cmd_cap_centre(pdb_file, text):
    """Report the cap centre; optionally move it to a new position.

    Returns the name of the file written, or None.
    """
    coords = parse_coordinates(text)
    if not coords:
        print("No atoms with valid coordinates were found.")
        return None

    centre = cap_centre_of(coords)
    max_dist = max(distance(centre, p) for p in coords.values())

    closest_serial = min(coords, key=lambda s: distance(centre, coords[s]))
    closest_dist = distance(centre, coords[closest_serial])

    # Retrieve the name and residue of the closest atom.
    atom_name = resname = resid = ""
    for line in text.splitlines():
        if is_atom_record(line):
            try:
                if int(line[6:11]) == closest_serial:
                    atom_name = line[12:16].strip()
                    resname = line[17:20].strip()
                    resid = line[22:26].strip()
                    break
            except ValueError:
                continue

    cx, cy, cz = coords[closest_serial]
    print(f"\nThe cap centre is:   {centre[0]:8.3f} {centre[1]:8.3f} "
          f"{centre[2]:8.3f}")
    print(f"Largest distance:    {max_dist:8.3f}")
    print(f"\nThe closest atom is  {closest_serial}{atom_name}")
    print(f"{resname:<4} {resid:>4}  {cx:8.3f} {cy:8.3f} {cz:8.3f}")
    print(f"Distance from the cap centre: {closest_dist:.3f}")

    move = ask("\nDo you want to move the cap centre to a new position? "
               "(n) ").lower()
    if move != 'y':
        return None

    target = ask_coordinates(
        "Enter the new cap centre coordinates as x y z "
        "(default: 0.000 0.000 0.000): ", (0.0, 0.0, 0.0))
    shift = (target[0] - centre[0], target[1] - centre[1],
             target[2] - centre[2])
    new_text = translate_structure(text, shift)

    out_pdb = ask("Enter the name of the output PDB file "
                  "(press Enter to overwrite the opened file): ", pdb_file)
    with open(out_pdb, "w") as handle:
        handle.write(new_text)
    print(f"The cap centre has been moved to {target[0]:8.3f} "
          f"{target[1]:8.3f} {target[2]:8.3f}")
    print(f"The translated structure has been written to '{out_pdb}'.")
    return out_pdb


# ----------------------------------------------------------------------
# het: keep or remove hetero groups and crystal waters
# ----------------------------------------------------------------------

# Buffer and salt ions from the crystallisation solution.
BUFFER_ION_RESIDUES = {
    'SO4', 'PO4', 'ACT', 'ACY', 'CIT', 'FLC', 'TRS', 'MES', 'EPE', 'NO3',
    'CL', 'BR', 'IOD', 'F', 'FMT', 'SCN', 'CAC', 'BCT', 'CO3', 'NH4',
    'AZI', 'MLI', 'TAR', 'TLA', 'BO3', 'SO3',
}
# Cryoprotectants, precipitants, and other additives.
ADDITIVE_RESIDUES = {
    'GOL', 'EDO', 'PEG', 'PGE', 'PG4', '1PE', '2PE', 'P6G', 'PE4', 'PG0',
    '12P', '15P', 'XPE', 'MPD', 'MRD', 'DMS', 'IPA', 'EOH', 'MOH', 'BME',
    'DTT', 'DTU', 'PGO', 'BU3',
}
METAL_CONTACT_DISTANCE = 3.0    # angstroms, metal ion to bound atom
WATER_FILE = "HOH.pdb"

HET_CATEGORIES = [
    # (key, title, removed by default, guidance)
    ("buffer", "Buffer ions", True,
     "Buffer and salt ions (for example, sulfate, SO4) come from the\n"
     "crystallisation solution and are normally removed."),
    ("additive", "Irrelevant molecules", True,
     "Cryoprotectants and additives (for example, glycerol, GOL) are\n"
     "almost always removed."),
    ("metal", "Metal ions", False,
     "Keep metal ions in the active site that have catalytic importance.\n"
     "Zn or other metal ions at the edge of the protein chains can have\n"
     "structural importance, connecting two chains of the protein.\n"
     "Consult the crystallographic article before removing a metal ion."),
    ("other", "Other hetero groups", False,
     "Ligands, cofactors, and other molecules. Keep those that are\n"
     "relevant to your study."),
]


def ask_removal(prompt, remove_by_default, allow_select=True):
    """Ask whether to remove something; return 'y', 'n', or 's'.

    'y' removes, 'n' keeps, and 's' (if allowed) lets the user decide
    for each group.  Pressing Enter accepts the default; any other
    answer is rejected and the question is repeated.
    """
    default = 'y' if remove_by_default else 'n'
    choices = "y/n/s" if allow_select else "y/n"
    while True:
        answer = ask(f"{prompt} [{choices}] ({default}) ", default).lower()
        if answer in ('y', 'n') or (answer == 's' and allow_select):
            return answer
        print("Please answer 'y' (remove), 'n' (keep)"
              + (", or 's' (decide for each group)." if allow_select
                 else "."))


def find_hetero_groups(lines):
    """Classify the hetero groups and water molecules of a structure.

    Returns (groups, waters, modified).  Each group is a dictionary with
    the keys 'key' (chain, residue number, residue name), 'category',
    'atoms' (coordinates), and 'model' (index of the model in which the
    group first occurs).  Waters and modified residues are lists of
    residue keys.  A modified residue of the polymer (e.g. MSE) is never
    offered for removal; it is a HETATM residue located before the TER
    record of its chain or, in files without TER records, one that is
    peptide-bonded to the chain.
    """
    has_ter = any(line.startswith("TER") for line in lines)
    terminated = set()
    last_chain = None
    groups = {}
    waters = []
    modified = []
    seen = set()
    backbone = []                # (model, key, atom name, coordinates)
    model = 0
    for line in lines:
        if line.startswith("ENDMDL"):
            # Models of the same entry can differ in their waters and
            # ions, so every model is read.
            model += 1
            terminated = set()
            continue
        if line.startswith("TER"):
            terminated.add(last_chain)
            continue
        if not (is_atom_record(line) and len(line) >= 54):
            continue
        last_chain = line[21]
        resname = line[17:20].strip().upper()
        key = (line[21], line[22:27], line[17:20])
        if resname in WATER_RESIDUES:
            if key not in seen:
                seen.add(key)
                waters.append(key)
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]),
                   float(line[46:54]))
        except ValueError:
            continue
        name = line[12:16].strip()
        if not line.startswith("HETATM"):
            if name in ("N", "C"):
                backbone.append((model, key, name, xyz))
            continue
        if has_ter and line[21] not in terminated:
            if key not in seen:
                seen.add(key)
                modified.append(key)
            if name in ("N", "C"):
                backbone.append((model, key, name, xyz))
            continue
        group = groups.setdefault(key, {'key': key, 'atoms': [],
                                        'elements': set(), 'model': model,
                                        'backbone': {}})
        if group['model'] == model:
            group['atoms'].append(xyz)
            group['elements'].add(line[76:78].strip().upper()
                                  or name.upper())
            if name in ("N", "C"):
                group['backbone'][name] = xyz

    # A group whose N or C atom is peptide-bonded to the polymer is a
    # modified residue.  Repeat until no further residue is found, so
    # that consecutive modified residues are recognised as well.
    found = True
    while found:
        found = False
        for key, group in list(groups.items()):
            for name, partner in (("N", "C"), ("C", "N")):
                xyz = group['backbone'].get(name)
                if xyz is not None and any(
                        other[0] == group['model'] and other[2] == partner
                        and distance(xyz, other[3]) <= PEPTIDE_MAX_DISTANCE
                        for other in backbone):
                    modified.append(key)
                    for atom, position in group['backbone'].items():
                        backbone.append((group['model'], key, atom,
                                         position))
                    del groups[key]
                    found = True
                    break

    for group in groups.values():
        resname = group['key'][2].strip().upper()
        if len(group['atoms']) == 1 and group['elements'] <= METAL_ELEMENTS:
            group['category'] = "metal"
        elif resname in BUFFER_ION_RESIDUES:
            group['category'] = "buffer"
        elif resname in ADDITIVE_RESIDUES:
            group['category'] = "additive"
        else:
            group['category'] = "other"
    return list(groups.values()), waters, modified


def counted(number, plural_name):
    """Text such as '1 buffer ion' or '3 buffer ions'."""
    name = plural_name.lower()
    return f"{number} {name[:-1] if number == 1 else name}"


def group_label(key):
    """Text such as 'SO4 A 301' for a residue key."""
    chain, number, resname = key
    return f"{resname.strip():>3} {chain} {number.strip()}"


def metal_environment(group, lines):
    """Describe the residues bound to a metal ion.

    Lists the residues with an atom within METAL_CONTACT_DISTANCE of
    the ion and states whether the ion bridges two protein chains.
    """
    centre = group['atoms'][0]
    bound = []
    chains = set()
    waters = 0
    seen = set()
    model = 0
    for line in lines:
        if line.startswith("ENDMDL"):
            model += 1
        if model != group['model'] \
                or not (is_atom_record(line) and len(line) >= 54):
            continue
        key = (line[21], line[22:27], line[17:20])
        if key == group['key'] or key in seen:
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]),
                   float(line[46:54]))
        except ValueError:
            continue
        if distance(centre, xyz) <= METAL_CONTACT_DISTANCE:
            seen.add(key)
            if line[17:20].strip().upper() in WATER_RESIDUES:
                waters += 1
            else:
                bound.append(group_label(key).strip())
                if line.startswith("ATOM"):
                    chains.add(line[21])
    if waters:
        bound.append(f"{waters} water" + ("s" if waters != 1 else ""))
    text = ("bound to " + ", ".join(bound)) if bound else \
        f"no atoms within {METAL_CONTACT_DISTANCE} Å"
    if len(chains) > 1:
        text += (f" -- bridges chains "
                 f"{' and '.join(sorted(chains))}")
    return text


def cmd_het(pdb_file, text):
    """List the hetero groups and remove those the user selects.

    Returns the name of the file written, or None.
    """
    lines = text.split("\n")
    groups, waters, modified = find_hetero_groups(lines)
    names = hetero_group_names(lines)

    if not groups and not waters:
        print("No hetero groups or water molecules were found.")
        return None

    def described(group):
        resname = group['key'][2].strip().upper()
        label = group_label(group['key'])
        if resname in names:
            label += f"  ({names[resname]})"
        if group['category'] == "metal":
            label += f"  {metal_environment(group, lines)}"
        return label

    # 1. Overview: one line with the number of groups in each category.
    counts = [(title, sum(1 for g in groups if g['category'] == category))
              for category, title, _, _ in HET_CATEGORIES]
    counts.append(("Crystal waters", len(waters)))
    print(f"\nHetero groups in '{pdb_file}':")
    print("    " + " | ".join(f"{title}: {count if count else 'none'}"
                              for title, count in counts))
    if modified:
        print(f"    Modified residues within the chains (always kept): "
              f"{len(modified)}")
        print_limited(["    " + group_label(key) for key in modified])

    # 2. One category at a time: guidance, the groups, then the question.
    removed = set()
    removed_summary = []
    for index, (category, title, by_default, guidance) in enumerate(
            HET_CATEGORIES, 1):
        members = [g for g in groups if g['category'] == category]
        if not members:
            continue
        print(f"\n({index}) {title}")
        for sentence in guidance.split("\n"):
            print(f"    {sentence}")
        print(f"{title} in '{pdb_file}':")
        if category == "metal":
            for group in members:
                print(f"    {described(group)}")
        else:
            # One line per kind of group.
            for resname in sorted({g['key'][2] for g in members}):
                same = [g for g in members if g['key'][2] == resname]
                chains = ", ".join(sorted({g['key'][0] for g in same}))
                name = names.get(resname.strip().upper())
                print(f"    {resname.strip():>3} | Chains: {chains} | "
                      f"Count: {len(same)}"
                      + (f" | {name}" if name else ""))
        answer = ask_removal(f"Remove the {counted(len(members), title)}?",
                             by_default)
        if answer == 'y':
            chosen = members
        elif answer == 's':
            chosen = [g for g in members
                      if ask_removal(f"  Remove {described(g).strip()}?",
                                     by_default, allow_select=False) == 'y']
        else:
            chosen = []
        removed.update(g['key'] for g in chosen)
        if chosen:
            removed_summary.append(counted(len(chosen), title))

    remove_waters = False
    water_file = WATER_FILE
    if waters:
        print("\n(5) Crystal waters")
        print("    Removing the crystal waters is optional and is useful "
              "before docking.\n"
              "    After docking, the waters can be put back, except "
              "those in short\n"
              "    contact with the docked ligand (see the 'shortcon' "
              "command).\n"
              "    Removed waters are saved in a separate file for "
              "later use.")
        print(f"Crystal waters in '{pdb_file}': {len(waters)}")
        remove_waters = ask_removal(
            f"Remove the {counted(len(waters), 'crystal waters')}?", False,
            allow_select=False) == 'y'
        if remove_waters:
            removed.update(waters)
            removed_summary.append(counted(len(waters), "crystal waters"))
            print(f"The removed crystal waters will be saved in "
                  f"'{WATER_FILE}'"
                  + (" (the existing file will be overwritten)."
                     if os.path.exists(WATER_FILE) else "."))
            while True:
                water_file = ask("Press Enter to accept this name, or "
                                 "enter another file name: ", WATER_FILE)
                if os.path.abspath(water_file) != os.path.abspath(pdb_file):
                    break
                print("The water file cannot be the opened PDB file.")

    if not removed:
        print("\nNothing was selected for removal; the file has not "
              "been changed.")
        return None

    # 3. Remove the selected groups (in every model) and keep the
    #    remaining records consistent.
    water_keys = set(waters) if remove_waters else set()
    removed_serials = set()
    removed_atoms = 0
    water_lines = []
    kept = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM", "ANISOU")) \
                and len(line) >= 27 \
                and (line[21], line[22:27], line[17:20]) in removed:
            if is_atom_record(line):
                removed_serials.add(line[6:11].strip())
                removed_atoms += 1
                if (line[21], line[22:27], line[17:20]) in water_keys:
                    water_lines.append(line)
            continue
        kept.append(line)
    kept = remove_conect_references(kept, removed_serials)
    new_text = "\n".join(kept)

    while True:
        out_pdb = ask_output_name(pdb_file, "HetRemoved")
        if not remove_waters \
                or os.path.abspath(out_pdb) != os.path.abspath(water_file):
            break
        print("The output file and the water file must have different "
              "names.")
    try:
        with open(out_pdb, "w") as handle:
            handle.write(new_text)
        if remove_waters:
            with open(water_file, "w") as handle:
                handle.write("\n".join(water_lines) + "\nEND\n")
    except OSError as error:
        print(f"Error: cannot write the output file ({error}).")
        return None

    print(f"Removed: {', '.join(removed_summary)} "
          f"({removed_atoms} atoms).")
    print(f"The structure has been written to '{out_pdb}'.")
    if remove_waters:
        print(f"The removed crystal waters have been saved in "
              f"'{water_file}'.")
    return out_pdb


# ----------------------------------------------------------------------
# missing: missing residues and atoms, and their rebuilding
# ----------------------------------------------------------------------

# Ideal side-chain geometry.  Each entry describes one heavy atom:
#   (atom, a, b, c, bond, angle, chi, scale, offset)
# The atom is bonded to c at the distance `bond` (angstroms), makes the
# angle b-c-atom (degrees), and has the torsion a-b-c-atom equal to
#   scale * chi_k + offset   (chi = k, a free side-chain torsion), or
#   offset                   (chi = None, a fixed torsion).
# The values are medians over well-resolved crystal structures.
SIDE_CHAINS = {
    'ALA': [
        ('CB', 'C', 'N', 'CA', 1.52, 110.2, None, 0.0, -122.8),
    ],
    'ARG': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.8, None, 0.0, -123.2),
        ('CG', 'N', 'CA', 'CB', 1.51, 114.1, 0, 1.0, 0.0),
        ('CD', 'CA', 'CB', 'CG', 1.51, 111.4, 1, 1.0, 0.0),
        ('NE', 'CB', 'CG', 'CD', 1.46, 111.3, 2, 1.0, 0.0),
        ('CZ', 'CG', 'CD', 'NE', 1.33, 124.6, 3, 1.0, 0.0),
        ('NH1', 'CD', 'NE', 'CZ', 1.33, 120.8, None, 0.0, 0.0),
        ('NH2', 'CD', 'NE', 'CZ', 1.33, 119.8, None, 0.0, 180.0),
    ],
    'ASN': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.9, None, 0.0, -124.4),
        ('CG', 'N', 'CA', 'CB', 1.52, 112.7, 0, 1.0, 0.0),
        ('OD1', 'CA', 'CB', 'CG', 1.23, 120.7, 1, 1.0, 0.0),
        ('ND2', 'CA', 'CB', 'CG', 1.33, 116.5, 1, 1.0, 180.0),
    ],
    'ASP': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.9, None, 0.0, -123.3),
        ('CG', 'N', 'CA', 'CB', 1.51, 113.0, 0, 1.0, 0.0),
        ('OD1', 'CA', 'CB', 'CG', 1.25, 119.4, 1, 1.0, 0.0),
        ('OD2', 'CA', 'CB', 'CG', 1.25, 118.0, 1, 1.0, 180.0),
    ],
    'CYS': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.2, None, 0.0, -122.3),
        ('SG', 'N', 'CA', 'CB', 1.80, 114.2, 0, 1.0, 0.0),
    ],
    'GLN': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.5, None, 0.0, -123.4),
        ('CG', 'N', 'CA', 'CB', 1.52, 113.9, 0, 1.0, 0.0),
        ('CD', 'CA', 'CB', 'CG', 1.51, 112.7, 1, 1.0, 0.0),
        ('OE1', 'CB', 'CG', 'CD', 1.23, 121.0, 2, 1.0, 0.0),
        ('NE2', 'CB', 'CG', 'CD', 1.33, 116.4, 2, 1.0, 180.0),
    ],
    'GLU': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.9, None, 0.0, -121.9),
        ('CG', 'N', 'CA', 'CB', 1.52, 114.7, 0, 1.0, 0.0),
        ('CD', 'CA', 'CB', 'CG', 1.51, 113.5, 1, 1.0, 0.0),
        ('OE1', 'CB', 'CG', 'CD', 1.25, 119.1, 2, 1.0, 0.0),
        ('OE2', 'CB', 'CG', 'CD', 1.25, 118.1, 2, 1.0, 180.0),
    ],
    'HIS': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.6, None, 0.0, -123.0),
        ('CG', 'N', 'CA', 'CB', 1.50, 113.5, 0, 1.0, 0.0),
        ('ND1', 'CA', 'CB', 'CG', 1.38, 122.8, 1, 1.0, 0.0),
        ('CD2', 'CA', 'CB', 'CG', 1.35, 131.1, 1, 1.0, 179.0),
        ('CE1', 'CB', 'CG', 'ND1', 1.32, 109.3, None, 0.0, 180.0),
        ('NE2', 'CB', 'CG', 'CD2', 1.37, 107.2, None, 0.0, 180.0),
    ],
    'ILE': [
        ('CB', 'C', 'N', 'CA', 1.56, 111.8, None, 0.0, -123.4),
        ('CG1', 'N', 'CA', 'CB', 1.53, 110.3, 0, 1.0, 0.0),
        ('CG2', 'N', 'CA', 'CB', 1.53, 110.9, 0, 1.0, -124.0),
        ('CD1', 'CA', 'CB', 'CG1', 1.52, 113.8, 1, 1.0, 0.0),
    ],
    'LEU': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.2, None, 0.0, -123.5),
        ('CG', 'N', 'CA', 'CB', 1.53, 116.6, 0, 1.0, 0.0),
        ('CD1', 'CA', 'CB', 'CG', 1.52, 110.2, 1, 1.0, 0.0),
        ('CD2', 'CA', 'CB', 'CG', 1.52, 110.1, 1, 1.0, 121.9),
    ],
    'LYS': [
        ('CB', 'C', 'N', 'CA', 1.53, 111.0, None, 0.0, -122.3),
        ('CG', 'N', 'CA', 'CB', 1.52, 114.0, 0, 1.0, 0.0),
        ('CD', 'CA', 'CB', 'CG', 1.52, 111.5, 1, 1.0, 0.0),
        ('CE', 'CB', 'CG', 'CD', 1.52, 111.7, 2, 1.0, 0.0),
        ('NZ', 'CG', 'CD', 'CE', 1.49, 111.2, 3, 1.0, 0.0),
    ],
    'MET': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.4, None, 0.0, -122.9),
        ('CG', 'N', 'CA', 'CB', 1.53, 113.3, 0, 1.0, 0.0),
        ('SD', 'CA', 'CB', 'CG', 1.81, 112.1, 1, 1.0, 0.0),
        ('CE', 'CB', 'CG', 'SD', 1.79, 100.1, 2, 1.0, 0.0),
    ],
    'PHE': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.9, None, 0.0, -123.0),
        ('CG', 'N', 'CA', 'CB', 1.50, 113.8, 0, 1.0, 0.0),
        ('CD1', 'CA', 'CB', 'CG', 1.39, 120.6, 1, 1.0, 0.0),
        ('CD2', 'CA', 'CB', 'CG', 1.39, 120.5, 1, 1.0, 180.0),
        ('CE1', 'CB', 'CG', 'CD1', 1.39, 120.8, None, 0.0, 180.0),
        ('CE2', 'CB', 'CG', 'CD2', 1.39, 120.9, None, 0.0, 180.0),
        ('CZ', 'CG', 'CD1', 'CE1', 1.39, 119.8, None, 0.0, 0.0),
    ],
    'PRO': [
        ('CB', 'C', 'N', 'CA', 1.53, 102.9, None, 0.0, -120.8),
        ('CG', 'N', 'CA', 'CB', 1.49, 104.0, 0, 1.0, 0.0),
        ('CD', 'CB', 'CA', 'N', 1.48, 111.0, 0, -0.33, -2.8),
    ],
    'SER': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.8, None, 0.0, -123.1),
        ('OG', 'N', 'CA', 'CB', 1.41, 110.5, 0, 1.0, 0.0),
    ],
    'THR': [
        ('CB', 'C', 'N', 'CA', 1.55, 111.3, None, 0.0, -123.2),
        ('OG1', 'N', 'CA', 'CB', 1.43, 109.2, 0, 1.0, 0.0),
        ('CG2', 'N', 'CA', 'CB', 1.53, 111.1, 0, 1.0, -121.2),
    ],
    'TRP': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.8, None, 0.0, -123.2),
        ('CG', 'N', 'CA', 'CB', 1.50, 114.1, 0, 1.0, 0.0),
        ('CD1', 'CA', 'CB', 'CG', 1.37, 126.9, 1, 1.0, 0.0),
        ('CD2', 'CA', 'CB', 'CG', 1.44, 126.8, 1, 1.0, 180.0),
        ('NE1', 'CB', 'CG', 'CD1', 1.37, 110.2, None, 0.0, 180.0),
        ('CE2', 'CB', 'CG', 'CD2', 1.41, 107.2, None, 0.0, 180.0),
        ('CE3', 'CB', 'CG', 'CD2', 1.40, 134.0, None, 0.0, 0.0),
        ('CZ2', 'CG', 'CD2', 'CE2', 1.40, 122.4, None, 0.0, 180.0),
        ('CZ3', 'CG', 'CD2', 'CE3', 1.39, 118.7, None, 0.0, 180.0),
        ('CH2', 'CD2', 'CE2', 'CZ2', 1.38, 117.5, None, 0.0, 0.0),
    ],
    'TYR': [
        ('CB', 'C', 'N', 'CA', 1.53, 110.8, None, 0.0, -122.0),
        ('CG', 'N', 'CA', 'CB', 1.51, 114.9, 0, 1.0, 0.0),
        ('CD1', 'CA', 'CB', 'CG', 1.39, 121.0, 1, 1.0, 0.0),
        ('CD2', 'CA', 'CB', 'CG', 1.39, 120.9, 1, 1.0, 180.0),
        ('CE1', 'CB', 'CG', 'CD1', 1.39, 121.2, None, 0.0, 180.0),
        ('CE2', 'CB', 'CG', 'CD2', 1.39, 121.2, None, 0.0, 180.0),
        ('CZ', 'CG', 'CD1', 'CE1', 1.38, 119.5, None, 0.0, 0.0),
        ('OH', 'CD1', 'CE1', 'CZ', 1.37, 119.7, None, 0.0, 180.0),
    ],
    'VAL': [
        ('CB', 'C', 'N', 'CA', 1.55, 111.7, None, 0.0, -123.5),
        ('CG1', 'N', 'CA', 'CB', 1.52, 110.8, 0, 1.0, 0.0),
        ('CG2', 'N', 'CA', 'CB', 1.52, 110.4, 0, 1.0, 123.8),
    ],
}

# Residue names that share the side chain of a standard amino acid.
SIDE_CHAIN_ALIASES = {
    'HID': 'HIS', 'HIE': 'HIS', 'HIP': 'HIS', 'CYX': 'CYS', 'CYM': 'CYS',
    'ASH': 'ASP', 'GLH': 'GLU', 'LYN': 'LYS', 'ARN': 'ARG',
}

# Torsion values (degrees) tried for each free side-chain torsion, in
# order of preference.
_CHI1 = (-60, 180, 60)
_SP3 = (180, -60, 60)
_PLANAR = (90, -90, 0, 180, 30, -30, 60, -60, 120, -120, 150, -150)
_SYMMETRIC = (90, 0, 30, 60, 120, 150)      # groups with twofold symmetry
CHI_CHOICES = {
    'ARG': (_CHI1, _SP3, _SP3, (180, 90, -90)),
    'ASN': (_CHI1, _PLANAR),
    'ASP': (_CHI1, _SYMMETRIC),
    'CYS': (_CHI1,),
    'GLN': (_CHI1, _SP3, _PLANAR),
    'GLU': (_CHI1, _SP3, _SYMMETRIC),
    'HIS': (_CHI1, _PLANAR),
    'ILE': (_CHI1, _SP3),
    'LEU': (_CHI1, _SP3),
    'LYS': (_CHI1, _SP3, _SP3, _SP3),
    'MET': (_CHI1, _SP3, _SP3),
    'PHE': (_CHI1, _SYMMETRIC),
    'PRO': ((28, -30),),                    # the two ring puckers
    'SER': (_CHI1,),
    'THR': (_CHI1,),
    'TRP': (_CHI1, _PLANAR),
    'TYR': (_CHI1, _SYMMETRIC),
    'VAL': (_SP3,),
}
# A rebuilt atom closer to another atom than these limits (angstroms) is
# a short contact.  The limits lie at the lower end of the distances
# observed in crystal structures: polar atoms (N, O) form hydrogen bonds
# and salt bridges, a polar atom can coordinate a metal ion, and two
# sulfur atoms can form a disulfide bond, so their limits are shorter.
REBUILD_CONTACT_LIMIT = 3.0             # two non-polar atoms
REBUILD_MIXED_CONTACT_LIMIT = 2.8       # a polar and a non-polar atom
REBUILD_POLAR_CONTACT_LIMIT = 2.4       # two polar atoms
REBUILD_BONDED_CONTACT_LIMIT = 1.9      # metal coordination, disulfide
# Backbone atoms of the neighbouring residues (and of the residue
# itself) are only a few bonds away, so their limits are shorter.
REBUILD_BACKBONE_RELIEF = 0.3
# The search stops at the first conformation in which every contact
# exceeds its limit by this margin.
REBUILD_CONTACT_MARGIN = 0.4
REBUILD_NEIGHBOUR_RADIUS = 16.0  # angstroms around CA considered


def read_missing_remarks(lines):
    """Read REMARK 465 (missing residues) and REMARK 470 (missing atoms).

    Returns (has_remarks, missing_residues, missing_atoms):
    missing_residues maps a chain ID to a dictionary {residue number:
    residue name}, and missing_atoms maps a text such as 'LYS A 45' to
    the missing atom names.  A PDB entry omits these remarks when
    nothing is missing, so their absence is conclusive only if the file
    has REMARK records.
    """
    has_remarks = any(line.startswith("REMARK") for line in lines)
    # In both remarks the residue table follows a column-header line.
    missing_residues = defaultdict(dict)
    missing_atoms = {}
    in_465_table = in_470_table = False
    for line in lines:
        if line.startswith("REMARK 465"):
            if "RES C SSSEQI" in line:
                in_465_table = True
            elif in_465_table and line[14:15] == " ":
                number = residue_number(line[21:26])
                if number is not None and line[15:18].strip():
                    missing_residues[line[19:20]][number] = \
                        line[15:18].strip().upper()
        elif line.startswith("REMARK 470"):
            if "RES CSSEQI" in line:
                in_470_table = True
            elif in_470_table and line[14:15] == " ":
                number = residue_number(line[20:24])
                atoms = line[25:].split()
                if number is not None and line[15:18].strip() and atoms:
                    key = f"{line[15:18]} {line[19:20]} {number}"
                    missing_atoms[key] = " ".join(atoms)
    return has_remarks, missing_residues, missing_atoms


def place_atom(a, b, c, bond, angle, torsion):
    """Coordinates of an atom bonded to c.

    The atom lies at the distance `bond` from c, with the angle
    b-c-atom and the torsion a-b-c-atom (both in degrees).
    """
    bc = [c[k] - b[k] for k in range(3)]
    norm = math.sqrt(sum(x * x for x in bc))
    bc = [x / norm for x in bc]
    ab = [b[k] - a[k] for k in range(3)]
    n = [ab[1] * bc[2] - ab[2] * bc[1],
         ab[2] * bc[0] - ab[0] * bc[2],
         ab[0] * bc[1] - ab[1] * bc[0]]
    norm = math.sqrt(sum(x * x for x in n))
    n = [x / norm for x in n]
    m = [n[1] * bc[2] - n[2] * bc[1],
         n[2] * bc[0] - n[0] * bc[2],
         n[0] * bc[1] - n[1] * bc[0]]
    angle = math.radians(angle)
    torsion = math.radians(torsion)
    along = -bond * math.cos(angle)
    across = bond * math.sin(angle) * math.cos(torsion)
    upward = bond * math.sin(angle) * math.sin(torsion)
    return tuple(c[k] + along * bc[k] + across * m[k] + upward * n[k]
                 for k in range(3))


def contact_class(element):
    """Class of an element for the contact limits."""
    element = element.strip().upper()
    if element in ("N", "O"):
        return "polar"
    if element == "S":
        return "sulfur"
    if element in METAL_ELEMENTS:
        return "metal"
    return "other"


def contact_limit(class1, class2):
    """Shortest acceptable distance between atoms of two classes."""
    classes = {class1, class2}
    if classes == {"polar"}:
        return REBUILD_POLAR_CONTACT_LIMIT
    if classes in ({"metal", "polar"}, {"metal", "sulfur"}, {"sulfur"}):
        return REBUILD_BONDED_CONTACT_LIMIT
    if "polar" in classes:
        return REBUILD_MIXED_CONTACT_LIMIT
    return REBUILD_CONTACT_LIMIT


def is_hydrogen(line):
    """True if an ATOM/HETATM record describes a hydrogen atom."""
    element = line[76:78].strip().upper()
    if element:
        return element in ("H", "D")
    return get_element(line[12:16]) == "H"


# Atom names of other naming conventions (CHARMM, GROMACS).
ATOM_NAME_ALIASES = {
    ('ILE', 'CD'): 'CD1',
    (None, 'OT1'): 'O', (None, 'O1'): 'O',
}


def read_residues(lines):
    """Collect the amino-acid residues (ATOM records) of a structure.

    Returns a list of dictionaries with the keys 'key' (chain, residue
    number with insertion code, residue name), 'resname', 'atoms'
    (heavy-atom name -> coordinates; first alternate location only),
    'bfactors', and 'first' and 'last' (indices of the first and last
    line of the residue, the latter including its ANISOU records).
    """
    residues = []
    current = None
    for index, line in enumerate(lines):
        if line.startswith("ANISOU") and current is not None \
                and (line[21], line[22:27], line[17:20]) == current['key']:
            current['last'] = index
            continue
        if not (line.startswith("ATOM") and len(line) >= 54):
            continue
        key = (line[21], line[22:27], line[17:20])
        if current is None or current['key'] != key:
            current = {'key': key, 'resname': line[17:20], 'atoms': {},
                       'altloc': line[16], 'bfactors': [],
                       'first': index, 'last': index}
            residues.append(current)
        current['last'] = index
        if is_hydrogen(line):
            continue
        if line[16] not in (" ", current['altloc']):
            if current['altloc'] == " ":
                current['altloc'] = line[16]
            else:
                continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]),
                   float(line[46:54]))
        except ValueError:
            continue
        name = line[12:16].strip()
        resname = canonical_residue_name(line[17:20])
        name = ATOM_NAME_ALIASES.get(
            (resname, name), ATOM_NAME_ALIASES.get((None, name), name))
        current['atoms'].setdefault(name, xyz)
        try:
            current['bfactors'].append(float(line[60:66]))
        except ValueError:
            pass
    return residues


def side_chain_template(resname):
    """Side-chain template of a residue name (None if not known)."""
    return SIDE_CHAINS.get(canonical_residue_name(resname))


def atoms_to_rebuild(residue):
    """Names of the side-chain atoms of a residue that must be built.

    These are the missing atoms and, for consistency, any existing atom
    further along the side chain that is bonded to a missing one: its
    position no longer fits the rebuilt atom.  A missing CB is the
    exception, because its position is fixed by the backbone, so the
    existing atoms beyond it are kept.
    """
    template = side_chain_template(residue['resname'])
    if template is None:
        return []
    rebuild = []
    for atom, _, _, parent, *_ in template:
        if atom not in residue['atoms'] \
                or (parent in rebuild and parent != "CB"):
            rebuild.append(atom)
    return rebuild


def canonical_residue_name(resname):
    """Name of the standard amino acid with the same side chain."""
    name = resname.strip().upper()
    return SIDE_CHAIN_ALIASES.get(name, name)


def tightest_contact(residue, rebuild, atoms, neighbours):
    """Tightest contact of the rebuilt atoms of one residue.

    `atoms` maps the atom names of the residue to coordinates, and
    `neighbours` is a list of (coordinates, label, contact class,
    relief), where the relief shortens the contact limit of that atom.
    Returns (clearance, distance, label); the clearance is the distance
    minus the contact limit of the atom pair, so a negative value is a
    short contact.  CB is not scored: its position is fixed by the
    backbone.
    """
    resname = canonical_residue_name(residue['resname'])
    # Own backbone atoms count as neighbours for atoms at the delta
    # position and beyond (closer atoms are bonded neighbours of them).
    own_backbone = [(atoms[name], f"{name} of the same residue",
                     contact_class(name), REBUILD_BACKBONE_RELIEF)
                    for name in ("N", "C", "O") if name in atoms]
    best = (float("inf"), float("inf"), "")
    for atom in rebuild:
        if atom == "CB":
            continue
        x, y, z = atoms[atom]
        kind = contact_class(atom[0])
        distant = resname != "PRO" and atom[1:2] not in ("B", "G")
        for (ox, oy, oz), label, other_kind, relief in (
                neighbours + own_backbone if distant else neighbours):
            d2 = (x - ox) ** 2 + (y - oy) ** 2 + (z - oz) ** 2
            if d2 < 36.0:
                dist = math.sqrt(d2)
                clearance = dist + relief - contact_limit(kind, other_kind)
                if clearance < best[0]:
                    best = (clearance, dist, f"{atom} to {label}")
    return best


def rebuild_side_chain(residue, rebuild, neighbours, fine=False):
    """Build the atoms `rebuild` of a residue, avoiding short contacts.

    Free side-chain torsions are sampled, and the conformation whose
    tightest contact (see tightest_contact) has the largest clearance
    is selected; the search stops at the first conformation with a
    clearance of REBUILD_CONTACT_MARGIN.  Torsions fixed by existing
    atoms are kept.  With fine=True the torsions are sampled on a
    regular grid instead of the preferred values.
    Returns (new_atoms, (clearance, distance, label)).
    """
    resname = canonical_residue_name(residue['resname'])
    template = SIDE_CHAINS[resname]
    kept = {name: xyz for name, xyz in residue['atoms'].items()
            if name not in rebuild}

    # Torsions that are already defined by an existing atom.
    known = {}
    for atom, a, b, c, _, _, chi, scale, offset in template:
        if chi is not None and chi not in known and scale \
                and all(name in kept for name in (atom, a, b, c)):
            known[chi] = (dihedral(kept[a], kept[b], kept[c], kept[atom])
                          - offset) / scale
    needed = sorted({chi for atom, *_, chi, _, _ in template
                     if atom in rebuild and chi is not None
                     and chi not in known})
    choices = []
    for chi in needed:
        if fine:
            step = 30 if len(needed) <= 3 else 60
            choices.append(tuple(range(-180, 180, step)))
        else:
            choices.append(CHI_CHOICES[resname][chi])

    def build(values):
        chis = dict(known)
        chis.update(zip(needed, values))
        atoms = dict(kept)
        for atom, a, b, c, bond, angle, chi, scale, offset in template:
            if atom in rebuild:
                torsion = offset if chi is None else \
                    scale * chis[chi] + offset
                atoms[atom] = place_atom(atoms[a], atoms[b], atoms[c],
                                         bond, angle, torsion)
        return atoms

    def combinations(index=0):
        if index == len(choices):
            yield ()
            return
        for value in choices[index]:
            for rest in combinations(index + 1):
                yield (value,) + rest

    best_atoms, best = None, (-float("inf"), 0.0, "")
    for values in combinations():
        atoms = build(values)
        contact = tightest_contact(residue, rebuild, atoms, neighbours)
        if contact[0] > best[0]:
            best_atoms, best = atoms, contact
        if contact[0] >= REBUILD_CONTACT_MARGIN:
            break
    return {atom: best_atoms[atom] for atom in rebuild}, best


# Ideal backbone geometry (angstroms and degrees).
BOND_C_N, BOND_N_CA, BOND_CA_C, BOND_C_O = 1.33, 1.46, 1.52, 1.23
ANGLE_CA_C_N, ANGLE_C_N_CA, ANGLE_N_CA_C, ANGLE_CA_C_O = 116.6, 121.7, \
    111.0, 120.5
# Common backbone conformations (phi, psi): helix, strand, polyproline
# II, bridge; the last two are available to glycine only.
PHI_PSI_REGIONS = ((-63, -43), (-120, 130), (-70, 145), (-90, 0),
                   (80, 10), (90, -170))
PROLINE_PHI = -65.0
OMEGA_TOLERANCE = 12.0          # degrees of deviation from trans allowed
LOOP_CLOSURE_TOLERANCE = 0.05   # angstroms, r.m.s. over N, CA, C
LOOP_CLOSURE_LIMIT = 0.30       # worse loops are not accepted
LONG_LOOP = 12                  # residues; longer loops are unreliable
MAX_LOOP = 30                   # residues; longer loops are not built
MAX_SPAN_PER_RESIDUE = 3.5      # angstroms between consecutive CA atoms


def rotate_point(point, origin, axis, cosine, sine):
    """Rotate a point about the unit vector `axis` through `origin`."""
    vx, vy, vz = (point[0] - origin[0], point[1] - origin[1],
                  point[2] - origin[2])
    ux, uy, uz = axis
    dot = ux * vx + uy * vy + uz * vz
    return (origin[0] + vx * cosine + (uy * vz - uz * vy) * sine
            + ux * dot * (1 - cosine),
            origin[1] + vy * cosine + (uz * vx - ux * vz) * sine
            + uy * dot * (1 - cosine),
            origin[2] + vz * cosine + (ux * vy - uy * vx) * sine
            + uz * dot * (1 - cosine))


def close_loop(atoms, targets, names, generator, sweeps):
    """Close a loop by cyclic coordinate descent.

    `atoms` is the flat list N, CA, C of the fixed residue before the
    loop, of the loop residues, and of a movable copy of the residue
    after the loop; `targets` are the true positions of that residue.
    The phi and psi torsions (and, within OMEGA_TOLERANCE, the omega
    torsions) are rotated in turn so that the copy moves onto its
    target.  `names` are the residue names of the loop residues and of
    the residue after the loop (the phi of a proline is not rotated).
    Returns the r.m.s. distance of the copy from its target.
    """
    last = len(atoms) - 1
    bonds = [index for index in range(2, last - 1)
             if not (index % 3 == 0 and names[index // 3 - 1] == "PRO")]

    def error():
        return math.sqrt(sum(distance(atoms[last - 2 + k], targets[k]) ** 2
                             for k in range(3)) / 3)

    rms = error()
    for _ in range(sweeps):
        if rms < LOOP_CLOSURE_TOLERANCE:
            break
        generator.shuffle(bonds)
        for index in bonds:
            origin = atoms[index + 1]
            axis = [origin[k] - atoms[index][k] for k in range(3)]
            norm = math.sqrt(sum(x * x for x in axis))
            axis = [x / norm for x in axis]
            # Rotation angle that brings the three end atoms closest to
            # their targets.
            numerator = denominator = 0.0
            for k in range(3):
                moving = atoms[last - 2 + k]
                if last - 2 + k < index + 2:
                    continue
                along = sum((moving[j] - origin[j]) * axis[j]
                            for j in range(3))
                foot = [origin[j] + along * axis[j] for j in range(3)]
                r = [moving[j] - foot[j] for j in range(3)]
                length = math.sqrt(sum(x * x for x in r))
                if length < 1e-6:
                    continue
                r = [x / length for x in r]
                s = [axis[1] * r[2] - axis[2] * r[1],
                     axis[2] * r[0] - axis[0] * r[2],
                     axis[0] * r[1] - axis[1] * r[0]]
                f = [targets[k][j] - foot[j] for j in range(3)]
                denominator += sum(f[j] * r[j] for j in range(3)) * length
                numerator += sum(f[j] * s[j] for j in range(3)) * length
            angle = math.atan2(numerator, denominator)
            if index % 3 == 2:
                # A peptide bond stays close to trans: limit the
                # rotation so that omega stays within the tolerance.
                omega = dihedral(atoms[index - 1], atoms[index],
                                 atoms[index + 1], atoms[index + 2])
                deviation = (omega % 360.0) - 180.0
                # Rotating the atoms after the bond by an angle changes
                # the torsion by the same angle.
                new = max(-OMEGA_TOLERANCE,
                          min(OMEGA_TOLERANCE,
                              deviation + math.degrees(angle)))
                angle = math.radians(new - deviation)
            if abs(angle) < 1e-7:
                continue
            cosine, sine = math.cos(angle), math.sin(angle)
            for k in range(index + 2, last + 1):
                atoms[k] = rotate_point(atoms[k], origin, axis, cosine, sine)
        rms = error()
    return rms


def random_torsion(resname, which, generator, extended=False):
    """Draw a phi or psi value from the common backbone conformations."""
    if which == "phi" and resname == "PRO":
        return PROLINE_PHI
    if extended:
        regions = PHI_PSI_REGIONS[1:3]
    elif resname == "GLY":
        regions = PHI_PSI_REGIONS
    else:
        regions = PHI_PSI_REGIONS[:4]
    value = generator.choice(regions)[0 if which == "phi" else 1]
    return value + generator.gauss(0, 15)


def residue_after(previous, psi, phi):
    """Backbone (N, CA, C) of the residue that follows `previous`.

    `psi` is the psi torsion of the previous residue and `phi` the phi
    torsion of the new one; the peptide bond is trans.
    """
    n, ca, c = previous
    new_n = place_atom(n, ca, c, BOND_C_N, ANGLE_CA_C_N, psi)
    new_ca = place_atom(ca, c, new_n, BOND_N_CA, ANGLE_C_N_CA, 180.0)
    new_c = place_atom(c, new_n, new_ca, BOND_CA_C, ANGLE_N_CA_C, phi)
    return new_n, new_ca, new_c


def residue_before(following, phi, psi):
    """Backbone (N, CA, C) of the residue that precedes `following`.

    `phi` is the phi torsion of the following residue and `psi` the psi
    torsion of the new one; the peptide bond is trans.
    """
    n, ca, c = following
    new_c = place_atom(c, ca, n, BOND_C_N, ANGLE_C_N_CA, phi)
    new_ca = place_atom(ca, n, new_c, BOND_CA_C, ANGLE_CA_C_N, 180.0)
    new_n = place_atom(n, new_c, new_ca, BOND_N_CA, ANGLE_N_CA_C, psi)
    return new_n, new_ca, new_c


def carbonyl_oxygen(ca, c, next_n):
    """Carbonyl O of a residue, in the plane of the peptide bond."""
    return place_atom(next_n, ca, c, BOND_C_O, ANGLE_CA_C_O, 180.0)


def beta_carbon(n, ca, c):
    """Ideal position of CB (used to keep room for the side chain)."""
    return place_atom(c, n, ca, 1.53, 110.4, -122.8)


def overlap(atoms, grid, skipped, earlier):
    """Total depth of the short contacts of some new backbone atoms.

    `atoms` is a list of (coordinates, contact class).  They are
    compared with the existing atoms in `grid` (4-angstrom cells of
    (coordinates, residue key, contact class); atoms of the residue
    keys in `skipped` are ignored) and with the atoms `earlier` built
    in non-neighbouring new residues.  The depth of a contact is the
    amount by which it falls below its contact limit.
    """
    total = 0.0
    for (x, y, z), kind in atoms:
        cx, cy, cz = int(x // 4), int(y // 4), int(z // 4)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for (ox, oy, oz), key, other in grid.get(
                            (cx + dx, cy + dy, cz + dz), ()):
                        d2 = (x - ox) ** 2 + (y - oy) ** 2 + (z - oz) ** 2
                        if d2 < 9.0 and key not in skipped:
                            depth = contact_limit(kind, other) \
                                - math.sqrt(d2)
                            if depth > 0:
                                total += depth
        for (ox, oy, oz), other in earlier:
            d2 = (x - ox) ** 2 + (y - oy) ** 2 + (z - oz) ** 2
            if d2 < 9.0:
                depth = contact_limit(kind, other) - math.sqrt(d2)
                if depth > 0:
                    total += depth
    return total


def residue_atoms(backbone, name, oxygen=None):
    """(coordinates, contact class) of N, CA, C, O, and CB of a residue."""
    n, ca, c = backbone
    atoms = [(n, "polar"), (ca, "other"), (c, "other")]
    if oxygen is not None:
        atoms.append((oxygen, "polar"))
    if name != "GLY":
        atoms.append((beta_carbon(n, ca, c), "other"))
    return atoms


def grow_backbone(segment, grid, generator, centre):
    """Grow the backbone of a run of missing residues, one at a time.

    For each new residue several (phi, psi) pairs are tried, and the
    one with the smallest overlap with the surroundings is kept.  In a
    gap, a residue must also stay within reach of the far end; in a
    terminal run, the residue farthest from the centre of the
    structure is preferred, so that the tail points into the solvent.
    Returns the list of (N, CA, C) of the new residues in chain order
    (for a gap, followed by a movable copy of the residue after it).
    """
    names = segment['names']
    count = len(names)
    before, after = segment['before'], segment['after']
    forward = segment['kind'] != "N-terminus"
    anchor = before if forward else after
    current = tuple(anchor['atoms'][name] for name in ("N", "CA", "C"))
    target = after['atoms']["N"] if segment['kind'] == "gap" else None
    extended = segment['kind'] != "gap"
    order = range(count) if forward else range(count - 1, -1, -1)

    # The psi of the residue before the run is fixed by its O atom.
    fixed_psi = None
    if forward and "O" in before['atoms']:
        fixed_psi = dihedral(*current, before['atoms']["O"]) - 180.0

    built = {}                   # position in the run -> (N, CA, C)
    placed = []                  # (position, [(coordinates, class)])
    previous_name = canonical_residue_name(anchor['resname'])
    for step, position in enumerate(order):
        name = names[position]
        skipped = {anchor['key']} if step == 0 else set()
        earlier = [atom for other, atoms in placed
                   if abs(other - position) >= 2 for atom in atoms]
        best = None
        for trial in range(16):
            if forward:
                psi = fixed_psi if step == 0 and fixed_psi is not None \
                    else random_torsion(previous_name, "psi", generator,
                                        extended)
                phi = random_torsion(name, "phi", generator, extended)
                backbone = residue_after(current, psi, phi)
                oxygen = None
            else:
                phi = random_torsion(previous_name, "phi", generator,
                                     extended)
                psi = random_torsion(name, "psi", generator, extended)
                backbone = residue_before(current, phi, psi)
                oxygen = carbonyl_oxygen(backbone[1], backbone[2],
                                         current[0])
            atoms = residue_atoms(backbone, name, oxygen)
            score = overlap(atoms, grid, skipped, earlier)
            if target is not None:
                # Stay within reach of the far end of the gap.
                reach = MAX_SPAN_PER_RESIDUE * (count - step - 1) + 1.4
                excess = distance(backbone[2], target) - reach
                if excess > 0:
                    score += 10.0 * excess
            elif score < 1e-9:
                # A tail should point away from the structure.
                score = -1e-3 * distance(backbone[1], centre)
            if best is None or score < best[0]:
                best = (score, backbone, atoms)
            if target is not None and score < 1e-9:
                break
        _, backbone, atoms = best
        built[position] = backbone
        placed.append((position, atoms))
        current, previous_name = backbone, name

    backbone = [built[position] for position in range(count)]
    if segment['kind'] == "gap":
        after_name = canonical_residue_name(after['resname'])
        backbone.append(residue_after(
            backbone[-1], random_torsion(names[-1], "psi", generator),
            random_torsion(after_name, "phi", generator)))
    return backbone


def build_missing_segment(segment, grid, generator, centre):
    """Build the backbone of one run of missing residues.

    `segment` describes the run (see find_missing_segments).  A gap
    inside a chain is grown from the residue before it and then closed
    onto the residue after it; a terminal run is grown as a free tail.
    Several conformations are built, and the one with the smallest
    overlap with the surroundings is kept.  The best loop is then
    refined: single torsions are changed at random, the loop is closed
    again, and changes that reduce the overlap are kept.
    Returns (residues, closure_error, atoms_in_contact), where
    `residues` is a list of {atom name: coordinates} (N, CA, C, O), or
    None if the gap could not be closed.
    """
    names = segment['names']
    count = len(names)
    before, after = segment['before'], segment['after']
    is_gap = segment['kind'] == "gap"
    if not is_gap or count > LONG_LOOP:
        attempts = 30
    elif count > 6:
        attempts = 80
    else:
        attempts = 120
    sweeps = 150
    last_torsion = generator.choice((-40.0, 140.0))
    if is_gap:
        start = [before['atoms'][name] for name in ("N", "CA", "C")]
        targets = [after['atoms'][name] for name in ("N", "CA", "C")]
        loop_names = names + [canonical_residue_name(after['resname'])]

    def evaluate(backbone):
        """Overlap of a complete conformation, with its O atoms."""
        new = []
        for r, (n, ca, c) in enumerate(backbone):
            if r + 1 < count:
                next_n = backbone[r + 1][0]
            else:
                next_n = after['atoms']["N"] if after is not None else None
            if next_n is not None:
                oxygen = carbonyl_oxygen(ca, c, next_n)
            else:
                oxygen = place_atom(n, ca, c, BOND_C_O, ANGLE_CA_C_O,
                                    last_torsion)
            new.append({"N": n, "CA": ca, "C": c, "O": oxygen})
        scored = [residue_atoms((atoms["N"], atoms["CA"], atoms["C"]),
                                names[r], atoms["O"])
                  for r, atoms in enumerate(new)]
        total = 0.0
        in_contact = 0
        for r, atoms in enumerate(scored):
            skipped = set()
            if r == 0 and before is not None:
                skipped.add(before['key'])
            if r == count - 1 and after is not None:
                skipped.add(after['key'])
            earlier = [atom for s, others in enumerate(scored)
                       if abs(s - r) >= 2 for atom in others]
            for atom in atoms:
                depth = overlap([atom], grid, skipped, earlier)
                total += depth
                in_contact += depth > 0
        return round(total, 3), in_contact, new

    best = None                  # (score, new, closure, contacts, atoms)
    for _ in range(attempts):
        backbone = grow_backbone(segment, grid, generator, centre)
        closure = 0.0
        atoms = None
        if is_gap:
            atoms = start + [atom for residue in backbone
                             for atom in residue]
            closure = close_loop(atoms, targets, loop_names, generator,
                                 sweeps)
            backbone = [tuple(atoms[3 * r + 3:3 * r + 6])
                        for r in range(count)]
        total, in_contact, new = evaluate(backbone)
        score = (closure > LOOP_CLOSURE_LIMIT, total, closure)
        if best is None or score < best[0]:
            best = (score, new, closure, in_contact, atoms)
        if not score[0] and total == 0:
            break

    score, new, closure, in_contact, atoms = best
    if score[0]:
        return None, closure, in_contact

    if is_gap and score[1] > 0:
        # Refine the best loop.
        bonds = [index for index in range(3, len(atoms) - 3)
                 if index % 3 != 2
                 and not (index % 3 == 0
                          and loop_names[index // 3 - 1] == "PRO")]
        total = score[1]
        # The cost of one step grows with the square of the length.
        steps = 250 if count <= LONG_LOOP \
            else max(20, int(250 * (LONG_LOOP / count) ** 2))
        for _ in range(steps):
            if total == 0:
                break
            trial = list(atoms)
            index = generator.choice(bonds)
            origin = trial[index + 1]
            axis = [origin[k] - trial[index][k] for k in range(3)]
            norm = math.sqrt(sum(x * x for x in axis))
            axis = [x / norm for x in axis]
            angle = math.radians(generator.gauss(0, 20))
            cosine, sine = math.cos(angle), math.sin(angle)
            for k in range(index + 2, len(trial)):
                trial[k] = rotate_point(trial[k], origin, axis, cosine,
                                        sine)
            trial_closure = close_loop(trial, targets, loop_names,
                                       generator, 40)
            if trial_closure > max(closure, LOOP_CLOSURE_TOLERANCE * 2):
                continue
            backbone = [tuple(trial[3 * r + 3:3 * r + 6])
                        for r in range(count)]
            trial_total, trial_contact, trial_new = evaluate(backbone)
            if trial_total < total:
                atoms, total, closure = trial, trial_total, trial_closure
                new, in_contact = trial_new, trial_contact
    return new, closure, in_contact


def segment_label(segment):
    """Text such as 'Chain A 16-38' for a run of missing residues."""
    # Negative residue numbers are joined with "to" for legibility.
    joiner = " to " if segment['first'] < 0 else "-"
    return (f"Chain {segment['chain']} {segment['first']}"
            + (f"{joiner}{segment['last']}"
               if segment['last'] != segment['first'] else ""))


def find_missing_segments(missing_residues, residues):
    """Turn the REMARK 465 residues into runs that can be rebuilt.

    Residues that are present in the structure are ignored.  Returns a
    list of dictionaries with the keys 'chain', 'first', 'last',
    'names', 'kind' ('gap', 'N-terminus', 'C-terminus', or None),
    'before' and 'after' (the residues next to the run), 'span' (CA-CA
    distance across a gap), and 'problem' (why the run cannot be
    rebuilt, or None).
    """
    by_chain = defaultdict(list)
    for residue in residues:
        by_chain[residue['key'][0]].append(residue)

    segments = []
    for chain, missing in missing_residues.items():
        members = by_chain.get(chain, [])
        present = {residue_number(residue['key'][1]) for residue in members}
        numbers = sorted(number for number in missing
                         if number not in present)
        runs = []
        for number in numbers:
            if runs and number == runs[-1][-1] + 1:
                runs[-1].append(number)
            else:
                runs.append([number])
        for run in runs:
            segment = {'chain': chain, 'first': run[0], 'last': run[-1],
                       'names': [canonical_residue_name(missing[number])
                                 for number in run],
                       'kind': None, 'before': None, 'after': None,
                       'span': None, 'problem': None}
            segments.append(segment)
            if not members:
                segment['problem'] = "the chain is not in the opened " \
                                     "structure"
                continue
            # The residues next to the run, by position in the chain.
            lower = [index for index, residue in enumerate(members)
                     if (residue_number(residue['key'][1]) or 0) < run[0]]
            index = lower[-1] if lower else -1
            before = members[index] if index >= 0 else None
            after = members[index + 1] if index + 1 < len(members) else None
            segment['before'], segment['after'] = before, after
            if before is not None and after is not None:
                segment['kind'] = "gap"
            elif before is None:
                segment['kind'] = "N-terminus"
            else:
                segment['kind'] = "C-terminus"

            unknown = sorted({name for name in segment['names']
                              if name != "GLY" and name not in SIDE_CHAINS})
            anchors = [residue for residue in (before, after)
                       if residue is not None]
            if unknown:
                segment['problem'] = "non-standard residue " \
                                     + ", ".join(unknown)
            elif any(name not in residue['atoms'] for residue in anchors
                     for name in ("N", "CA", "C")):
                segment['problem'] = "a neighbouring residue has an " \
                                     "incomplete backbone"
            elif (before is not None and residue_number(
                    before['key'][1]) != run[0] - 1) \
                    or (after is not None and residue_number(
                        after['key'][1]) != run[-1] + 1) \
                    or any(residue['key'][1][4:5].strip()
                           for residue in anchors):
                segment['problem'] = "the residue numbers next to the " \
                                     "run do not match the structure"
            elif segment['kind'] == "gap":
                segment['span'] = distance(before['atoms']["CA"],
                                           after['atoms']["CA"])
                if len(run) > MAX_LOOP:
                    segment['problem'] = (
                        f"longer than {MAX_LOOP} residues; use a "
                        "dedicated modelling program")
                elif segment['span'] > MAX_SPAN_PER_RESIDUE * (len(run) + 1):
                    segment['problem'] = (
                        f"its ends are {segment['span']:.1f} Å apart, too "
                        f"far for {len(run)} residue"
                        f"{'s' if len(run) != 1 else ''}")
    return segments


def add_missing_residues(lines, segments):
    """Build the selected runs of missing residues into the structure.

    Returns (new_lines, built), where `built` lists the segments that
    were built.  The new residues are written with the backbone atoms
    N, CA, C, and O; their side chains are added afterwards like any
    other missing side chain.
    """
    # 4-angstrom cells -> (coordinates, residue key, contact class)
    grid = defaultdict(list)
    protein = []
    for line in lines:
        if is_atom_record(line) and len(line) >= 54 \
                and not is_hydrogen(line):
            try:
                xyz = (float(line[30:38]), float(line[38:46]),
                       float(line[46:54]))
            except ValueError:
                continue
            grid[(int(xyz[0] // 4), int(xyz[1] // 4),
                  int(xyz[2] // 4))].append(
                (xyz, (line[21], line[22:27], line[17:20]),
                 contact_class(line[76:78].strip()
                               or get_element(line[12:16]))))
            if line.startswith("ATOM"):
                protein.append(xyz)
    centre = tuple(sum(xyz[k] for xyz in protein) / len(protein)
                   for k in range(3))

    after_line = defaultdict(list)    # line index -> lines to add after
    before_line = defaultdict(list)   # line index -> lines to add before
    dropped = set()                   # indices of TER lines to remove
    built = []
    for segment in segments:
        # The same seed gives the same result each time.
        generator = random.Random(
            f"{segment['chain']}{segment['first']}{segment['last']}")
        label = segment_label(segment)
        new, closure, contacts = build_missing_segment(segment, grid,
                                                       generator, centre)
        if new is None:
            print(f"    {label}: not built; the gap could not be closed "
                  f"with ideal geometry (closure error {closure:.2f} Å).")
            continue
        built.append(segment)
        segment['contacts'] = contacts

        anchors = [residue for residue in (segment['before'],
                                           segment['after'])
                   if residue is not None]
        values = [b for residue in anchors for b in residue['bfactors']]
        bfactor = sum(values) / len(values) if values else 0.0
        anchor = anchors[0]
        template = next(
            line for line in lines[anchor['first']:anchor['last'] + 1]
            if line.startswith("ATOM")).rstrip("\n").ljust(80)
        new_lines = []
        for offset, atoms in enumerate(new):
            resname = segment['names'][offset]
            number = segment['first'] + offset
            key = (segment['chain'], f"{number:>4} ", f"{resname:>3}")
            for name in ("N", "CA", "C", "O"):
                x, y, z = atoms[name]
                new_lines.append(
                    f"ATOM  {0:>5}  {name:<3} {resname:>3} "
                    f"{segment['chain']}{number:>4}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{bfactor:6.2f}"
                    f"{template[66:76]}{name[0]:>2}".rstrip())
                grid[(int(x // 4), int(y // 4), int(z // 4))].append(
                    ((x, y, z), key, contact_class(name[0])))
        if segment['kind'] == "N-terminus":
            before_line[segment['after']['first']] += new_lines
        else:
            after_line[segment['before']['last']] += new_lines
        if segment['kind'] == "gap":
            # A TER record between the two ends no longer applies.
            for index in range(segment['before']['last'] + 1,
                               segment['after']['first']):
                if lines[index].startswith("TER"):
                    dropped.add(index)

        count = len(new)
        note = f"built {count} residue{'s' if count != 1 else ''}"
        if segment['kind'] == "gap":
            note += f"; closure error {closure:.2f} Å"
        note += f"; backbone atoms in short contact: {contacts}"
        print(f"    {label}: {note}")

    new_lines = []
    for index, line in enumerate(lines):
        new_lines += before_line.get(index, [])
        if index not in dropped:
            new_lines.append(line)
        new_lines += after_line.get(index, [])
    return new_lines, built


def residue_label(residue):
    """Text such as 'GLN A 12' for a residue of read_residues."""
    return (f"{residue['resname']} {residue['key'][0]} "
            f"{residue['key'][1].strip()}")


def build_side_chains(lines, residues, candidates):
    """Rebuild the missing side-chain atoms of the `candidates`.

    `candidates` is a list of (residue, atom names to build).  The
    surroundings of a residue are the existing heavy atoms plus the
    atoms already rebuilt in other residues.
    Returns (insertions, replaced, removed_waters, short_contacts):
    the new ATOM lines by line index, the (residue key, atom name)
    pairs whose old lines must be dropped, the residue keys of crystal
    waters to delete, and the number of residues left with a short
    contact.
    """
    # Entries: (coordinates, label, class, residue key, atom name,
    # is a water molecule).
    existing = []
    for line in lines:
        if is_atom_record(line) and len(line) >= 54 \
                and not is_hydrogen(line):
            try:
                xyz = (float(line[30:38]), float(line[38:46]),
                       float(line[46:54]))
            except ValueError:
                continue
            existing.append(
                (xyz, f"{line[12:16].strip()} of {line[17:20]} {line[21]} "
                      f"{line[22:27].strip()}",
                 contact_class(line[76:78].strip()
                               or get_element(line[12:16])),
                 (line[21], line[22:27], line[17:20]), line[12:16].strip(),
                 line[17:20].strip().upper() in WATER_RESIDUES))
    built = {}                   # residue key -> {atom name: coordinates}
    dropped = {residue['key']: set(rebuild)
               for residue, rebuild in candidates}
    removed_waters = set()       # residue keys of waters to delete

    def neighbours_of(residue, skip_waters=False):
        centre = residue['atoms']["CA"]
        limit = REBUILD_NEIGHBOUR_RADIUS ** 2
        near = [entry for entry in existing
                if (entry[0][0] - centre[0]) ** 2
                + (entry[0][1] - centre[1]) ** 2
                + (entry[0][2] - centre[2]) ** 2 <= limit]
        # Residues that are peptide-bonded to this one.
        adjacent = set()
        for xyz, _, _, key, name, _ in near:
            partner = {"C": "N", "N": "C"}.get(name)
            if partner in residue['atoms'] and key != residue['key'] \
                    and distance(xyz, residue['atoms'][partner]) \
                    <= PEPTIDE_MAX_DISTANCE:
                adjacent.add(key)
        is_proline = canonical_residue_name(residue['resname']) == "PRO"
        neighbours = []
        for xyz, text_label, kind, key, name, is_water in near:
            if is_water and (skip_waters or key in removed_waters):
                continue
            if key == residue['key'] or name in dropped.get(key, ()):
                continue
            relief = 0.0
            if key in adjacent and name in ("N", "CA", "C", "O"):
                if is_proline:
                    continue     # the proline ring is bonded to them
                relief = REBUILD_BACKBONE_RELIEF
            neighbours.append((xyz, text_label, kind, relief))
        for other, _ in candidates:
            if other['key'] != residue['key'] and other['key'] in built:
                for name, xyz in built[other['key']].items():
                    if (xyz[0] - centre[0]) ** 2 \
                            + (xyz[1] - centre[1]) ** 2 \
                            + (xyz[2] - centre[2]) ** 2 <= limit:
                        neighbours.append(
                            (xyz, f"{name} of {residue_label(other)}",
                             contact_class(name[0]), 0.0))
        return neighbours

    def current_contact(residue, rebuild):
        atoms = {name: xyz for name, xyz in residue['atoms'].items()
                 if name not in rebuild}
        atoms.update(built[residue['key']])
        return tightest_contact(residue, rebuild, atoms,
                                neighbours_of(residue))

    for residue, rebuild in candidates:
        built[residue['key']], _ = rebuild_side_chain(
            residue, rebuild, neighbours_of(residue))
    # Residues that still have a short contact are built again, now
    # with all other rebuilt atoms in place and on a finer torsion grid.
    for _ in range(3):
        improved = False
        for residue, rebuild in candidates:
            before = current_contact(residue, rebuild)
            if before[0] >= 0:
                continue
            neighbours = neighbours_of(residue)
            for fine in (False, True):
                atoms, contact = rebuild_side_chain(residue, rebuild,
                                                    neighbours, fine)
                if contact[0] > before[0] + 1e-6:
                    built[residue['key']], before = atoms, contact
                    improved = True
                if before[0] >= 0:
                    break
        if not improved:
            break

    # A crystal water is sometimes modelled where a disordered side
    # chain lies.  If a short contact with a water remains, the side
    # chain is built without regard to the waters, and the waters that
    # overlap it are offered for removal.
    with_waters = dict(built)
    for residue, rebuild in candidates:
        before = current_contact(residue, rebuild)
        if before[0] >= 0:
            continue
        neighbours = neighbours_of(residue, skip_waters=True)
        for fine in (False, True):
            atoms, contact = rebuild_side_chain(residue, rebuild,
                                                neighbours, fine)
            if contact[0] > before[0] + 1e-6:
                built[residue['key']], before = atoms, contact
            if before[0] >= 0:
                break
    overlapping = {}             # water residue key -> label
    new_atoms = [(name, xyz) for atoms in built.values()
                 for name, xyz in atoms.items() if name != "CB"]
    for xyz, text_label, kind, key, _, is_water in existing:
        if is_water and any(
                distance(xyz, position)
                < contact_limit(kind, contact_class(name[0]))
                for name, position in new_atoms):
            overlapping[key] = text_label.split(" of ", 1)[1]
    if overlapping:
        print(f"{len(overlapping)} crystal water"
              f"{'s' if len(overlapping) != 1 else ''} in short contact "
              "with the rebuilt atoms: "
              + ", ".join(sorted(set(overlapping.values()))))
        if ask("Remove "
               f"{'these waters' if len(overlapping) != 1 else 'this water'}"
               "? (y) ").lower() != 'n':
            removed_waters.update(overlapping)
        else:
            # Keep the conformations that avoid the waters as far as
            # possible.
            built.update(with_waters)

    insertions = {}              # line index -> new ATOM lines
    replaced = set()             # (residue key, atom name) lines to drop
    short_contacts = 0
    report = []
    for residue, rebuild in candidates:
        clearance, dist, where = current_contact(residue, rebuild)
        residue_lines = [
            line for line in lines[residue['first']:residue['last'] + 1]
            if line.startswith("ATOM")]
        template = residue_lines[0].rstrip("\n").ljust(80)
        old_serials = {line[12:16].strip(): line[6:11]
                       for line in residue_lines}
        bfactor = (sum(residue['bfactors']) / len(residue['bfactors'])
                   if residue['bfactors'] else 0.0)
        new_lines = []
        for atom in rebuild:
            x, y, z = built[residue['key']][atom]
            name = atom if len(atom) == 4 else f" {atom:<3}"
            # A replaced atom keeps its serial number until the final
            # renumbering, so that CONECT records can follow it.
            new_lines.append(
                f"ATOM  {old_serials.get(atom, '    0'):>5} {name} "
                f"{template[17:30]}"
                f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{bfactor:6.2f}"
                f"{template[66:76]}{atom[0]:>2}".rstrip())
            if atom in residue['atoms']:
                replaced.add((residue['key'], atom))
        insertions[residue['last']] = new_lines

        text = f"{residue_label(residue)}: rebuilt {' '.join(rebuild)}"
        if where:
            text += f"; tightest contact {dist:.2f} Å ({where})"
            if clearance < 0:
                short_contacts += 1
                text += "  <-- short contact, inspect this residue"
        report.append(text)
    for text in report if len(report) <= 3 * MAX_LISTED else \
            [text for text in report if "<--" in text]:
        print(f"    {text}")
    if len(report) > 3 * MAX_LISTED:
        print(f"    ({len(report)} residues rebuilt; only those with a "
              "short contact are listed.)")
    return insertions, replaced, removed_waters, short_contacts


def cmd_missing(pdb_file, text):
    """Report missing residues and atoms and rebuild them on request.

    Missing residues (REMARK 465) can be rebuilt as loops or tails, and
    missing side-chain atoms are rebuilt with ideal geometry.
    Returns the name of the file written, or None.
    """
    lines = text.split("\n")
    has_remarks, missing_residues, missing_atoms = read_missing_remarks(lines)
    STEP_INFO['missing'] = (missing_residues, missing_atoms)

    # 1. Missing residues and atoms according to REMARK 465 and 470.
    if not has_remarks:
        print(f"'{pdb_file}' has no REMARK records (for example, because "
              "it has been tidied),\nso the missing residues and atoms "
              "listed by the Protein Data Bank cannot be read\nfrom it.")
        while True:
            original = ask("Enter the name of the original PDB file with "
                           "all REMARK lines\n(press Enter to skip): ")
            if not original:
                break
            try:
                with open(original, "r") as handle:
                    original_lines = handle.read().split("\n")
            except OSError as error:
                print(f"Error: cannot read '{original}' ({error}).")
                continue
            has_remarks, missing_residues, missing_atoms = \
                read_missing_remarks(original_lines)
            STEP_INFO['missing'] = (missing_residues, missing_atoms)
            if has_remarks:
                break
            print(f"'{original}' has no REMARK records either.")

    residues = read_residues(lines)
    several_models = sum(1 for line in lines
                         if line.startswith("MODEL")) > 1
    segments = []
    if has_remarks:
        segments = find_missing_segments(missing_residues, residues)
        count = sum(len(segment['names']) for segment in segments)
        print(f"\nMissing residues (REMARK 465): {count if count else 'none'}")
        for index, segment in enumerate(segments, 1):
            size = len(segment['names'])
            where = {"gap": "gap inside the chain",
                     "N-terminus": "at the N-terminus",
                     "C-terminus": "at the C-terminus",
                     None: ""}[segment['kind']]
            line = (f"    {index}. {segment_label(segment)}"
                    + f": {size} residue{'s' if size != 1 else ''}"
                    + (f", {where}" if where else ""))
            if segment['span'] is not None:
                line += f" ({segment['span']:.1f} Å between its ends)"
            if segment['problem']:
                line += f" -- cannot be rebuilt: {segment['problem']}"
            elif segment['kind'] == "gap" and size > LONG_LOOP:
                line += " -- long loop"
            print(line)
        print(f"\nResidues with missing atoms (REMARK 470): "
              f"{len(missing_atoms) if missing_atoms else 'none'}")
        print_limited([f"{key}: {atoms}"
                       for key, atoms in missing_atoms.items()])
    else:
        print("\nMissing residues: unknown (no REMARK records available).")

    # 2. Rebuilding of missing residues (optional).
    buildable = [segment for segment in segments if not segment['problem']]
    rebuilt_residues = []
    if buildable and several_models:
        print("\nThe file contains several models; missing residues can "
              "be rebuilt only in a\nsingle-model structure.")
    elif buildable:
        gaps = [segment for segment in buildable if segment['kind'] == "gap"]
        print("\nMissing residues are normally left out, especially at "
              "the chain termini.\nIf you rebuild them, a gap inside a "
              "chain is built as a loop that connects\nboth of its ends, "
              "and a terminal run as a free tail. Both have ideal\n"
              "geometry and avoid short contacts, but their conformation "
              "is not a prediction:\ntreat them as a starting model"
              + (f", above all loops longer than {LONG_LOOP} residues."
                 if any(len(segment['names']) > LONG_LOOP
                        for segment in gaps) else "."))
        options = "n = none" + (", g = gaps inside the chains" if gaps
                                else "") + ", a = all, s = select"
        while True:
            answer = ask(f"Rebuild missing residues? [{options}] (n) ",
                         "n").lower()
            if answer in ("n", "a", "s") or (answer == "g" and gaps):
                break
            print("Please answer with one of the letters shown.")
        if answer == "g":
            selected = gaps
        elif answer == "a":
            selected = buildable
        elif answer == "s":
            selected = [
                segment for segment in buildable
                if ask(f"  Rebuild run {segments.index(segment) + 1} "
                       f"({segment_label(segment)}, "
                       f"{len(segment['names'])} residue"
                       f"{'s' if len(segment['names']) != 1 else ''})"
                       "? (n) ").lower() == 'y']
        else:
            selected = []
        if selected:
            print("\nBuilding the backbone of the missing residues ...")
            lines, rebuilt_residues = add_missing_residues(lines, selected)
            residues = read_residues(lines)

    # 3. Missing atoms found in the coordinates themselves.
    candidates = []
    incomplete_backbone = []
    for residue in residues:
        if side_chain_template(residue['resname']) is None:
            continue
        absent = [name for name in ("N", "CA", "C", "O")
                  if name not in residue['atoms']]
        rebuild = atoms_to_rebuild(residue)
        if absent:
            incomplete_backbone.append(
                f"{residue_label(residue)}: {' '.join(absent + rebuild)}")
        elif rebuild:
            candidates.append((residue, rebuild))

    print("\nResidues with missing side-chain atoms"
          + (" (including the residues just built)" if rebuilt_residues
             else f" in '{pdb_file}'")
          + f": {len(candidates) if candidates else 'none'}")
    print_limited([f"{residue_label(residue)}: {' '.join(rebuild)}"
                   for residue, rebuild in candidates])
    if incomplete_backbone:
        print(f"Residues with missing backbone atoms (not rebuilt): "
              f"{len(incomplete_backbone)}")
        print_limited(incomplete_backbone)

    insertions, replaced, removed_waters, short_contacts = {}, set(), \
        set(), 0
    rebuilt_side_chains = []
    if candidates and several_models:
        print("The file contains several models; side chains can be "
              "rebuilt only in a\nsingle-model structure.")
    elif candidates and ask(
            f"\nRebuild the missing side-chain atoms of "
            f"{len(candidates)} residue"
            f"{'s' if len(candidates) != 1 else ''}? (y) ").lower() != 'n':
        if any(is_atom_record(line) and is_hydrogen(line)
               for line in lines):
            print("Note: the structure contains hydrogen atoms. Only "
                  "heavy atoms are rebuilt;\nadd the hydrogens of the "
                  "rebuilt atoms afterwards.")
        print("\nRebuilding the side chains ...")
        insertions, replaced, removed_waters, short_contacts = \
            build_side_chains(lines, residues, candidates)
        rebuilt_side_chains = candidates
    elif not candidates:
        print("There are no side-chain atoms to rebuild.")
    if not rebuilt_residues and not rebuilt_side_chains:
        return None

    # 4. Write the structure with the new atoms and consecutive serial
    #    numbers (CONECT records are updated accordingly).  The REMARK
    #    465/470 entries of rebuilt residues are removed.
    done_465 = {(segment['chain'], number)
                for segment in rebuilt_residues
                for number in range(segment['first'], segment['last'] + 1)}
    done_470 = {(residue['key'][0], residue_number(residue['key'][1]))
                for residue, _ in rebuilt_side_chains}
    merged = []
    for index, line in enumerate(lines):
        key = (line[21:22], line[22:27], line[17:20])
        if line.startswith(("ATOM", "ANISOU")) \
                and (key, line[12:16].strip()) in replaced:
            pass
        elif line.startswith(("ATOM", "HETATM", "ANISOU")) \
                and key in removed_waters:
            pass
        elif line.startswith("REMARK 465") and line[14:15] == " " \
                and (line[19:20], residue_number(line[21:26])) in done_465:
            pass
        elif line.startswith("REMARK 470") and line[14:15] == " " \
                and (line[19:20], residue_number(line[20:24])) in done_470:
            pass
        else:
            merged.append(line)
        merged.extend(insertions.get(index, ()))

    first = next((int(line[6:11]) for line in merged
                  if is_atom_record(line) and line[6:11].strip().isdigit()
                  and line[6:11].strip() != "0"), 1)
    serial = first - 1
    new_serial = {}
    output = []
    for line in merged:
        if is_atom_record(line):
            serial += 1
            old = line[6:11].strip()
            if old != "0":
                new_serial[old] = str(serial % 100000)
            line = f"{line[:6]}{serial % 100000:>5}{line[11:]}"
        elif line.startswith("ANISOU"):
            line = f"{line[:6]}{serial % 100000:>5}{line[11:]}"
        elif line.startswith("TER") and line[6:11].strip().isdigit():
            serial += 1
            line = f"{line[:6]}{serial % 100000:>5}{line[11:]}"
        elif line.startswith("CONECT"):
            continue             # rewritten below
        output.append(line)
    conect = []
    for line in merged:
        if line.startswith("CONECT"):
            # Follow the new serial numbers; drop references to atoms
            # that are not in the structure.
            fields = [line[i:i + 5].strip()
                      for i in range(6, len(line.rstrip()), 5)]
            fields = [new_serial.get(field) for field in fields if field]
            if not fields or fields[0] is None:
                continue
            partners = [field for field in fields[1:] if field is not None]
            if partners:
                conect.append("CONECT" + "".join(
                    f"{field:>5}" for field in [fields[0]] + partners))
    if conect:
        # CONECT records stay where the first one was.
        position = next(index for index, line in enumerate(merged)
                        if line.startswith("CONECT"))
        position -= sum(1 for line in merged[:position]
                        if line.startswith("CONECT"))
        output[position:position] = conect

    out_pdb = ask_output_name(pdb_file, "rebuilt")
    try:
        with open(out_pdb, "w") as handle:
            handle.write("\n".join(output))
    except OSError as error:
        print(f"Error: cannot write the output file ({error}).")
        return None
    parts = []
    if rebuilt_residues:
        count = sum(len(segment['names']) for segment in rebuilt_residues)
        parts.append(f"built {count} missing residue"
                     f"{'s' if count != 1 else ''}")
    if rebuilt_side_chains:
        count = sum(len(rebuild) for _, rebuild in rebuilt_side_chains)
        parts.append(f"rebuilt {count} side-chain atom"
                     f"{'s' if count != 1 else ''} in "
                     f"{len(rebuilt_side_chains)} residue"
                     f"{'s' if len(rebuilt_side_chains) != 1 else ''}")
    if removed_waters:
        parts.append(f"removed {len(removed_waters)} crystal water"
                     f"{'s' if len(removed_waters) != 1 else ''}")
    summary = ", ".join(parts)
    print(f"{summary[0].upper()}{summary[1:]}.\nThe atoms have been "
          "renumbered consecutively.")
    if rebuilt_residues and not rebuilt_side_chains and candidates:
        print("Warning: the new residues have backbone atoms only.")
    strained = [segment_label(segment) for segment in rebuilt_residues
                if segment['contacts']]
    if strained:
        print("Warning: the backbone still has short contacts in "
              + ", ".join(strained) + ".")
    if short_contacts:
        print(f"Warning: {short_contacts} residue"
              f"{'s' if short_contacts != 1 else ''} still "
              f"{'have' if short_contacts != 1 else 'has'} a short "
              "contact (see above).")
    print("The rebuilt atoms have ideal bond lengths and angles, and "
          "their conformations\nwere chosen only to avoid short "
          "contacts. Refine them by energy minimisation\nbefore "
          "production calculations.")
    print(f"The structure has been written to '{out_pdb}'.")
    return out_pdb


# ----------------------------------------------------------------------
# rename
# ----------------------------------------------------------------------

def cmd_rename(pdb_file):
    """Rename the opened PDB file on disk; return the working file name.

    The proposed name adds the prefix '00-' to the file name.  This
    follows the convention used when preparing a structure for MD
    simulations: the starting file is 00-<name>.pdb and the file
    written at each later step is prefixed 01-, 02-, and so on.
    """
    if not os.path.isfile(pdb_file):
        print(f"Error: the file '{pdb_file}' no longer exists.")
        return pdb_file

    directory, name = os.path.split(pdb_file)
    print(f"The opened PDB file is '{pdb_file}'.")

    new_name = ""
    # Propose the 00- prefix unless the name already has a step prefix.
    if not re.match(r"[0-9]{2}-", name):
        suggestion = os.path.join(directory, "00-" + name)
        if ask(f"Do you want to rename it to '{suggestion}'? (y) "
               ).lower() != 'n':
            new_name = suggestion
    else:
        print("The file name already starts with a step prefix.")
    if not new_name:
        new_name = ask("Enter the new file name "
                       "(press Enter to keep the current name): ")
        if not new_name:
            print("The file has not been renamed.")
            return pdb_file

    if os.path.isdir(new_name):
        print(f"Error: '{new_name}' is a directory. "
              "The file has not been renamed.")
        return pdb_file
    if os.path.exists(new_name):
        if os.path.samefile(new_name, pdb_file):
            print("The new name is the same as the current name.")
            return pdb_file
        if ask(f"The file '{new_name}' already exists. Overwrite it? (n) "
               ).lower() != 'y':
            print("The file has not been renamed.")
            return pdb_file
    try:
        os.replace(pdb_file, new_name)
    except OSError as error:
        print(f"Error: cannot rename the file ({error}).")
        return pdb_file
    print(f"The file has been renamed to '{new_name}'.")
    print(f"The program now operates on '{new_name}'.")
    return new_name


# ----------------------------------------------------------------------
# Start-up: loading or downloading the structure
# ----------------------------------------------------------------------

def download_pdb():
    """Download an entry from the Protein Data Bank.

    Asks for the PDB ID, saves the entry as '<id>.pdb' in the working
    directory, and returns that file name.  Returns None if the user
    cancels or the download fails.
    """
    while True:
        pdb_id = ask("Enter the PDB ID (e.g. 1UBQ; press Enter to cancel): ")
        if not pdb_id:
            return None
        # A PDB ID is a digit followed by three letters or digits.
        if re.fullmatch(r"[0-9][A-Za-z0-9]{3}", pdb_id):
            break
        print(f"'{pdb_id}' is not a valid PDB ID. A PDB ID has four "
              "characters and starts with a digit, e.g. 1UBQ.")

    out_pdb = f"{pdb_id.lower()}.pdb"
    if os.path.exists(out_pdb):
        overwrite = ask(f"The file '{out_pdb}' already exists. Download it "
                        "again and overwrite it? (n) ").lower()
        if overwrite != 'y':
            print(f"Using the existing file '{out_pdb}'.")
            return out_pdb

    url = PDB_DOWNLOAD_URL.format(pdb_id=pdb_id.upper())
    print(f"Downloading {pdb_id.upper()} from the Protein Data Bank ...")
    try:
        with urllib.request.urlopen(url, timeout=DOWNLOAD_TIMEOUT) as response:
            data = response.read()
    except urllib.error.HTTPError as error:
        if error.code == 404:
            print(f"Error: no PDB-format file is available for "
                  f"'{pdb_id.upper()}'. Check the ID; note that very large "
                  "entries are distributed in mmCIF format only.")
        else:
            print(f"Error: the download failed (HTTP {error.code}).")
        return None
    except (urllib.error.URLError, OSError) as error:
        reason = getattr(error, "reason", error)
        print(f"Error: cannot reach the Protein Data Bank ({reason}). "
              "Check your internet connection.")
        return None

    if not data.strip():
        print("Error: the downloaded file is empty.")
        return None
    try:
        with open(out_pdb, "wb") as handle:
            handle.write(data)
    except OSError as error:
        print(f"Error: cannot write '{out_pdb}' ({error}).")
        return None
    print(f"The structure has been saved as '{out_pdb}'.")
    return out_pdb


def load_structure():
    """Ask for a local PDB file or download one; return (name, text)."""
    while True:
        pdb_file = ask("Enter the name of your PDB file\n"
                       "(or press Enter to download a structure from the "
                       "Protein Data Bank): ")
        if not pdb_file:
            pdb_file = download_pdb()
            if pdb_file is None:
                continue
        try:
            with open(pdb_file, "r") as handle:
                return pdb_file, handle.read()
        except OSError as error:
            print(f"Error: cannot read '{pdb_file}' ({error}).")
            raise SystemExit(1)


# ----------------------------------------------------------------------
# Main command loop
# ----------------------------------------------------------------------

def readable_duration(duration):
    """A time span in words, for example '7 minutes 24 seconds'."""
    seconds = int(duration.total_seconds())
    parts = []
    for size, word in ((86400, "day"), (3600, "hour"), (60, "minute")):
        number, seconds = divmod(seconds, size)
        if number:
            parts.append(f"{number} {word}{'' if number == 1 else 's'}")
    if seconds or not parts:
        parts.append(f"{seconds} second{'' if seconds == 1 else 's'}")
    return " ".join(parts[:2]) if len(parts) > 2 else " ".join(parts)


def main():
    start_time = datetime.now()
    # The banner and messages contain non-ASCII symbols.  On terminals
    # whose encoding lacks them (e.g. some Windows consoles), substitute
    # the symbol instead of aborting with a UnicodeEncodeError.
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="replace")
    print_banner()

    pdb_file, text = load_structure()

    atom_count = print_structure_summary(text)
    # The set-up steps of this session, for the reports.
    log = {'structure': None, 'steps': [], 'reported': True}

    while True:
        print("\nPress Enter to view the available commands.")
        command = input("Enter a command: ").strip().lower()
        written = None       # file written by a structure-modifying command
        STEP_INFO.clear()
        source = pdb_file

        if command == "":
            print(HELP_TEXT)
        elif command in ("q", "*"):
            described = sum(1 for step in log['steps'] if step['sentences'])
            if described >= 2 and not log['reported'] \
                    and ask("\nWrite an overall report of the set-up steps "
                            "of this session, with text for a\n"
                            "manuscript? (y) ").lower() != 'n':
                cmd_report(log)
            break
        elif command in ("report", "rep"):
            cmd_report(log)
        elif command in ("shortcon", "shc", "short con"):
            written = cmd_shortcon(pdb_file, text)
        elif command in ("occ", "oc"):
            written = cmd_occ(pdb_file, text)
        elif command in ("cys", "cy"):
            written = cmd_cys(pdb_file, text)
        elif command in ("flip", "fl"):
            written = cmd_flip(pdb_file, text)
        elif command == "ps":
            written = cmd_ps(pdb_file, text)
        elif command in ("his", "h"):
            print("The 'his' command has been merged into 'ps', which "
                  "assigns the histidine states together\nwith those of "
                  "Asp, Glu, Lys and Arg. Use 'ps'.")
        elif command in ("tidy", "t"):
            written = cmd_tidy(pdb_file)
        elif command in ("chain", "ch"):
            written = cmd_chain(pdb_file)
        elif command in ("renumber", "re"):
            written = cmd_renumber(pdb_file)
        elif command in ("rename", "rn"):
            pdb_file = cmd_rename(pdb_file)
            if pdb_file != source:
                log['steps'].append({'command': "rename", 'source': source,
                                     'output': pdb_file, 'sentences': [],
                                     'details': []})
        elif command == "het":
            written = cmd_het(pdb_file, text)
        elif command in ("missing", "miss"):
            written = cmd_missing(pdb_file, text)
        elif command in ("ile", "thr"):
            written = cmd_invert_beta(pdb_file, command)
        elif command == "rmsd":
            refreshed = cmd_rmsd(pdb_file, atom_count)
            if refreshed is not None:
                text = refreshed
        elif command in ("dist", "d", "ang", "tor"):
            cmd_geometry(command, text)
        elif command == "ter":
            written = cmd_ter(pdb_file)
        elif command == "terp":
            # The former name of the protein mode of 'ter'.
            written = cmd_ter(pdb_file, "p")
        elif command in ("charge", "cc"):
            cmd_charge(pdb_file)
        elif command in ("cap centre", "cap center", "cap"):
            written = cmd_cap_centre(pdb_file, text)
        else:
            print("Invalid command. Please try again.")

        command_name = COMMAND_NAMES.get(command, command)
        if written:
            # Continue with the file just written, so that the next
            # command is applied to the result of this one.
            try:
                with open(written, "r") as handle:
                    new_text = handle.read()
            except OSError as error:
                print(f"Error: cannot read '{written}' ({error}). The "
                      f"program still operates on '{pdb_file}'.")
                continue
            before_text, text = text, new_text
            atom_count = sum(1 for line in text.split("\n")
                             if is_atom_record(line))
            if written != pdb_file:
                pdb_file = written
                print(f"The program now operates on '{pdb_file}' "
                      f"({atom_count} atoms).")
            record_step(log, command_name, source, written, before_text,
                        text)
        elif STEP_INFO:
            # A step that changed nothing can still be reported.
            record_step(log, command_name, source, source, text, text)

    end_time = datetime.now()
    written_files = [step['output'] for step in log['steps']
                     if step['output'] != step['source']]
    print("\n" + "─" * 64)
    print("✅ Session finished")
    print("─" * 64)
    print(f"Started   : {start_time:%A}, {start_time.day} "
          f"{start_time:%B %Y, %H:%M:%S}")
    print(f"Finished  : {end_time:%A}, {end_time.day} "
          f"{end_time:%B %Y, %H:%M:%S}")
    print(f"Duration  : {readable_duration(end_time - start_time)}")
    if written_files:
        print(f"Structure files written: {len(written_files)}. Your latest "
              f"structure is '{pdb_file}'.")
    else:
        print("No structure file was written in this session.")
    print("Thank you for using ProteinSetup. If it was useful for your "
          "work, please cite it\n(see the acknowledgements at the start "
          "of the program).")


if __name__ == "__main__":
    main()
