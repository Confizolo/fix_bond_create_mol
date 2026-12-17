# Fix bond/create/mol and bond/create/angle/mol

## Overview
Modified versions of the LAMMPS fixes [bond/create](https://docs.lammps.org/fix_bond_create.html) and [bond/create/angle](https://docs.lammps.org/fix_bond_create.html#fix-bond-create-angle-command). They keep track of which atoms form each molecule and reject ring closures through the periodic boundaries, an artifact that appears in dense polymer solutions once polymers grow longer than the box.

## Difference from bond/create and bond/create/angle
Candidate bonds are found as in bond/create: each reactive atom picks its closest eligible partner within ``Rmin``, and two atoms that pick each other form a candidate bond. The candidates of all processors are then gathered and checked against the molecule lists kept by fix topocalc:

- a bond between two different molecules (ligation, e.g. 1,2 -> 1,linear) is always created, and fix topocalc merges the two molecules in its lists;
- a bond between the two ends of the same molecule (cyclization, e.g. 1,linear -> 1,ring) is created only if the end-to-end distance of the molecule, reconstructed bead by bead with the minimum image convention, is at most ``epsilon``. Otherwise the two ends only face each other through the periodic boundaries, and the bond is skipped.

The figure below summarizes the logic, for a tolerance $\epsilon = 1.5$.

![Ligation algorithm](figures/ligation_alg.png)

With ``debugflag`` set in ``fix_bond_create_mol.h`` (on by default), the fix prints every ligation event and the end-to-end distance of every attempted cyclization.

## How to run
The standard fix bond/create/angle takes
``fix ID group-ID style Nevery itype jtype Rmin bondtype keyword values ...``

bond/create/mol and bond/create/angle/mol take two more arguments:
``fix ID group-ID style Nevery itype jtype Rmin bondtype epsilon top_fix keyword values ...``

- ``epsilon``: the largest end-to-end distance, after reconstruction with the minimum image convention, at which the two ends of the same polymer may bond. Choose it larger than ``Rmin`` and much smaller than the box.
- ``top_fix``: the ID of the fix topocalc that stores the molecule lists. It must be defined before the bond/create fixes, as ``fix ID group-ID topocalc top_file dump_flag [dump_file nevery]``:
  1. ``top_file``: path of the file with the initial molecules, one molecule per row, listing its atom IDs in order from one end to the other;
  2. ``dump_flag``: 1 to dump the molecule lists to a file;
  3. ``dump_file``: the file to dump to (only with ``dump_flag`` 1);
  4. ``nevery``: dump every this many timesteps (only with ``dump_flag`` 1).

Example:
```
fix topostore all topocalc topo.txt 1 mol_ids.txt 1000000
fix 5 all bond/create/angle/mol 10 2 2 1.1 1 2 topostore iparam 2 1 jparam 2 1
```

## Installation
Copy the files in ``src`` into ``src/MC`` of the LAMMPS source tree and compile LAMMPS with the ``MC`` package.

## Tests
The directories ``tests_one_family`` and ``tests_two_families`` contain small test runs that show how the fix works.

# Contributions

This fix was developed by:
-  Filippo Conforto (University of Edinburgh, s2469797@ed.ac.uk) - Main Source Code
-  Yair Augusto Gutierrez Fosado (University of Edinburgh, yair.fosado@ed.ac.uk) - Test and Debugging
