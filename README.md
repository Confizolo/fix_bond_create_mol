# README

## Overview
This project provides a modified version of both fix bond/create/angle and bond/create/angle with additional topology reconstruction and end-to-end measurements in order to counteract the finite size effect happening for dense solutions of polymers.

## How to run
The current version of fix bond/create/angle requires the following arguments
``fix ID group-ID style Nevery itype jtype Rmin bondtype keyword values ...``

The current version requires two additional arguments 
``fix ID group-ID style Nevery itype jtype Rmin bondtype epsilon top_file keyword values ...``

- ``epsilon`` is the tolerance we consider between the total box size and the end to end distance of the polymer once reconstructed in Minimal Image Conditions. If the end-to-end distance is larger than this threshold then we neglect ligation between the ends of the same polymer.

- ``top_file`` is the full path of the file containing the initial topology of the system. The molecule topology has to be defined such that each row in the file contains the atom IDs in order from each of the two sides of the molecule.

## Difference compared to original bon/create/angle
Through memorisation of topology information every ligation events is stored and leads to a change both in the internal topology array containing the correct order of atom IDs for each atom and on the Molecule IDs internally stored by LAMMPS.

This allows through a debug flag:
- Print ligation events as they happen
- Verify that cyclisation events are not affected by finite size effects
  
Finally, this also allows getting systems that consist uniquely of ring and linear polymers.
