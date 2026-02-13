# Tests: one family

This folder contains test cases where all polymers belong to a single family. The tests exercise the modified `fix bond/create/mol` and `fix bond/create/angle/mol` workflow with topology reconstruction via `fix topocalc`.

## How to run
Each test directory (e.g., `test2.0`, `test3.1`) contains:
- `bash.sh`: convenience script to launch the simulation.
- `run.ligation.lammps`: LAMMPS input for the ligation run.
- `topo.txt` and `molecule_info0.txt`: initial topology and molecule data.

Run a test by entering a test directory and executing the script:
1. `cd tests_one_family/testX.Y`
2. `bash bash.sh`

Outputs are written to the `REP1` subfolder.