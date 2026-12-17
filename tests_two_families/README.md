# Tests: two families

This folder contains test cases with two polymer families (distinct initial topologies). The tests validate that ligation and topology reconstruction behave correctly when multiple families coexist, including inter-family ligation and cyclisation filtering.

## How to run
Each test directory (e.g., `test2.0`, `test3.2`) contains:
- `bash.sh`: convenience script to launch the simulation.
- `run.ligation.lammps`: LAMMPS input for the ligation run.
- `topo.txt` and `molecule_info0.txt`: initial topology and molecule data.

Run a test by entering a test directory and executing the script:
1. `cd tests_two_families/testX.Y`
2. `bash bash.sh`

Outputs are written to the `REP1` subfolder.