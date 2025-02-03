// clang-format off
/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   Steve Plimpton, sjplimp@sandia.gov

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Contributing authors: Filippo Conforto (s2469797@ed.ac.uk)
------------------------------------------------------------------------- */

#include "fix_topocalc.h"

// The atom class provides access to various atom properties, including the atom type, molecular ID, position, velocity, and force
#include "atom.h"

// Came by default in fix_swap_atom
#include <cmath>
#include <cctype>
#include <cfloat>
#include <cstring>
#include "atom.h"
#include "update.h"
#include "modify.h"
#include "fix.h"
#include "comm.h"
#include "compute.h"
#include "modify.h"
#include "group.h"
#include "domain.h"
#include "region.h"
#include "random_park.h"
#include "force.h"
#include "pair.h"
#include "bond.h"
#include "angle.h"
#include "dihedral.h"
#include "improper.h"
#include "kspace.h"
#include "memory.h"
#include "error.h"
#include "neighbor.h"
#include<array> 

#include <fix_bond_history.h>

// Davide include them (with more)
#include "math.h"
#include "stdlib.h"
#include "string.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "random_mars.h"
#include "citeme.h"
#include <stdlib.h>
#include <time.h>  /* Important for random number generator */
#include <sstream> // std::stringstream
#include <fstream> //ofstream
#include <algorithm>
#include <iterator>

#include "input.h"
#include "variable.h"
#include <iostream>
#include <algorithm>

using namespace LAMMPS_NS;
using namespace FixConst;

static
const char cite_fix_TOPOCALC[] =
  "fix dump smc command:\n\n";

/* ---------------------------------------------------------------------- */

FixTOPOCALC::FixTOPOCALC(LAMMPS * lmp, int narg, char ** arg):
  Fix(lmp, narg, arg){
    if (lmp -> citeme) lmp -> citeme -> add(cite_fix_TOPOCALC);
    // Number of arguments for the fix. The first three arguments are parsed by Fix base class constructor.
    // The rest are specific to this fix. 7 are mandatory
    // 4. mol_id_file: file containing initial topology information on the molecules
    // 5. dump_topo: bool to dump topology information
    // 6. dumpFilestr: name of file to use for dumping
    // 7. nevery: every how many times to dump

    if ((narg < 4)) error -> all(FLERR, "Illegal fix TOPOCALC command");

    mol_id_file = arg[3];

    // Check if mol_id_file is an actual file
    std::ifstream infile(mol_id_file);
    if (!infile.good()) {
      error->all(FLERR, "Invalid mol_id_file in fix bond/create command");
    }

    std::string line;
    while (std::getline(infile, line)) {
      std::istringstream iss(line);
      std::vector<int> mol;
      std::vector<std::array<double, 3>> txyz;

      int id;
      while (iss >> id) {
        mol.push_back(id);
        txyz.push_back({0, 0, 0});
      }
      mol_ids.push_back(mol);
      mol_xyz.push_back(txyz);
    }
    infile.close();
    
    atom_to_mol.resize(atom->natoms + 1, -1);
    // Create a map from atom id to molecule id
    for (int i = 0; i < mol_ids.size(); i++) {
      for (int j = 0; j < mol_ids[i].size(); j++) {
      atom_to_mol[mol_ids[i][j]-1] = i + 1;
      }
    }
    
    int total_atoms_in_mol_ids = 0;
    for (const auto& mol : mol_ids) {
      total_atoms_in_mol_ids += mol.size();
    }

    if (total_atoms_in_mol_ids < atom->natoms) {
      error->all(FLERR, "The number of all the indexes in mol_ids is smaller than the number of atoms");
    }

    dump_topo = utils::inumeric(FLERR, arg[4], false, lmp);

    if (dump_topo){
      dumpFilestr = arg[5];
      nevery = utils::inumeric(FLERR, arg[6], false, lmp);
      if (nevery <= 0) error -> all(FLERR, "Illegal fix TOPOCALC command");
    }

    last_update_xyz = -1;
    
    // Flag to activate dump in restart file of fix smc structure
    restart_global = 1;

  }

/* ---------------------------------------------------------------------- */

FixTOPOCALC::~FixTOPOCALC() {
}

/* ---------------------------------------------------------------------- */

int FixTOPOCALC::setmask() {
  int mask = 0;
  mask |= POST_INTEGRATE;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixTOPOCALC::init() {

}

/* -------------------------------------------*/
/*Main dump code to run after integration*/
/*--------------------------------------------*/
void FixTOPOCALC::post_integrate() {

  if (update->ntimestep % nevery) return;

  if (dump_topo) {
    std::ofstream dumpFile(dumpFilestr);
    if (!dumpFile.is_open()) {
      error->all(FLERR, "Could not open dump file in fix TOPOCALC");
    }

    for (const auto& mol : mol_ids) {
      for (const auto& id : mol) {
        dumpFile << id << " ";
      }
      dumpFile << "\n";
    }

    dumpFile.close();
  }

  return;
}

void FixTOPOCALC::fix_mol_list(int atom_i, int atom_j, int mol_i, int mol_j)
{
  std::vector<int> mol_ids_temp;
  std::vector<std::array<double, 3>> mol_xyz_temp;

  // Check if atom_i is the first or last atom of mol_ids for mol_i
  bool atom_i_first = (mol_ids[mol_i-1].front() == atom_i);
  bool atom_i_last = (mol_ids[mol_i-1].back() == atom_i);

  // Check if atom_j is the first or last atom of mol_ids for mol_j
  bool atom_j_first = (mol_ids[mol_j-1].front() == atom_j);
  bool atom_j_last = (mol_ids[mol_j-1].back() == atom_j);

  // Copy the molecule ids and positions such that atom_i and atom_j are next to each other
  if (atom_i_last && atom_j_first) {
    mol_ids_temp.insert(mol_ids_temp.end(), mol_ids[mol_i-1].begin(), mol_ids[mol_i-1].end());
    mol_ids_temp.insert(mol_ids_temp.end(), mol_ids[mol_j-1].begin(), mol_ids[mol_j-1].end());
    mol_xyz_temp.insert(mol_xyz_temp.end(), mol_xyz[mol_i-1].begin(), mol_xyz[mol_i-1].end());
    mol_xyz_temp.insert(mol_xyz_temp.end(), mol_xyz[mol_j-1].begin(), mol_xyz[mol_j-1].end());
  } else if (atom_i_first && atom_j_last) {
    mol_ids_temp.insert(mol_ids_temp.end(), mol_ids[mol_j-1].begin(), mol_ids[mol_j-1].end());
    mol_ids_temp.insert(mol_ids_temp.end(), mol_ids[mol_i-1].begin(), mol_ids[mol_i-1].end());
    mol_xyz_temp.insert(mol_xyz_temp.end(), mol_xyz[mol_j-1].begin(), mol_xyz[mol_j-1].end());
    mol_xyz_temp.insert(mol_xyz_temp.end(), mol_xyz[mol_i-1].begin(), mol_xyz[mol_i-1].end());
  } else if (atom_i_last && atom_j_last) {
    mol_ids_temp.insert(mol_ids_temp.end(), mol_ids[mol_i-1].begin(), mol_ids[mol_i-1].end());
    std::reverse(mol_ids[mol_j-1].begin(), mol_ids[mol_j-1].end());
    mol_ids_temp.insert(mol_ids_temp.end(), mol_ids[mol_j-1].begin(), mol_ids[mol_j-1].end());
    mol_xyz_temp.insert(mol_xyz_temp.end(), mol_xyz[mol_i-1].begin(), mol_xyz[mol_i-1].end());
    std::reverse(mol_xyz[mol_j-1].begin(), mol_xyz[mol_j-1].end());
    mol_xyz_temp.insert(mol_xyz_temp.end(), mol_xyz[mol_j-1].begin(), mol_xyz[mol_j-1].end());
  } else if (atom_i_first && atom_j_first) {
    std::reverse(mol_ids[mol_i-1].begin(), mol_ids[mol_i-1].end());
    mol_ids_temp.insert(mol_ids_temp.end(), mol_ids[mol_i-1].begin(), mol_ids[mol_i-1].end());
    mol_ids_temp.insert(mol_ids_temp.end(), mol_ids[mol_j-1].begin(), mol_ids[mol_j-1].end());
    std::reverse(mol_xyz[mol_i-1].begin(), mol_xyz[mol_i-1].end());
    mol_xyz_temp.insert(mol_xyz_temp.end(), mol_xyz[mol_i-1].begin(), mol_xyz[mol_i-1].end());
    mol_xyz_temp.insert(mol_xyz_temp.end(), mol_xyz[mol_j-1].begin(), mol_xyz[mol_j-1].end());
  }
  else {
    error->all(FLERR, "Atoms are not adjacent in the molecule list");
  }

  // Replace the old molecule ids and positions with the new combined molecule ids and positions
  mol_ids[mol_i-1] = mol_ids_temp;
  mol_xyz[mol_i-1] = mol_xyz_temp;
  mol_ids.erase(mol_ids.begin() + mol_j - 1);
  mol_xyz.erase(mol_xyz.begin() + mol_j - 1);

  for (int i = 0; i < mol_ids.size(); i++) {
    for (int j = 0; j < mol_ids[i].size(); j++) {
    atom_to_mol[mol_ids[i][j]-1] = i + 1;
    }
  }
}

void FixTOPOCALC::compute_mol_xyz(){

  if (last_update_xyz == update->ntimestep) return;
  
  for (int i = 0; i < mol_xyz.size(); i++) {
    std::vector<int> ncounts_temp(mol_xyz[i].size(), 0);
    for (int j = 0; j < mol_xyz[i].size(); j++) {
      int mapped_catom = atom->map(mol_ids[i][j]);
      if ((mapped_catom >=0) && (mapped_catom < atom->nlocal)){
        mol_xyz[i][j][0] = atom->x[mapped_catom][0];
        mol_xyz[i][j][1] = atom->x[mapped_catom][1];
        mol_xyz[i][j][2] = atom->x[mapped_catom][2];
        ncounts_temp[j] += 1;
      }
      else{
        mol_xyz[i][j][0] = 0.0;
        mol_xyz[i][j][1] = 0.0;
        mol_xyz[i][j][2] = 0.0;
      }
    } 

    // Sum the molecule positions across all processors
    for (int j = 0; j < mol_xyz[i].size(); j++) {
      double local_pos[3] = {mol_xyz[i][j][0], mol_xyz[i][j][1], mol_xyz[i][j][2]};
      double global_pos[3];

      MPI_Allreduce(local_pos, global_pos, 3, MPI_DOUBLE, MPI_SUM, world);
      MPI_Allreduce(&ncounts_temp[j], &ncounts_temp[j], 1, MPI_INT, MPI_SUM, world);
      MPI_Barrier(world);

      mol_xyz[i][j][0] = global_pos[0]/ncounts_temp[j];
      mol_xyz[i][j][1] = global_pos[1]/ncounts_temp[j];
      mol_xyz[i][j][2] = global_pos[2]/ncounts_temp[j];
    }
  }

  last_update_xyz = update->ntimestep;
}

int FixTOPOCALC::get_atom_id(int mol, int index)
{
  if (mol > mol_ids.size()) {
    error->all(FLERR, "Molecule index out of bounds in get_atom_id");
  }

  else if (abs(index) > mol_ids[mol-1].size()) {
    error->all(FLERR, "Index out of bounds in get_atom_id");
  }

  else if (index < 0) {
    index = mol_ids[mol-1].size() + index;
  }

  return mol_ids[mol-1][index];
}

int FixTOPOCALC::get_mol_id(int atom_id)
{
  return atom_to_mol[atom_id-1];
}

std::vector<std::vector<std::array<double,3>>> FixTOPOCALC::get_mol_xys()
{
return mol_xyz;
}


void FixTOPOCALC::update_atoms()
{
  // Loop over the molecule ids and assign the molecule index to every atom contained in each list
  for (int i = 0; i < mol_ids.size(); i++) {
    for (int j = 0; j < mol_ids[i].size(); j++) {
      int atom_id = mol_ids[i][j];
      int atom_index = atom->map(atom_id);
    }
  }
}

/* ----------------------------------------------------------------------
   memory usage 
------------------------------------------------------------------------- */

double FixTOPOCALC::memory_usage() {
  double bytes = atom->natoms * sizeof(int);
  return bytes;
}


void FixTOPOCALC::write_restart(FILE * fp)
{
  int rn = 0;
  long rlist[1 + 1 + mol_ids.size() + atom->natoms];

  rlist[rn++] = static_cast < long > (update -> ntimestep);

  rlist[rn++] = mol_ids.size();

  for (int i = 0; i < mol_ids.size(); i++) {
    rlist[rn++] = mol_ids[i].size();
    for (int j = 0; j < mol_ids[i].size(); j++) {
      rlist[rn++] = mol_ids[i][j];
    }
  }

  if (comm -> me == 0) {
    int size = rn * sizeof(long);
    fwrite( & size, sizeof(int), 1, fp);
    fwrite(rlist, sizeof(long), rn, fp);
  }

}

void FixTOPOCALC::restart(char * buf)
{
  int rn = 0;
  long * rlist = (long * ) buf;

  bigint ntimestep_restart = static_cast < bigint > (rlist[rn++]);
  if (ntimestep_restart != update -> ntimestep)
    error -> all(FLERR, "Must not reset timestep when restarting fix bond/create/mol");

  bigint nmol = static_cast < bigint > (rlist[rn++]);

  mol_ids.clear();
  mol_xyz.clear();
  for (int i = 0; i < nmol; i++) {
    int n = static_cast < int > (rlist[rn++]);
    std::vector < int > mol_ids_temp;
    std::vector <std::array<double, 3>> mol_xyz_temp;
    for (int j = 0; j < n; j++) {
      mol_ids_temp.push_back(static_cast < int > (rlist[rn++]));
      mol_xyz_temp.push_back({0, 0, 0});
    }
    mol_ids.push_back(mol_ids_temp);
    mol_xyz.push_back(mol_xyz_temp);
  }

  for (int i = 0; i < mol_ids.size(); i++) {
    for (int j = 0; j < mol_ids[i].size(); j++) {
      atom_to_mol[mol_ids[i][j]-1] = i + 1;
      }
    }
  
}

