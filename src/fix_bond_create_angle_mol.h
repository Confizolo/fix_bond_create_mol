/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifdef FIX_CLASS
// clang-format off
FixStyle(bond/create/angle/mol,FixBondCreateAngleMol);
// clang-format on
#else

#ifndef LMP_FIX_BOND_CREATE_ANGLE_MOL_H
#define LMP_FIX_BOND_CREATE_ANGLE_MOL_H

#include "fix_bond_create_mol.h"

namespace LAMMPS_NS {

class FixBondCreateAngleMol : public FixBondCreateMol {
 public:
  FixBondCreateAngleMol(LAMMPS *_lmp, int narg, char **arg) : FixBondCreateMol(_lmp, narg, arg) {}

 private:
  int constrain(int, int, double, double) override;
};

}    // namespace LAMMPS_NS

#endif
#endif
