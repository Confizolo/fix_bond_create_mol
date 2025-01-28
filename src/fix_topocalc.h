/* -*- c++ -*- ----------------------------------------------------------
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
   Contributing authors: Filippo Conforto (s2469797@ed.ac.uk), 
------------------------------------------------------------------------- */
#ifdef FIX_CLASS
// clang-format off
FixStyle(topocalc,FixTOPOCALC);
// clang-format on
#else

#ifndef LMP_FIX_TOPOCALC_H
#define LMP_FIX_TOPOCALC_H

#include "fix.h"
#include <string>
#include <fstream>

namespace LAMMPS_NS
{

   class FixTOPOCALC : public Fix
   {
   public:
      FixTOPOCALC(class LAMMPS *, int, char **);
      ~FixTOPOCALC() override;
      int setmask() override;
      void init() override;
      void post_integrate() override;
      void fix_mol_list(int, int, int, int);
      void compute_mol_xyz();
      int get_atom_id(int,int);
      int get_mol_id(int);
      std::vector<std::vector<std::array<double, 3>>> get_mol_xys();
      void update_atoms();
      double memory_usage() override;
      void write_restart(FILE *fp) override;
      void restart(char *) override;

   private:
      std::string mol_id_file;
      std::vector<std::vector<int>> mol_ids;
      std::vector<int> atom_to_mol;
      std::vector<std::vector<std::array<double, 3>>> mol_xyz;
      int nevery;
      int last_update_xyz;
      std::string dumpFilestr;
      bool dump_topo;
   };

} // namespace LAMMPS_NS

#endif
#endif
