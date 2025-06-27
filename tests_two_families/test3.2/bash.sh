#!/bin/bash

#Number of cpus to use per replica
ncpu=4

LAMMPSparallel=

#LAMMPS script
lscript="run.ligation.lammps"
initconf="poly.m6.n32.p2.linear3.2"

#System:
M=6
N=32
rho=1.0
p=2

cwd=$(pwd)

  i=1
  mkdir REP${i}
  cd    REP${i}
  
  cp ../${lscript}  .
  cp ../${initconf} .

  #Create random numbers that can be used in LAMMPS 
  r1=$(od -An -N2 -i /dev/urandom)
  r2=$(od -An -N2 -i /dev/urandom)
  r3=$(od -An -N2 -i /dev/urandom)
  echo "variable seed equal ${r1}"        >  parameters.dat
  echo "variable seedprob equal ${r2}"   >> parameters.dat
  
  #mpirun -np ${ncpu} ${LAMMPSparallel} -in ${lscript}
  ${LAMMPSparallel} -in ${lscript}
