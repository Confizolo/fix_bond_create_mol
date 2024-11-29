
LAMMPS=""
LAMMPSparallel="/Users/s2469797/Documents/lammps/build/lmp"

L=20
mr=0
nr=0
ml=4
nl=32
mode="start"
step=0

wdir="/Users/s2469797/Documents/fix_bond_create_mol/output/L${L}/mr${mr}/nr${nr}/ml${ml}/nl${nl}/ligation${step}"
mkdir -p ${wdir}

lscript=run.lig.lammps

#########################
####  RESTART FILE  #####
#########################

cp ${lscript} ${wdir}
cd ${wdir}


restartname="/Users/s2469797/Documents/fix_bond_create_mol/test/melt.ring.l${L}mr${mr}nr${nr}ml${ml}nl${nl}"
echo "read_data ${restartname} extra/bond/per/atom 2 extra/angle/per/atom 6 extra/special/per/atom 16" > restart.txt

mkdir restarts
mkdir dumps
mkdir smcpos

r1=$(od -An -N2 -i /dev/urandom)
r2=$(od -An -N2 -i /dev/urandom)
r3=$(od -An -N2 -i /dev/urandom)

#########################
#### PARAMETER FILE #####
#########################
echo "variable seedthermo equal ${r1}" >  parameters.dat
echo "variable seedtopo equal ${r2}" >>  parameters.dat
echo "variable seedsmc equal ${r3}" >>  parameters.dat
echo "variable simname index melt-ligation" >>  parameters.dat
	
ncpu=4

cwd=`pwd`

mpirun -np ${ncpu} ${LAMMPSparallel} -in ${lscript}
