#!/bin/bash
#
#SBATCH --job-name=ol-gel-lig256-96
#SBATCH --output=ol-gel-lig256-96.o
#
#SBATCH --ntasks=16
#SBATCH --partition=long
#SBATCH --time=168:00:00

#SBATCH --mem-per-cpu=512
LAMMPS=""
LAMMPSparallel="/storage/datastore-personal/s2469797/main/lammps_testing/build/lmp"

L=60
mr=93
nr=256
ml=1
nl=96
mode="start"
step=0

wdir="/storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels/L${L}/mr${mr}/nr${nr}/ml${ml}/nl${nl}/ligation${step}"
mkdir -p ${wdir}

lscript=run.lig.lammps
g_t=0

if [ ${g_t} == 1 ]

	then 

	cp "g_calc.txt" ${wdir}

	else

	echo "" >  ${wdir}/g_calc.txt

fi

if [ ${mode} == "restart" ]

	then
	
		if [ ${step} == 0 ]
		then
			cp restart.txt ${wdir}

			cp ${lscript} ${wdir}
			cd ${wdir}
		else
			cp ${lscript} ${wdir}
			cd ${wdir}

			echo $wdir
			cp ../ligation$((step-1))/parameters.dat .
			echo "read_data ../progreq$((step-1))/restart.dat extra/bond/per/atom 2 extra/angle/per/atom 6 extra/special/per/atom 16" > restart.txt
		fi

	else

	#########################
	####  RESTART FILE  #####
	#########################

	cp ${lscript} ${wdir}
	cd ${wdir}
	

	restartname="/storage/datastore-personal/s2469797/main/olympic_gels/1_init/melt.ring.l${L}mr${mr}nr${nr}ml${ml}nl${nl}"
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

fi
	
ncpu=16

cwd=`pwd`

mpirun -np ${ncpu} ${LAMMPSparallel} -in ${lscript}
