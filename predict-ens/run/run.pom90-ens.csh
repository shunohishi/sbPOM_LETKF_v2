#!/bin/csh
#=======================================================================
# Setting for ensemble prediction |
#=======================================================================

set REGION=test
set EXE=pom.exe
set DIR=/data/R/R2402/ohishi/TEST/predict-ens
set NCDIR=/data/R/R2402/ohishi/TEST/prep/in
set ATMDIR=${NCDIR}
set RIVDIR=${NCDIR}
set LDIR=/data/R/R2402/ohishi/TEST/letkf/output #LETKF output (restart file)

set NPROC=48   #Total processor size per node (Fugaku & JSS3: 48)
set EPROC=16   #Processor for each simulation
set NMEM=128   #Ensemble size
set ENODE=4    #Node size per simulation

set BUDGET=0     #Save heat and salinity budget terms [1:On, 0:Off]
set TS_NUDGE=0.  #T surface nudging [day] (*0: Off)
set TI_NUDGE=0.  #T internal
set SS_NUDGE=30. #S surface
set SI_NUDGE=0.  #S internal
set ICLIM_ATM=1  #Atmospheric forcing [1: Climatology, 0: Daily]
set ICLIM_RIV=1  #River forcing       [1: Climatology, 0: Daily]
set RM_ENS=1     #Remove ensemble member 1: On, 0: Off
set machine="jss3"         #Machine
#set machine="fugaku"
set elapse_time="02:00:00" #Elapse time (each month)
set debug=0                #Debug switch [1: ON (1-day simulation), 0:Off]

set sdate=(2015 1)  #Reference time (= sdate in LETKF)
set idate=(2017 1)  #First initial time (YYYY MM, 1st day)
set edate=(2017 1)  #Last initial time  (YYYY MM, 1st day)
set pmon=1          #Prediction period [month]

#=========================================================================
# Compile Option |
#=========================================================================

if(${machine} == "jss3")then

    set option="-Kfast -Kopenmp -Kparallel -Kcmodel=large -Nalloc_assign ${fflag_SORA} ${cflag_SORA} ${flib_SORA} ${clib_SORA} ${static_SORA}"

else if(${machine} == "fugaku")then

    setenv SPACK_ROOT /vol0004/apps/oss/spack
    source /vol0004/apps/oss/spack/share/spack/setup-env.csh
    spack load ${netcdf_fj}

    set option="-Kfast -Kopenmp -Kparallel -Kcmodel=large -Nalloc_assign ${fflag_fj} ${cflag_fj} ${flib_fj} ${clib_fj} ${static_fj}"

endif

#===========================================================================
# Compile |
#===========================================================================

cd ${DIR}/run/
echo "Compile"
make
if(! -f ${EXE})then
    echo "***Error: Not found pom.exe" 
    exit
endif

mpifrtpx ens/julian.f90 ens/mesp_ens_mpi.f90 -o mesp_ens_mpi.out ${option}
if(! -f mesp_ens_mpi.out)then
    echo "***Error: Not found mesp_ens_mpi.out"
    exit
endif

#============================================================================
# Main loop (Initial time) |
#============================================================================

@ iyr = ${idate[1]}
@ imon = ${idate[2]}

while(${iyr} <= ${edate[1]})

    if(${iyr} == ${edate[1]})then
	@ emon = ${edate[2]}
    else
	@ emon = 12
    endif

    while(${imon} <= ${emon})

	cd ${DIR}/run/
	csh run.pom90-ens-each-case.csh ${REGION} ${EXE} ${DIR} ${NCDIR} ${ATMDIR} ${RIVDIR} ${LDIR} \
	${NPROC} ${EPROC} ${NMEM} ${ENODE} \
	${BUDGET} ${TS_NUDGE} ${TI_NUDGE} ${SS_NUDGE} ${SI_NUDGE} ${ICLIM_ATM} ${ICLIM_RIV} ${RM_ENS} \
	${machine} ${elapse_time} ${debug} \
	${sdate[1]} ${sdate[2]} ${iyr} ${imon} ${pmon}
	if($status != 0)then
	    echo "***Error: run.pom90-ens-each-case.csh"
	    exit 1
	endif

	@ imon++

    end #imon

    @ iyr++
    @ imon = 1

end #iyr

#=========================================================================#
echo "#####ALL END######"
#=========================================================================#
