#!/bin/csh
#=======================================================================
# Setting for single simulation|
#=======================================================================
set REGION=test  #File name
set DIR=/data/R/R2402/ohishi/TEST/predict-det   #POM Directory
set PDIR=/data/R/R2402/ohishi/TEST/prep/program #Pre-process source file directory
set NCDIR=/data/R/R2402/ohishi/TEST/prep/in     #Pre-process netcdf directory
set ATMDIR=${NCDIR} #Atmospheric directory
set RIVDIR=${NCDIR} #River directory
set LDIR=/data/R/R2402/ohishi/TEST/letkf/output/mean #LETKF ensemble mean (restart file)
set CURDIR=`pwd`    #Current directory
set NPROC=48        #Proceccor size per node (JSS3 & Fugaku: 48)
set NODE=4          #Node size (total)
set PROC=16         #Processor size (total)
@ THREAD = ${NPROC} * ${NODE} / ${PROC}         #THREAD size
set BUDGET=0        #Save Heat and Salinity budget (1:On, 0: Off)
set TS_NUDGE=0.     #T surface nudging [day] (*0: Off)
set TI_NUDGE=0.     #T internal [day]
set SS_NUDGE=30.    #S surface [day]
set SI_NUDGE=0.     #S internal [day]
set ICLIM_ATM=1     #Atmospheric forcing [1: Climatology, 0: Daily]
set ICLIM_RIV=1     #River forcing       [1: Climatology, 0: Daily]
set machine="jss3"         #Machine
#set machine="fugaku"
set elapse_time="01:30:00" #Elapse time
set debug=0         #Debug switch [1: ON (1-day simulation), 0:Off]

set sdate=(2015 1) #Reference time (= sdate in LETKF)
set idate=(2017 1) #First initial time (YYYY MM, 1st day)
set edate=(2017 1) #Last initial time  (YYYY MM, 1st day)
set pmon=1         #Prediction period [month]

#========================================================================

#-----------------------------------
# Execution file |
#-----------------------------------

#---POM
set EXE=pom.exe  #Execute file
echo "Compile"
make
if(! -f ${EXE})then
    echo "***Error: Not found ${EXE}"
    exit 1
endif

#-----------------------------------
# Start: Loop (Initial time) |
#-----------------------------------

@ iyr_i = ${idate[1]}
@ imon_i = ${idate[2]}
@ ym_i = ${iyr_i} * 100 + ${imon_i}
@ ym_e = ${edate[1]} * 100 + ${edate[2]}

while(${ym_i} <= ${ym_e})

    #*** Initial time & LETKF mean restart date (last day of previous month)
    set yyyy_i=`printf "%04d" ${iyr_i}`;set mm_i=`printf "%02d" ${imon_i}`
    set CASEDIR=${DIR}/output/${yyyy_i}${mm_i}01

    if(${imon_i} == 1)then
	@ iyr_r = ${iyr_i} - 1
	@ imon_r = 12
    else
	@ iyr_r = ${iyr_i}
	@ imon_r = ${imon_i} - 1
    endif

    if(${imon_r} == 2 && ${iyr_r} % 4 == 0)then
	set dd_r=29
    else if(${imon_r} == 2 && ${iyr_r} % 4 != 0)then
	set dd_r=28
    else if(${imon_r} == 4 || ${imon_r} == 6 || ${imon_r} == 9 || ${imon_r} == 11)then
	set dd_r=30
    else
	set dd_r=31
    endif
    set yyyymmdd_r=`printf "%04d%02d%02d" ${iyr_r} ${imon_r} ${dd_r}`

    echo "Initial time: ${yyyy_i}${mm_i}01 (LETKF mean restart: ${yyyymmdd_r})"

    #-----------------------------------
    # Loop (Prediction month) |
    #-----------------------------------

    @ iyr = ${iyr_i}
    @ imon = ${imon_i}
    @ ipmon = 1

    while(${ipmon} <= ${pmon})

    cd ${DIR}/run/
    
    #-----------------------------------------
    # Setting date information |
    #-----------------------------------------

    if(${imon} == 1)then
	@ imon_n1 = 12
	@ iyr_n1 = ${iyr} - 1
    else
	@ imon_n1 = ${imon} - 1
	@ iyr_n1 = ${iyr}
    endif

    set syyyy=`printf "%04d" ${sdate[1]}`;set smm=`printf "%02d" ${sdate[2]}`     
    set yyyy_n1=`printf "%04d" ${iyr_n1}`;set mm_n1=`printf "%02d" ${imon_n1}`
    set yyyy=`printf "%04d" ${iyr}`;set mm=`printf "%02d" ${imon}`

    if(${imon} == 2 && ${iyr} % 4 == 0)then
	set nday=29.
    else if(${imon} == 2 && ${iyr} % 4 != 0)then
	set nday=28.
    else if(${imon} == 4 || ${imon} == 6 || ${imon} == 9 || ${imon} == 11)then
	set nday=30.
    else
	set nday=31.
    endif

    if(${debug} == 1)then
	set nday=1. #DEBUG
	set elapse_time="00:10:00"
    endif
    
    #-----------------------------------
    echo "Start ${yyyy}${mm} [${ipmon} / ${pmon}]"
    #-----------------------------------

    echo "Make Workdir"
    set WORKDIR=${CASEDIR}/${yyyy}${mm}
    set WORKDIR_n1=${CASEDIR}/${yyyy_n1}${mm_n1}
    rm -rf ${WORKDIR}
    mkdir -p ${WORKDIR}
    mkdir -p ${WORKDIR}/in
    mkdir -p ${WORKDIR}/out
    
    #-------------------------------------
    echo "Make link"
    #-------------------------------------

    cd ${DIR}/run/
    csh make_link.csh ${DIR} ${NCDIR} ${ATMDIR} ${RIVDIR} ${WORKDIR} ${REGION} ${smm} ${EXE}
    if($status != 0) exit 1
    
    #-------------------------------------
    # Restart file  #*** LETKF mean (1st month) / previous month
    #-------------------------------------

    if(${ipmon} == 1)then
	set rstfile=${LDIR}/restart.${yyyymmdd_r}.nc
    else
	set rstfile=${WORKDIR_n1}/out/restart.nc
    endif

    if(-f ${rstfile})then
	@ switch_rst = 1
	ln -s ${rstfile} ${WORKDIR}/in/restart.nc
    else
	echo "***Error: Not found ${rstfile}"
	exit 1
    endif

    #--------------------------------------
    # Namelist
    #--------------------------------------

    cd ${DIR}/run/    
    csh make_namelist.csh ${REGION} ${WORKDIR} \
    ${BUDGET} ${TS_NUDGE} ${TI_NUDGE} ${SS_NUDGE} ${SI_NUDGE} \
    ${syyyy} ${smm} ${switch_rst} ${nday} ${ICLIM_ATM} ${ICLIM_RIV}
    if($status != 0) exit 1

    #---------------------------------------
    # Submite job 
    #---------------------------------------
    
    cd ${DIR}/run/    
    csh submit_job.csh ${REGION} ${WORKDIR} ${NODE} ${PROC} ${THREAD} ${machine} ${EXE} \
    ${yyyy} ${mm} ${elapse_time}
    if($status != 0) exit 1
    
    #---------------------------------------
    # TIMER
    #---------------------------------------

    cd ${WORKDIR}
    echo "Wait for Job finish"
    @ int = 10 #Interval [sec.]
    @ isec = 0
    while(${isec} >= 0)
	sleep ${int}s
	@ isec = ${isec} + ${int}
	@ sec = ${isec} % 60
	@ min = ${isec} / 60
	echo "sbPOM: ${min}:${sec} elapsed" 
	if(-f ${WORKDIR}/FINISHED)then
	    echo "End ${yyyy}${mm}"
	    break
	endif
	if(-f ${WORKDIR}/FAILED)then
	    echo "Failed ${yyyy}${mm}"
	    exit 1
	endif
    end

    #---Check restart file
    if(! -f ${WORKDIR}/out/restart.nc)then
        echo "***Error: Not found ${WORKDIR}/out/restart.nc (sbPOM may have stopped)"
        exit 1
    endif
    
    #---Post process  #*** -l (symbolic link), add atm_clim/river_clim/EXE
    if(-l ${WORKDIR}/${EXE}) unlink ${WORKDIR}/${EXE}
    foreach filename(grid ic lbc tsclim tsdata atm_clim river_clim)
	if(-l ${WORKDIR}/in/${REGION}.${filename}.nc) unlink ${WORKDIR}/in/${REGION}.${filename}.nc
    end
    foreach dirname(atm river)
	if(-l ${WORKDIR}/in/${dirname}) unlink ${WORKDIR}/in/${dirname}
    end
    if(-l ${WORKDIR}/in/restart.nc) unlink ${WORKDIR}/in/restart.nc
    cd ${CURDIR}

    #*** Next prediction month
    @ ipmon++
    if(${imon} == 12)then
	@ imon = 1
	@ iyr++
    else
	@ imon++
    endif

    end #ipmon

    #*** Next initial time
    if(${imon_i} == 12)then
	@ imon_i = 1
	@ iyr_i++
    else
	@ imon_i++
    endif
    @ ym_i = ${iyr_i} * 100 + ${imon_i}

end #initial time

#-----------------------------------
# End: Loop |
#-----------------------------------
echo "#####ALL END######"
