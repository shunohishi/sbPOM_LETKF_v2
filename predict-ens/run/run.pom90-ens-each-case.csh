#!/bin/csh
#========================================================
# Ensemble prediction for one initial time |
#========================================================

#========================================================
# Argument |
#========================================================

set REGION=${argv[1]}
set EXE=${argv[2]}
set DIR=${argv[3]}
set NCDIR=${argv[4]}
set ATMDIR=${argv[5]}
set RIVDIR=${argv[6]}
set LDIR=${argv[7]}

set NPROC=${argv[8]}
set EPROC=${argv[9]}
set NMEM=${argv[10]}
set ENODE=${argv[11]}

set BUDGET=${argv[12]}
set TS_NUDGE=${argv[13]}
set TI_NUDGE=${argv[14]}
set SS_NUDGE=${argv[15]}
set SI_NUDGE=${argv[16]}
set ICLIM_ATM=${argv[17]}
set ICLIM_RIV=${argv[18]}
set RM_ENS=${argv[19]}

set machine=${argv[20]}
set elapse_time=${argv[21]}
set debug=${argv[22]}

set syr=${argv[23]}
set smon=${argv[24]}
set iyr_i=${argv[25]}
set imon_i=${argv[26]}
set pmon=${argv[27]}

@ THREAD = ${NPROC} * ${ENODE} / ${EPROC} #Thread size per each simulation
@ NODE = ${ENODE} * ${NMEM}               #Total node
@ PROC = ${EPROC} * ${NMEM}               #Total processor size

set yyyy_s=`printf "%04d" ${syr}`;set mm_s=`printf "%02d" ${smon}`;set dd_s="01"

#========================================================
# Initial time & LETKF restart date |
#========================================================

set yyyy_i=`printf "%04d" ${iyr_i}`;set mm_i=`printf "%02d" ${imon_i}`
set CASEDIR=${DIR}/output/${yyyy_i}${mm_i}01

#Last day of the previous month (restart.yyyymmdd.nc in LETKF)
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

echo "Initial time: ${yyyy_i}${mm_i}01 (LETKF restart: ${yyyymmdd_r})"

#========================================================
# Main loop (Prediction month) |
#========================================================

@ iyr = ${iyr_i}
@ imon = ${imon_i}
@ ipmon = 1

while(${ipmon} <= ${pmon})

    #-----------------------------------------
    # Setting date information
    #-----------------------------------------

    if(${imon} == 1)then
	@ imon_n1 = 12
	@ iyr_n1 = ${iyr} - 1
    else
	@ imon_n1 = ${imon} - 1
	@ iyr_n1 = ${iyr}
    endif

    set yyyy_n1=`printf "%04d" ${iyr_n1}`;set mm_n1=`printf "%02d" ${imon_n1}`
    set yyyy=`printf "%04d" ${iyr}`;set mm=`printf "%02d" ${imon}`;set dd="01"

    if(${imon} == 2 && ${iyr} % 4 == 0)then
	set nday=29
    else if(${imon} == 2 && ${iyr} % 4 != 0)then
	set nday=28
    else if(${imon} == 4 || ${imon} == 6 || ${imon} == 9 || ${imon} == 11)then
	set nday=30
    else
	set nday=31
    endif

    if(${debug} == 1)then
	set nday=1 #DEBUG
	set elapse_time="00:10:00"
    endif
    
    #-----------------------------------
    echo "Start ${yyyy}${mm} [${ipmon} / ${pmon}]"
    #-----------------------------------

    echo "Make Workdir"
    set WORKDIR=${CASEDIR}/${yyyy}${mm}
    set WORKDIR_n1=${CASEDIR}/${yyyy_n1}${mm_n1}
    rm -rf ${WORKDIR}

    if(! -d ${WORKDIR}/mean) mkdir -p ${WORKDIR}/mean
    if(! -d ${WORKDIR}/sprd) mkdir -p ${WORKDIR}/sprd
    if(! -d ${WORKDIR}/eens) mkdir -p ${WORKDIR}/eens
    
    @ IMEM = 1
    while(${IMEM} <= ${NMEM})

	set MMMMM=`printf "%05d" ${IMEM}`

	#--------------------------------------------------------
	if(${IMEM} == 1) echo "Make in/out DIR"
	#--------------------------------------------------------
	foreach dir(in out)
	    if( ! -d ${WORKDIR}/${MMMMM}/${dir})then
		mkdir -p ${WORKDIR}/${MMMMM}/${dir}
	    endif
	end

	#---------------------------------------------------------
	if(${IMEM} == 1) echo "Make restart file link"
	#---------------------------------------------------------
	if(${ipmon} == 1)then
	    set rstfile=${LDIR}/${MMMMM}/restart.${yyyymmdd_r}.nc
	else
	    set rstfile=${WORKDIR_n1}/${MMMMM}/out/restart.nc
	endif

	if(-f ${rstfile})then
	    ln -s ${rstfile} ${WORKDIR}/${MMMMM}/in/restart.nc
	else
	    echo "***Error: Not found ${rstfile}"
	    exit 1
	endif

	@ IMEM++

    end #IMEM

    #-------------------------------------------------
    echo "Make link"
    #-------------------------------------------------

    csh ${DIR}/run/make_link.csh ${REGION} ${EXE} ${DIR} ${NCDIR} ${ATMDIR} ${RIVDIR} ${NMEM} ${WORKDIR} ${mm_s}
    if($status != 0)then
	echo "***Error: make_link.csh"
	exit 1
    endif
    
    #--------------------------------------------------
    echo "Make namelist"
    #--------------------------------------------------
    
    csh ${DIR}/run/make_namelist.csh ${REGION} ${DIR} ${NMEM} ${BUDGET} \
    ${TS_NUDGE} ${TI_NUDGE} ${SS_NUDGE} ${SI_NUDGE} \
    ${WORKDIR} ${yyyy_s} ${mm_s} ${nday} 1 ${ICLIM_ATM} ${ICLIM_RIV}
    if($status != 0)then
	echo "***Error: make_namelist.csh"
	exit 1
    endif
    
    #---------------------------------------------------
    echo "Make vcoordfile"
    #---------------------------------------------------

    cd ${DIR}/run/
    csh ${DIR}/run/make_vcoord.csh ${WORKDIR} ${NMEM} ${ENODE} ${EPROC}
    if($? == 99)then
	echo "***Error: make_vcoord.csh"
    	exit 1
    endif

    #-------------------------------------------------------
    echo "Submit Job: Ensemble simulation"
    #-------------------------------------------------------
    
    cd ${WORKDIR}
    echo "Ensemble size: ${NMEM}"
    echo "Each Node: ${ENODE}, Each Processor: ${EPROC}, Each Thread: ${THREAD}"
    echo "Total Node: ${NODE}, Total Processor: ${PROC}"
    
    csh ${DIR}/run/submit_job.csh ${REGION} ${DIR} ${EXE} \
    ${EPROC} ${NMEM} ${THREAD} ${NODE} ${PROC} ${machine} \
    ${yyyy} ${mm} ${WORKDIR} ${elapse_time}
    
    #------------------------------------------------------
    # Timer |
    #------------------------------------------------------
    
    echo "Wait for ensemble forecast to finish"
    @ int = 10 #Interval [sec.]
    @ isec = 0
    while(${isec} >= 0)
	sleep ${int}s
	@ isec = ${isec} + ${int}
	@ sec = ${isec} % 60
	@ min = ${isec} / 60
	set FIN_NUM=`find ${WORKDIR} -name FINISHED_sbPOM | wc -l`
	set ERR_NUM=`find ${WORKDIR} -name FAILED_sbPOM | wc -l`
	echo "sbPOM FINISHED [ ${FIN_NUM} / ${NMEM} ], ${min}:${sec} passed"
	if(${ERR_NUM} > 0)then
	    echo "***Error: ${ERR_NUM} member(s) failed in ${yyyy}${mm}"
	    exit 1
	endif	
	if(${FIN_NUM} == ${NMEM})then
	    echo "Success ensemble forecast in ${yyyy}${mm}"
	    break
	endif
    end

    #------------------------------------------------------
    echo "Remove link"
    #------------------------------------------------------
    
    @ IMEM = 1
    while(${IMEM} <= ${NMEM})
    
    	set MMMMM=`printf "%05d" ${IMEM}`
	if(-l ${WORKDIR}/${MMMMM}/pom.exe) unlink ${WORKDIR}/${MMMMM}/pom.exe
	rm -f ${WORKDIR}/${MMMMM}/pom.nml
	
	foreach filename(grid tsclim ic tsdata lbc atm_clim river_clim)
	    if(-l ${WORKDIR}/${MMMMM}/in/${REGION}.${filename}.nc) unlink ${WORKDIR}/${MMMMM}/in/${REGION}.${filename}.nc
	end
	
	foreach dirname(atm river)
	    if(-l ${WORKDIR}/${MMMMM}/in/${dirname}) unlink ${WORKDIR}/${MMMMM}/in/${dirname}
	end

	if(-l ${WORKDIR}/${MMMMM}/in/restart.nc) unlink ${WORKDIR}/${MMMMM}/in/restart.nc
	
	@ IMEM++
	
    end

    #-----------------------------------------------------
    echo "Post process"
    #-----------------------------------------------------
    cd ${DIR}/run/
    csh submit_post.csh ${REGION} ${DIR} ${NPROC} ${NMEM} ${BUDGET} ${RM_ENS} ${machine} \
    ${yyyy_s} ${mm_s} ${dd_s} ${yyyy} ${mm} ${dd} ${nday} ${WORKDIR}
    
    #-----------------------------------------------------
    # Next month
    #-----------------------------------------------------
    @ ipmon++
    if(${imon} == 12)then
	@ imon = 1
	@ iyr++
    else
	@ imon++
    endif

end #ipmon

echo "End case: ${yyyy_i}${mm_i}01"
exit 0
