#!/bin/bash
set -e
################################################

project_binary_dir=$(realpath "$1")
project_source_dir=$(realpath "$2")

# Set HOMEglobal here if running GDASApp outside of GW
#HOMEglobal=
HOMEglobal=${HOMEglobal:-"$project_source_dir/../../../"}
HOMEglobal=$(realpath "$HOMEglobal")
EXECDIR="$project_source_dir/build/bin"
WORKDIR=${WORKING_DIRECTORY:-"$project_binary_dir/test/testrun"}

export GDASAPP_LAND_TESTDATA=/scratch4/NCEPDEV/land/data/DA/LAND_INC
RSTDIR="$GDASAPP_LAND_TESTDATA/snow/bkg"
INCDIR="$GDASAPP_LAND_TESTDATA/snow/inc"

# Detect machine
source "${HOMEglobal}/ush/detect_machine.sh"
#source "${project_source_dir}/ush/detect_machine.sh"

# Set up the PYTHONPATH to include wxflow from HOMEglobal
if [[ -d "${HOMEglobal}/sorc/wxflow/src" ]]; then
    PYTHONPATH="${PYTHONPATH:+${PYTHONPATH}:}${HOMEglobal}/sorc/wxflow/src"
fi

# Set python path for workflow utilities and tasks
wxflowPATH="${HOMEglobal}/ush/python"
PYTHONPATH="${PYTHONPATH:+${PYTHONPATH}:}${wxflowPATH}"
export PYTHONPATH

# Export library path
export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:${HOMEglobal}/lib"

# stage restarts
# stage increments
if [[ ! -e $WORKDIR ]]; then
    mkdir -p "$WORKDIR"
    cp "$project_binary_dir/test/snow/fv3jedi_snow_incr.yaml" "$WORKDIR/"
fi

if [[ -e $WORKDIR ]]; then
#    rm -rf $WORKDIR
    #mkdir -p $WORKDIR
    rm -f "$WORKDIR/bkg" "$WORKDIR/inc"
    ln -s "$RSTDIR" "$WORKDIR/bkg"
    ln -s "$INCDIR" "$WORKDIR/inc"
    mkdir -p "$WORKDIR/anl"
    #cp $project_binary_dir/fv3jedi_snow_incr.yaml $WORKDIR
else
    echo "error! workdir doesn't exist"
    exit 1
fi

cd "$WORKDIR"

# ToDO: add template parsing to produce fv3jedi_snow_incr.yaml
# for now using exising .yaml 

echo 'do_snowDA: calling fv3jedi add snow increment'

# Create script to run executable
runsh="./apply_incr.sh"
cat <<EOF > $runsh
#!/bin/bash
set -ex
# Set APRUN for machine
APRUN="srun -n 6"
if [[ ${MACHINE_ID} == 'wcoss2' ]]; then
   APRUN="mpiexec -n 6"
fi

# Run executable
\${APRUN} ${EXECDIR}/fv3jedi_snow_incr.x fv3jedi_snow_incr.yaml > snowinc.erlog 2>&1
EOF
chmod 755 $runsh

# Create yaml with job configuration
memory="8Gb"
if [[ ${MACHINE_ID} == "gaeac6" ]]; then
    memory=0
fi
submitsh="./submit.sh"
config_yaml="./config.yaml"
cat <<EOF > ${config_yaml}
machine: ${MACHINE_ID}
homegfs: ${HOMEglobal}
job_name: apply_jedi_incr
walltime: "00:30:00"
nodes: 1
ntasks_per_node: 6
threads_per_task: 1
memory: ${memory}
command: ${runsh}
filename: ${submitsh}
EOF


# Create submission script
${project_source_dir}/gdas/test/workflow/generate_job_script.py ${config_yaml}

hosts_yaml="$project_source_dir/gdas/test/workflow/hosts/${MACHINE_ID}.yaml"
[[ -r "$hosts_yaml" ]] || { echo "Missing hosts file: $hosts_yaml" >&2; exit 1; }

SCHEDULER=$(awk -F: '/^[[:space:]]*SCHEDULER[[:space:]]*:/ {
  gsub(/[[:space:]]/, "", $2); print $2; exit
}' "$hosts_yaml")

#SCHEDULER=$(echo `grep SCHEDULER ${$project_source_dir}/test/workflow/hosts/${MACHINE_ID}.yaml | cut -d":" -f2` | tr -d ' ')

case "$SCHEDULER" in
  slurm)  sbatch --export=ALL --wait "$submitsh" ;;
  pbspro) qsub -V -W block=true "$submitsh" ;;
  *)      echo "Unknown scheduler: $SCHEDULER" >&2; exit 1 ;;
esac

## Submit script
#if [[ $SCHEDULER = 'slurm' ]]; then
#    sbatch --export=ALL --wait ${submitsh}
#elif [[ $SCHEDULER = 'pbspro' ]]; then
#    qsub -V -W block=true ${submitsh}
#else
#    echo "UNKOWN SCHEDULER $SCHEDULER"
#fi

rc=$?

exit $rc

