#!/bin/sh
#
# Run the test of the data exchange, and look at the report of the models.
#
#   run_exchange.sh name layout "PETs" processors debuglevel
#
# Exit status for make check: 0 passed, 1 failed, 77 not possible here
#
name=$1; layout=$2; pets=$3; np=$4; debug=$5
src=`cd "${srcdir:-.}" && pwd`
exe=`pwd`/exchange.x
MPIRUN=${MPIRUN:-mpirun}
# Number of the checks: 21 of the ocean, 2 of the atmosphere, 2 of the rivers
expected=25

if ! command -v `echo $MPIRUN | cut -d' ' -f1` > /dev/null 2>&1; then
  echo "$MPIRUN not found: use make check MPIRUN=..."
  exit 77
fi

# The fields are written on files only with the parallel I/O of ESMF
if [ $debug -ge 3 ]; then
  case "$ESMFLIBPTH" in
    *pio*) ;;
    *) echo "ESMF has been compiled without PIO: no output of the fields"
       exit 77 ;;
  esac
fi

rm -rf run_$name && mkdir run_$name && cd run_$name || exit 1
cp "$src/exfield.tbl" . || exit 1
sed -e "s/^PETLayoutOption:.*/PETLayoutOption: $layout/" \
    -e "s/^PETs:.*/PETs: $pets/" \
    -e "s/^DebugLevel:.*/DebugLevel: $debug/" \
    "$src/namelist.rc" > namelist.rc || exit 1

# Few cores are enough: allow more processes than cores with Open MPI
OMPI_MCA_rmaps_base_oversubscribe=1
PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe
OMP_NUM_THREADS=1
export OMPI_MCA_rmaps_base_oversubscribe OMP_NUM_THREADS
export PRTE_MCA_rmaps_default_mapping_policy

$MPIRUN -np $np "$exe" > out.log 2>&1 < /dev/null
status=$?

grep '^ CHECK ' out.log
passed=`grep -c '^ CHECK .* OK ' out.log`
failed=`grep -c '^ CHECK .* FAILED ' out.log`
echo "$name: $passed of $expected checks passed, $failed failed, exit status $status"
if [ $status -ne 0 ] || [ $failed -ne 0 ] || [ $passed -ne $expected ]; then
  echo "See `pwd`/out.log and the PET*.ESMF_LogFile files there"
  cat PET*ESMF_LogFile 2>/dev/null | grep ERROR | head -5
  tail -5 out.log
  exit 1
fi
exit 0
