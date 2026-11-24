#!/bin/bash
#------------------------------------------------------------------------------
# Mesh, run and post-process one case created by setupCase.py.
#
# Usage:  runCase.sh <caseDir> <nProcs>
# Env:    SOLVER    solver executable (default interDielectricFoam)
#         PYTHON    python with numpy (default python3)
#         WATCH     if set (one process only), stop the run once the peak deformation
#                   is known or the drop leaves the fine mesh (watchCase.py)
#         INIT_EPS  if set, start from r = a0 (1 + INIT_EPS P2(cos theta))
#                   (initEllipsoid.py) instead of a sphere (setAlphaField)
#------------------------------------------------------------------------------
set -e
CASE=$(cd "$1" && pwd)
NP=${2:-3}
SOLVER=${SOLVER:-interDielectricFoam}
PYTHON=${PYTHON:-python3}
TOOLS=$(cd "${0%/*}" && pwd)

MPI_ENV="-x LD_LIBRARY_PATH"
# macOS strips DYLD_LIBRARY_PATH when /bin/bash starts a script, and the
# solver then falls back to the serial (dummy) Pstream library under mpirun.
if [ "$(uname)" = Darwin ] && [ -n "$FOAM_LD_LIBRARY_PATH" ]; then
    export DYLD_LIBRARY_PATH=$FOAM_LD_LIBRARY_PATH
    MPI_ENV="$MPI_ENV -x DYLD_LIBRARY_PATH"
fi

cd "$CASE"
blockMesh > log.blockMesh 2>&1
postProcess -funcs '(writeCellCentres writeCellVolumes)' -time 0 > log.cellCentres 2>&1
if [ -n "$INIT_EPS" ]; then
    "$PYTHON" "$TOOLS/initEllipsoid.py" . "$INIT_EPS" > log.initEllipsoid 2>&1
else
    setAlphaField > log.setAlphaField 2>&1
fi

if [ "$NP" -gt 1 ]; then
    decomposePar -force > log.decomposePar 2>&1
    # shellcheck disable=SC2086
    mpirun -np "$NP" $MPI_ENV "$SOLVER" -parallel > log.solver 2>&1
    # Reconstruction is optional (deformation.py reads processor* directly)
    reconstructPar -fields '(alpha.phase1 rhoE Ue U)' > log.reconstructPar 2>&1 || true
elif [ -n "$WATCH" ]; then
    # Stop the run once the peak deformation is known (see watchCase.py)
    "$SOLVER" > log.solver 2>&1 &
    spid=$!
    "$PYTHON" "$TOOLS/watchCase.py" . "$spid" > log.watch 2>&1 &
    wait "$spid"
else
    "$SOLVER" > log.solver 2>&1
fi

"$PYTHON" "$TOOLS/deformation.py" . D.csv > log.deformation 2>&1
echo "$CASE finished: $(tail -1 log.deformation)"
