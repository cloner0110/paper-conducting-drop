#!/bin/bash
#------------------------------------------------------------------------------
# Continue a finished case to a later end time and rebuild D.csv.
#
# Usage:  continueCase.sh <caseDir> <endTime in units of t_ic>
# Env:    SOLVER, PYTHON (as in runCase.sh)
#
# The case restarts from its latest time (startFrom latestTime in controlDict).
#------------------------------------------------------------------------------
set -e
CASE=$(cd "$1" && pwd)
TEND=$2
SOLVER=${SOLVER:-interDielectricFoam}
PYTHON=${PYTHON:-python3}
TOOLS=$(cd "${0%/*}" && pwd)

cd "$CASE"
tic=$(awk '$1 == "tic" {print $2}' caseParameters)
end=$("$PYTHON" -c "print(repr($TEND * $tic))")
perl -pi -e "s/^(\s*endTime\s+)[^;]*;/\${1}$end;/" system/controlDict
"$SOLVER" >> log.solver 2>&1
"$PYTHON" "$TOOLS/deformation.py" . D.csv > log.deformation 2>&1
echo "$CASE continued to $TEND t_ic: $(tail -1 log.deformation)"
