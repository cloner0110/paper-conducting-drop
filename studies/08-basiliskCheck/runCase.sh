#!/bin/bash
# Usage: runCase.sh <runDir> key=value ...
# Runs pulsedDrop in <runDir> (created if needed). The command line goes to
# <runDir>/cmd and the solver output to <runDir>/out. If <runDir>/restart
# exists the run continues from it and appends to the log.
set -e
here=$(cd "$(dirname "$0")" && pwd)
dir=$1
shift
mkdir -p "$dir"
cd "$dir"
echo "$here/pulsedDrop $*" > cmd
"$here/pulsedDrop" "$@" > out 2>&1
