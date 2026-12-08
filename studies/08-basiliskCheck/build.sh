#!/bin/bash
# Build pulsedDrop with Basilisk's qcc.
# BASILISK must point to the folder basilisk/src of a Basilisk installation.
# qcc must be run from this folder (it crashes on sources given as ../file.c).
set -e
cd "$(dirname "$0")"
: "${BASILISK:?set BASILISK to the folder basilisk/src}"
export BASILISK PATH="$BASILISK:$PATH"
qcc -O2 -Wall -disable-dimensions pulsedDrop.c -o pulsedDrop -lm
echo "built $(pwd)/pulsedDrop"
