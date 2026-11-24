#!/bin/bash
#------------------------------------------------------------------------------
# Run the commands of a job file, one solver process each, without crowding the
# machine.
#
# Usage:  pool.sh <jobFile>          (one shell command per line, # for comments)
# Env:    PHYS     physical cores of the machine          (default 10)
#         RESERVE  cores always left free                  (default 1)
#         MINJOBS  jobs allowed even when the others fill  (default 1)
#                  the machine; they then run on spare hyperthreads.
#                  Use MINJOBS=0 to keep RESERVE cores free at all times.
#         MAXJOBS  upper limit of our jobs                 (default 8)
#
# Every minute the script counts the CPU in use by all processes that are not our
# solver (rounded up to whole cores) and allows
#     PHYS - RESERVE - others       jobs, at least MINJOBS and at most MAXJOBS.
# If other work arrives while our jobs run, the newest solver processes are paused
# (SIGSTOP) until the machine has room again, and then resumed (SIGCONT). A paused
# run loses nothing. The jobs are started at the lowest priority (nice 19).
# The script only reads the process list. It acts on every process of this user
# whose name starts with interDielectric.
#
# Stop it with:  kill <PID of pool.sh>. Paused solvers stay paused after that:
# resume them with  pkill -CONT interDielectric  or end them with  pkill interDielectric.
#------------------------------------------------------------------------------
JOBS=$1
PHYS=${PHYS:-10}; RESERVE=${RESERVE:-1}; MINJOBS=${MINJOBS:-1}; MAXJOBS=${MAXJOBS:-8}
ME=$(id -un)

others() {   # cores in use by processes other than our solver, rounded up
    ps -eo pcpu,comm --no-headers | awk '$2 !~ /^interDielectric/ {s += $1} END {printf "%d", (s + 99)/100}'
}
solvers() {  # our solver processes, oldest first:  pid state
    ps -u "$ME" -o pid=,stat=,comm= --sort=start_time | awk '$3 ~ /^interDielectric/ {print $1, substr($2, 1, 1)}'
}
running_pids() { solvers | awk '$2 != "T" {print $1}'; }
paused_pids()  { solvers | awk '$2 == "T" {print $1}'; }
stamp() { date '+%m-%d %H:%M'; }

throttle() {   # pause or resume solvers so that at most $1 of them run
    local allowed=$1 run p
    run=$(running_pids | wc -l)
    if [ "$run" -gt "$allowed" ]; then
        for p in $(running_pids | tail -n $((run - allowed))); do
            kill -STOP "$p" && echo "$(stamp) paused solver $p (allowed $allowed)"
        done
    elif [ "$run" -lt "$allowed" ]; then
        for p in $(paused_pids | head -n $((allowed - run))); do
            kill -CONT "$p" && echo "$(stamp) resumed solver $p (allowed $allowed)"
        done
    fi
}

grep -v '^\s*#' "$JOBS" | grep -v '^\s*$' > "$JOBS.todo"
total=$(wc -l < "$JOBS.todo"); i=0
while :; do
    allowed=$((PHYS - RESERVE - $(others)))
    [ "$allowed" -lt "$MINJOBS" ] && allowed=$MINJOBS
    [ "$allowed" -gt "$MAXJOBS" ] && allowed=$MAXJOBS
    throttle "$allowed"
    active=$(jobs -rp | wc -l)          # started jobs that have not finished
    if [ "$i" -lt "$total" ] && [ "$active" -lt "$allowed" ] && [ -z "$(paused_pids)" ]; then
        i=$((i + 1))
        cmd=$(sed -n "${i}p" "$JOBS.todo")
        echo "$(stamp) start $i/$total (allowed $allowed): $cmd"
        nice -n 19 bash -c "$cmd" &
        sleep 45          # let the solver process appear before counting again
    elif [ "$i" -ge "$total" ] && [ "$active" -eq 0 ]; then
        break
    else
        sleep 60
    fi
done
wait
echo "$(stamp) all $total jobs finished"
