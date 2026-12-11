#!/usr/bin/env bash
# Process several years one after another, then (optionally) power off the workstation.
#
#   nohup ./run_years.sh 1996 2000 --shutdown > run_years.log 2>&1 &
#
# Before each year it waits until no other run_year.py is running and no GridSat
# download for that year is still going. A failed year does not stop the loop: the
# summary at the end lists each year's result. Edit the paths below to suit.

STORMS_DIR=/data/storms            # folder with 1996.csv, 1997.csv, ...
GRIDSAT_ROOT=/data/gridsat         # gridsat_<year> folders are here
WORK_ROOT=/data/gridsat            # work_<year> folders go here
WORKERS=3                          # months in parallel (memory: see run_year.py)

first=$1; last=$2; shutdown=0
[ "$3" = "--shutdown" ] && shutdown=1
[ -z "$first" ] || [ -z "$last" ] && { echo "usage: $0 FIRST_YEAR LAST_YEAR [--shutdown]"; exit 1; }
HERE=$(cd "$(dirname "$0")" && pwd)
summary=()

wait_for() {   # wait while any process matches the pattern
    while pgrep -f "$1" > /dev/null; do
        echo "$(date '+%F %T')  waiting: $2"; sleep 600
    done
}

for y in $(seq "$first" "$last"); do
    echo; echo "=== $y  $(date '+%F %T')"
    wait_for "run_year.py" "another run_year.py is running"
    wait_for "get_gridsat.py.*gridsat_$y" "GridSat download for $y is still running"
    csv=$STORMS_DIR/$y.csv; gs=$GRIDSAT_ROOT/gridsat_$y
    if [ ! -f "$csv" ] || [ ! -d "$gs" ]; then
        echo "skip $y: missing $csv or $gs"; summary+=("$y: skipped (missing input)"); continue
    fi
    echo "GridSat files for $y: $(ls "$gs" | grep -c '\.nc$') (a full year is about 2940)"
    python3 "$HERE/run_year.py" --year "$y" --storms "$csv" --gridsat "$gs" \
        --work "$WORK_ROOT/work_$y" --workers "$WORKERS"
    rc=$?
    qc=$WORK_ROOT/work_$y/qc_$y.csv
    if [ -f "$qc" ]; then failed=$(grep -c "failed" "$qc"); else failed="? (no QC file)"; fi
    summary+=("$y: run_year exit $rc, months failed: $failed")
done

echo; echo "=== summary  $(date '+%F %T')"; printf '%s\n' "${summary[@]}"

if [ $shutdown -eq 1 ]; then
    echo "powering off in 5 minutes (cancel with: pkill -f run_years.sh)"
    sleep 300
    systemctl poweroff || echo "power-off refused: this account may not be allowed to shut the machine down"
fi
