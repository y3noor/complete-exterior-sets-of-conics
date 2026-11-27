#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1:-}" in
    quick|full) mode=$1 ;;
    *) printf 'Usage: sh replay.sh quick|full\n' >&2; exit 2 ;;
esac
c++ -O3 ${CXXFLAGS:-} -std=c++17 extended/search.cpp -o extended/search
mkdir -p replay-output
if [ "$mode" = quick ]; then
    python3 extended/run.py --q 7 11 19 23 27 31 43 243 --output replay-output/quick.json
    python3 verify_coverage.py replay-output/quick.json --csv replay-output/field-record.csv
    python3 revision3/verify_structure.py
else
    python3 extended/run.py --controls --bound 4095 --output replay-output/interval.json
    python3 verify_coverage.py replay-output/interval.json --csv replay-output/field-record.csv
fi
