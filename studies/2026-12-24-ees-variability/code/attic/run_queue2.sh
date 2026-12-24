#!/bin/bash
# After the second freeze: case study, matched injections, tests, robustness, tables. Every step resumes from its own cache.
cd "$(dirname "$0")"; W=${EES_WORK:-/home/user/ees_work}; L=../logs
until ! pgrep -f "s09_targets.py" >/dev/null; do sleep 3; done
python s09_targets.py --work $W --roles PILOT,PRIMARY,EXTENSION,CASE >> $L/s09.log 2>&1
python s11_case.py --work $W --target P1-417 --ref 66305 --late 66308 --out ../results/p1417 > $L/s11.log 2>&1
python s08_controls.py --work $W --set all --matched --tag matched --salt 202 --mags "" > $L/s08_matched.log 2>&1
python s12_tests.py --work $W --out ../results > $L/s12.log 2>&1
python s15_robust.py --work $W > $L/s15.log 2>&1
python s30_tables.py --work $W > $L/s30.log 2>&1
echo done > $L/queue2.done
