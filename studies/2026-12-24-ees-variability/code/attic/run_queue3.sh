#!/bin/bash
# After queue 2: physical scale, detectability, comparisons, exploratory analyses.
cd "$(dirname "$0")"; W=${EES_WORK:-/home/user/ees_work}; L=../logs
until [ -f $L/queue2.done ]; do sleep 2; done
(python s17_physical.py --work $W > $L/s17.log 2>&1; python s18_compare.py --work $W > $L/s18.log 2>&1; python s19_drivers.py --work $W > $L/s19.log 2>&1; python s23_null_tables.py --work $W > $L/s23.log 2>&1) &
python s25_structure.py --work $W > $L/s25.log 2>&1
python s26_timescale.py --work $W --nboot 400 > $L/s26.log 2>&1
python s29_amplitude.py --work $W > $L/s29.log 2>&1
python s27_periods.py --work $W > $L/s27.log 2>&1
python s13_completeness.py --work $W > $L/s13.log 2>&1
python s14_alias.py --work $W > $L/s14.log 2>&1
wait
python s28_contact.py --work $W --out /home/user/ees_work/contact > $L/s28.log 2>&1
echo done > $L/queue3a.done
python s16_pixelcheck.py --work $W > $L/s16.log 2>&1
python s20_evidence.py --work $W > $L/s20.log 2>&1
echo done > $L/queue3.done
