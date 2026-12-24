#!/bin/bash
# Full reproduction from an empty work directory. Every step skips finished pieces, so the script can be restarted at any time.
# usage: EES_WORK=/path/with/30GB ./run_all.sh        
# needs input_package/data/positions.csv, plan.csv and compare_only.csv, which are not published (see input_package/README.md)
# (needs https access to nasa-irsa-euclid-dr1.s3.amazonaws.com for steps 01 and 03)
set -e
cd "$(dirname "$0")/code"; W=${EES_WORK:?set EES_WORK}; R=../results; ALL=PILOT,PRIMARY,EXTENSION,CASE
mkdir -p $W ../logs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python s01_headers.py --work $W
python s02_coverage.py --work $W --out $R/coverage_geom.csv
python s03_strips.py --work $W --cov $R/coverage_geom.csv --roles $ALL
python s04_sources.py --work $W --cov $R/coverage_geom.csv --roles $ALL
python s05_psf.py --work $W --out $R
python s06_register.py --work $W --out $R
python s07_zeropoints.py --work $W --out $R
python s10_fieldstars.py --work $W
python s08_controls.py --work $W --set dev --limit 60 --mags 24.5,25.5,26.3 --tag dev1
python s08_controls.py --work $W --set hold --mags 24.8,25.6,26.2 --tag hold --salt 101
python s09_targets.py --work $W --roles $ALL
python s11_case.py --work $W --target P1-417 --ref 66305 --late 66308 --out $R/p1417
python s08_controls.py --work $W --set all --matched --tag matched --salt 202 --mags ""
python s12_tests.py --work $W --out $R
python s15_robust.py --work $W
python s17_physical.py --work $W
python s13_completeness.py --work $W
python s14_alias.py --work $W
python s16_pixelcheck.py --work $W
python s18_compare.py --work $W
python s19_drivers.py --work $W
python s24_case_supplement.py --work $W
python s25_structure.py --work $W
python s26_timescale.py --work $W --nboot 400
python s27_periods.py --work $W
python s29_amplitude.py --work $W
python s32_recentre.py --work $W
python s33_recentre_summary.py --work $W
python s35_case_poserror.py --work $W
python s36_case_peak.py --work $W --inflate 1.54 2.0
python s30_tables.py --work $W
python s23_null_tables.py --work $W
python s22_figures.py --work $W
python s21_case_figures.py --work $W
python s34_examples.py --work $W
python s20_evidence.py --work $W
python s31_checkpoint.py --work $W
