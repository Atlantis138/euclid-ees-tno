#!/bin/bash
# controls queue: waits for the development run, then measures the field stars
. /home/user/ees_work/venv/bin/activate
cd "$(dirname "$0")"
while pgrep -f "s08_controls.py.*dev1" > /dev/null; do sleep 2; done
python s10_fieldstars.py --work /home/user/ees_work > ../logs/s10.log 2>&1
