"""Run S5 extraction on each subset observation as soon as its download finishes."""
import os
import subprocess
import sys
import time

from common import WORK, load, log

HERE = os.path.dirname(os.path.abspath(__file__))
keep = set(sys.argv[1:])          # observations whose images are kept (for injection tests)
for oid in load("subset.json")["order_by_time"]:
    d = os.path.join(WORK, "stk", oid)
    while not os.path.exists(os.path.join(d, "downloaded")):
        time.sleep(20)
    if os.path.exists(os.path.join(d, "extracted")) and not os.path.exists(os.path.join(d, "STK.fits")):
        continue
    if os.path.exists(os.path.join(d, "extracted")) and oid in keep:
        continue
    log("extract", oid)
    args = [sys.executable, os.path.join(HERE, "04_extract.py"), oid] + (["--keep-images"] if oid in keep else [])
    r = subprocess.run(args)
    log("extract", oid, "exit", r.returncode)
log("driver done")
