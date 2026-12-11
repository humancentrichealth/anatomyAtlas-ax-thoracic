# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
from time import monotonic,sleep
from concurrent.futures import ThreadPoolExecutor
from struct import unpack_from
import subprocess,sys
import author as a
import construct as c
def cmd(*args):
    p=subprocess.run([sys.executable,"-B",*args],cwd=a.ROOT)
    if p.returncode:raise RuntimeError((args,p.returncode))
def ready(*paths):
    until=monotonic()+2700.
    while not all(f.is_file() for f in paths):
        if monotonic()>until:raise FileNotFoundError([path for path in paths if not path.is_file()])
        sleep(4)
def run():
    right="right-t6-t7-foramen-same-frame-lateral-window.json"
    ready(a.R/"adjudicated-local-cuts/export/sections"/right)
    if not (a.C/"semantic-readback.json").is_file():cmd("semantics.py")
    ready(a.R/"native-adjudicated-cut-replay.json",a.R/"right-transverse-refinement.json",
          a.R/"native-bilateral-foraminal-corridors.json",a.R/"primary/export"/a.LEAF,a.R/"primary/export"/a.FIELD,
          a.R/"exact-cuts/export/diagnostics"/"axial-t6-vertebral-foramen-and-demifacets.json")
    if unpack_from("<H",a.A["section_bytes"](a.R/"primary/export"/a.LEAF,16),8)[0]!=len(c.make_rig(None)):
        cmd("material_rig.py")
    with ThreadPoolExecutor(2) as pool:
        for job in [pool.submit(cmd,"release.py",arg) for arg in ("measurement","preview")]:job.result()
    ready(a.REGISTERED_OLD/"focused-disc-preview/review-receipt.json")
    cmd("release.py","pack","validate","handoff")
if __name__=="__main__":run()
