# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
from time import monotonic,sleep
from concurrent.futures import ThreadPoolExecutor
from struct import unpack_from
import author as a
import construct as c
import subprocess,sys
def cmd(*parts):
    result=subprocess.run([sys.executable,"-B",*parts],cwd=a.ROOT)
    if result.returncode:raise RuntimeError((parts,result.returncode))
def await_ready(files):
    until=monotonic()+2700
    while not all(p.is_file() for p in files):
        if monotonic()>until:raise FileNotFoundError([p for p in files if not p.is_file()])
        sleep(4)
def run():
    with ThreadPoolExecutor(3) as pool:
        exact=pool.submit(cmd,"seal_cuts.py","exact")
        local=next(iter(c.properties()))
        await_ready([a.R/"local-cuts/export/sections"/(local+".json"),a.role_stage("intact-local")/"export/intact-local.10d"])
        shape=pool.submit(cmd,"semantics.py")
        qualified=pool.submit(cmd,"cut_replay.py")
        for task in (qualified,shape,exact):task.result()
    await_ready([a.R/"primary/export"/a.LEAF,a.R/"primary/export"/a.FIELD,a.R/"native-bilateral-foraminal-corridors.json"])
    base=a.R/"primary/export"/a.LEAF
    if unpack_from("<H",a.A["section_bytes"](base,16),8)[0]!=len(c.make_rig(None)):
        cmd("material_rig.py")
    with ThreadPoolExecutor(2) as p:
        jobs=[p.submit(cmd,"release.py",step) for step in ("measurement","preview")]
        for result in jobs:result.result()
    await_ready([a.REGISTERED_OLD/"focused-disc-preview/review-receipt.json"])
    cmd("release.py","pack","validate","handoff")
if __name__=="__main__":run()
