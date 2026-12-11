# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from time import monotonic,sleep
from struct import unpack_from
import author as a
import construct as c
source=a.R/"primary/export"/a.LEAF
deadline=monotonic()+2400
while not source.is_file():
    if monotonic()>deadline:raise FileNotFoundError(source)
    sleep(4)
data=a.A["section_bytes"](source,16)
if unpack_from("<H",data,8)[0]==len(c.make_rig(None)):
    print("Primary already includes all native disc stratum identities.")
else:
    rows=a.HEADER.copy()
    c.make_rig(rows)
    rows[-1]=rows[-1].replace("source:sealed.asset",'source:"original-primary"')
    print(a.A["run_native_source"](a.R/"material-rig",a.A["file_bank"](rows,{a.LEAF:"rigged.container_10d"}),
                                     [("original-primary","10d",source)]),flush=True)
