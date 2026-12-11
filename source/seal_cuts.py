# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from time import monotonic,sleep
import author as a
import construct as c
import json,sys
scope=sys.argv[1] if len(sys.argv)>1 else "qualified-local"
cases=c.properties() if scope.endswith("local") else {k:("diag",v) for k,v in c.EXACT.items()}
roles=sorted({value[0] for value in cases.values()})
instances=[(k,"10d",a.role_stage(k)/"export"/(k+".10d")) for k in roles]
deadline=monotonic()+1800
while not all(p.is_file() for _,_,p in instances):
    if monotonic()>deadline:raise RuntimeError("Native section sources still absent")
    sleep(3)
rows=a.HEADER.copy(); keep={}
for i,(name,(role,plane)) in enumerate(cases.items()):
    var=f"cut_{i}"
    a.A["cut"](rows,var,json.dumps(role),plane)
    keep[("sections/" if scope.endswith("local") else "diagnostics/")+name+".json"]=var+".descriptor"
print(a.A["run_native_source"](a.R/(scope+"-cuts"),a.A["file_bank"](rows,keep),instances),flush=True)
