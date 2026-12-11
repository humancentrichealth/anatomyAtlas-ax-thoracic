# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import author as a
import construct as c
from concurrent.futures import ThreadPoolExecutor
d=c.disc_calibration()[5]
nuc=c.rings(d,True);disc=c.rings(d,False)
rows=a.HEADER.copy(); records=[]
for key,rings,rev,role in (("disc_outer",disc,False,"disc"),("intact_nucleus",nuc,False,"nucleus")):
    rows.append(a.loft(key,rings,True,rev))
    out=key+"_section"
    close="true" if key=="intact_nucleus" else "false"
    rows.append(a.invoke(out,"manifold.bisect_plane",f'{{mesh:{key},plane_origin:[{d["x"]+.00011},0,0],plane_normal:[1,0,0],clear_outer:true,clear_inner:false,fill_cap:{close}}}'))
    records.append((out,role))
rows.append(a.assemble("section_chart",records))
folder=a.A["run_native_source"](a.REGISTERED_OLD/"focused-disc-clean",a.A["file_bank"](rows,{"sagittal-t6-t7-disc-demonstration.10d":"section_chart.container_10d"}))
a.N(a.ROOT,["preview","--asset",folder/"sagittal-t6-t7-disc-demonstration.10d","--out",a.REGISTERED_OLD/"focused-disc-preview-clean"],
    a.REGISTERED_OLD/"focused-disc-preview-clean.log",timeout=450,gpu=True)
