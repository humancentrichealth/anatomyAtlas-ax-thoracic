# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import author as a
import construct as c
d=c.disc_calibration()[c.FOCUS-1]
ox,oy,oz=d["centreM"]
window=[[ox-.011,d["yLower"]-.001,oz-.010],[ox+.011,d["yUpper"]+.001,oz+.010]]
rows=a.HEADER+[a.loft("local_intact_nucleus",c.rings(d,True),True)]
c.sample(rows,"local","local_intact_nucleus",a.IRI+"#registered-intact-nucleus-only",a.FILL,a.NEUTRAL,48,.00125,window)
print(a.A["run_native_source"](a.role_stage("intact-local"),a.A["file_bank"](rows,{"intact-local.10d":"local.asset","intact-local.sdfb":"local.field"})))
