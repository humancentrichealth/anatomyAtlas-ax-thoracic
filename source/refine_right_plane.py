# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from math import sqrt
from itertools import product
import author as a
import construct as c
from audit import W
from foraminal_proof import slices,flood
start=c.foramen_planes()["right"]
candidates=[]
for shift,nz in product((.00022,.00034,.00010,.00045,-.00016,-.00029,.00061,-.00043),(.2148617827,.193,.232)):
    m=sqrt(1-nz*nz)
    p=[-m,0,nz,start[3]+shift]
    gate=flood(slices(W,p,"right"),p,.00010)
    if not gate["closed"]:continue
    strong=flood(slices(W,p,"right"),p,.00007)
    if strong["closed"]:
        print("right candidate",p,strong["estimatedAreaMm2"],flush=True)
        candidates.append(dict(plane=p,criterion=strong))
        if len(candidates)>=4:break
a.write(a.R/"right-transverse-refinement.json",a.license(nativeWitness=a.pin(W),sourcePriorPlane=start,qualifiedCandidatePlanes=candidates))
