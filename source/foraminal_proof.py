# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Read the real T6–T7 aperture in a transverse plane and measure each native wall's contribution."""
from collections import deque,Counter
from itertools import product
from math import dist
import author as a
import construct as c
import audit
from scan_foramen import spans_at_y
from apposition import shave,area

NAMES=("t6","t7","disc_6_cartilaginous_endplate_and_annulus")
def slices(leaf,plane,side):
    pts,fs,rr=audit.faces_for(leaf)
    names=(*NAMES,"capsule_"+side)
    return {k:a.A["cut_contours"]([tuple(pts[i] for i in f) for f in fs[rr[k][0]:rr[k][1]]],plane) for k in names}
def flood(loops,plane,step=.00012,keep_region=False):
    y0=-.01208;z0=-.00106
    count=round(.011/step)
    cell={}
    for i in range(-count,count+1):
        line=y0+i*step
        hits={k:sorted(z for row in loops[k]["loops"] for z in spans_at_y(row["sectionCoordinates"],line)) for k in loops}
        for j in range(-count,count+1):
            z=z0+j*step
            cell[i,j]=tuple(k for k,h in hits.items() if sum(x>z for x in h)%2)
    seeds=sorted((k for k,v in cell.items() if not v),key=lambda k:k[0]**2+k[1]**2)
    if not seeds or max(abs(t)*step for t in seeds[0])>.0013:return dict(closed=False,reason="No positive route-adjacent sample")
    seed=seeds[0]
    queue=deque([seed]); seen={seed}
    wall=Counter()
    while queue:
        i,j=queue.popleft()
        if max(abs(i),abs(j))>=count:return dict(closed=False,reason="Inside route reaches planar exterior without crossing actual tissue",positiveNodesBeforeExterior=len(seen))
        for q in ((i+1,j),(i-1,j),(i,j+1),(i,j-1)):
            if q in seen:continue
            if cell[q]:
                wall.update(cell[q])
            else:
                seen.add(q);queue.append(q)
    y=y0+seed[0]*step;z=z0+seed[1]*step
    x=-(plane[1]*y+plane[2]*z+plane[3])/plane[0]
    return dict(region=seen if keep_region else None,originYZMetres=[y0,z0],samplingPitchM=step,closed=True,positiveNodes=len(seen),estimatedAreaMm2=len(seen)*step**2*1e6/abs(plane[0]),seedM=[x,y,z],
                sourceBoundaryAdjacentSegments={k:{"gridSegments":n,"projectedApproximateBorderLengthMm":n*step*1000} for k,n in wall.items()})

def capsule_attachment(leaf):
    pts,faces,rr=audit.faces_for(leaf)
    out=[]
    for p in c.capsule_calibration():
        side=p["side"]; xmin,zmin=p["centreXZMetres"]
        u,v=rr["capsule_"+side]
        for level,y in (("t6",p["yUpper"]),("t7",p["yLower"])):
            lo,hi=rr[level]
            planes={pts[j][1] for tri in faces[u:v] for j in tri}
            native_y=min(planes,key=lambda q:abs(q-y))
            cap=[list(audit.projector(pts,f)) for f in faces[u:v] if all(pts[j][1]==native_y for j in f)]
            wall=[list(audit.projector(pts,f)) for f in faces[lo:hi] if all(pts[j][1]==native_y for j in f)]
            overlap=sum(shave(p,q) for p in wall for q in cap if area(p)>1e-14 and area(q)>1e-14)
            out.append(dict(side=side,corticalInsertion=level,insertionCentreM=[xmin,native_y,zmin],
                 contactAreaMm2=overlap*1e6,exactSameQuantizedY=True,corticalTriangles=len(wall),capsuleTriangles=len(cap)))
    return out

def run():
    data={}
    for side,p in c.foramen_planes().items():
        loops=slices(audit.W,p,side)
        sample=flood(loops,p)
        data[side]=dict(plane=p,nativeContourProjection=loops,result=sample)
        print(side,sample,flush=True)
    pads=capsule_attachment(audit.W)
    print("attach",pads,flush=True)
    a.write(a.R/"bilateral-foraminal-capsular-contact.json",a.license(nativeSource=a.pin(audit.W),opposingFacetInsertions=pads,sides=data))
if __name__=="__main__":run()
