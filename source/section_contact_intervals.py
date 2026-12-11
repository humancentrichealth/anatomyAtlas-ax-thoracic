# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from itertools import product
import author as a
import construct as c
from foraminal_proof import slices,capsule_attachment
from audit import W
 
def spans(p,y):
    return [sorted([u[1],v[1]]) for loop in p["loops"] for u,v in zip(loop["sectionCoordinates"],loop["sectionCoordinates"][1:]+loop["sectionCoordinates"][:1])
            if abs(u[0]-y)<1e-8 and abs(v[0]-y)<1e-8]
def intervals(side,p):
    q=slices(W,p,side)
    d=c.disc_calibration()[5]
    a06=capsule_attachment(W)
    report={}
    for bone,source,y in (("t6","disc_6_cartilaginous_endplate_and_annulus",d["yUpper"]),("t7","disc_6_cartilaginous_endplate_and_annulus",d["yLower"]),
             *((bone,"capsule_"+side,next(k["insertionCentreM"][1] for k in a06 if k["side"]==side and k["corticalInsertion"]==bone)) for bone in ("t6","t7"))):
        datum=round(y*1e8)*1e-8
        # The disc calibration Y is measured on the output by selecting its native plateau.
        if source.startswith("disc"):
            datum=min([v[0] for f in q[source]["loops"] for v in f["sectionCoordinates"]],key=lambda h:abs(h-y))
        lo,hi=spans(q[bone],datum),spans(q[source],datum)
        intersections=[(max(i[0],k[0]),min(i[1],k[1])) for i,k in product(lo,hi)]
        positive=[p for p in intersections if p[1]>p[0]+1e-8]
        report[bone+"_"+source]=dict(Ym=datum,overlapIntervalsZm=positive,overlapLengthMm=sum(p[1]-p[0] for p in positive)*1000)
    return report
if __name__=="__main__":
    for side,p in c.foramen_planes().items():
        print(side,intervals(side,p),flush=True)
    p=[.9845684333757608,0,.175,-.00904442415408887]
    print("left updated",intervals("left",p),flush=True)
