# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Read actual indexed bone/disc geometry, tissue interfaces and endplate contacts."""
from collections import Counter,defaultdict
from pathlib import Path
from itertools import accumulate
from math import dist
import argparse,json
import author as a
import construct as c
W=a.R/"witness/export/witness.10d"
def faces_for(p):
    data=a.read(p.parents[1]/"native-face-index.json")["components"]
    levels=sorted((k for k in data if k.startswith("t")),key=lambda k:int(k[1:]))
    names=levels+sorted((k for k in data if k.startswith("disc")),key=lambda k:(int(k.split("_")[1]),0 if "cartilaginous" in k else 1 if "inner_boundary" in k else 2))
    names.extend(k for k in ("capsule_left","capsule_right") if k in data)
    counts=[data[k]["faceCount"] for k in names]
    ends=list(accumulate(counts))
    pts,f=a.triangles(p)
    assert ends[-1]==len(f),(ends[-1],len(f),names)
    return pts,f,dict(zip(names,zip([0]+ends[:-1],ends)))

def projector(p,tri,xy=(0,2)):
    q=[p[i] for i in tri]
    return tuple((x[xy[0]],x[xy[1]]) for x in q)

def contains(poly,q,eps=1e-14):
    v=[]
    for p,n in zip(poly,poly[1:]+poly[:1]):
        v.append((n[0]-p[0])*(q[1]-p[1])-(n[1]-p[1])*(q[0]-p[0]))
    return min(v)>=-eps or max(v)<=eps

def profile_triangles(points,faces,station,tol=.0000049):
    return [tri for tri in faces if all(abs(points[i][1]-station)<=tol for i in tri)]
def cross(x,y):
    return x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]
def signed_volume(t):
    x,y,z=t
    return sum(u*v for u,v in zip(x,cross(y,z)))/6
def evidence(p):
    pts,faces,ranges=faces_for(p)
    roles={}
    for key,(low,high) in ranges.items():
        tris=[[pts[i] for i in f] for f in faces[low:high]]
        edges=Counter()
        for tri in tris:
            edges.update(zip(tri,tri[1:]+tri[:1]))
        vol=sum(signed_volume(t) for t in tris)*1e9
        roles[key]=dict(range=[low,high],faces=high-low,zeroArea=sum(len(set(t))!=3 for t in tris),
             windingDefects=sum(n!=1 or edges.get((v,u))!=1 for (u,v),n in edges.items()),signedVolumeMm3=vol)
    disks=[]
    for d in c.disc_calibration():
        i=d["level"]; px,pz=d["x"],d["z"]
        n0,n1=f"disc_{i}_annulus_inner_boundary",f"disc_{i}_nucleus"
        outer_name=f"disc_{i}_cartilaginous_endplate_and_annulus"
        count=roles[outer_name]["faces"]
        olo,ohi=ranges[outer_name]
        clearance=[]
        for bone,station in ((f"t{i}",d["yUpper"]),(f"t{i+1}",d["yLower"])):
            lo,hi=ranges[bone]
            ctrl=profile_triangles(pts,faces[lo:hi],station)
            cover=[projector(pts,t) for t in ctrl]
            samples=[(px,pz),(px+.0004,pz),(px-.0004,pz),(px,pz+.0004),(px,pz-.0004)]
            exact=sum(any(contains(t,q) for t in cover) for q in samples)
            targets=profile_triangles(pts,faces[olo:ohi],station)
            plate=[projector(pts,t) for t in targets]
            disc_count=sum(any(contains(t,q) for t in plate) for q in samples)
            closest=min((abs(pts[i][1]-station) for f in faces[lo:hi] for i in f if abs(pts[i][0]-px)<.0018 and abs(pts[i][2]-pz)<.0018),default=None)
            clearance.append(dict(bone=bone,planeYMetres=station,flatCorticalTriangleCount=len(ctrl),flatDiscTriangleCount=len(targets),
               commonContactSamples=min(exact,disc_count),requiredSamples=len(samples),nearestCorticalVertexMm=None if closest is None else closest*1000))
        raw=[{pts[k] for t in faces[ranges[n][0]:ranges[n][1]] for k in t} for n in (n0,n1)]
        shared=len(raw[0]&raw[1])
        perfect=raw[0]==raw[1]
        disks.append(dict(level=i,calibration=d,outsideDiscFaces=count,nucleusFaces=roles[n1]["faces"],
                 minimumExactInterfaceVertices=shared,sameQuantizedBoundaryVertexSet=perfect,
                 annulusInnerAndNucleusVolumeClosureErrorMm3=roles[n0]["signedVolumeMm3"]+roles[n1]["signedVolumeMm3"],
                 endplateInterfaces=clearance))
    out=a.license(nativeSource=a.pin(p),faces=len(faces),physicalRoles=roles,discs=disks)
    a.write(a.R/"native-disc-and-endplate-audit.json",out)
    print("faces",len(faces), "part winding defects",sum(v["windingDefects"] for v in roles.values()))
    for o in disks:print(o["level"],o["sameQuantizedBoundaryVertexSet"],o["annulusInnerAndNucleusVolumeClosureErrorMm3"],[(q["commonContactSamples"],q["flatCorticalTriangleCount"],q["nearestCorticalVertexMm"]) for q in o["endplateInterfaces"]])
    return out
if __name__=="__main__":evidence(W)
