# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure zero-gap contact area from quantized native disc/endplate triangles."""
from math import sqrt
import author as a
import audit as audit
import construct as c

def cross(a,b,q):
    return (b[0]-a[0])*(q[1]-a[1])-(b[1]-a[1])*(q[0]-a[0])
def area(r):
    return abs(sum(p[0]*q[1]-p[1]*q[0] for p,q in zip(r,r[1:]+r[:1])))*.5
def shave(poly,cutter):
    winding=1 if cross(*cutter)>0 else -1
    for a,b in zip(cutter,cutter[1:]+cutter[:1]):
        if not poly:break
        out=[]
        for x,y in zip(poly,poly[1:]+poly[:1]):
            fx=winding*cross(a,b,x);fy=winding*cross(a,b,y)
            if fx>=-1e-16:out.append(x)
            if (fx>=-1e-16)!=(fy>=-1e-16):
                u=fx/(fx-fy)
                out.append((x[0]+u*(y[0]-x[0]),x[1]+u*(y[1]-x[1])))
        poly=out
    return area(poly)

def run():
    points,faces,parts=audit.faces_for(audit.W)
    records=[]
    for d in c.disc_calibration():
        i=d["level"]
        rkey=f"disc_{i}_cartilaginous_endplate_and_annulus"
        u,v=parts[rkey]
        for key,side,station in ((f"t{i}","cranial",d["yUpper"]),(f"t{i+1}","caudal",d["yLower"])):
            lo,hi=parts[key]
            face_nodes={points[j][1] for f in faces[u:v] for j in f}
            plane=min(face_nodes,key=lambda x:abs(x-station))
            cap=[list(audit.projector(points,f)) for f in faces[u:v] if all(points[j][1]==plane for j in f)]
            wall=[list(audit.projector(points,f)) for f in faces[lo:hi] if all(points[j][1]==plane for j in f)]
            overlap=sum(shave(poly,tri) for poly in wall for tri in cap if area(poly)>1e-14 and area(tri)>1e-14)
            assert overlap>3e-7,(key,side,plane,overlap)
            records.append(dict(globalDisc=i,plate=side,corticalLevel=key,actualPlaneYMetres=plane,
               sharedZeroGapContactAreaMm2=overlap*1e6,planarNativeCorticalTriangles=len(wall),planarNativeDiscTriangles=len(cap)))
    a.write(a.R/"endplate-contact-areas.json",a.license(witness=a.pin(audit.W),actualOpposedContacts=records,
                 minimumSharedAreaMm2=min(q["sharedZeroGapContactAreaMm2"] for q in records),
                 definition="Intersection of the actual native disc cap and neighboring bony endplate triangles on the exact identical quantized Y plane. Both surfaces have opposing outward orientation."))
    print([round(r["sharedZeroGapContactAreaMm2"],3) for r in records],flush=True)
if __name__=="__main__":run()
