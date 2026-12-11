# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Test actual T6–T7 transverse openings without creating artificial perimeter tissue."""
from collections import deque
from itertools import product
from math import sqrt
import author as a
import audit
import construct as c

def spans_at_y(polygon,y):
    hits=[]
    for (a,b),(s,t) in zip(polygon,polygon[1:]+polygon[:1]):
        if (a>y)!=(s>y):
            hits.append(b+(t-b)*(y-a)/(s-a))
    return hits

def scan():
    pts,faces,bounds=audit.faces_for(audit.W)
    face_names=["t6","t7","disc_6_cartilaginous_endplate_and_annulus"]
    parts=[]
    for k in face_names:
        lo,hi=bounds[k]
        parts.append([tuple(pts[i] for i in f) for f in faces[lo:hi]])
    route_y=sum(a.STATIONS[k][1] for k in (5,6))*.5
    route_z=sum(a.STATIONS[k][2] for k in (5,6))*.5
    base_x=sum(a.STATIONS[k][0] for k in (5,6))*.5
    outcomes=[]
    for label,side in (("left",1),("right",-1)):
        first=[]
        for x_mm,ty,tz in product((7.,8.,9.,10.,11.,12.,13.,14.,15.),(0.,.12,-.12,.24,-.24),(0.,.13,-.13)):
            x=base_x+side*x_mm*.001
            n=(side,ty,tz)
            m=sqrt(sum(v*v for v in n))
            p=[v/m for v in n]
            origin=(x,route_y,route_z)
            p.append(-sum(v*k for v,k in zip(p,origin)))
            slices=[a.A["cut_contours"](part,p) for part in parts]
            if any(o["openVertices"] for o in slices):continue
            def test(step):
                positions=[(route_y+step*j,route_z+step*k) for j,k in product(range(-round(.010/step),round(.010/step)+1),repeat=2)]
                length=round(sqrt(len(positions)))
                grid=set()
                for j in range(length):
                    y=positions[j*length][0]
                    per_part=[sorted(z for loop in item["loops"] for z in spans_at_y(loop["sectionCoordinates"],y)) for item in slices]
                    for k in range(length):
                        z=positions[j*length+k][1]
                        if not any(sum(z<t for t in hits)%2 for hits in per_part):grid.add((j,k))
                seeds=sorted(grid,key=lambda jk:sum(abs(t-length//2) for t in jk))
                if not seeds:return None
                for seed in seeds[:3]:
                    if max(abs(v-length//2) for v in seed)*step>.0011:return None
                    todo=deque([seed]);seen={seed};escaped=False
                    while todo:
                        j,k=todo.popleft()
                        if min(j,k)==0 or max(j,k)==length-1:
                            escaped=True
                            break
                        for u,v in ((j+1,k),(j-1,k),(j,k+1),(j,k-1)):
                            if (u,v) in grid and (u,v) not in seen:seen.add((u,v));todo.append((u,v))
                    if not escaped:
                        area=len(seen)*step*step*1e6
                        y,z=positions[seed[0]*length+seed[1]]
                        x=-(p[1]*y+p[2]*z+p[3])/p[0]
                        return dict(estimatedEnclosedAreaMm2=area,sampledPointCount=len(seen),seedM=[x,y,z])
                return None
            r=test(.00046)
            if r and r["estimatedEnclosedAreaMm2"]>.7:
                rr=test(.00011)
                if rr:
                    first.append(dict(plane=p,routePointM=list(origin),draft=r,fine=rr))
        print(label,len(first),sorted(first,key=lambda r:r["fine"]["estimatedEnclosedAreaMm2"],reverse=True)[:3],flush=True)
        outcomes.append(dict(side=label,candidates=first))
    a.write(a.R/"foramen-real-section-search.json",a.license(witness=a.pin(audit.W),sourceComponents=face_names,rows=outcomes,
           testedNormalsPerSide=135,method="Native signed transverse axis directions across exact adjacent cortical and disc surfaces, planar union of independently closed physical regions, positive flood from measured interpedicular seed. Coarse closed proposals rechecked at 0.11 mm grid."))
if __name__=="__main__":scan()
