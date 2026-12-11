# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from collections import Counter
from bisect import bisect_right
from math import sqrt
import argparse
import author as a
import audit as geom
import construct as c

def review(folder):
    p=folder/"witness/export/witness.10d"
    points,faces,ranges=geom.faces_for(p)
    lookup=list(ranges)
    ends=[high for low,high in ranges.values()]
    sup=a.read(folder/"witness/export/fast-triangle-crossings.json")
    assert sup["source"]["sha256"]==a.pin(p)["sha256"]
    disk={d["level"]:d for d in c.disc_calibration()}
    remaining=[];accepted=Counter(); max_quant=0.
    cap={f"capsule_{d['side']}":d for d in c.capsule_calibration()}
    def radius(t):
        return sqrt(sum(v*v for v in t))
    for hit in sup["nonAdjacentCrossings"]:
        i,j=hit["triangles"]
        u,v=[lookup[bisect_right(ends,k)] for k in (i,j)]
        A,B=hit["triangleVertices"]
        is_disk=lambda name:name.startswith("disc_")
        if is_disk(u) and is_disk(v) and u.split("_")[1]==v.split("_")[1] and "inner_boundary" in u and v.endswith("_nucleus"):
            sub=lambda p,q:tuple(x-y for x,y in zip(p,q))
            axis=geom.cross(sub(A[1],A[0]),sub(A[2],A[0]))
            rho=radius(axis)
            gap=max(abs(sum(x*y for x,y in zip(axis,sub(p,A[0]))))/rho for p in B) if rho else 0
            max_quant=max(max_quant,gap*1000)
            if gap<4e-6:
                accepted["opposedQuantizedCoreApposition"]+=1
                continue
        if u.startswith("t") and ((is_disk(v) and "cartilaginous" in v) or v in cap):
            level=int(u[1:])
            cal=disk[int(v.split("_")[1])] if v not in cap else {**cap[v],"level":6}
            if level in (cal["level"],cal["level"]+1):
                superior=level==cal["level"]
                y=cal["yUpper"] if superior else cal["yLower"]
                sign=1 if superior else -1
                shared=[q[1] for q in A+B if abs(q[1]-y)<5.2e-6]
                if len(shared)>=4:
                    plane=min(shared,key=lambda z:abs(z-y))
                    # After native quantization a genuine opposed finite-area contact occupies opposite half-spaces.
                    if min(sign*(p[1]-plane) for p in A)>=-2.5e-9 and max(sign*(p[1]-plane) for p in B)<=2.5e-9:
                        accepted["opposedEndplateContact"]+=1
                        continue
        remaining.append(dict(parts=[u,v],triangles=[i,j],pointCloudM=A+B))
    a.write(folder/"physical-crossing-classification.json",a.license(witness=a.pin(p),
            screen=a.pin(p.parent/"fast-triangle-crossings.json"),classifiedOpposedInterfaces=dict(accepted),maximumCoreAppositionSamplingUnevennessMm=max_quant,
            trueRemaining=remaining))
    print("remaining",len(remaining),"interfaces",dict(accepted),"maxQuantMm",max_quant)
    for k,n in Counter(tuple(x["parts"]) for x in remaining).most_common(22):print(n,k)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--stage",default=a.R.name);s=p.parse_args()
    review(a.ROOT/s.stage)
