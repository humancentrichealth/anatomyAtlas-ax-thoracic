# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Trace both interpedicular paths at every level through the exported cortical surfaces."""
from math import dist,ceil
import author as a
import construct as c
def inside(y,crossings):return sum(y<t for t in crossings)%2==1
def pair(level):
    w=a.R/"witness/export"
    return [a.BoneTrace(w/f"t{k}.10d") for k in (level,level+1)]
def disc_occupies(p,disc):
    x,y,z=p
    return (disc["yLower"]<=y<=disc["yUpper"] and
            ((x-disc["x"])/disc["rX"])**2+((z-disc["z"])/disc["rZ"])**2<1.09)
def run_side(level,side,bones,disc):
    s=1 if side=="left" else -1
    p,q=a.STATIONS[level-1:level+1]
    cx=(p[0]+q[0])*.5
    cy=(p[1]+q[1])*.5
    cz=(p[2]+q[2])*.5
    wall=s*max(s*point[0] for b in bones for point in a.triangles(b.path)[0])
    xs=[cx+s*k*.001 for k in range(0,int(abs(wall-cx)*1000)+1)]+[wall+s*.0011]
    dy=.00065
    cache={}
    def state(i,j,k):
        key=(i,j,k)
        if key in cache:return cache[key]
        x=xs[i]; y=cy+j*dy;z=cz+k*dy
        hits=[m.ray(x,z) for m in bones]
        if any(inside(y,u) for u in hits) or disc_occupies((x,y,z),disc):
            cache[key]=None
            return None
        lower=max((t for q in hits for t in q if t<=y),default=None)
        upper=min((t for q in hits for t in q if t>=y),default=None)
        above=.012 if upper is None else upper-y
        below=.012 if lower is None else y-lower
        if min(above,below)<.00011:
            cache[key]=None
            return None
        data=dict(xyzM=[x,y,z],superiorFaceClearanceMm=above*1000 if upper is not None else None,
                  inferiorFaceClearanceMm=below*1000 if lower is not None else None)
        cache[key]=data
        return data
    best={(j,k):(abs(j)+abs(k),[state(0,j,k)]) for j in range(-5,6) for k in range(-4,5) if state(0,j,k)}
    for i in range(1,len(xs)):
        nxt={}
        for j in range(-8,9):
            for k in range(-8,7):
                here=state(i,j,k)
                if here is None:continue
                above,bottom=here["superiorFaceClearanceMm"],here["inferiorFaceClearanceMm"]
                clear=min(above if above is not None else 8,bottom if bottom is not None else 8,4)
                clamp=.07*abs(j)+.13*abs(k)+.5/(.4+clear)
                for u in range(j-1,j+2):
                    for v in range(k-1,k+2):
                        if (u,v) not in best:continue
                        score,previous=best[u,v]
                        ys,zs=previous[-1]["xyzM"][1:]
                        xx=(previous[-1]["xyzM"][0]+here["xyzM"][0])*.5
                        midpoint=(xx,(ys+here["xyzM"][1])*.5,(zs+here["xyzM"][2])*.5)
                        if disc_occupies(midpoint,disc) or any(inside(midpoint[1],b.ray(midpoint[0],midpoint[2])) for b in bones):continue
                        merit=score+clamp+.3*(abs(j-u)+abs(k-v))
                        if (j,k) not in nxt or merit<nxt[j,k][0]:nxt[j,k]=(merit,previous+[here])
        if not nxt:
            return dict(level=level,side=side,physicalRoute=False,blockedSlice=i,blockedXM=xs[i])
        best=nxt
    route=min(best.values(),key=lambda result:result[0])[1]
    plausible=[x for x in route if .006<=abs(x["xyzM"][0]-cx)<=.017 and
         x["superiorFaceClearanceMm"] is not None and x["inferiorFaceClearanceMm"] is not None]
    if plausible:
        throat=min(plausible,key=lambda x:x["superiorFaceClearanceMm"]+x["inferiorFaceClearanceMm"])
        throat["osseoSuperiorInferiorOpeningMm"]=sum(throat[k] for k in ("superiorFaceClearanceMm","inferiorFaceClearanceMm"))
    else:throat=None
    coordinates=[x["xyzM"] for x in route]
    return dict(level=level,side=side,physicalRoute=True,pairedPedicleThroat=throat,
           anchorM=coordinates[0],lateralEndpointM=coordinates[-1],cortexLateralLimitM=wall,lengthMm=sum(dist(u,v)*1000 for u,v in zip(coordinates,coordinates[1:])),
           nativeCorticalSources=[a.pin(b.path) for b in bones],path=route)
def main():
    rows=[]
    for d in c.disc_calibration():
        level=d["level"];bones=pair(level)
        for side in ("left","right"):
            row=run_side(level,side,bones,d)
            print(level,side,row["physicalRoute"],row.get("pairedPedicleThroat"),flush=True)
            rows.append(row)
    a.write(a.R/"native-bilateral-foraminal-corridors.json",a.license(
        occupiedPrimaryWitness=a.pin(a.R/"witness/export/witness.10d"),
        method="Common calibrated chart. Native Y ray parity and interpolation through actual adjacent cortical meshes. Crossing starts in the central vertebral canal and advances laterally beyond the physical bounding bone. Disc footprint excluded.",
        rows=rows))
if __name__=="__main__":main()
