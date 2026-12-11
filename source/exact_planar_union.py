# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Source-exact planar union of thoracic cortical/disc/capsular sections."""
from collections import Counter,defaultdict
from itertools import product
from math import dist,hypot,sqrt
import author as a
import audit
import construct as c
from foraminal_proof import slices
from scan_foramen import spans_at_y
 
def minus(a,b):return a[0]-b[0],a[1]-b[1]
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def step(a,d,t):return a[0]+d[0]*t,a[1]+d[1]*t
def options(a0,b0,a1,b1):
    u,v=minus(b0,a0),minus(b1,a1)
    disp=minus(a1,a0);x=cross(u,v)
    if abs(x)>1e-17:
        r=cross(disp,v)/x
        s=cross(disp,u)/x
        if -1e-8<=r<=1+1e-8 and -1e-8<=s<=1+1e-8:return [max(0.,min(r,1.))]
    elif abs(cross(disp,u))<5e-14:
        result=[]
        den=dot(u,u)
        for h in (a1,b1):
            s=dot(minus(h,a0),u)/den
            if 0<s<1:result.append(s)
        return result
    return []

def contains(loops,q):return sum(q[1]<v for p in loops for v in spans_at_y(p,q[0]))%2==1
def border(solid_geometry):
    polys={key:[t["sectionCoordinates"] for t in d["loops"]] for key,d in solid_geometry.items()}
    e=[]
    for name,rings in polys.items():
        for p in rings:
            for u,v in zip(p,p[1:]+p[:1]):
                if dist(u,v)>1e-9:
                    e.append((name,u,v,[(min(x,y),max(x,y)) for x,y in zip(u,v)]))
    outgoing=defaultdict(set); incoming=defaultdict(set); owner=defaultdict(set)
    key=lambda p:tuple(round(v,8) for v in p)
    def inside(p):return any(contains(loops,p) for loops in polys.values())
    for k,p,q,bbox in e:
        t=[0.,1.]
        for j,u,v,extent in e:
            if j==k or any(a>d+1e-9 or c>b+1e-9 for (a,b),(c,d) in zip(bbox,extent)):continue
            t.extend(options(p,q,u,v))
        order=sorted(set(round(t,11) for t in t))
        vector=minus(q,p); norm=hypot(*vector)
        epsilon=1.1e-8
        normal=(-epsilon*vector[1]/norm,epsilon*vector[0]/norm)
        for x,y in zip(order,order[1:]):
            u,v=key(step(p,vector,x)),key(step(p,vector,y))
            if u==v:continue
            m=step(p,vector,(x+y)*.5)
            l=inside(step(m,normal,1));r=inside(step(m,normal,-1))
            if l==r:continue
            if not l:u,v=v,u
            outgoing[u].add(v)
            incoming[v].add(u)
            owner[u,v].add(k)
    loops=[]
    rem=set(outgoing)
    while rem:
        node=rem.pop()
        component={node}
        queue=[node]
        for i in queue:
            for p in outgoing[i]|incoming[i]:
                if p not in component:
                    component.add(p)
                    queue.append(p)
        rem-=component
        if any(len(outgoing[q])!=1 or len(incoming[q])!=1 for q in component):continue
        ring=[node]
        nxt=next(iter(outgoing[node]))
        while nxt!=node:
            ring.append(nxt);nxt=next(iter(outgoing[nxt]))
        area=sum(cross(x,y) for x,y in zip(ring,ring[1:]+ring[:1]))*.5
        details=Counter()
        for e1,e2 in zip(ring,ring[1:]+ring[:1]):
            for k in owner[e1,e2]:details[k]+=dist(e1,e2)*1000
        loops.append(dict(physicalLoopYZMetres=ring,signedProjectedAreaMm2=area*1e6,contributingBorderLengthsMm=dict(details)))
    return loops

def test(plane,side):
    loops=border(slices(audit.W,plane,side))
    hits=[q for q in loops if q["signedProjectedAreaMm2"]<0 and contains([q["physicalLoopYZMetres"]],(-.01208,-.00106))]
    for h in hits:h.update(physicalTransverseAreaMm2=-h["signedProjectedAreaMm2"]/abs(plane[0]))
    return hits
 
def run():
    data={}
    requested=c.foramen_planes()
    for side,p in requested.items():
        trials=[p]
        for d,nz in product((.0001,.0002,-.0001,-.0002,.0003,-.0003,.00043,-.00043,.00057,-.00057),(.2148617827,.232,.194,.175,.25)):
            n=sqrt(1-nz*nz)*(1 if side=="left" else -1)
            trials.append([n,0,nz,p[3]+d])
        verified=[]
        for plane in trials:
            closed=test(plane,side)
            if closed:
                print(side,plane,closed[0]["physicalTransverseAreaMm2"],closed[0]["contributingBorderLengthsMm"],flush=True)
                verified.append(dict(planeABCD=plane,closures=closed))
                if len(verified)>=4:break
        data[side]=verified
    a.write(a.R/"exact-foraminal-union-contours.json",a.license(nativeWitness=a.pin(audit.W),geometricClosures=data,
       method="Exact per-part projected source polygons, point-parity union, edge intersections and opposed-material segment orientation; source loop traces in native metres."))
if __name__=="__main__":run()
