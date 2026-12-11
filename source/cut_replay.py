# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay the native cut triangulator and qualify cut triangles against physical source geometry."""
from pathlib import Path
from math import dist
from functools import lru_cache
from itertools import product
from struct import unpack_from,unpack,pack
import ast,collections,itertools,json,math,struct,sys
import author as a
import audit
import construct as c
from scan_foramen import spans_at_y
CORNERS=((0,0,0),(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1),(0,1,1),(1,1,1))
TETS=((0,1,3,7),(0,3,2,7),(0,2,6,7),(0,6,4,7),(0,4,5,7),(0,5,1,7))
ROOT=a.ROOT
DENTAL=a.PROD/"anatomy-wave71/dental-arches-pulp-r3/audit.py"
RENDERER=a.PROD/"anatomy-wave73/sense-bilateral-visual-chiasm-r3/supervisor/independent-native-cap-replay.py"
def bind(path,name):
    f=next(x for x in ast.parse(path.read_text(encoding="utf-8-sig")).body if isinstance(x,ast.FunctionDef) and x.name==name)
    src=ast.unparse(f)
    if name=="aperture_report":
        src=src.replace("neg_count = 0","neg_count = 0\n    negative_triangles = []")
        src=src.replace("neg_count += len(triangulate(poly, False))",
                        "negative_triangles.extend(triangulate(poly,False))\n                    neg_count = len(negative_triangles)")
        src=src.replace("out.append(dict(triangles=len(tris)", "out.append(dict(nativeTriangles=tris,triangles=len(tris)")
        src=src.replace("return dict(plane=plane, tissueTriangles=neg_count", "return dict(negativeTriangles=negative_triangles, plane=plane, tissueTriangles=neg_count")
    exec(src,globals())
for f in ("dot","cross","sub","interp","f32","aperture_report"):bind(DENTAL,f)
bind(RENDERER,"renderer_graph")
class Values:
    def __init__(self,n,fn):self.n=n;self.fn=fn
    def __getitem__(self,i):
        n=self.n;z,r=divmod(i,n*n);y,x=divmod(r,n)
        return self.fn((x,y,z))
def leaf(role):return a.role_stage(role)/"export"/(role+".10d")
def fld(role):return leaf(role).with_suffix(".sdfb")
def dpath(key):return a.R/"adjudicated-local-cuts/export/sections"/(key+".json")
def section(path,plane):
    return a.A["cut_contours"](a.A["mesh_surface"](path),plane)
def world(t):return [sum(p[j] for p in t[:3])/3 for j in range(3)]
def centroid_condition(poly,axes):
    def inside(q):
        x,y=(q[k] for k in axes)
        return sum(y<v for v in spans_at_y(poly,x))%2==1
    return inside
def report(key,role,plane):
    src=leaf(role); sdf=fld(role); dp=dpath(key)
    native=a.read(dp)
    assert native["source_sha256"]==a.pin(src)["sha256"] and native["cut_wall_triangles"]>=200
    sd,cell,w,steps,size,sp,_=renderer_graph(sdf)
    assert len(set(size))==1
    value=(size[0],w((0,0,0)),w(tuple(x-1 for x in size)),Values(size[0],sd))
    raw=aperture_report(value,plane)
    assert raw["lumenTriangles"]==native["lumen_triangles"] and raw["tissueTriangles"]==native["cut_wall_triangles"],(key,raw["lumenTriangles"],native["lumen_triangles"],raw["tissueTriangles"],native["cut_wall_triangles"])
    axis=max(range(3),key=lambda i:abs(plane[i])); axes=[i for i in range(3) if i!=axis]
    surface=None
    if role in ("canal","enucleated","intact"):
        walls=section(leaf("intact-local") if role=="intact" else src,plane)
        if role=="intact":
            cand=walls["loops"]
            assert len(cand)==1
        else:
            cand=[p for p in walls["loops"] if p["nestingDepth"]%2==1]
            assert len(cand)==1
        surface=cand[0]
        query=centroid_condition(surface["sectionCoordinates"],axes)
        border=[candidate["sectionCoordinates"] for candidate in walls["loops"]]
        assertion={"actualContourAreaMm2":surface["areaMm2"],"actualContourCentroidM":surface["centroidM"]}
        if role=="intact":
            official=section(leaf("enucleated"),plane)
            shell=next(x for x in official["loops"] if x["nestingDepth"]==1)
            assert abs(shell["areaMm2"]-surface["areaMm2"])<.08
            assertion.update(nativeReverseCavityContourAreaMm2=shell["areaMm2"],registeredAreaDifferenceMm2=abs(shell["areaMm2"]-surface["areaMm2"]))
    else:
        side="left" if key.startswith("left") else "right"
        matches=a.read(a.R/"exact-foraminal-union-contours.json")["geometricClosures"][side]
        exact=next(row for row in matches if row["planeABCD"]==plane)
        assert len(exact["closures"])==1
        closure=exact["closures"][0]
        border=[closure["physicalLoopYZMetres"]]
        query=centroid_condition(border[0],axes)
        assertion={"actualContourAreaMm2":closure["physicalTransverseAreaMm2"],
                   "nativeSourceWallContributions":closure["contributingBorderLengthsMm"]}
    if role=="intact":
        sets=[dict(nativeTriangles=raw["negativeTriangles"],triangles=len(raw["negativeTriangles"]))]
    else:sets=raw["apertures"]
    out=[]
    def edge_distance(q):
        x,y=[q[i] for i in axes]
        best=float("inf")
        for poly in border:
            for u,v in zip(poly,poly[1:]+poly[:1]):
                dx,dy=v[0]-u[0],v[1]-u[1]
                den=dx*dx+dy*dy
                f=min(1,max(0,((x-u[0])*dx+(y-u[1])*dy)/den)) if den else 0.
                best=min(best,math.hypot(x-u[0]-dx*f,y-u[1]-dy*f))
        return best
    for g in sets:
        good=[];off=[]
        for t in g["nativeTriangles"]:
            point=world(t)
            (good if query(point) else off).append(t)
        outside_max=max((edge_distance(world(t))*1000 for t in off),default=0.)
        out.append(dict(**{k:v for k,v in g.items() if k!="nativeTriangles"},
              qualifiedTriangles=len(good),rawPhysicallyExcluded=len(off),maximumExcludedCentroidToRealBoundaryMm=outside_max,
              qualifiedAreaMm2=sum(t[3] for t in good)*1e6))
    count=sum(row["qualifiedTriangles"] for row in out)
    # A completely unqualified component must never inherit an anatomical pick.
    unmatched=sum(x["qualifiedTriangles"]==0 for x in out)
    return dict(source=a.pin(src),field=a.pin(sdf),descriptor=a.pin(dp),planeABCD=plane,
                rawWallTriangles=raw["tissueTriangles"],rawNativePositiveTriangles=raw["lumenTriangles"],
                qualifiedTriangles=count,unqualifiedComponentCount=unmatched,
                nativeGroups=out,binding=assertion)
def run():
    all={}
    for key,(role,plane) in c.properties().items():
        all[key]=report(key,role,plane)
        print(key,all[key]["qualifiedTriangles"],all[key]["unqualifiedComponentCount"],flush=True)
    a.write(a.R/"native-adjudicated-cut-replay.json",a.license(reviews=all))
if __name__=="__main__":run()
