# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Build the native column using single-subject BoneHub calipers and independently fit all eleven teaching discs."""
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
from math import cos,sin,tau,pi,hypot
import inspect
from itertools import product
import json,runpy,sys
ROOT=Path(__file__).resolve().parent
PROD=ROOT.parents[1]
OLD=PROD/"anatomy-wave63/thoracic-t1-t12-cortical-r3"
PRECEDENT=OLD/"geometry-probe-j"
BONE_SOURCE=PRECEDENT/"source.vibe"
METROLOGY=PRECEDENT/"donor-metrology.json"
CALIBRATION_SCOPE="Gross skeletal calibration uses CT-based calipers from the single adult Visible Human Female subject in BoneHub."
ANALYTIC_SCOPE="Discs, endplate contact patches, and focal facet capsules are analytic teaching geometry. Population averages and donor-specific soft-tissue segmentation are outside the evidence."
W=runpy.run_path(str(OLD/"author.py"))
A=runpy.run_path(str(PROD/"anatomy-wave68/found-ledger-ids-r2/author.py"))
A["native"].__globals__["HERE"]=ROOT
write=A["write_json"]; text=A["write_text"]; pin=A["pin"]; license=A["licensed"]; N=A["native"]
HEADER=["// Copyright (c) 2026 Timothy Charles Holborn","// CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/",
        'requires [capability("capability.invoke")];']
JOB="AX-THORACIC"; PRODUCER="w77-p7-ax-thoracic-t1-t12-complete-discs"
SLUG="female-complete-t1-to-t12-thoracic-vertebrae-cortical-pedicles-costal-demifacets-and-eleven-intervertebral-discs-skl2"
IRI="urn:qualia:anatomy:medical-atlas:thoracic:adult-reference:"+SLUG+":r4"
CANAL=IRI+"#thoracic-t1-t12-continuous-vertebral-canal-lumen"
NUCLEUS=IRI+"#thoracic-intervertebral-nucleus-pulposus-lumen"
FORAMEN=IRI+"#thoracic-intervertebral-foraminal-exit-lumen"
CORTEX=IRI+"#thoracic-cortical-and-annular-tissue"
FILL=IRI+"#intact-nucleus-pulposus-tissue"
NEUTRAL=IRI+"#mixed-whole-field-diagnostic"
C=ROOT/"canonical-qualified-calibration"; R=ROOT/"selected-native"
LEAF=SLUG+".10d"; FIELD=SLUG+".sdfb"; HMC=SLUG+".hmc"
REGISTERED_OLD=ROOT/"release-native"
def role_stage(role):
    return (REGISTERED_OLD if role in ("canal","foramina","enucleated","intact-local","focused-disc-view") else R)/role

ROWS=json.loads(METROLOGY.read_text(encoding="utf-8-sig"))["measurements"]
STATIONS=W["stations"](ROWS)
# Reuse the admitted cortical loft shape. The two local endplate patches per body
# share the exact call chain and update only the supported contact footprint.
_raw_profile=inspect.getsource(W["profiles"])
_cover_profile=_raw_profile.replace('def profiles(', 'def paired_plate_profiles(')
_cover_profile=_cover_profile.replace('smoothstep(.0045,.0065,dx)', 'smoothstep(.0074,.0102,dx)')
_cover_profile=_cover_profile.replace('smoothstep(.0045,.0065,dz)', 'smoothstep(.0070,.0098,dz)')
_cover_profile=_cover_profile.replace("for cx,cz,height,endpoint in contact_pads:", "for cx,cz,height,endpoint,rx,rz,guard in contact_pads:")
_guard_marker="        return [round(origin[0]+x*.01"
assert _guard_marker in _cover_profile
_guard="        for cx,cz,height,endpoint,rx,rz,guard in contact_pads:\n" \
       "            if abs(origin[0]+x*.01-cx)<=rx*1.055+.0032 and abs(origin[2]+(z+.62)*.01-cz)<=rz*1.055+guard:\n" \
       "                limit=(height-origin[1])*100\n" \
       "                y=max(y,limit) if endpoint==0 else min(y,limit)\n"
_cover_profile=_cover_profile.replace(_guard_marker,_guard+_guard_marker)
_cover_profile=_cover_profile.replace("smoothstep(.0074,.0102,dx)", "smoothstep(.0045 if rx<.003 else .0074,.0060 if rx<.003 else .0102,dx)")
_cover_profile=_cover_profile.replace("smoothstep(.0070,.0098,dz)", "smoothstep(.0044 if rz<.003 else .0070,.0061 if rz<.003 else .0098,dz)")
_shape_locals={}
exec(compile(_cover_profile,str(OLD/"author.py"),"exec"),W["profiles"].__globals__,_shape_locals)
PAIRED_PROFILE=_shape_locals["paired_plate_profiles"]
def read(p):return json.loads(p.read_text(encoding="utf-8-sig"))
def invoke(name,op,args):return W["base"].invoke(name,op,args)
def loft(name,rings,cap=False,reverse=False):
    src=[list(reversed(ring)) for ring in rings] if reverse else rings
    src=[[[round(v,10) for v in q] for q in ring] for ring in src]
    return invoke(name,"manifold.loft",'{sections:'+json.dumps(src,separators=(",",":"))+
          ',interpolation:"linear",samples:2,caps:'+("true" if cap else "false")+"}")
def cortical_rows(levels=range(1,13),contact=None):
    originals=BONE_SOURCE.read_text(encoding="utf-8").splitlines()
    out=[]
    origins=STATIONS
    for k in levels:
        if contact and k in contact:
            row=ROWS[k-1]; paired=list(zip(ROWS,origins))
            neighbours=(paired[k-2] if k>1 else None,paired[k] if k<12 else None)
            rings=PAIRED_PROFILE(row,origins[k-1],neighbours,contact_pads=contact[k])
            out.append(W["loft"](f"t{k}_open",rings,caps=False,samples=1))
        else:
            out.append(next(line for line in originals if line.startswith(f"let t{k}_open ")))
        out.append(f"let t{k}=t{k}_open;")
    return out

def assemble(name,nodes):
    colors={"osseous":[.83,.77,.63,1],"disc":[.36,.56,.65,1],"nucleus":[.69,.50,.48,1]}
    arguments=[]
    for key,kind in nodes:
        arguments.append('{key:"'+key+'",mesh:'+key+',semantic_id:"'+IRI+"#"+key.replace("_","-")+
                         '",color:'+json.dumps(colors[kind])+',roughness:0.62,metallic:0.01}')
    return invoke(name,"manifold.sweep_assembly_profile",'{title:"Thoracic levels and eleven intervertebral discs",parts:['+",".join(arguments)+"]}")

def prepare_native_bones():
    rows=HEADER+cortical_rows()
    entries={}
    for k in range(1,13):
        rows.append(invoke("seal_t"+str(k),"manifold.compile_10d",'{mesh:t'+str(k)+',entity_iri:"'+IRI+'#t'+str(k)+'"}'))
        entries[f"t{k}.10d"]="seal_t"+str(k)
    rows.append(assemble("series",[(f"t{i}","osseous") for i in range(1,13)]))
    rows.append(invoke("full_cortical_reference","manifold.compile_10d",'{mesh:series.mesh,entity_iri:"'+IRI+'#unmodified-cortical-witness"}'))
    entries["cortical-fit-reference.10d"]="full_cortical_reference"
    return A["run_native_source"](R/"bone-fit",A["file_bank"](rows,entries))

def triangles(path):
    p,f,lo,hi=A["mesh_sections"](path)
    vertices=[tuple(a+(b-a)*v/65535 for a,b,v in zip(lo,hi,x)) for x in p]
    return vertices,f

class BoneTrace:
    def __init__(self,path):
        p,f=triangles(path)
        self.path=path
        self.grid=defaultdict(list)
        self.width=.002
        for fs in f:
            a,b,c=(p[i] for i in fs)
            ux,uz=b[0]-a[0],b[2]-a[2]; vx,vz=c[0]-a[0],c[2]-a[2]
            det=ux*vz-uz*vx
            if abs(det)<1.e-15:continue
            record=(a,ux,uz,vx,vz,b[1]-a[1],c[1]-a[1],det)
            cols=[range(int(min(a[i],b[i],c[i])//self.width),int(max(a[i],b[i],c[i])//self.width)+1) for i in (0,2)]
            for key in product(*cols):self.grid[key].append(record)
    @lru_cache(maxsize=120000)
    def ray(self,x,z):
        k=int(x//self.width),int(z//self.width)
        hits=set()
        for a,ux,uz,vx,vz,uy,vy,det in self.grid[k]:
            ax=x-a[0];az=z-a[2]
            u=(ax*vz-az*vx)/det;v=(ux*az-uz*ax)/det
            if min(u,v)>=-1.e-10 and u+v<=1+1.e-10:
                hits.add(round(a[1]+u*uy+v*vy,8))
        return sorted(hits)

def traces():
    new=R/"bone-fit/export"
    src=new if (new/"t12.10d").is_file() else PRECEDENT/"export"
    return [BoneTrace(src/f"t{k}.10d") for k in range(1,13)]

def footprint(cx,cz,rx,rz,theta,scale=1):
    x=rx*cos(theta);z=rz*sin(theta)
    notch=1-.085*max(0,-sin(theta))**10+.035*max(0,sin(theta))**8
    return cx+x*scale*notch,cz+z*scale
def fit():
    native=traces(); discs=[]
    for i,(u,l) in enumerate(zip(native,native[1:]),1):
        p,q=STATIONS[i-1:i+1]
        row,below=ROWS[i-1:i+1]
        base_x=(p[0]+q[0])*.5
        base_z=(p[2]+q[2])*.5
        rx0=min(r["bodyWidthMm"] for r in (row,below))*.00043
        candidates=[]
        for scale,rz in ((1.,.008),(1.,.006),(1.,.004),(.86,.004),(.74,.0038),(.60,.0032)):
            for dx,dz in product((0,-.0008,.0008),(.012,.013,.014,.015,.016,.017,.018,.019,.020,.022,.024)):
                cx=base_x+dx;cz=base_z+dz;rx=rx0*scale
                pts=[(cx,cz)]+[footprint(cx,cz,rx,rz,t,s) for t in (tau*k/36 for k in range(36)) for s in (.35,.68,1.)]
                sampled=[(u.ray(x,z),l.ray(x,z)) for x,z in pts]
                if any(not a or not b for a,b in sampled):continue
                spans=[(a[0],b[-1]) for a,b in sampled]
                lower=max(t[1] for t in spans);upper=min(t[0] for t in spans)
                if upper-lower<.0012:continue
                area=rx*rz
                score=area*1000+min(upper-lower,.004)*.04-abs(dx)
                candidates.append((score,cx,cz,rx,rz,lower,upper,spans))
        assert candidates, f"No paired native endplate support at T{i} through T{i+1}"
        _,cx,cz,rx,rz,lo,hi,spans=max(candidates,key=lambda x:x[0])
        # A small conservative allowance assigns exterior mesh clearances before calibrated pad contact.
        lo+=.00016;hi-=.00016
        assert hi>lo+.0005
        discs.append(dict(level=i,x=cx,z=cz,yLower=lo,yUpper=hi,rX=rx,rZ=rz,
                     centreM=[cx,(lo+hi)*.5,cz],heightMm=(hi-lo)*1000,
                     oldEndplateRayCount=len(spans),corticalInputs=[pin(u.path),pin(l.path)]))
    out=ROOT/"disc-calibration.json"
    write(out,license(sourceProfile=pin(BONE_SOURCE),donor=pin(METROLOGY),stationsM=STATIONS,discs=discs))
    for d in discs:print(d["level"],d["centreM"],d["heightMm"],flush=True)
    return discs

if __name__=="__main__":
    if sys.argv[1:]==["fit"]:fit()
    else:print(prepare_native_bones(),flush=True)
