from pathlib import Path
p=Path("author.py")
s=p.read_text()
s=s.replace('R=ROOT/"articulated-native"','R=ROOT/"facets-native"')
needle='_shape_locals={}'
d='''_cover_profile=_cover_profile.replace("smoothstep(.0074,.0102,dx)", "smoothstep(.0045 if rx<.003 else .0074,.0060 if rx<.003 else .0102,dx)")
_cover_profile=_cover_profile.replace("smoothstep(.0070,.0098,dz)", "smoothstep(.0044 if rz<.003 else .0070,.0061 if rz<.003 else .0098,dz)")
'''
s=s.replace(needle,d+needle)
p.write_text(s,encoding="utf-8")
p=Path("construct.py")
s=p.read_text()
s=s.replace('def contact_pads(discs):','''def capsule_calibration():
    return a.read(a.ROOT/"t6-t7-capsular-calibration.json")["cases"]

def foramen_planes():
    base=.0002631045
    nx=.9766444667; nz=.2148617827
    return {"left":[nx,0,nz,-.0088874646-nx*base],
            "right":[-nx,0,nz,-.0088874646+nx*base]}

def cap_rings(d):
    from math import cos,sin
    x,z=d["centreXZMetres"]
    forms=[(0,.92),(.10,1),(.30,.98),(.50,.96),(.70,.98),(.90,1),(1,.92)]
    return [[(x+d["rx"]*rx*cos(tau*i/36),
              d["yLower"]+(d["yUpper"]-d["yLower"])*y,
              z+d["rz"]*rx*sin(tau*i/36)) for i in range(36)] for y,rx in forms]

def contact_pads(discs):''')
s=s.replace('''    return pads

def rings''','''    for case in capsule_calibration():
        x,z=case["centreXZMetres"]
        pads[6].append((x,z,case["yUpper"],0.0,case["rx"],case["rz"]))
        pads[7].append((x,z,case["yLower"],1.0,case["rx"],case["rz"]))
    return pads

def rings''')
s=s.replace('("foramina",[1,0,0,-.0104])','("foramina",foramen_planes()["left"])').replace('("foramina",[1,0,0,.0101])','("foramina",foramen_planes()["right"])')
s=s.replace('''    rows.append(a.assemble("specimen",components))''','''    if role in ("primary","diag","intact","witness","foramina"):
        for boundary in capsule_calibration():
            key=f"capsule_{boundary['side']}"
            r=cap_rings(boundary)
            rows.append(a.loft(key,r,True))
            components.append((key,"disc"));external.append((key,"disc"))
            manifest[key]={"faceCount":len(r)*len(r[0])*2,"calibration":boundary}
    rows.append(a.assemble("specimen",components))''')
# Bilateral signed aperture aliases will be accepted only against individually
# verified closed physical footprints, otherwise stage marks genuine open scope.
s=s.replace('"foramina":a.NEUTRAL','"foramina":a.FORAMEN')
s=s.replace('''        if role in ("intact","enucleated"):''','''        if role=="foramina":
            refinement=[[-.017,-.018,-.012],[.017,-.006,.011]]
        if role in ("intact","enucleated"):''')
p.write_text(s,encoding="utf-8")
p=Path("audit.py")
s=p.read_text().replace('counts=[data[k]["faceCount"] for k in names]','names.extend(k for k in ("capsule_left","capsule_right") if k in data)\n    counts=[data[k]["faceCount"] for k in names]')
p.write_text(s,encoding="utf-8")
p=Path("classify.py")
s=p.read_text().replace('remaining=[];accepted=Counter(); max_quant=0.','''remaining=[];accepted=Counter(); max_quant=0.
    cap={f"capsule_{d['side']}":d for d in c.capsule_calibration()}''')
s=s.replace('''        if u.startswith("t") and is_disk(v) and "cartilaginous" in v:
            level=int(u[1:]);cal=disk[int(v.split("_")[1])]''','''        if u.startswith("t") and ((is_disk(v) and "cartilaginous" in v) or v in cap):
            level=int(u[1:])
            cal=disk[int(v.split("_")[1])] if v not in cap else {**cap[v],"level":6}''')
p.write_text(s,encoding="utf-8")
