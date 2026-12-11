from pathlib import Path
p=Path("construct.py")
s=p.read_text(encoding="utf-8-sig")
key='    args=[]'
at=s.index(key,s.index("def make_rig"))
s=s[:at]+'''    for i in range(1,12):
        rig.append((a.IRI+f"#disc-{i}-nucleus",12+i,0))
        rig.append((a.IRI+f"#disc-{i}-cartilaginous-endplate-and-annulus",12+i,0))
''' + s[at:]
p.write_text(s,encoding="utf-8")
p=Path("semantics.py")
s=p.read_text().replace('"hasRigNode",49','"hasRigNode",71')
s=s.replace('    for node,parent,dist in c.make_rig(None):','''    for case in c.capsule_calibration():
        focus=iri("capsule-"+case["side"])
        add(a.FORAMEN,"focalPosteriorCapsularBoundary",focus,True)
        add(focus,"attachesCraniallyTo",iri("t6"),True)
        add(focus,"attachesCaudallyTo",iri("t7"),True)
        add(focus,"occupiesScope","Posterior facet capsule only")
    for node,parent,dist in c.make_rig(None):''')
p.write_text(s,encoding="utf-8")
