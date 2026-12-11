from pathlib import Path
p=Path("construct.py")
s=p.read_text(encoding="utf-8-sig").replace('"right":[-nx,0,nz,-.0088874646+nx*base]','"right":[-.9727157858285225,0,.232,-.008410505045911131]')
p.write_text(s,encoding="utf-8")
p=Path("author.py")
s=p.read_text(encoding="utf-8-sig").replace('C=ROOT/"canonical"','C=ROOT/"canonical-qualified"')
p.write_text(s,encoding="utf-8")
for key in ("cut_replay.py","release.py"):
    p=Path(key)
    s=p.read_text(encoding="utf-8-sig").replace('local-cuts','qualified-local-cuts')
    if key=="release.py":
        s=s.replace('path=R/(cat+"-cuts")/"export"','path=R/("qualified-local-cuts" if cat=="local" else "exact-cuts")/"export"')
        s=s.replace('"bilateral-foraminal-capsular-contact.json","native-physical-cut-replay.json","signed-routes-and-occupied-contrast.json"','"bilateral-foraminal-capsular-contact.json","right-transverse-refinement.json","native-physical-cut-replay.json","signed-routes-and-occupied-contrast.json"')
        s=s.replace('"bilateral-foraminal-capsular-contact.json","native-disc-and-endplate-audit.json",','"bilateral-foraminal-capsular-contact.json","right-transverse-refinement.json","native-disc-and-endplate-audit.json",')
    p.write_text(s,encoding="utf-8")
p=Path("seal_cuts.py")
s=p.read_text(encoding="utf-8-sig").replace('scope=sys.argv[1] if len(sys.argv)>1 else "local"','scope=sys.argv[1] if len(sys.argv)>1 else "qualified-local"')
s=s.replace('if scope=="local" else','if scope.endswith("local") else')
p.write_text(s,encoding="utf-8")
