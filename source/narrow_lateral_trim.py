from pathlib import Path
p=Path("author.py")
s=p.read_text(encoding="utf-8-sig").replace('R=ROOT/"release-native"','R=ROOT/"selected-native"')
s=s.replace('rx*1.055+guard','rx*1.055+.0032')
marker='LEAF=SLUG+".10d"; FIELD=SLUG+".sdfb"; HMC=SLUG+".hmc"'
s=s.replace(marker,marker+'''
REGISTERED_OLD=ROOT/"release-native"
def role_stage(role):
    return (REGISTERED_OLD if role in ("canal","foramina","enucleated","intact-local","focused-disc-view") else R)/role
''')
p.write_text(s,encoding="utf-8")
for name in ("cut_replay.py","seal_cuts.py","semantics.py"):
    p=Path(name);s=p.read_text(encoding="utf-8-sig")
    s=s.replace('a.R/role/"export"','a.role_stage(role)/"export"').replace('a.R/k/"export"','a.role_stage(k)/"export"')
    p.write_text(s,encoding="utf-8")
p=Path("signed_routes.py")
s=p.read_text(encoding="utf-8-sig").replace('if __name__=="__main__":run','    return out\nif __name__=="__main__":run')
p.write_text(s,encoding="utf-8")
p=Path("release.py")
s=p.read_text().replace('keep(R/role/"source.vibe"','keep(a.role_stage(role)/"source.vibe"')
s=s.replace('keep(R/"focused-disc-preview"/key','keep(a.REGISTERED_OLD/"focused-disc-preview"/key')
s=s.replace('detail=R/"focused-disc-view/export/sagittal-t6-t7-disc-demonstration.10d"','detail=a.role_stage("focused-disc-view")/"export/sagittal-t6-t7-disc-demonstration.10d"')
p.write_text(s,encoding="utf-8")
