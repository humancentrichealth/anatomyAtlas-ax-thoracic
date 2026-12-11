from pathlib import Path
p=Path("author.py")
s=p.read_text()
s=s.replace('R=ROOT/"paired-endplates"','R=ROOT/"articulated-native"')
needle='_shape_locals={}'
add='''_cover_profile=_cover_profile.replace("for cx,cz,height,endpoint in contact_pads:", "for cx,cz,height,endpoint,rx,rz in contact_pads:")
_guard_marker="        return [round(origin[0]+x*.01"
assert _guard_marker in _cover_profile
_guard="        for cx,cz,height,endpoint,rx,rz in contact_pads:\\n" \\
       "            if abs(origin[0]+x*.01-cx)<=rx*1.055+.0032 and abs(origin[2]+(z+.62)*.01-cz)<=rz*1.055+.0032:\\n" \\
       "                limit=(height-origin[1])*100\\n" \\
       "                y=max(y,limit) if endpoint==0 else min(y,limit)\\n"
_cover_profile=_cover_profile.replace(_guard_marker,_guard+_guard_marker)
'''.replace("\\n", "\\n")
s=s.replace(needle,add+needle)
p.write_text(s,encoding="utf-8")
p=Path("construct.py")
s=p.read_text()
s=s.replace('d["yUpper"],0.0))','d["yUpper"],0.0,d["rX"],d["rZ"]))').replace('d["yLower"],1.0))','d["yLower"],1.0,d["rX"],d["rZ"]))')
p.write_text(s,encoding="utf-8")
