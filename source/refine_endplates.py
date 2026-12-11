# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
p=Path("author.py")
s=p.read_text(encoding="utf-8-sig")
s=s.replace('from math import cos,sin,tau,pi,hypot','from math import cos,sin,tau,pi,hypot\nimport inspect')
s=s.replace('C=ROOT/"canonical"; R=ROOT/"native"','C=ROOT/"canonical"; R=ROOT/"paired-endplates"')
s=s.replace('STATIONS=W["stations"](ROWS)','''STATIONS=W["stations"](ROWS)
# Reuse the admitted cortical loft shape. The two local endplate patches per body
# share the exact call chain and update only the supported contact footprint.
_raw_profile=inspect.getsource(W["profiles"])
_cover_profile=_raw_profile.replace('def profiles(', 'def paired_plate_profiles(')
_cover_profile=_cover_profile.replace('smoothstep(.0045,.0065,dx)', 'smoothstep(.0074,.0102,dx)')
_cover_profile=_cover_profile.replace('smoothstep(.0045,.0065,dz)', 'smoothstep(.0070,.0098,dz)')
_shape_locals={}
exec(compile(_cover_profile,str(OLD/"author.py"),"exec"),W["profiles"].__globals__,_shape_locals)
PAIRED_PROFILE=_shape_locals["paired_plate_profiles"]''')
s=s.replace('rings=W["profiles"](row,origins[k-1],neighbours,contact_pads=contact[k])','rings=PAIRED_PROFILE(row,origins[k-1],neighbours,contact_pads=contact[k])')
p.write_text(s,encoding="utf-8")
