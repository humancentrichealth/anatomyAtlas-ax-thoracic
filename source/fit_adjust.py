from pathlib import Path
p=Path("author.py")
s=p.read_text()
start=s.index('        for dx,dz in product')
end=s.index('        assert candidates',start)
s=s[:start]+'''        for scale,rz in ((1.,.008),(1.,.006),(1.,.004),(.86,.004),(.74,.0038),(.60,.0032)):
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
''' + s[end:]
p.write_text(s,encoding="utf-8")
