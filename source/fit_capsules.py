# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Fit bilateral representative facet-capsular boundaries from exact native apposition rays."""
from itertools import product
from math import tau,cos,sin
import author as a
def run():
    base=a.R/"witness/export"
    upper=a.BoneTrace(base/"t6.10d")
    lower=a.BoneTrace(base/"t7.10d")
    success=[]
    for side,sgn in (("left",1),("right",-1)):
        options=[]
        for dx,dz in product((0,-.00035,.00035,-.0007,.0007),(0,-.00035,.00035,-.0007,.0007)):
            x=.0002631045+sgn*(.01090+dx);z=-.0093+dz
            rx,rz=.00130,.00112
            coords=[(x,z)]+[(x+rx*r*cos(tau*k/28),z+rz*r*sin(tau*k/28)) for r in (.5,1,1.08) for k in range(28)]
            h=[(upper.ray(u,v),lower.ray(u,v)) for u,v in coords]
            if any(len(t)<2 or len(b)<2 for t,b in h):continue
            hi=min(t[0] for t,b in h)-.00012
            lo=max(b[-1] for t,b in h)+.00012
            if not .0012<hi-lo<.007:continue
            score=-abs(dx)*2-abs(dz)*2+min(hi-lo,.003)*.07
            options.append((score,x,z,lo,hi,rx,rz))
        assert options,side
        _,x,z,lo,hi,rx,rz=max(options)
        success.append(dict(side=side,centreXZMetres=[x,z],yLower=lo,yUpper=hi,rx=rx,rz=rz,
                            corticalSource=[a.pin(upper.path),a.pin(lower.path)]))
    a.write(a.ROOT/"t6-t7-capsular-calibration.json",a.license(rootScope="Bilateral focal modeled facet-capsular teaching boundaries, with native cortical load contacts at real corresponding posterior facet zones. The capsular model follows the exact prior Wave63 authored approach and new same-frame cortical rays.",cases=success))
    for d in success:print(d,flush=True)
if __name__=="__main__":run()
