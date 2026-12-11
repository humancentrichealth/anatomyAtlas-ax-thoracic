import author as a
import audit
from collections import defaultdict
P,T,R=audit.faces_for(audit.W)
d={z["level"]:z for z in a.read(a.ROOT/"disc-calibration.json")["discs"]}
j=a.read(a.R/"physical-crossing-classification.json")
groups=defaultdict(list)
for row in j["trueRemaining"]:
    t,b=row["parts"]; level=int(t[1:]); i=int(b.split("_")[1]); g=d[i]
    s=1 if level==i else -1
    lo,hi=R[b]
    ty=g["yUpper" if s==1 else "yLower"]
    exact=min({P[v][1] for f in T[lo:hi] for v in f},key=lambda y:abs(y-ty))
    A,B=row["pointCloudM"][:3],row["pointCloudM"][3:]
    groups[t,b].append((min(s*(v[1]-exact)*1000 for v in A), max(s*(v[1]-exact)*1000 for v in B),A,B))
for k,v in groups.items():
    print(k,len(v),min(x[0] for x in v),max(x[1] for x in v),sum(r[0]<0 or r[1]>0 for r in v))
    print(min(v,key=lambda x:x[0]))
