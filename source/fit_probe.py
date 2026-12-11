from author import *
r=traces()
for i,(u,l) in enumerate(zip(r,r[1:]),1):
    p,q=STATIONS[i-1:i+1]
    x=(p[0]+q[0])*.5; z=(p[2]+q[2])*.5
    print(i,p,q,ROWS[i-1]["anteriorReachMm"],ROWS[i]["anteriorReachMm"])
    print([(i,tuple(round(y*1000,2) for y in u.ray(x,z+.001*i)),tuple(round(y*1000,2) for y in l.ray(x,z+.001*i))) for i in range(5,29,2)])
