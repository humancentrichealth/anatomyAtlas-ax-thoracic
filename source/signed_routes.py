# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Check signed canals, through-exit routes and intact/interface contrast."""
from math import dist
import author as a
import construct as c
from cut_replay import leaf,fld

def measured(points,field,step=.12):
    coords=[[x*1000 for x in u] for u in points]
    return a.A["signed_series"](field,coords,step=step)

def run(full_leaf):
    parameter=a.R/"primary/export"/a.FIELD
    allfield=a.A["field_lattice"](parameter)
    origin,spacing,dim,*_=allfield
    hi=tuple(v+d*(n-1) for v,d,n in zip(origin,spacing,dim))
    cranial=a.STATIONS[0]
    caudal=a.STATIONS[-1]
    endpoints=[(cranial[0],hi[1]-.0010,cranial[2]),*a.STATIONS,(caudal[0],origin[1]+.0010,caudal[2])]
    spinal=measured(endpoints,allfield,.40)
    assert spinal["positivePath"],spinal
    source=a.R/"native-bilateral-foraminal-corridors.json"
    project=a.read(source)["rows"]
    assert len(project)==22 and all(r["physicalRoute"] and r["pairedPedicleThroat"] for r in project)
    local=a.A["field_lattice"](fld("foramina"))
    sides={}
    for r in project:
        if r["level"]!=6:continue
        points=[d["xyzM"] for d in r["path"]]
        check=measured(points,local)
        assert check["positivePath"],(r["side"],check)
        nx,_,nz,d=c.foramen_planes()[r["side"]]
        y,z=-.01208,-.00106
        mm=[1000*(-nz*z-d)/nx,y*1000,z*1000]
        assert a.A["sample_tetra"](local,mm)>0
        sides[r["side"]]=dict(patentSignedRoute=check,firstAnchorM=points[0],lateralEndpointM=points[-1],
                  physicalRouteThroat=r["pairedPedicleThroat"],pointsM=points,transverseSectionSeedM=[x*.001 for x in mm])
    disc=c.disc_calibration()[5]
    centre=[1000*x for x in disc["centreM"]]
    cut=a.A["field_lattice"](fld("enucleated"))
    gel=a.A["field_lattice"](fld("intact"))
    st=lambda geom:1000*a.A["sample_tetra"](geom,centre)
    measured_contrast={"sameCentreM":disc["centreM"],"intactSignedMm":st(gel),"enucleatedSignedMm":st(cut)}
    assert measured_contrast["intactSignedMm"]<0 and measured_contrast["enucleatedSignedMm"]>0,measured_contrast
    out=a.license(fullPrimary=a.pin(full_leaf),nativeWholeField=a.pin(parameter),
       vertebralCanal=dict(pointsM=endpoints,replay=spinal,scope="Continuous open bony canal from beyond the cranial T1 rim to beyond the caudal T12 rim."),
       bilateralInterpedicularRoutes=dict(source=a.pin(leaf("foramina")),field=a.pin(fld("foramina")),allLevelGeometry=a.pin(source),routes=sides),
       nucleusOccupancyContrast=dict(**measured_contrast,intact=a.pin(leaf("intact")),intactField=a.pin(fld("intact")),
                               teachingDissection=a.pin(leaf("enucleated")),dissectionField=a.pin(fld("enucleated"))))
    a.write(a.R/"signed-routes-and-occupied-contrast.json",out)
    print("full canal",spinal["sampleCount"],spinal["minSignedDistanceMm"],"T6–T7",[(k,v["patentSignedRoute"]["minSignedDistanceMm"]) for k,v in sides.items()],measured_contrast,flush=True)
    return out
if __name__=="__main__":run(a.R/"primary/export"/a.LEAF)
