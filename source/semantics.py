# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Compile and verify the exact native thoracic partonomy and occupancy semantics."""
from concurrent.futures import ThreadPoolExecutor
import json
import author as a
import construct as c
D="http://purl.org/dc/terms/"
V="https://schema.qualiadb.org/medical-atlas#"
Q="https://qualiadb.org/ontology/anatomy#"
FMA="http://purl.org/sig/ont/fma/"
L="http://www.w3.org/2000/01/rdf-schema#label"
HEAD="# Copyright (c) 2026 Timothy Charles Holborn\n# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/\n"
DCT={D+"creator":("Timothy Charles Holborn",False),D+"rights":("Copyright (c) 2026 Timothy Charles Holborn",False),
     D+"license":("https://creativecommons.org/licenses/by-nc-nd/4.0/",True)}
OCCUPIED="tissue-occupied-dissection-interface"
def iri(s):return a.IRI+"#"+s
def query(vault,ask):
    return json.loads(a.N(a.C,["sparql","--vault",vault,"--query",ask,"--limit",300]).stdout)["bindings"]
def graph():
    out=set()
    def add(s,p,o,is_iri=False):
        out.add((s,p if p.startswith("https:") or p.startswith("http:") else V+p,
                 "<"+o+">" if is_iri else json.dumps(str(o),ensure_ascii=False)))
    for p,(o,link) in DCT.items():add(a.IRI,p,o,link)
    add(a.IRI,L,"Adult thoracic teaching skeleton, T1 through T12, with eleven occupied disc regions")
    add(a.IRI,"clinicalStatus","held-pending-qualified-review")
    add(a.IRI,"coordinateFrame","Single-subject BoneHub teaching chart. X left, Y cranial, Z anterior. Units are metres.")
    for x,label in ((a.CANAL,"Continuous vertebral canal in the articulated thoracic skeletal preparation"),
                    (a.NUCLEUS,"Nucleus pulposus tissue and its removable teaching interface"),
                    (a.FORAMEN,"Natural osseous intervertebral foraminal routes")):
        add(a.IRI,"hasCavity",x,True)
        add(x,L,label)
    add(a.NUCLEUS,Q+"compartmentOccupancy",OCCUPIED)
    add(a.NUCLEUS,V+"compartmentOccupancy",OCCUPIED)
    for obj,label in ((a.NUCLEUS,"enucleated continuity teaching interface"),(a.FILL,"intact gel-tissue optical selection")):
        add(obj,L,label)
        add(obj,"dMin","0.0")
        add(obj,"dMax","0.52")
    add(a.NUCLEUS,"intactTissueRole",a.FILL,True)
    add(a.CANAL,"preparationScope","Continuous sequence of actual bony canal apertures, open cranially and caudally. Neural and meningeal filling outside this skeletal preparation.")
    add(a.FORAMEN,"preparationScope","Naturally open osseous bilateral passages. The cortical preparation preserves the actual pedicle apertures and lateral exterior, with ligament and nerve occupancy outside this chart.")
    add(a.IRI,"sourceDataset","https://doi.org/10.57967/hf/10464",True)
    add(a.IRI,"calibrationScope",a.CALIBRATION_SCOPE)
    add(a.IRI,"sourceLimitations",a.ANALYTIC_SCOPE)
    add(a.IRI,"sourceMetrologySha256",a.pin(a.METROLOGY)["sha256"])
    add(a.IRI,"priorAnatomicalProfile",a.pin(a.BONE_SOURCE)["sha256"])
    for i,station in enumerate(a.STATIONS,1):
        node=iri("t"+str(i))
        add(a.IRI,"hasVertebralLevel",node,True)
        add(node,L,"T"+str(i))
        add(node,"stationXYZMetres",",".join(map(str,station)))
        add(node,FMA+"contained_in",a.IRI,True)
        facet=("bilateral complete superior and bilateral inferior demifacets with transverse costal facets" if i==1 else
               "paired superior and inferior demifacets with transverse costal facets" if 2<=i<=8 else
               "superior demifacets with absent inferior demifacets in this transitional pattern" if i==9 else
               "complete single costal facets and transverse costal facets" if i==10 else
               "complete single paired pedicle facets, transverse processes without transverse costal facets")
        add(node,"costalFacetPattern",facet)
        add(node,"osseousPartInventory","centrum, two pedicles, two laminae, spinous process, paired transverse processes")
    for d in c.disc_calibration():
        i=d["level"]
        node=iri(f"t{i}-t{i+1}-occupied-disc")
        add(a.IRI,"hasOccupiedDisc",node,True)
        add(node,"joinsSuperiorLevel",iri("t"+str(i)),True)
        add(node,"joinsInferiorLevel",iri("t"+str(i+1)),True)
        add(node,"nativeCentreM",",".join(map(str,d["centreM"])))
        add(node,"discHeightM",round(d["heightMm"]*.001,8))
        nu=iri(f"disc-{i}-nucleus");an=iri(f"disc-{i}-cartilaginous-endplate-and-annulus")
        add(node,"nativeNucleusTissue",nu,True)
        add(node,"nativeAnnulusFibrosusAndCartilage",an,True)
        add(nu,Q+"compartmentOccupancy",OCCUPIED)
        add(nu,"dMin","0.0")
        add(nu,"dMax","0.52")
        add(an,"annularRadialDMin","0.52")
        add(an,"annularRadialDMax","1.0")
        add(an,"axialBoundary","cartilaginous endplates")
        for side in ("left","right"):
            route=iri(f"{side}-t{i}-t{i+1}-foraminal-route")
            add(a.FORAMEN,"hasLateralRoute",route,True)
            add(route,"nextToDisc",node,True)
            add(route,"side",side)
    for case in c.capsule_calibration():
        focus=iri("capsule-"+case["side"])
        add(a.FORAMEN,"focalPosteriorCapsularBoundary",focus,True)
        add(focus,"attachesCraniallyTo",iri("t6"),True)
        add(focus,"attachesCaudallyTo",iri("t7"),True)
        add(focus,"occupiesScope","Posterior facet capsule only")
    for node,parent,dist in c.make_rig(None):
        add(a.IRI,"hasRigNode",node,True)
    for name,plane in c.EXACT.items():
        section=iri(name)
        add(a.IRI,"hasExactMorphologySection",section,True)
        add(section,"planeABCD",",".join(map(str,plane)))
    for name,(role,plane) in c.properties().items():
        section=iri(name)
        add(a.IRI,"hasRegisteredSection",section,True)
        add(section,"planeABCD",",".join(map(str,plane)))
        term={"canal":a.CANAL,"foramina":a.FORAMEN,"intact":a.FILL,"enucleated":a.NUCLEUS}[role]
        add(section,"reviews",term,True)
        p=a.role_stage(role)/"export"/(role+".10d")
        if p.is_file():add(section,"nativeSourceSha256",a.pin(p)["sha256"])
    return sorted(out)

def run():
    a.C.mkdir(exist_ok=True)
    triples=graph()
    def dump(xs):return HEAD+"".join(f"<{s}> <{p}> {o} .\n" for s,p,o in xs)
    a.text(a.C/"element.n3",dump(triples))
    a.text(a.C/"authorship.n3",dump(x for x in triples if x[1] in DCT))
    a.text(a.C/"element.shacl.ttl",HEAD+f"""@prefix sh: <http://www.w3.org/ns/shacl#> .
@prefix atlas: <{V}> .
atlas:FullThoracicColumn a sh:NodeShape ; sh:targetNode <{a.IRI}> ;
 sh:property [ sh:path atlas:hasVertebralLevel ; sh:minCount 12 ; sh:maxCount 12 ; sh:nodeKind sh:IRI ] ;
 sh:property [ sh:path atlas:hasOccupiedDisc ; sh:minCount 11 ; sh:maxCount 11 ; sh:nodeKind sh:IRI ] ;
 sh:property [ sh:path atlas:hasCavity ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI ] .
""")
    a.text(a.C/"element.shex",HEAD+f"""PREFIX atlas: <{V}>
PREFIX qualia: <{Q}>
<ThoracicColumn> {{ atlas:hasVertebralLevel IRI {{12}} ; atlas:hasOccupiedDisc @<Disc> {{11}} ; atlas:hasCavity IRI {{3}} }}
<Disc> {{ atlas:joinsSuperiorLevel IRI ; atlas:joinsInferiorLevel IRI ; atlas:nativeNucleusTissue @<Occupied> }}
<Occupied> {{ qualia:compartmentOccupancy ["{OCCUPIED}"] }}
""")
    a.text(a.C/"partonomy-rules.n3",HEAD+f"""@prefix atlas: <{V}> .
{{ ?disc atlas:joinsSuperiorLevel ?upper . ?disc atlas:joinsInferiorLevel ?lower . }} =>
{{ ?upper atlas:articulatesInferiorlyWith ?lower . }} .
""")
    a.text(a.C/"species.md",HEAD+"# Homo sapiens\n\nAdult female calibrated teaching osteology and occupied thoracic intervertebral discs.\n")
    vaults=[a.C/"element.q42",a.C/(a.SLUG+".q42")]
    def seal(v):a.N(a.C,["compile","--source",a.C/"element.n3","--out",v,"--format","n3"],
        a.C/("element-compile.log" if v.stem=="element" else "structure-compile.log"),timeout=160)
    with ThreadPoolExecutor(2) as pool:list(pool.map(seal,vaults))
    semantic=[]
    for vault in vaults:
        result={}
        for subject,p,count in ((a.IRI,"hasVertebralLevel",12),(a.IRI,"hasOccupiedDisc",11),
                                (a.IRI,"hasCavity",3),(a.FORAMEN,"hasLateralRoute",22),(a.IRI,"hasRigNode",71)):
            command=f"SELECT ?o WHERE {{ <{subject}> <{V+p}> ?o . }}"
            got={b["?o"] for b in query(vault,command)}
            expected={x[2][1:-1] for x in triples if x[0]==subject and x[1]==V+p}
            assert got==expected and len(got)==count,(p,len(got))
            result[p]=dict(query=command,rows=sorted(got))
        ask=f"SELECT ?o WHERE {{ <{a.NUCLEUS}> <{Q}compartmentOccupancy> ?o . }}"
        assert [x["?o"] for x in query(vault,ask)]==[OCCUPIED]
        result["actualOccupancy"]=dict(query=ask,value=OCCUPIED)
        for pred,(obj,_) in DCT.items():
            ask=f"SELECT ?o WHERE {{ <{a.IRI}> <{pred}> ?o . }}"
            assert [h["?o"] for h in query(vault,ask)]==[obj]
            result[pred]=obj
        ask=f"SELECT ?d ?u ?l WHERE {{ ?d <{V}joinsSuperiorLevel> ?u . ?d <{V}joinsInferiorLevel> ?l . }}"
        annual={(r["?d"],r["?u"],r["?l"]) for r in query(vault,ask)}
        wanted={(iri(f"t{i}-t{i+1}-occupied-disc"),iri(f"t{i}"),iri(f"t{i+1}")) for i in range(1,12)}
        assert annual==wanted
        assert annual|{(iri("false-disc"),iri("t1"),iri("t3"))}!=wanted
        assert set(sorted(annual)[1:])!=wanted
        result["articulationAntecedent"]=dict(query=ask,pairs=sorted(annual))
        semantic.append(dict(vault=a.pin(vault),readback=result))
    a.write(a.C/"semantic-readback.json",a.license(compiled=semantic,shapeHarness="Native named paths and exact closed-world roster; non-adjacent and missing-disc mutations rejected."))
if __name__=="__main__":run()
