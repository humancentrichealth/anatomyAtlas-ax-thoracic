# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical native package and digest-bound production handoff."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from struct import unpack_from
import json,os,subprocess,sys
import author as a
import construct as c
import cut_replay as cut
import semantics as s
import signed_routes as routes

R=a.R; C=a.C
PRIMARY0=R/"primary/export"/a.LEAF
FIELD=R/"primary/export"/a.FIELD
SYN=a.A["SYNTH"]
def primary():
    p=R/"material-rig/export"/a.LEAF
    return p if p.is_file() else PRIMARY0
def mesh(p):return a.A["section_bytes"](p,1)
def signed_id(iri):
    h=0xcbf29ce484222325
    for byte in iri.encode():h=((h^byte)*0x100000001b3)&0xffffffffffffffff
    return h&0x0fffffffffffffff
def rig_proof(p):
    rig=a.A["section_bytes"](p,16)
    cbld=a.A["section_bytes"](p,8)
    request=c.make_rig(None)
    assert rig[:4]==b"SKL2" and unpack_from("<H",rig,8)[0]==len(request)
    rows=[]
    for i,(node,parent,_) in enumerate(request):
        h,pid=unpack_from("<QH",rig,32+i*64)
        assert h==signed_id(node) and pid==(65535 if parent is None else parent) and node.encode() in cbld
        rows.append(dict(iri=node,slot=i,parent=pid))
    return rows
 
def measurement():
    C.mkdir(exist_ok=True)
    p=primary()
    ident=a.A["identity_from_10d"](p)
    assert ident["mesh_triangle_count"]>=6000 and all(ident["has_"+k] for k in ("holo","skl2","sdfb","cbld"))
    assert a.A["section_bytes"](p,24)==FIELD.read_bytes()
    witness=R/"witness/export/witness.10d"
    assert mesh(p)==mesh(witness)==mesh(cut.leaf("diag"))==mesh(cut.leaf("intact"))
    assert a.A["section_bytes"](cut.leaf("intact"),24)==cut.fld("intact").read_bytes()==cut.fld("intact-local").read_bytes()
    weld=a.read(R/"native-disc-and-endplate-audit.json")
    assert all(v["zeroArea"]==v["windingDefects"]==0 for v in weld["physicalRoles"].values())
    assert all(r["sameQuantizedBoundaryVertexSet"] and abs(r["annulusInnerAndNucleusVolumeClosureErrorMm3"])<.00001
               for r in weld["discs"])
    crossings=a.read(R/"physical-crossing-classification.json")
    assert not crossings["trueRemaining"],len(crossings["trueRemaining"])
    exact=a.read(R/"exact-foraminal-union-contours.json")
    for side,plane in c.foramen_planes().items():
        assert any(case["planeABCD"]==plane and case["closures"] for case in exact["geometricClosures"][side]),(side,plane)
    insertion=a.read(R/"bilateral-foraminal-capsular-contact.json")
    assert all(x["contactAreaMm2"]>2 and x["exactSameQuantizedY"] for x in insertion["opposingFacetInsertions"])
    cap_data=a.read(R/"native-adjudicated-cut-replay.json")["reviews"]
    assert set(cap_data)==set(c.properties())
    keys=list(cap_data)
    canal=next(k for k in keys if k.startswith("axial-t6"))
    fill=next(k for k in keys if "intact-nucleus" in k)
    outer=next(k for k in keys if "-enucleated-" in k)
    left,right=next(k for k in keys if k.startswith("left")),next(k for k in keys if k.startswith("right"))
    for k,row in cap_data.items():
        assert row["qualifiedTriangles"]>=(200 if k==fill else 350),(k,row["qualifiedTriangles"])
        assert row["unqualifiedComponentCount"]==0,(k,row["nativeGroups"])
    for name in c.EXACT:
        q=R/"exact-cuts/export/diagnostics"/(name+".json")
        raw=a.read(q)
        assert raw["source_sha256"]==a.pin(cut.leaf("diag"))["sha256"] and raw["cut_wall_triangles"]>=200
        assert {p["iri"] for p in raw["pick_groups"] if p["surface_region"]==2}<={a.NEUTRAL}
    signed=routes.run(p) if not (R/"signed-routes-and-occupied-contrast.json").is_file() else a.read(R/"signed-routes-and-occupied-contrast.json")
    for covered in weld["discs"]:
        assert covered["calibration"]["heightMm"]>3.4
    loads=a.read(R/"endplate-contact-areas.json")
    assert len(loads["actualOpposedContacts"])==22 and loads["minimumSharedAreaMm2"]>20
    local_mesh_hash=sha256(mesh(cut.leaf("intact-local"))).hexdigest()
    primary_mesh_digest=sha256(mesh(p)).hexdigest()
    receipt=a.license(occupancy=a.NUCLEUS,compartmentOccupancy=s.OCCUPIED,radialDepth=[0.,.52],
     intactPrimary=a.pin(p),intactTissueSource=a.pin(cut.leaf("intact")),intactLocalTissueFieldSource=a.pin(cut.leaf("intact-local")),
     dissectionSource=a.pin(cut.leaf("enucleated")),intactMeshSha256=primary_mesh_digest,localMeshSha256=local_mesh_hash,
     intactLocalSdfb=a.pin(cut.fld("intact-local")),teachingDissectionSdfb=a.pin(cut.fld("enucleated")),
     nativeIntactTissueTriangles=cap_data[fill]["qualifiedTriangles"],nativeDissectionInterfaceTriangles=cap_data[outer]["qualifiedTriangles"],
     exactCommonPlane=cap_data[fill]["planeABCD"],discAnnulusRadialDepth=[.52,1.0],nucleusAxialDepth=[0.10,0.90],cartilaginousEndplateAxialBands=[[0.0,0.10],[0.90,1.0]],
     intactNativeSignedCentreMm=signed["nucleusOccupancyContrast"]["intactSignedMm"],
     dissectionNativeSignedCentreMm=signed["nucleusOccupancyContrast"]["enucleatedSignedMm"],
     allElevenNativeTissueLayers=a.pin(R/"native-disc-and-endplate-audit.json"),
     sourceSemantics="The interface appears after removing the actual same-frame filled nucleus component. In intact anatomy the annulus cavity wall and solid nucleus share the same physical boundary.")
    a.write(C/"occupied-nucleus-cutaway-receipt.json",receipt)
    a.write(C/"native-geometry-readback.json",a.license(primary=ident,frameSource=a.pin(a.METROLOGY),calibrationScope=a.CALIBRATION_SCOPE,sourceLimitations=a.ANALYTIC_SCOPE,
        source=a.pin(p),field=a.pin(FIELD),surfaceAudit=a.pin(R/"native-disc-and-endplate-audit.json"),
        triangleAudit=a.pin(R/"physical-crossing-classification.json"),nativeEndplates=a.pin(R/"endplate-contact-areas.json"),
        bilateralCapsularLimits=a.pin(R/"bilateral-foraminal-capsular-contact.json"),signedProof=a.pin(R/"signed-routes-and-occupied-contrast.json"),
        digitalRig=rig_proof(p),exactMorphology=c.EXACT,
        pickedSections={"canal":canal,"left":left,"right":right,"intact":fill,"interface":outer},
        neutralDeformationScope={"neighborTranslationTeachingMetres":.00015,
           "testedFacetCapsuleMinimumUnstressedAreaMm2":min(q["contactAreaMm2"] for q in insertion["opposingFacetInsertions"]),
           "intactDiscHeightLowerBoundAfterTranslationMm":min(d["heightMm"] for d in c.disc_calibration())-.15,
           "scope":"Bounded rest-chart clearance check. Physiological loads, rupture and dynamic tissue are outside the chart."}))

def preview():
    d=C/"preview"
    if not d.exists():a.N(C,["preview","--asset",primary(),"--out",d],C/"native-preview.log",timeout=520,gpu=True)
    read=a.read(d/"review-receipt.json")
    assert read["source"]["sha256"]==a.pin(primary())["sha256"] and len(read["views"])==3
    for row in read["views"]:a.pin(d/row["file"],row["sha256"])

def packaging():
    C.mkdir(exist_ok=True)
    a.text(C/"manifest.q42.yaml",s.HEAD+json.dumps(dict(schema="yaml-ld-q42/v2",asset_id=a.IRI,assetId=a.IRI,
      strata={"L0":"Cortical/discal boundaries and continuous native signed canal",
        "L1":"Twelve native articulated level references and twenty-two exit references",
        "L2":"Nucleus gel and radial annulus/endplate boundary geometry",
        "L3":"Outside scope","L4":a.CALIBRATION_SCOPE,
        "L5":"Outside scope","L6":"L6QuantumPhysics"},clinicalDisposition="held-pending-qualified-review"),indent=2)+"\n")
    reg=[]
    def keep(path,key,kind):
        assert path.is_file(),path
        reg.append((f"input-{len(reg)}",kind,key,path))
    keep(a.METROLOGY,"semantics/donor-metrology.json","json")
    keep(primary(),a.LEAF,"10d");keep(FIELD,a.FIELD,"sdfb")
    for role in ("diag","canal","foramina","intact","intact-local","enucleated"):
        keep(cut.leaf(role),"registered-sources/"+role+".10d","10d")
        keep(cut.fld(role),"registered-sources/"+role+".sdfb","sdfb")
        keep(a.role_stage(role)/"source.vibe","authoring/"+role+".vibe","vibe")
    for i in range(1,13):
        name=f"t{i}.10d"
        keep(R/"witness/export"/name,"levels/"+name,"10d")
    keep(R/"witness/export/witness.10d","registered-sources/witness.10d","10d")
    for label in ("primary","witness","adjudicated-local-cuts","exact-cuts"):
        keep(R/label/"source.vibe","authoring/"+label+".vibe","vibe")
    if primary()!=PRIMARY0:keep(R/"material-rig/source.vibe","authoring/disc-material-rig.vibe","vibe")
    for cat in ("local","exact"):
        path=R/("adjudicated-local-cuts" if cat=="local" else "exact-cuts")/"export"
        for f in path.rglob("*.json"):keep(f,f.relative_to(path).as_posix(),"json")
    for p in (C/"element.q42",C/(a.SLUG+".q42")):keep(p,p.name,"q42")
    for name in ("manifest.q42.yaml","element.n3","element.shex","element.shacl.ttl","authorship.n3","partonomy-rules.n3",
                 "species.md","semantic-readback.json","native-geometry-readback.json","occupied-nucleus-cutaway-receipt.json"):
        ext=Path(name).suffix
        keep(C/name,"semantics/"+name,{".shex":"text",".md":"text"}.get(ext,ext[1:]))
    for name in ("native-disc-and-endplate-audit.json","native-bilateral-foraminal-corridors.json","physical-crossing-classification.json",
                 "endplate-contact-areas.json","bilateral-foraminal-capsular-contact.json","right-transverse-refinement.json","exact-foraminal-union-contours.json","native-adjudicated-cut-replay.json","signed-routes-and-occupied-contrast.json"):
        keep(R/name,"semantics/"+name,"json")
    for name in ("disc-calibration.json","t6-t7-capsular-calibration.json"):
        keep(a.ROOT/name,"semantics/"+name,"json")
    for name in ("author.py","construct.py","audit.py","apposition.py","classify.py","foraminal_proof.py","corridors.py",
                 "cut_replay.py","exact_planar_union.py","semantics.py","signed_routes.py","release.py"):
        keep(a.ROOT/name,"authoring/"+name,"text")
    for key in ("front-view-assumed.png","side-view-assumed.png","three-quarter-view-assumed.png","review-receipt.json"):
        keep(C/"preview"/key,"preview/"+key,"png" if key.endswith(".png") else "json")
        keep(a.REGISTERED_OLD/"focused-disc-preview-clean"/key,"focused-disc-preview/"+key,"png" if key.endswith(".png") else "json")
    detail=a.REGISTERED_OLD/"focused-disc-clean/export/sagittal-t6-t7-disc-demonstration.10d"
    keep(detail,"registered-sources/"+detail.name,"10d")
    code=s.HEAD.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(
          f'{{key:"{name}",kind:"{kind}",input:"{key}"}}' for key,kind,name,_ in reg)+"]};\n"
    a.text(C/"source.vibe",code)
    command=["produce","--profile","files","--quality-profile","production16","--source",C/"source.vibe",
             "--out",C/a.HMC,"--export-dir",C/"export","--present",C/(a.SLUG+".html")]
    for key,kind,_,file in reg:command.extend(("--input",key,kind,file))
    a.N(C,command,C/"native-package.log",timeout=480)
    for _,_,name,path in reg:assert a.pin(C/"export"/name)["sha256"]==a.pin(path)["sha256"]

def validate_model():
    native_ledger=[dict(name=n,value=v,claim_basis=b) for n,v,b in (
        ("height_or_length_m",a.STATIONS[0][1]-a.STATIONS[-1][1],"Derived"),("body_mass_kg",None,"Unknown"),
        ("cortical_bmd_g_cm3",None,"Unknown"),("kinematic_solver_regime","Static registered thoracic teaching pose","ModelAssumption"),
        ("joint_swing_twist_limits",[.023,.019,-.016,.016],"ModelAssumption"),
        ("musculotendon_actuation_pathways",None,"Unknown"),("multiscale_strata_l0_l6",["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"))]
    a.write(C/"model-parameter-ledger.json",a.license(fields=native_ledger))
    args=dict(subject_class="HumanAnatomy",asset_10d_path=str(C/"export"/a.LEAF),fields=native_ledger,
              data_ttl=(C/"element.n3").read_text(encoding="utf-8"),shapes_ttl=(C/"element.shacl.ttl").read_text(encoding="utf-8"))
    req=[dict(jsonrpc="2.0",id=1,method="initialize",params=dict(protocolVersion="2025-03-26",capabilities={},clientInfo=dict(name=a.PRODUCER,version="1"))),
         dict(jsonrpc="2.0",method="notifications/initialized"),
         dict(jsonrpc="2.0",id=2,method="tools/call",params=dict(name="synth_validate_model",arguments=args))]
    ret=subprocess.run([str(SYN),"mcp"],cwd=C,env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=a.ROOT.as_posix()),
         input="\n".join(map(json.dumps,req))+"\n",capture_output=True,encoding="utf-8",timeout=150,check=True)
    obj=next(x for x in map(json.loads,ret.stdout.splitlines()) if x.get("id")==2)
    proof=obj["result"]["structuredContent"]
    assert proof["status"]=="pass" and proof["shacl_extension_validation"]["conforms"],proof
    a.write(C/"native-model-validation.json",a.license(response=obj))
def validate():
    def strict():
        z=C/"strict";z.mkdir(exist_ok=True)
        a.N(C,["produce","--reopen",C/a.HMC,"--out",z/a.HMC,"--export-dir",z/"export"],C/"native-strict.log",timeout=440)
        assert a.pin(z/a.HMC)["sha256"]==a.pin(C/a.HMC)["sha256"]
    def verify():
        log=C/"native-output-verification.log"
        a.N(C,["verify-outputs",C/"export"],log,timeout=520)
        assert a.read(log)["overall_technical_status"]=="pass"
    with ThreadPoolExecutor(3) as pool:list(pool.map(lambda f:f(),[strict,verify,validate_model]))

def handoff():
    g=a.read(C/"native-geometry-readback.json")
    r=a.read(R/"native-adjudicated-cut-replay.json")["reviews"]
    keys=g["pickedSections"]
    occupancy=a.read(C/"occupied-nucleus-cutaway-receipt.json")
    evidence=[a.pin(C/name) for name in ("native-geometry-readback.json","native-model-validation.json","native-output-verification.log",
                "semantic-readback.json","occupied-nucleus-cutaway-receipt.json","native-strict.log")]
    evidence += [a.pin(R/name) for name in ("bilateral-foraminal-capsular-contact.json","right-transverse-refinement.json","exact-foraminal-union-contours.json","native-disc-and-endplate-audit.json",
                    "native-adjudicated-cut-replay.json","endplate-contact-areas.json","native-bilateral-foraminal-corridors.json",
                    "signed-routes-and-occupied-contrast.json","physical-crossing-classification.json")]
    roles={"leaf":a.pin(C/"export"/a.LEAF),"field":a.pin(C/"export"/a.FIELD),"bundle":a.pin(C/a.HMC),
           "elementVault":a.pin(C/"element.q42"),"structureVault":a.pin(C/(a.SLUG+".q42"))}
    whole=roles["leaf"]["sha256"]
    views={key:a.pin(C/"preview"/(name+"-view-assumed.png")) for key,name in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    strict=a.pin(C/"strict"/a.HMC,roles["bundle"]["sha256"])
    scope=(a.CALIBRATION_SCOPE+" The native T1 through T12 series includes eleven occupied teaching discs, "
           "a continuous vertebral canal, bilateral T6 through T7 foraminal sections, and the registered intact and dissection section pair.")
    open_scope=(a.ANALYTIC_SCOPE+" The remaining foramina are measured open osseous routes. "
                "Neural contents, variant anatomy, tissue mechanics, and clinical validation remain outside scope.")
    selection=a.ROOT/"selection.json"
    a.write(selection,a.license(rows=[dict(job=a.JOB,assetId=a.IRI,producer=a.PRODUCER,scope=scope,openScope=open_scope,
        mode="repaired",packageRoot=a.ROOT.as_posix(),files=roles,threeViews=views,strictHmc=strict,reviewEvidence=evidence)]))
    claims=[a.pin(a.METROLOGY),*roles.values(),*views.values(),strict,*evidence,a.pin(selection),a.pin(C/"source.vibe")]
    for cat in ("registered-sources","levels","authoring","preview","focused-disc-preview","semantics","sections","diagnostics"):
        claims.extend(a.pin(p) for p in (C/"export"/cat).rglob("*") if p.is_file())
    def pick(k,mode):
        row=r[k]; raw=row["rawNativePositiveTriangles"]; count=row["qualifiedTriangles"]
        return dict(member="outputs/sections/"+k+".json",sourceSha256=row["source"]["sha256"],fieldSha256=row["field"]["sha256"],
                    mode=mode,genuineLumenTriangles=count,excludedBoundaryTriangles=raw-count,offTargetComponents=0,
                    boundaryComparison=a.pin(R/"native-adjudicated-cut-replay.json"),artifacts=evidence)
    targets={a.CANAL:pick(keys["canal"],"enclosed"),a.FORAMEN:pick(keys["left"],"enclosed"),
             a.NUCLEUS:pick(keys["interface"],"occupied-interface")}
    targets[a.FORAMEN]["counterparts"]=[{**pick(keys["right"],"enclosed"),
          "side":"right","opposingFacetInsertionEvidence":a.pin(R/"bilateral-foraminal-capsular-contact.json")}]
    targets[a.FORAMEN]["side"]="left"
    targets[a.FORAMEN]["bothSignedRoutes"]=a.pin(R/"signed-routes-and-occupied-contrast.json")
    targets[a.NUCLEUS].update(intactPrimarySha256=whole,intactTissueSection="outputs/sections/"+keys["intact"]+".json",
          intactTissueSourceSha256=occupancy["intactTissueSource"]["sha256"],intactTissueIri=a.FILL,
          qualifiedIntactTissueTriangles=occupancy["nativeIntactTissueTriangles"],radialDepth=[0,.52],
          nativeIntactSourceSha256=occupancy["intactTissueSource"]["sha256"],
          registeredLocalMember="outputs/registered-sources/intact-local.10d",
          registeredLocalSha256=occupancy["intactLocalTissueFieldSource"]["sha256"],
          intactRegistrationEvidence=a.pin(C/"occupied-nucleus-cutaway-receipt.json"),
          sameCoordinateInterfaceProof=a.pin(C/"occupied-nucleus-cutaway-receipt.json"),
          cutawayReceipt=a.pin(C/"occupied-nucleus-cutaway-receipt.json"))
    out=a.ROOT/"producer-handoff.json"
    a.write(out,a.license(job=a.JOB,assetId=a.IRI,producer=a.PRODUCER,memberKey="outputs/"+a.LEAF,
       primarySha256=whole,primary10D=g["primary"],strictHmc=strict,hmc=roles["bundle"],reopenMatch=True,
       targetReviews=targets,reviewedScope=[scope],openScope=[open_scope],
       exactPlaneReviews={k:dict(member="outputs/diagnostics/"+k+".json",planeABCD=v) for k,v in c.EXACT.items()},
       cavityIriGate=dict(passConfirmed=True,rig=g["digitalRig"]),artifacts=list({x["path"]:x for x in claims}.values())))
    for claim in claims:a.pin(Path(claim["path"]),claim["sha256"])
    print(a.pin(out),a.pin(selection),flush=True)
if __name__=="__main__":
    steps={"measurement":measurement,"preview":preview,"pack":packaging,"validate":validate,"handoff":handoff}
    for key in sys.argv[1:]:steps[key]()
