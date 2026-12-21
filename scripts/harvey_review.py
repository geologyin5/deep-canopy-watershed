"""Prepare fixed, blinded Harvey aerial review evidence; score only actual exported labels."""
import argparse,datetime as dt,hashlib,io,json,math,re,subprocess,sys
from pathlib import Path
from urllib.parse import urlsplit
import numpy as np
from scripts.collect_watershed import ROOT,json_write
from scripts.collect_satellite import digest
from scripts.harvey_terrain import geo_context,spectral
from scripts.reference_study import read_samples,reference_config,season_references,target_resistance
from scripts.comparative_extension import fetch,NAIP

SIZE=120
LABELS={"none":0,"minor":1,"moderate":2,"severe":3}
OTHER={"conversion","unassessable"}
SCOPE=("Fixed preselected Clear Creek Harvey pilot, no CDR or NDVI values in review payload. "
       "USDA NAIP natural-color imagery via Planetary Computer, reprojected to identical 120 m Landsat sample footprints at 1 m display spacing, no artificial detail. "
       "Catalogue dates are not verified per-pixel acquisition dates; imagery spans multiple seasons and years. "
       "Coverage checks do not detect all clouds, shadows, phenology, mowing or alignment errors. Labels describe visible canopy loss across dated images, not causal Hurricane Harvey damage. "
       "Use unassessable when images cannot support interpretation; no inferred labels. Label progress is stored locally; exports are not uploaded automatically.")
SCHEMA="bayouwatch-harvey-review-v1"
def paths(root):
    return root/"data/harvey-review/clear-creek",root/"data/comparative-extension/clear-creek/imagery.json"
def provenance(root):
    out,src=paths(root);j=json.loads(src.read_text());return j,digest(src)
def sample_key(s):
    data={k:s[k] for k in ("id","row","col","footprint","before","after")}
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(",",":")).encode()).hexdigest()
def safe_id(s):
    if not re.fullmatch(r"H[0-9]{3}",s):raise ValueError("Invalid pilot sample ID")
    return s
def get_pair(root,id_):
    import rasterio
    from rasterio.vrt import WarpedVRT
    from rasterio.enums import Resampling,ColorInterp
    from affine import Affine
    from PIL import Image
    import planetary_computer
    from shapely.geometry import Polygon,shape
    from pyproj import Transformer
    out,_=paths(root);roster,sha=provenance(root);s=next(s for s in roster["samples"] if s["id"]==safe_id(id_))
    if "before" not in s or "after" not in s:raise ValueError("No catalogue pair")
    key=sample_key(s);folder=out/"chips";folder.mkdir(parents=True,exist_ok=True);pairdir=out/"pairs";pairdir.mkdir(exist_ok=True)
    prior=pairdir/(id_+".json")
    if prior.exists():
        old=json.loads(prior.read_text())
        if old.get("key")==key and all((out/old[k]["image"]).is_file() and digest(out/old[k]["image"])==old[k]["image_sha256"] for k in ("before","after")):
            print(id_,"verified cached pair",flush=True);return
    cfg,sat,a,mask,g,sp,hp,sm,_=geo_context(root);r,c=s["row"],s["col"]
    if not mask[r,c]:raise ValueError("Point outside grid")
    if abs(a.a-120)>1e-6 or abs(a.e+120)>1e-6 or abs(a.b)+abs(a.d)>1e-6:raise ValueError("Unexpected sample footprint")
    tr=Transformer.from_crs(sat["epsg"],4326,always_xy=True)
    actual=[tr.transform(*(a*(x,y))) for x,y in [(c,r),(c+1,r),(c+1,r+1),(c,r+1)]]
    if not np.allclose(actual,s["footprint"],atol=1e-7,rtol=0):raise ValueError("Roster/grid mismatch")
    transform=a*Affine.translation(c,r)*Affine.scale(1/SIZE,1/SIZE)
    results={};buffers={}
    for side in ("before","after"):
        meta=s[side];url=NAIP+"/"+meta["id"]
        if url!=meta["item_url"]:raise ValueError("Source item path mismatch")
        item,metadata_hash=fetch(url,limit=2_000_000)
        if item["id"]!=meta["id"] or item["collection"]!="naip" or item["properties"]["datetime"][:10]!=meta["date"]:raise ValueError("Source identity or date changed")
        if not shape(item["geometry"]).covers(Polygon(actual)):raise ValueError("Source footprint does not cover sample")
        href=item["assets"]["image"]["href"];parts=urlsplit(href)
        if parts.scheme!="https" or not parts.hostname.endswith(".blob.core.windows.net"):raise ValueError("Unexpected aerial asset host")
        unsigned=parts._replace(query="",fragment="").geturl()
        signed=planetary_computer.sign(unsigned)
        with rasterio.Env(GDAL_HTTP_TIMEOUT="12",GDAL_HTTP_CONNECTTIMEOUT="8",GDAL_HTTP_MAX_RETRY="1",GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",CPL_LOG="/dev/null"):
            with rasterio.open(signed) as src:
                if src.count<3 or src.crs is None or any(src.dtypes[i]!="uint8" for i in range(3)):raise ValueError("Unexpected NAIP RGB raster")
                with WarpedVRT(src,crs=f"EPSG:{sat['epsg']}",transform=transform,width=SIZE,height=SIZE,resampling=Resampling.bilinear,add_alpha=ColorInterp.alpha not in src.colorinterp) as vrt:
                    rgb=vrt.read([1,2,3]);alpha_index=vrt.colorinterp.index(ColorInterp.alpha)+1;alpha=vrt.read(alpha_index);valid=alpha>0
                    coverage=float(valid.mean())
                    if coverage<.98:raise ValueError("Incomplete registered chip")
        rgb=np.moveaxis(rgb,0,-1);rgba=np.dstack([rgb,np.where(valid,255,0).astype(np.uint8)])
        buf=io.BytesIO();Image.fromarray(rgba,"RGBA").save(buf,format="PNG",optimize=True);data=buf.getvalue()
        if len(data)>100_000:raise ValueError("Chip exceeds byte budget")
        file=f"chips/{id_}-{side}-{key[:12]}.png";buffers[side]=data
        results[side]={"date":meta["date"],"item_id":meta["id"],"item_url":url,"asset":unsigned,"metadata_sha256":metadata_hash,
                       "image":file,"image_sha256":hashlib.sha256(data).hexdigest(),"coverage":coverage,"gsd":meta.get("gsd")}
    for side,data in buffers.items():(out/results[side]["image"]).write_bytes(data)
    evidence=hashlib.sha256((key+results["before"]["image_sha256"]+results["after"]["image_sha256"]).encode()).hexdigest()
    json_write(prior,{"id":id_,"key":key,"evidence_id":evidence,"source_roster_sha256":sha,"grid":{"crs":sat["epsg"],"transform":list(transform)[:6],"shape":[SIZE,SIZE]},**results})
    print(id_,"prepared pair",flush=True)

def manifest(root):
    out,_=paths(root);roster,sha=provenance(root);out.mkdir(parents=True,exist_ok=True);samples=[]
    failures=out/"failures.json";failed=json.loads(failures.read_text()) if failures.exists() else {}
    for s in roster["samples"]:
        id_=safe_id(s["id"]);record={"id":id_,"cover":s["cover"],"noaa_view":s["noaa_view"],"status":"no catalogue pair"}
        if "before" in s and "after" in s:
            record.update({"status":failed.get(id_,"pair pending"),"before":{"date":s["before"]["date"],"item_url":s["before"]["item_url"]},"after":{"date":s["after"]["date"],"item_url":s["after"]["item_url"]}})
            p=out/"pairs"/(id_+".json")
            if p.exists():
                j=json.loads(p.read_text())
                if j["key"]==sample_key(s) and all((out/j[k]["image"]).is_file() and digest(out/j[k]["image"])==j[k]["image_sha256"] for k in ("before","after")):
                    record.update({"status":"ready","evidence_id":j["evidence_id"],"before":j["before"],"after":j["after"]})
        samples.append(record)
    j={"schema":SCHEMA,"roster_sha256":sha,"scope":SCOPE,"samples":samples,"ready":sum(s["status"]=="ready" for s in samples)}
    json_write(out/"manifest.json",j)
    return j

def prepare(root):
    out,_=paths(root);out.mkdir(parents=True,exist_ok=True);roster,_=provenance(root);failed={};failures=0
    for s in roster["samples"]:
        if "before" not in s or "after" not in s:continue
        id_=safe_id(s["id"])
        if failures>=4:
            failed[id_]="pending after repeated source errors";continue
        try:
            run=subprocess.run([sys.executable,"-m","scripts.harvey_review","--pair",id_],cwd=root,timeout=60,capture_output=True,text=True)
            if run.returncode:raise RuntimeError("source or coverage failure")
            failures=0;print(id_,"ready",flush=True)
        except (subprocess.TimeoutExpired,RuntimeError):
            failures+=1;failed[id_]="source or coverage check failed; retry needed";print(id_,failed[id_],flush=True)
        json_write(out/"failures.json",failed);manifest(root)
    json_write(out/"failures.json",failed);j=manifest(root);print("Review pairs ready",j["ready"],"/",len(j["samples"]),flush=True)
def ranks(v):
    v=np.asarray(v);order=np.argsort(v,kind="stable");result=np.empty(len(v),float);i=0
    while i<len(v):
        j=i+1
        while j<len(v) and v[order[j]]==v[order[i]]:j+=1
        result[order[i:j]]=(i+j-1)/2;i=j
    return result
def spearman(a,b):
    if len(a)<5:return None
    x,y=ranks(a),ranks(b)
    return float(np.corrcoef(x,y)[0,1]) if x.std()>0 and y.std()>0 else None
def validate_export(labels,man):
    if labels.get("schema")!=SCHEMA or labels.get("roster_sha256")!=man["roster_sha256"]:raise ValueError("Review export does not match roster")
    ready={s["id"]:s for s in man["samples"] if s["status"]=="ready"};seen=set();out=[]
    for row in labels["labels"]:
        id_=row["id"]
        if id_ in seen or id_ not in ready or row.get("evidence_id")!=ready[id_]["evidence_id"]:raise ValueError("Duplicate, stale, or unavailable image review")
        seen.add(id_)
        if row["label"] not in set(LABELS)|OTHER or row["confidence"] not in ("low","medium","high"):raise ValueError("Unknown review label")
        out.append(row)
    return out

def score(root,source,dst):
    out,_=paths(root);man=manifest(root);labels=validate_export(json.loads(source.read_text()),man)
    roster,_=provenance(root);ss={s["id"]:s for s in roster["samples"]}
    cfg,sat,a,mask,g,sp,hp,sm,_=geo_context(root);w=sm["config"]["weights"];rc=reference_config(root)
    refs,_,hashes=season_references(sp,sm,rc,3)
    ref=refs.get("ref_1990_1994")
    if ref is None:raise ValueError("Fixed reference pending")
    arrays=[read_samples(sp,sm["periods"][p],("all","ndvi","nbr","water"),g["shape"]) for p in ("2016-Q3","2017-Q3","2018-Q3")]
    fields={k:[a[k] for a in arrays] for k in ("ndvi","nbr")};fields["score"]=[spectral(a,w) for a in arrays];fields["cdr"]=[target_resistance(a,{"fixed":ref},rc,w)[0]["fixed"] for a in arrays]
    data=[];excluded={}
    for label in labels:
        s=ss[label["id"]];reason=None
        if label["label"] not in LABELS:reason=label["label"]
        elif label["confidence"]=="low":reason="low confidence"
        elif s["before"]["date"][:4]!="2016" or s["after"]["date"][:4]!="2018":reason="different image years"
        v={}
        for k,a in fields.items():
            z=[x[s["row"],s["col"]] for x in a]
            if not np.isfinite(z).all():reason=reason or "missing matched score"
            v[k+" event decline"]=float(z[0]-z[1]);v[k+" following deficit"]=float(z[0]-z[2])
        if reason:excluded[reason]=excluded.get(reason,0)+1;continue
        data.append({"id":label["id"],"ordinal_loss":LABELS[label["label"]],**v})
    keys=[k for k in data[0] if k not in ("id","ordinal_loss")] if data else []
    stats=[{"metric":k,"n":len(data),"spearman":spearman([d["ordinal_loss"] for d in data],[d[k] for d in data])} for k in keys]
    report={"scope":"Exploratory ordinal visual canopy-loss agreement on identical medium/high-confidence 2016/2018 dated pairs only. Annual image dates differ from Landsat quarterly composites; not acute storm damage, causal validation or representative sampling. Conversion and unassessable excluded separately; no significance tests. CDR and raw spectral decline/deficit are not equivalent ecological measures.","submitted":len(labels),"matched":len(data),"excluded":excluded,"results":stats,"source_labels_sha256":digest(source),"reference_sha256":hashes}
    json_write(dst,report);print(json.dumps(report,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--pair");p.add_argument("--prepare",action="store_true");p.add_argument("--score",type=Path);p.add_argument("--output",type=Path);a=p.parse_args()
    if a.pair:get_pair(ROOT,a.pair)
    elif a.prepare:prepare(ROOT)
    elif a.score:
        if not a.output:p.error("--score requires --output")
        score(ROOT,a.score,a.output)
    else:manifest(ROOT)
