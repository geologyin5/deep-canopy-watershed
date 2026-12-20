"""Derived spatial CDR views. Native 120 m systematic sample centres; display
blocks are 5x5 sample footprints, not classified land pixels or upscaled imagery.
Reference logic is shared with the matched-window statistical study.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import rasterio
from rasterio.transform import Affine
from pyproj import Transformer
from scripts.reference_study import reference_config,read_samples,season_references,target_resistance

ROOT=Path(__file__).resolve().parents[1]
BLOCK=5
NODATA=-9999.0

def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def mean_count(a,mask):
    v=a[mask&np.isfinite(a)]
    return {"n":int(v.size),"mean":float(v.mean()) if v.size else None}

def changes(current,previous):
    """Same-season change on exact paired pixel support; no imputation."""
    return {k:np.where(np.isfinite(a)&np.isfinite(previous[k]),a-previous[k],np.nan)
            for k,a in current.items() if k in previous}

def make_features(grid,mask,individual,common,delta_i,delta_c,block=BLOCK):
    """One feature per populated sample block, preserving nulls and counts."""
    transform=Affine(*grid["transform"])
    reverse=Transformer.from_crs(grid["epsg"],4326,always_xy=True)
    h,w=mask.shape
    features=[]
    for r in range(0,h,block):
        for c in range(0,w,block):
            r2=min(r+block,h);c2=min(c+block,w);sl=np.s_[r:r2,c:c2]
            z=mask[sl]
            if not z.any():continue
            props={"block_id":f"r{r:04d}_c{c:04d}","candidate_n":int(z.sum())}
            for support,rs,ds in (("individual",individual,delta_i),("common",common,delta_c)):
                for key,a in rs.items():
                    summary=mean_count(a[sl],z)
                    if summary["n"]:
                        # Flat properties improve direct import into GIS software.
                        props[f"{support}_{key}_r"]=summary["mean"]
                        props[f"{support}_{key}_n"]=summary["n"]
                    if key in ds:
                        d=mean_count(ds[key][sl],z)
                        if d["n"]:
                            props[f"{support}_{key}_change"]=d["mean"]
                            props[f"{support}_{key}_change_n"]=d["n"]
            # No fill geometry for wholly unavailable blocks.
            if len(props)==2:continue
            corners=[(c,r),(c2,r),(c2,r2),(c,r2),(c,r)]
            ring=[list(reverse.transform(*(transform*p))) for p in corners]
            # RFC 7946 exterior rings are counterclockwise.
            if sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(ring,ring[1:]))<0:ring.reverse()
            features.append({"type":"Feature","geometry":{"type":"Polygon","coordinates":[ring]},"properties":props})
    return {"type":"FeatureCollection","features":features}

def write_raster(path,grid,individual,common,delta_i,delta_c,quarter,previous,source_hash):
    """Native sample-grid GeoTIFF with explicit band labels and nodata."""
    bands=[]
    for support,rs,ds in (("individual",individual,delta_i),("common",common,delta_c)):
        for key,a in rs.items():
            if np.isfinite(a).any():bands.append((f"{support}_{key}_R",a))
            if key in ds and np.isfinite(ds[key]).any():bands.append((f"{support}_{key}_same_season_change",ds[key]))
    if not bands:return []
    h,w=grid["shape"]
    with rasterio.open(path,"w",driver="GTiff",height=h,width=w,count=len(bands),dtype="float32",
                       crs=f"EPSG:{grid['epsg']}",transform=Affine(*grid["transform"]),nodata=NODATA,
                       compress="deflate",predictor=3,tiled=True,blockxsize=128,blockysize=128) as dst:
        dst.update_tags(evaluation_quarter=quarter,previous_archived_same_season=previous or "none",
                        source_manifest_sha256=source_hash,method="systematic_sample_centers_not_native_Landsat_coverage",
                        support="individual or all_four_common; changes require paired centers")
        for i,(name,a) in enumerate(bands,1):
            dst.write(np.where(np.isfinite(a),a,NODATA).astype("float32"),i)
            dst.set_band_description(i,name)
    return [{"band":i,"name":name} for i,(name,_) in enumerate(bands,1)]

def counts(rs,ds):
    return {k:{"n":int(np.isfinite(a).sum()),"change_n":int(np.isfinite(ds[k]).sum()) if k in ds else 0} for k,a in rs.items()}

def build(root,cfg,out):
    out.mkdir(parents=True,exist_ok=True)
    sat=root/"data/satellite"/cfg["watershed"]; mf=sat/"manifest.json"
    report={"config":cfg,"block_samples":BLOCK,"periods":{},"readiness":{},"sources":{}}
    if not mf.exists():return report
    m=json.loads(mf.read_text()); grid=m["grid"]; weights=m["config"]["weights"];source_hash=hash_file(mf)
    report.update(grid=grid,manifest_sha256=source_hash)
    # Reset only generated map artifacts; deployment output is independent of archive.
    for path in out.glob("????-Q?.geojson"):path.unlink()
    for path in out.glob("????-Q?.tif"):path.unlink()
    for season in range(1,5):
        refs,readiness,hashes=season_references(sat,m,cfg,season)
        report["readiness"][str(season)]=readiness;report["sources"].update(hashes)
        prev=None;prev_ind={};prev_common={}
        for p,e in sorted(m["periods"].items()):
            if p[-1]!=str(season) or int(p[:4])<cfg["evaluation_first_year"]:continue
            entry={"source_status":e["status"],"previous":prev,"individual":{},"common":{},"status":"waiting_for_reference"}
            report["periods"][p]=entry
            if e["status"]!="sampled":
                entry["status"]=e["status"];continue
            arrays=read_samples(sat,e,["ndvi","nbr","water","all"],grid["shape"])
            report["sources"][p]=e["sha256"]
            ind,common=target_resistance(arrays,refs,cfg,weights)
            di=changes(ind,prev_ind);dc=changes(common,prev_common)
            entry["individual"]=counts(ind,di);entry["common"]=counts(common,dc)
            features=make_features(grid,arrays["all"],ind,common,di,dc) if ind else {"type":"FeatureCollection","features":[]}
            features["metadata"]={"quarter":p,"previous":prev,"manifest_sha256":source_hash,"block_samples":BLOCK,"reference_config":cfg["source"]}
            if features["features"]:
                geo=out/(p+".geojson");geo.write_text(json.dumps(features,allow_nan=False,separators=(",",":"))+"\n")
                raster=out/(p+".tif");bands=write_raster(raster,grid,ind,common,di,dc,p,prev,source_hash)
                entry.update(status="ready",map=geo.name,raster=raster.name,bands=bands,map_sha256=hash_file(geo),raster_sha256=hash_file(raster))
            elif ind:entry["status"]="no_eligible_centers"
            # Last sampled post-reference quarter, even if no eligible pairs.
            prev,prev_ind,prev_common=p,ind,common
    return report

def main():
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    report=build(ROOT,reference_config(),a.output)
    (a.output/"manifest.json").write_text(json.dumps(report,allow_nan=False,separators=(",",":"))+"\n")
    print("CDR map quarters:",len(report["periods"]),"ready:",sum(e["status"]=="ready" for e in report["periods"].values()))
if __name__=="__main__":main()
