"""Compact ERA5 severity archive. Raw hourly responses are reduced to auditable daily and event summaries."""
import argparse,csv,datetime as dt,hashlib,html,json,math
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
import numpy as np
from scripts.collect_watershed import ROOT,json_write
from scripts.collect_satellite import digest
from scripts.harvey_model import numeric,design_ridge,splits,metrics
from scripts.harvey_terrain import geo_context,spectral,history_stats
from scripts.reference_study import read_samples
from scripts.event_validation import groups_of_events,history_periods
from scripts.multi_event import periods

API="https://archive-api.open-meteo.com/v1/archive"
HOURLY={"temperature_2m":"°C","precipitation":"mm","wind_speed_10m":"m/s","wind_gusts_10m":"m/s"}
DAILY={"temperature_2m_max":"°C","precipitation_sum":"mm"}
WINDOWS={"ike-2008":("2008-09-12","2008-09-14"),"drought-2011":("2011-07-01","2011-09-30"),
         "harvey-2017":("2017-08-25","2017-08-31"),"freeze-2021":("2021-02-13","2021-02-20"),
         "drought-2023":("2023-07-01","2023-09-30"),"beryl-2024":("2024-07-07","2024-07-09")}
SCOPE=("ERA5 via Open-Meteo, 0.25-degree regional grid, four archived grid centers; hourly 2 m temperature, precipitation, 10 m wind and gust estimates. "
       "UTC analysis windows, not local civil dates; precipitation includes modeled solid precipitation water equivalent. "
       "Short storm/freeze windows are preselected around independently documented regional events, not local landfall or exposure boundaries. "
       "Drought windows are full Q3. ERA5 may smooth wind extremes, coastal flooding and precipitation; no direct storm-surge or flood-depth estimate. "
       "Hours at or below 0°C and at or above 35°C count hourly values, not continuous freezing duration or actual tissue temperature. "
       "1991–2020 seasonal comparisons use complete same-grid seasonal daily estimates; full reference is a 30-year sample, not station climate normals. "
       "Only Harvey has independent mapped inundation in this archive; other events' flooding is unknown.")
MODEL_SCOPE=("Exploratory Q3 leave-event-group-out and buffered spatial holdout only, with the 2023–2024 overlap held together. "
             "Same paired dry Landsat pre/event outcomes, historical features censored for held event triplets, fixed ridge penalty and training-only scaling. "
             "Nearest of four ERA5 regional grid centers assigned to each sample; identical complete-case observations across models. "
             "Climate predictors are seasonal precipitation anomaly, maximum daily precipitation, mean daily maximum temperature anomaly, and maximum hourly wind; "
             "1991–2020 climate comparator excludes all named event triplet years. Not independent at the sample-center level: four grid cells and few event groups. "
             "Only score differences, not ecological recovery or causal attribution. Freeze is excluded from pooled transfer because no other Q1 event exists. "
             "No claim that wind, temperature or rain predictors measure local physical disturbance; no landfall, flood flag or gauge reading transferred to unrelated centers.")
def day_list(start,end):
    a,b=dt.date.fromisoformat(start),dt.date.fromisoformat(end)
    return [(a+dt.timedelta(days=i)).isoformat() for i in range((b-a).days+1)]

def quarter_window(year,q):
    return (f"{year}-01-01",f"{year}-03-31") if q==1 else (f"{year}-07-01",f"{year}-09-30")

def cells_from(root,watershed):
    m=json.loads((root/"data/environment"/watershed/"manifest.json").read_text())
    c=m["rain_cells"]
    if len(c)!=4 or len({x["id"] for x in c})!=4:raise ValueError("Unexpected regional cell support")
    return [{"id":x["id"],"latitude":x["latitude"],"longitude":x["longitude"]} for x in c]

def request(cells,start,end,kind):
    vars=HOURLY if kind=="hourly" else DAILY
    address=API+"?"+urlencode({"latitude":",".join(str(x["latitude"]) for x in cells),"longitude":",".join(str(x["longitude"]) for x in cells),
        "start_date":start,"end_date":end,kind:",".join(vars),"timezone":"GMT","models":"era5","temperature_unit":"celsius","wind_speed_unit":"ms","precipitation_unit":"mm","cell_selection":"nearest"})
    with urlopen(address,timeout=120) as f:raw=f.read(20_000_001)
    if len(raw)>20_000_000:raise ValueError("Climate response exceeds cap")
    return json.loads(raw),{"url":address,"response_sha256":hashlib.sha256(raw).hexdigest(),"product":"ERA5 via Open-Meteo","retrieved_utc":dt.datetime.now(dt.timezone.utc).isoformat()}

def parse(payload,cells,start,end,kind):
    if not isinstance(payload,list):payload=[payload]
    if len(payload)!=len(cells):raise ValueError("Unexpected weather cell count")
    wanted={c["id"] for c in cells};out={}
    days=day_list(start,end);expected=([d+f"T{h:02}:00" for d in days for h in range(24)] if kind=="hourly" else days)
    units=HOURLY if kind=="hourly" else DAILY
    for d in payload:
        cid=f"{round(d['latitude'],4):.4f},{round(d['longitude'],4):.4f}"
        if cid not in wanted or cid in out or d["utc_offset_seconds"]!=0:raise ValueError("Unexpected climate grid or offset")
        values=d[kind]
        if values["time"]!=expected:raise ValueError("Missing, duplicate or unexpected climate timestamp")
        out[cid]={}
        for key,unit in units.items():
            if d[kind+"_units"][key]!=unit or len(values[key])!=len(expected):raise ValueError("Climate unit/length mismatch "+key)
            v=np.array([numeric(x) if x is not None else np.nan for x in values[key]],dtype=float)
            if key in ("precipitation","precipitation_sum","wind_speed_10m","wind_gusts_10m") and np.any(v[np.isfinite(v)]<0):raise ValueError("Negative precipitation or wind")
            out[cid][key]=v
    return dates_and_values(expected,out)

def dates_and_values(times,values):return times,values

def summarize(v):
    def stat(key,fn):
        a=v[key];return float(fn(a)) if len(a) and np.isfinite(a).all() else None
    temp=v["temperature_2m"]
    rain=v["precipitation"]
    return {"hours":len(temp),"rain_mm":stat("precipitation",np.sum),
            "minimum_c":stat("temperature_2m",np.min),"maximum_c":stat("temperature_2m",np.max),
            "mean_daily_max_c":float(temp.reshape(-1,24).max(axis=1).mean()) if len(temp)%24==0 and np.isfinite(temp).all() else None,
            "hours_at_or_below_0c":int((temp<=0).sum()) if np.isfinite(temp).all() else None,
            "hours_at_or_above_35c":int((temp>=35).sum()) if np.isfinite(temp).all() else None,
            "max_daily_rain_mm":float(rain.reshape(-1,24).sum(axis=1).max()) if len(rain)%24==0 and np.isfinite(rain).all() else None,
            "max_hourly_wind_ms":stat("wind_speed_10m",np.max),"max_hourly_gust_ms":stat("wind_gusts_10m",np.max)}

def collect_baseline(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root);cells=cells_from(root,cfg["watershed"])
    out=root/"data/event-severity"/cfg["watershed"];out.mkdir(parents=True,exist_ok=True)
    dst=out/"baseline.json"
    if dst.exists():
        d=json.loads(dst.read_text())
        if d["cells"]!=cells or d["period"]!=[1991,2020]:raise ValueError("Climate reference configuration changed")
        print("Existing climate reference",flush=True);return
    rows=[];sources=[]
    for a,b in ((1991,2000),(2001,2010),(2011,2020)):
        start,end=f"{a}-01-01",f"{b}-12-31";payload,src=request(cells,start,end,"daily");sources.append(src)
        times,data=parse(payload,cells,start,end,"daily");times=np.array(times)
        for year in range(a,b+1):
            for q in (1,3):
                st,en=quarter_window(year,q);sel=(times>=st)&(times<=en)
                for cid,values in data.items():
                    r=values["precipitation_sum"][sel];t=values["temperature_2m_max"][sel]
                    rows.append({"year":year,"quarter":q,"cell":cid,"days":int(sel.sum()),"rain_mm":float(r.sum()) if np.isfinite(r).all() else None,
                                 "mean_daily_max_c":float(t.mean()) if np.isfinite(t).all() else None})
    json_write(dst,{"period":[1991,2020],"cells":cells,"sources":sources,"rows":rows,"scope":"Complete calendar-quarter daily ERA5 totals and mean maximum temperatures at fixed regional grid cells, no area weighting."})
    print("Climate reference",len(rows),"cell seasons",flush=True)

def collect_event(event,root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root);cells=cells_from(root,cfg["watershed"])
    out=root/"data/event-severity"/cfg["watershed"];out.mkdir(parents=True,exist_ok=True)
    e=next(e for e in cfg["events"] if e["id"]==event)
    y=int(e["quarter"][:4]);q=int(e["quarter"][-1]);start,end=quarter_window(y,q)
    p=out/(event+".json")
    if p.exists():
        d=json.loads(p.read_text())
        if d["cells"]!=cells or d["quarter"]!=[start,end] or d["event_window"]!=list(WINDOWS[event]):raise ValueError("Event weather configuration changed")
        print("Existing event weather",event,flush=True);return
    payload,src=request(cells,start,end,"hourly");times,data=parse(payload,cells,start,end,"hourly")
    days=day_list(start,end);wstart,wend=WINDOWS[event];ix=[i for i,t in enumerate(times) if wstart<=t[:10]<=wend]
    if len(ix)!=24*len(day_list(wstart,wend)):raise ValueError("Event window outside quarter")
    results=[];daily=[]
    for cid,v in data.items():
        results.append({"cell":cid,"quarter":summarize(v),"event_window":summarize({k:vals[ix] for k,vals in v.items()})})
        for i,day in enumerate(days):daily.append({"cell":cid,"date":day,**summarize({k:vals[24*i:24*(i+1)] for k,vals in v.items()})})
    json_write(p,{"event":event,"cells":cells,"quarter":[start,end],"event_window":[wstart,wend],"source":src,"results":results,"daily":daily})
    print("Weather archived",event,len(daily),"daily cell summaries",flush=True)

def baseline_mean(base,q,cid,excluded=()):
    rows=[r for r in base["rows"] if r["quarter"]==q and r["cell"]==cid and r["year"] not in excluded]
    expected=30-len(set(excluded)&set(range(1991,2021)))
    if len(rows)!=expected or expected<15 or any(r["rain_mm"] is None or r["mean_daily_max_c"] is None for r in rows):return None
    return {"years":sorted(r["year"] for r in rows),"rain_mm":float(np.mean([r["rain_mm"] for r in rows])),"mean_daily_max_c":float(np.mean([r["mean_daily_max_c"] for r in rows]))}

def gauge_context(root,watershed,event,start,end):
    ep=root/"data/environment"/watershed;m=json.loads((ep/"manifest.json").read_text())
    e=m["years"].get(start[:4],{}).get("hydrology")
    if e is None:return {"status":"year not collected","rows":[]}
    p=ep/e["file"]
    if digest(p)!=e["sha256"]:raise ValueError("Gauge source checksum")
    dates=set(day_list(start,end));data={};duplicates=set()
    with p.open(newline="") as f:
        for r in csv.DictReader(f):
            if r["date"] not in dates or r["approval"].lower()!="approved" or r["qualifier"].strip() or r["statistic"]!="00003" or r["parameter"] not in ("00060","00065"):continue
            v=numeric(r["value"])
            if v is None or not r["unit"] or not r["series"]:continue
            k=(r["location"],r["parameter"],r["series"],r["unit"]);d=data.setdefault(k,{})
            if r["date"] in d:duplicates.add((k,r["date"]))
            d[r["date"]]=v
    rows=[]
    for k,rs in data.items():
        values=[v for d,v in rs.items() if (k,d) not in duplicates];complete=len(values)==len(dates)
        rows.append({"station":k[0],"parameter":k[1],"series":k[2],"unit":k[3],"days":len(values),"expected":len(dates),
                     "max_daily_mean":max(values) if complete else None,"median_daily_mean":float(np.median(values)) if complete else None})
    return {"status":"verified archive","sha256":e["sha256"],"rows":rows,"rule":"Approved unqualified daily means, same station/series/unit; full window required; not instantaneous peak or flood depth."}

def severity_features(base,weather,q,excluded):
    out={}
    for row in weather["results"]:
        cid=row["cell"];r=row["quarter"];b=baseline_mean(base,q,cid,excluded)
        if b is None or b["rain_mm"]<=0 or any(r[k] is None for k in ("rain_mm","mean_daily_max_c","max_daily_rain_mm","max_hourly_wind_ms")):continue
        out[cid]=[(r["rain_mm"]-b["rain_mm"])/b["rain_mm"],r["mean_daily_max_c"]-b["mean_daily_max_c"],r["max_daily_rain_mm"],r["max_hourly_wind_ms"]]
    return out

def cell_grid(cells,a,mask,epsg):
    from pyproj import Transformer
    tr=Transformer.from_crs(4326,epsg,always_xy=True)
    x,y=tr.transform([c["longitude"] for c in cells],[c["latitude"] for c in cells])
    rr,cc=np.indices(mask.shape);gx,gy=a*(cc+.5,rr+.5)
    return np.argmin(np.stack([(gx-i)**2+(gy-j)**2 for i,j in zip(x,y)]),axis=0)

def evaluate_weather(train,test,shape,axis,buffer):
    if not train or not test:return []
    models={"training mean":[],"landscape + history":list(range(7)),"weather only":list(range(7,11)),"landscape + history + weather":list(range(11))}
    ntrain=sum(len(d["y"]) for d in train);data=train+test
    x=np.concatenate([d["x"] for d in data]);y=np.concatenate([d["y"] for d in data]);coord=np.concatenate([d["c"] if axis=="east-west" else d["r"] for d in data])
    span=shape[1] if axis=="east-west" else shape[0];eligible=np.arange(len(y))<ntrain
    refs=np.full(len(y),np.nan);preds={k:np.full(len(y),np.nan) for k in models}
    for fold,tr,te in splits(coord,span,buffer):
        a=eligible&tr;b=~eligible&te
        if a.sum()<100 or b.sum()<30:continue
        refs[b]=y[a].mean()
        for k,cols in models.items():preds[k][b]=design_ridge(x[:,cols],y,a,b)
    rows=[];start=ntrain
    for d in test:
        sl=slice(start,start+len(d["y"]));start+=len(d["y"]);b=refs[sl]
        if not len(b) or not np.isfinite(b).all():
            rows.append({"event":d["id"],"model":"all","status":"incomplete_folds","n":int(np.isfinite(b).sum()),"rmse":None,"mae":None,"skill_vs_training_mean":None,"rmse_change_vs_landscape":None});continue
        v={k:metrics(y[sl],p[sl],b) for k,p in preds.items()}
        for k,m in v.items():rows.append({"event":d["id"],"model":k,"status":"evaluated","n":len(b),**m,"rmse_change_vs_landscape":m["rmse"]-v["landscape + history"]["rmse"]})
    return rows

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root);out=root/"data/event-severity"/cfg["watershed"]
    cells=cells_from(root,cfg["watershed"]);base=json.loads((out/"baseline.json").read_text()) if (out/"baseline.json").exists() else None
    weather={};eventrows=[];source={"weather":{},"landsat":{}}
    if base and base["cells"]!=cells:raise ValueError("Climate baseline grid changed")
    source["baseline"]=digest(out/"baseline.json") if base else None
    for e in cfg["events"]:
        eid=e["id"];f=out/(eid+".json");q=int(e["quarter"][-1]);st,en=WINDOWS[eid]
        gauges=gauge_context(root,cfg["watershed"],eid,st,en)
        event={"id":eid,"title":e["title"],"window":[st,en],"status":"weather pending","gauge":gauges,"inundation":"Unknown; no verified event map"}
        if eid=="harvey-2017":
            fm=json.loads((hp/"flood2017.json").read_text())
            if fm["grid"]!=g or digest(hp/"flood2017.npz")!=fm["archive_sha256"]:raise ValueError("Flood evidence mismatch")
            event["inundation"]={"mapped_centers":fm["mapped_centers"],"outside_or_unknown_centers":fm["outside_or_unknown_centers"],"scope":fm["outside_semantics"],"sha256":fm["archive_sha256"]}
        if f.exists():
            d=json.loads(f.read_text())
            if d["cells"]!=cells or d["event_window"]!=[st,en]:raise ValueError("Weather cell/window mismatch")
            weather[eid]=d;source["weather"][eid]=digest(f);event["status"]="weather archived";event["cells"]=[]
            for r in d["results"]:
                b=baseline_mean(base,q,r["cell"]) if base else None
                rain=r["quarter"]["rain_mm"];temp=r["quarter"]["mean_daily_max_c"]
                event["cells"].append({**r,"seasonal_reference":b,"rain_anomaly_mm":rain-b["rain_mm"] if b and rain is not None else None,
                                      "temperature_anomaly_c":temp-b["mean_daily_max_c"] if b and temp is not None else None})
        eventrows.append(event)
    rows=[];plans=[]
    if base:
        tm=json.loads((hp/"terrain-source.json").read_text())
        if tm["grid"]!=g or digest(hp/"terrain.npz")!=tm["archive_sha256"] or tm["flowlines_sha256"]!=sm["flowlines_sha256"]:raise ValueError("Terrain source mismatch")
        source["terrain"]=tm["archive_sha256"]
        with np.load(hp/"terrain.npz",allow_pickle=False) as f:t={k:f[k] for k in f.files}
        ix=cell_grid(cells,a,mask,sat["epsg"]);cache={};weights=sm["config"]["weights"]
        excluded={int(p[:4]) for e in cfg["events"] for p in periods(e)}
        def score(p):
            if p not in cache:
                e=sm["periods"].get(p,{})
                if e.get("status")!="sampled":return None
                source["landsat"][p]=e["sha256"];cache[p]=spectral(read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"]),weights)
            return cache[p]
        def make(e,censor):
            eid=e["id"];y=int(e["quarter"][:4]);q=int(e["quarter"][-1]);p=periods(e)
            if eid not in weather:return None
            sf=severity_features(base,weather[eid],q,excluded)
            if len(sf)!=len(cells):return None
            pre,cur=score(p[0]),score(p[1])
            if pre is None or cur is None:return None
            hist={k:v for k in history_periods(y,q,censor) if (v:=score(k)) is not None}
            n,mean,sd,_=history_stats(hist,mask.shape)
            features=[pre,t["elevation_m"],t["slope_deg"],t["relative_stream_elevation_m"],np.log1p(t["stream_distance_m"]),mean,sd]
            sev=np.array([sf[c["id"]] for c in cells])
            features.extend([sev[ix,i] for i in range(4)])
            valid=np.isfinite(cur)&np.logical_and.reduce([np.isfinite(v) for v in features])
            r,c=np.nonzero(valid)
            return {"id":eid,"x":np.stack([v[valid] for v in features],axis=1).astype(float),"y":(cur-pre)[valid],"r":r,"c":c}
        for group in groups_of_events([e for e in cfg["events"] if e["quarter"].endswith("Q3")]):
            held={e["id"] for e in group};censor={p for e in group for p in periods(e)}
            training=[e for e in cfg["events"] if e["id"] not in held and e["quarter"].endswith("Q3")]
            train=[v for e in training if (v:=make(e,censor)) is not None];test=[v for e in group if (v:=make(e,censor)) is not None]
            name="+".join(sorted(held))
            plans.append({"held_group":name,"training":[v["id"] for v in train],"held":[v["id"] for v in test],"status":"ready" if len(train)==len(training) and len(train)>=3 and len(test)==len(group) else "insufficient_weather_or_support"})
            if len(train)!=len(training) or len(train)<3 or len(test)!=len(group):continue
            for axis,buffer in [("east-west",10),("north-south",20)]:
                for v in evaluate_weather(train,test,mask.shape,axis,buffer):rows.append({"held_group":name,"axis":axis,"buffer_m":buffer*120,**v})
    report={"scope":SCOPE,"model_scope":MODEL_SCOPE,"events":eventrows,"model_plan":plans,"models":rows,"source_sha256":source}
    json_write(out/"report.json",report)
    with (out/"models.csv").open("w",newline="") as f:
        keys=["held_group","axis","buffer_m","event","model","status","n","rmse","mae","skill_vs_training_mean","rmse_change_vs_landscape"]
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
    short=[]
    for e in eventrows:
        for c in e.get("cells",[]):
            short.append({"event":e["id"],"cell":c["cell"],**c["event_window"],"quarter_rain_mm":c["quarter"]["rain_mm"],"rain_anomaly_mm":c["rain_anomaly_mm"],"temperature_anomaly_c":c["temperature_anomaly_c"]})
    if short:
        with (out/"severity.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(short[0]));w.writeheader();w.writerows(short)
    else:(out/"severity.csv").write_text("event,cell,status\n")
    json_write(out/"summary.json",{"events":[{"event":e["id"],"status":e["status"],"gauge":e["gauge"],"inundation":e["inundation"]} for e in eventrows],"severity":short,"models":rows,"model_plan":plans})
    def cell(v):return "—" if v is None else html.escape(f"{v:.4f}" if isinstance(v,float) else str(v))
    def table(rs,keys):
        if not rs:return "<p>Awaiting source coverage.</p>"
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+cell(r.get(k))+'</td>' for k in keys)+'</tr>' for r in rs)+'</tbody></table></div>'
    page=f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Disturbance severity | BayouWatch</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../../comparative.html">Comparative research</a><h1>Disturbance severity and exposure</h1><p>{html.escape(SCOPE)}</p><p>Source: <a href="https://open-meteo.com/en/docs/historical-weather-api">ECMWF ERA5 via Open-Meteo</a>, CC BY 4.0. <a href="../../../landscape.html">Regional event documentation</a>.</p><h2>Weather exposure by regional grid cell</h2>{table(short,["event","cell","rain_mm","minimum_c","maximum_c","hours_at_or_below_0c","hours_at_or_above_35c","max_hourly_wind_ms","max_hourly_gust_ms","quarter_rain_mm","rain_anomaly_mm","temperature_anomaly_c"])}<h2>Independent gauge and flood evidence</h2>{table([{"event":e["id"],"gauge":e["gauge"]["status"],"complete series":sum(r["max_daily_mean"] is not None for r in e["gauge"]["rows"]),"inundation":e["inundation"]} for e in eventrows],["event","gauge","complete series","inundation"])}<h2>Weather-assisted unseen-event predictions</h2><p>{html.escape(MODEL_SCOPE)}</p>{table(rows,["event","axis","model","status","n","rmse","skill_vs_training_mean","rmse_change_vs_landscape"])}<p><a href="severity.csv">Weather severity (CSV)</a> · <a href="models.csv">Holdout comparison (CSV)</a> · <a href="report.json">Source provenance, gauge details and methods (JSON)</a></p></main></body></html>"""
    (out/"index.html").write_text(page,encoding="utf-8")
    print("Severity report",len(weather),"events",len(rows),"model rows",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--baseline",action="store_true");p.add_argument("--event",choices=list(WINDOWS));p.add_argument("--report",action="store_true");a=p.parse_args()
    if a.baseline:collect_baseline()
    if a.event:collect_event(a.event)
    if a.report:build()
if __name__=="__main__":main()
