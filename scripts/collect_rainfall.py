#!/usr/bin/env python3
"""Incrementally archive Open-Meteo ERA5 historical daily rainfall at one pilot point.

The station is not a delineated watershed; values are gridded reanalysis.
Requires only Python standard library. Missing data is never filled with 0.
"""
import argparse
import csv
import datetime as dt
import io
import json
import math
import os
from pathlib import Path
import tempfile
import urllib.parse
import urllib.request

ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/"data"/"rainfall"
CSV_PATH=DEST/"daily.csv"
META_PATH=DEST/"metadata.json"
LAT=29.54
LON=-95.09
URL="https://archive-api.open-meteo.com/v1/archive"

def validate(day, precipitation):
    try:
        date=dt.date.fromisoformat(day)
        if not isinstance(precipitation,(float,int)) or isinstance(precipitation,bool):
            return None
        value=float(precipitation)
        if not math.isfinite(value) or value < 0:
            return None
    except (ValueError,TypeError,OverflowError):
        return None
    return date.isoformat(),round(value,3)

def parse_payload(payload):
    daily=payload.get("daily",{})
    dates=daily.get("time",[])
    amounts=daily.get("precipitation_sum",[])
    if not isinstance(dates,list) or not isinstance(amounts,list) or len(dates)!=len(amounts):
        raise ValueError("Missing or misaligned daily rainfall arrays")
    out={}
    for day,mm in zip(dates,amounts):
        valid=validate(day,mm)
        if valid is not None:out[valid[0]]=valid[1]
    return out

def load_archive(path=None):
    path = CSV_PATH if path is None else path
    if not path.exists():return {}
    out={}
    with path.open(newline="",encoding="utf-8") as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=["date","precipitation_mm"]:
            raise ValueError("Unexpected rainfall CSV header")
        for row in reader:
            if row["date"] in out:raise ValueError("Duplicate archived date: "+row["date"])
            try:value=float(row["precipitation_mm"])
            except (TypeError, ValueError):raise ValueError("Invalid archived rainfall value")
            valid=validate(row["date"],value)
            if valid is None:raise ValueError("Invalid archived rainfall row")
            out[valid[0]]=valid[1]
    return out

def atomic_write(path,contents):
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w",encoding="utf-8",dir=path.parent,delete=False,newline="") as f:
        temp=f.name
        f.write(contents)
    os.replace(temp,path)

def save_archive(records,cutoff):
    buf=io.StringIO()
    writer=csv.writer(buf,lineterminator="\n")
    writer.writerow(["date","precipitation_mm"])
    for day,value in sorted(records.items()):writer.writerow([day,f"{value:.3f}"])
    atomic_write(CSV_PATH,buf.getvalue())
    metadata={"dataset":"Daily precipitation, pilot point","latitude":LAT,"longitude":LON,
              "location_scope":"single pilot sampling point, not watershed average",
              "source":"Open-Meteo historical archive, ERA5 reanalysis",
              "api":URL,"model":"era5","timezone":"UTC","units":"mm/day",
              "date_min":min(records) if records else None,
              "date_max":max(records) if records else None,
              "observation_count":len(records),
              "collection_cutoff_date":cutoff.isoformat(),
              "missing_values":"omitted, never imputed as zero"}
    atomic_write(META_PATH,json.dumps(metadata,indent=2)+"\n")

def request(start,end):
    args={"latitude":LAT,"longitude":LON,"start_date":start.isoformat(),"end_date":end.isoformat(),
          "daily":"precipitation_sum","timezone":"UTC","models":"era5"}
    url=URL+"?"+urllib.parse.urlencode(args)
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"DeepCanopyWatershed/0.1"}),timeout=80) as response:
        payload=json.load(response)
    if not isinstance(payload,dict) or payload.get("error"):
        raise ValueError("Provider rejected rainfall request")
    return parse_payload(payload)

def missing_ranges(existing,start,end,max_span=30):
    cursor=start
    while cursor<=end:
        if cursor.isoformat() in existing:
            cursor+=dt.timedelta(days=1);continue
        begin=cursor;count=0
        while cursor<=end and cursor.isoformat() not in existing and count<max_span:
            cursor+=dt.timedelta(days=1);count+=1
        yield begin,cursor-dt.timedelta(days=1)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start",type=dt.date.fromisoformat,default=dt.date(2025,1,1))
    parser.add_argument("--end",type=dt.date.fromisoformat)
    parser.add_argument("--backfill-days",type=int,default=120,help="Maximum missing calendar days queried in this run")
    args=parser.parse_args()
    if args.backfill_days<1:parser.error("--backfill-days must be positive")
    # Historical reanalysis can arrive with delay: stop at least 7 days before UTC today.
    cutoff=dt.datetime.now(dt.timezone.utc).date()-dt.timedelta(days=7)
    end=min(args.end or cutoff,cutoff)
    if args.start>end:parser.error("Start must be on/before the available cutoff")
    existing=load_archive()
    budget=args.backfill_days
    # Fill recent gaps first, then oldest gaps, to keep dashboards current while backfilling.
    starts=[(max(args.start,end-dt.timedelta(days=44)),end),(args.start,end)]
    selected=[]
    seen=set()
    for low,high in starts:
        for begin,finish in missing_ranges(existing,low,high):
            for day in (begin+dt.timedelta(days=i) for i in range((finish-begin).days+1)):
                if day not in seen and budget:
                    seen.add(day);selected.append(day);budget-=1
        if not budget:break
    if not selected:
        print("No missing dates in requested interval")
        save_archive(existing,cutoff);return
    # Group selected days into runs of <=30 days, leaving non-selected days intact.
    selected.sort()
    segments=[]
    for day in selected:
        if not segments or day>segments[-1][-1]+dt.timedelta(days=1) or len(segments[-1])==30:segments.append([])
        segments[-1].append(day)
    fetched={}
    for segment in segments:
        result=request(segment[0],segment[-1])
        fetched.update(result)
        print(f"Retrieved {len(result)} observations for {segment[0]}..{segment[-1]}")
    existing.update(fetched)
    save_archive(existing,cutoff)
    print(f"Archive now contains {len(existing)} observations; {len(fetched)} collected this run")

if __name__=="__main__":main()
