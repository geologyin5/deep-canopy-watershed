"use strict";
(() => {
const ROOT="data/", W=ROOT+"watersheds/clear-creek/", E=ROOT+"environment/clear-creek/", S=ROOT+"satellite/clear-creek/", R=ROOT+"reference/clear-creek/", C=ROOT+"cdr-map/clear-creek/", L=ROOT+"landscape/clear-creek/", X=ROOT+"experiments/clear-creek/", P=ROOT+"rainfall/";
const datasets=[
 {id:"rain",name:"Pilot rainfall",path:P+"metadata.json",page:"rainfall",provider:"Open-Meteo / ERA5",kind:"Modeled precipitation"},
 {id:"water",name:"Water quality",path:W+"manifest.json",page:"water-quality",provider:"Water Quality Portal / TCEQ",kind:"Source measurements"},
 {id:"env",name:"Hydrology & regional rainfall",path:E+"manifest.json",page:"analysis",provider:"USGS / Open-Meteo",kind:"Measured flow and modeled precipitation"},
 {id:"sat",name:"Landsat archive",path:S+"manifest.json",page:"satellite",provider:"USGS / Planetary Computer",kind:"Satellite-derived indices"},
 {id:"cdr",name:"CDR resistance",path:C+"manifest.json",page:"cdr-map",provider:"DeepCanopy Studio / Landsat",kind:"Derived experimental estimates"},
 {id:"land",name:"Land cover & events",path:L+"report.json",page:"landscape",provider:"USGS Annual NLCD / Landsat / NWS",kind:"Derived landscape research"},
 {id:"ref",name:"Baseline sensitivity",path:R+"report.json",page:"reference",provider:"DeepCanopy Studio / Landsat",kind:"Derived experimental analysis"},
 {id:"exp",name:"Disturbance experiments",path:X+"report.json",page:"experiments",provider:"DeepCanopy Studio / Landsat",kind:"Derived experimental analysis"},
 {id:"val",name:"Independent validation",path:ROOT+"validation/clear-creek/report.json",page:"validation",provider:"DeepCanopy Studio / source archives",kind:"Derived validation analysis"}
];
const entries=o=>Object.entries(o||{}), list=o=>Array.isArray(o)?o:[], count=n=>n.toLocaleString(), sum=xs=>xs.reduce((a,b)=>a+(Number.isFinite(b)?b:0),0);
function stats(id,d){
 if(!d)return ["Not available","Manifest not published or could not be loaded."];
 const years=entries(d.years),periods=entries(d.periods);
 switch(id){
 case "rain":return [Number.isInteger(d.observation_count)?count(d.observation_count)+" days":"Unknown coverage",d.date_min&&d.date_max?d.date_min+" to "+d.date_max:"Pilot point · missing dates never imputed"];
 case "water":return [count(sum(years.map(([,v])=>v.records)))+" source records",years.length+" retrieved calendar years · "+(d.priority_station_ids?.length??"unknown")+" priority stations"];
 case "env":return [years.length+" archived years",count(sum(years.map(([,v])=>v.hydrology?.records)))+" hydrology records · "+count(sum(years.map(([,v])=>v.rainfall?.records)))+" regional rainfall records"];
 case "sat":return [periods.filter(([,v])=>v.status==="sampled").length+" sampled quarters",periods.length+" resolved quarter entries · not all have valid observations"];
 case "cdr":return [periods.filter(([,v])=>v.map).length+" mapped quarters",periods.length+" evaluation entries · withheld where baseline support is insufficient"];
 case "land":return [list(d.years).length+" land-cover years",list(d.events).filter(v=>v.map).length+" mapped event windows"];
 case "ref":return [list(d.rows).length+" analysis rows","Rows may represent unavailable reference support"];
 case "exp":return [list(d.periods).filter(v=>v.map).length+" evidence maps","Research classifications, not a validated impact assessment"];
 default:return ["Report available","See the detailed validation tool for sample support and results."];
 }
}
function paths(id,d){
 const result=[], add=(label,file,sha)=>{if(typeof file==="string"&&file&&!file.startsWith("/")&&!file.includes("..")&&!file.includes(":"))result.push({label,file,sha});};
 if(!d)return result;
 if(id==="rain"&&Number.isInteger(d.observation_count)&&d.observation_count>0)add("Pilot daily precipitation CSV","daily.csv");
 if(id==="water"){add("WBD boundary","boundary.geojson");add("Station locations","stations.geojson");for(const [y,v] of entries(d.years))add(y+" water-quality CSV",v.file,v.sha256);}
 if(id==="env"){add("USGS gauge locations","gauges.geojson");for(const [y,v] of entries(d.years)){add(y+" hydrology CSV",v.hydrology?.file,v.hydrology?.sha256);add(y+" regional rainfall CSV",v.rainfall?.file,v.rainfall?.sha256);}}
 if(id==="sat"){add("Hydrography","flowlines.geojson");for(const [q,v] of entries(d.periods)){add(q+" sample archive",v.archive,v.sha256);add(q+" indices map",v.map);}}
 if(id==="cdr")for(const [q,v] of entries(d.periods)){add(q+" resistance map",v.map);add(q+" raster",v.raster);}
 if(id==="land"){for(const v of list(d.years))add(v.year+" land cover",v.map);for(const v of list(d.events))add(v.title+" event map",v.map);}
 if(id==="exp"){for(const v of list(d.periods))add(v.quarter+" evidence",v.map);for(const v of list(d.prediction?.periods))add(v.quarter+" prediction evaluation",v.map);}
 return result;
}
const specs={
 ndvi:{id:"sat",page:"satellite",base:S,metric:p=>p.ndvi?.n>0?p.ndvi.mean:null,label:"NDVI",range:[-1,1]},
 nbr:{id:"sat",page:"satellite",base:S,metric:p=>p.nbr?.n>0?p.nbr.mean:null,label:"NBR",range:[-1,1]},
 cdr:{id:"cdr",page:"cdr-map",base:C,metric:p=>p.individual_baseline_n>0?p.individual_baseline_r:null,label:"Resistance R · individual support",range:[0,1]},
 land:{id:"land",page:"landscape",base:L,metric:p=>p.code,label:"Dominant land-cover class",categorical:true},
 event:{id:"land",page:"landscape",base:L,metric:p=>p.score?.n>0?p.score.event_minus_pre:null,label:"Event minus pre-event spectral score",range:[-.25,.25]},
 evidence:{id:"exp",page:"experiments",base:X,metric:p=>p.code,label:"Disturbance evidence class",categorical:true}
};
function layerPeriods(key,d){if(!d||!specs[key])return [];let rows;
 if(key==="land")rows=list(d.years).map(v=>[String(v.year),v.year+"",v]);
 else if(key==="event")rows=list(d.events).map(v=>[v.id,v.title,v]);
 else if(key==="evidence")rows=list(d.periods).map(v=>[v.quarter,v.quarter,v]);
 else rows=entries(d.periods).map(([q,v])=>[q,q,v]);
 return rows.filter(([, ,v])=>typeof v.map==="string"&&v.map&&!v.map.includes("..")&&!v.map.includes(":")&&!v.map.startsWith("/")).sort((a,b)=>b[0].localeCompare(a[0]));
}
if(typeof module!=="undefined")module.exports={stats,paths,layerPeriods,specs};
if(typeof document==="undefined")return;
const el=id=>document.getElementById(id), node=(tag,t)=>{const n=document.createElement(tag);if(t!==undefined)n.textContent=t;return n;}, link=(name,url)=>{const n=node("a",name);n.href=url;return n;};
async function json(path){try{const r=await fetch(path,{cache:"no-store"});if(!r.ok)return null;const d=await r.json();return d&&typeof d==="object"?d:null;}catch{return null;}}
const getDataset=id=>datasets.find(d=>d.id===id);
async function dashboard(){const root=el("archive-dashboard");if(!root)return;const ds=datasets.slice(0,6);const loaded=await Promise.all(ds.map(d=>json(d.path)));root.replaceChildren(...ds.map((d,i)=>{const [v,detail]=stats(d.id,loaded[i]),card=node("article");card.className="archive-tile";card.append(node("b",d.name),node("strong",v),node("small",detail),link("View archive →",d.page+".html"));return card;}));}
async function catalogue(){const root=el("catalogue-content");if(!root)return;const loaded=await Promise.all(datasets.map(d=>json(d.path)));root.replaceChildren(...datasets.map((d,i)=>{const data=loaded[i], [v,detail]=stats(d.id,data),box=node("details");box.append(node("summary",d.name+" · "+v),node("p",d.kind+" · "+d.provider+". "+detail),link("Open detailed explorer →",d.page+".html"));
 if(data){const base=d.path.slice(0,d.path.lastIndexOf("/")+1),files=node("ul");files.className="catalogue-files";const add=(label,url,sha)=>{const li=node("li"),a=link(label,url);a.download="";li.append(a);if(sha)li.append(node("small","SHA-256: "+sha));files.append(li);};
 add("Published manifest / report JSON",d.path);for(const f of paths(d.id,data))add(f.label,base+f.file,f.sha);box.append(files);
 const cite=node("button","Copy archive citation");cite.type="button";cite.className="catalogue-cite";const note=node("p");note.setAttribute("role","status");cite.onclick=async()=>{const citation="DeepCanopy Studio. "+d.name+" [Watershed Observatory archive]. Source: "+d.provider+". Accessed "+new Date().toISOString().slice(0,10)+". "+new URL(d.path,location.href).href;try{await navigator.clipboard.writeText(citation);note.textContent="Citation copied.";}catch{note.textContent=citation;}};box.append(cite,note);}
 return box;}));}
const landColors={11:"#466f9d",12:"#c8e3eb",21:"#e4b9af",22:"#d97565",23:"#b54443",24:"#842e37",31:"#b5aca2",41:"#79a777",42:"#2b6746",43:"#4e875e",52:"#bdad78",71:"#d8cf86",81:"#e6dd68",82:"#b49c43",90:"#638b8d",95:"#9cbdb6"},evidenceColors={1:"#5a8b6d",2:"#aa9268",3:"#8bbf98",4:"#af5d43",5:"#d3a25d",6:"#3d7ea3",7:"#735b84"};
function color(key,v){if(key==="land")return landColors[v]||"#a1a1a1";if(key==="evidence")return evidenceColors[v]||"#a1a1a1";const [lo,hi]=specs[key].range,t=Math.max(0,Math.min(1,(v-lo)/(hi-lo))),a=t<.5?[172,70,45]:[239,231,177],b=t<.5?[239,231,177]:[22,108,77],f=t<.5?t*2:(t-.5)*2;return "rgb("+a.map((c,i)=>Math.round(c+(b[i]-c)*f)).join(",")+")";}
async function explorer(){
 if(!el("portal-map"))return;const status=el("portal-map-status"),ctx=el("portal-context"),period=el("portal-period"),pick=el("portal-layer"),legend=el("portal-legend"),dl=el("portal-download"),detail=el("portal-detail");
 if(typeof globalThis.L==="undefined"){status.textContent="Map library could not load. Use the detailed tools or data catalogue.";ctx.textContent="Map unavailable.";return;}
 const leaf=globalThis.L,map=leaf.map("portal-map",{scrollWheelZoom:false,preferCanvas:true}).setView([29.57,-95.2],10);
 leaf.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png",{attribution:"© OpenStreetMap contributors",maxZoom:18}).addTo(map);
 map.createPane("portalData");map.getPane("portalData").style.zIndex=350;
 const dataGroup=leaf.layerGroup().addTo(map),overlays={},context=[["boundary",W+"boundary.geojson"],["stations",W+"stations.geojson"],["gauges",E+"gauges.geojson"],["streams",S+"flowlines.geojson"]];
 const results=await Promise.all(context.map(([,p])=>json(p)));const absent=[];
 context.forEach(([name],i)=>{const d=results[i];if(!Array.isArray(d?.features)){absent.push(name);return;}
 const g=leaf.geoJSON(d,{style:{color:name==="boundary"?"#173f36":"#2878ad",weight:name==="boundary"?2:1,fill:false},pointToLayer:(f,ll)=>leaf.circleMarker(ll,{radius:5,weight:2,color:name==="gauges"?"#285aab":"#184b32",fillColor:"#fff",fillOpacity:1}),onEachFeature:(f,l)=>{const p=f.properties||{};if(name==="stations"||name==="gauges")l.bindPopup(node("span",name==="stations"?(p.MonitoringLocationName||"Station")+" · "+(p.MonitoringLocationIdentifier||""):(p.monitoring_location_name||"Gauge")+" · "+(p.id||"")));}});
 overlays[name]=g;const cb=document.querySelector('[data-overlay="'+name+'"]');if(cb.checked)g.addTo(map);cb.onchange=()=>{if(cb.checked)g.addTo(map);else map.removeLayer(g);};if(name==="boundary"&&g.getBounds().isValid())map.fitBounds(g.getBounds(),{padding:[16,16]});});
 for(const n of absent)document.querySelector('[data-overlay="'+n+'"]').disabled=true;
 ctx.textContent=absent.length?"Unavailable overlays: "+absent.join(", ")+".":"All context overlays loaded. Station locations do not imply current sampling.";
 let version=0,rows=[],manifest=null;
 function legendItem(value,name,key){const row=node("div");row.className="legend-item";const sw=node("i");sw.style.background=color(key,value);row.append(sw,node("span",name));legend.append(row);}
 function clear(){dataGroup.clearLayers();dl.hidden=true;dl.removeAttribute("href");legend.replaceChildren();}
 async function render(){const token=++version;clear();const k=pick.value,s=specs[k],row=rows.find(r=>r[0]===period.value);if(!s)return;if(!row){status.textContent="No published map for this layer. See the detailed tool for archive readiness.";return;}
 status.textContent="Loading "+row[1]+"…";const d=await json(s.base+row[2].map);if(token!==version)return;if(!Array.isArray(d?.features)){status.textContent="Declared map could not be loaded.";return;}
 const valid=d.features.filter(f=>Number.isFinite(s.metric(f.properties||{})));let labels={};if(k==="land")labels=manifest.land_cover?.classes||{};if(k==="evidence")labels=manifest.labels||{};
 if(s.categorical){for(const v of [...new Set(valid.map(f=>s.metric(f.properties)))].sort((a,b)=>a-b))legendItem(v,labels[v]||"Class "+v,k);}else{const [a,b]=s.range;for(const v of [a,(a+b)/2,b])legendItem(v,v.toFixed(2),k);if(k==="event")legend.append(node("p","Colors clipped at ±0.25; values unchanged."));}
 const style=f=>({pane:"portalData",color:color(k,s.metric(f.properties)),fillColor:color(k,s.metric(f.properties)),weight:.6,fillOpacity:.8});
 leaf.geoJSON({type:"FeatureCollection",features:valid},{pane:"portalData",style,pointToLayer:(f,ll)=>leaf.circleMarker(ll,{...style(f),radius:5}),onEachFeature:(f,l)=>{const v=s.metric(f.properties);l.bindPopup(node("span",s.label+": "+(s.categorical?(labels[v]||v):v.toFixed(4))));}}).addTo(dataGroup);
 dl.href=s.base+row[2].map;dl.hidden=false;status.textContent=row[1]+" · "+valid.length.toLocaleString()+" displayable blocks. "+(valid.length?"Click a block for its value.":"No eligible values; nothing imputed.")+" Download includes the original archived map, not a filtered export.";
 }
 async function switchLayer(){const token=++version;clear();rows=[];manifest=null;period.replaceChildren();period.disabled=true;const k=pick.value,s=specs[k];if(!s){detail.href="water-quality.html";status.textContent="Monitoring context · select an archived research layer to compare.";return;}detail.href=s.page+".html";status.textContent="Checking published archive…";const d=await json(getDataset(s.id).path);if(token!==version)return;manifest=d;rows=layerPeriods(k,d);for(const [id,label] of rows){const o=node("option",label);o.value=id;period.append(o);}period.disabled=!rows.length;await render();}
 pick.onchange=switchLayer;period.onchange=render;await switchLayer();
}
dashboard();catalogue();explorer().catch(()=>{if(el("portal-map-status"))el("portal-map-status").textContent="Map initialization failed. Use the data catalogue or detailed explorers.";});
})();
