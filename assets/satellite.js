"use strict";
const dir="data/satellite/clear-creek/";
const by=id=>document.getElementById(id);
const load=async url=>{const r=await fetch(url);if(!r.ok)throw Error("Unavailable: "+url);return r.json();};
const fmt=n=>Number.isFinite(n)?n.toFixed(3):"—";
let manifest,map,points,streams,version=0;
function table(parent,headers,rows){
 const t=document.createElement("table"),head=t.createTHead().insertRow();
 for(const h of headers){const a=document.createElement("th");a.textContent=h;head.append(a);}
 const body=t.createTBody();for(const row of rows){const tr=body.insertRow();for(const v of row)tr.insertCell().textContent=v;}
 const wrap=document.createElement("div");wrap.style.overflowX="auto";wrap.append(t);parent.replaceChildren(wrap);
}
function color(v,key){const x=Math.max(0,Math.min(1,key==="ndvi"||key==="nbr"?(v+1)/2:v));return key==="water"?`hsl(205 75% ${90-55*x}%)`:`hsl(${15+125*x} 70% 39%)`;}
async function update(){
 const seq=++version,p=by("quarter").value,key=by("metric").value,e=manifest.periods[p];
 if(points)points.clearLayers();
 by("sat-downloads").replaceChildren();by("sat-summary").replaceChildren();by("sat-cdr").replaceChildren();
 by("sat-status").textContent=p+": "+e.status.replaceAll("_"," ")+" · "+e.scenes.length+" selected / "+e.eligible_scenes+" eligible scenes";
 by("sat-legend").textContent=key==="water"?"Light to dark blue: 0–1 QA water frequency":key==="cdr"?"Red to green: resistance proxy 0–1":"Red to green: index −1 to +1";
 if(e.status!=="sampled")return;
 const rows=Object.entries(e.summary).map(([zone,s])=>[zone.replaceAll("_"," "),fmt(s.ndvi.mean),s.ndvi.n,fmt(s.nbr.mean),s.nbr.n,fmt(s.water.mean),s.water.n]);
 table(by("sat-summary"),["Zone","NDVI","n","NBR","n","QA water","n"],rows);
 by("sat-cdr").textContent="CDR: "+e.cdr.status.replaceAll("_"," ")+" ("+e.cdr.baseline_quarters+" archived baseline quarters).";
 if(e.cdr.status==="experimental"){
 const el=document.createElement("div");by("sat-cdr").append(el);
 table(el,["NDVI/NBR weights","Zone","Mean R","n"],Object.entries(e.cdr).filter(([k])=>k.includes("/")).flatMap(([k,s])=>Object.entries(s).map(([z,v])=>[k,z,fmt(v.mean),v.n])));
 }
 for(const [name,path] of [["Sample archive (NPZ)",e.archive],["Block map (GeoJSON)",e.map],["Source manifest","manifest.json"],["Stream network","flowlines.geojson"]]){
 if(!path)continue;const a=document.createElement("a");a.href=dir+path;a.download="";a.textContent=name+" ";by("sat-downloads").append(a,document.createTextNode(" · "));
 }
 if(!e.map)return;
 try{const data=await load(dir+e.map);if(seq!==version)return;
 let count=0;
 L.geoJSON(data,{filter:f=>Number.isFinite(f.properties[key]?.mean),pointToLayer:(f,ll)=>{const v=f.properties[key];count++;return L.circleMarker(ll,{radius:5,color:color(v.mean,key),fillOpacity:.8,weight:1}).bindTooltip(`${key}: ${fmt(v.mean)} | ${v.n}/${f.properties.samples} samples`);}}).addTo(points);
 if(!count)by("sat-status").textContent+=" · No eligible samples for this layer.";
 }catch(err){if(seq===version)by("sat-status").textContent+=" · Map file unavailable.";}
}
(async()=>{
 try{
 map=L.map("sat-map").setView([29.57,-95.2],10);L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png",{attribution:"© OpenStreetMap contributors",maxZoom:18}).addTo(map);
 const boundary=await load("data/watersheds/clear-creek/boundary.geojson");
 map.fitBounds(L.geoJSON(boundary,{style:{color:"#27634b",weight:2,fillOpacity:0.04}}).addTo(map).getBounds());
 points=L.layerGroup().addTo(map);
 try{streams=L.geoJSON(await load(dir+"flowlines.geojson"),{style:{color:"#297c9e",weight:1,opacity:.65}}).addTo(map);}catch{}
 by("streams").onchange=()=>{if(streams){if(by("streams").checked)map.addLayer(streams);else map.removeLayer(streams);}};
 manifest=await load(dir+"manifest.json");const quarters=Object.keys(manifest.periods).sort().reverse();
 if(!quarters.length)throw Error("No archived quarters");
 for(const p of quarters){const opt=document.createElement("option");opt.value=p;opt.textContent=p;by("quarter").append(opt);}
 by("quarter").disabled=false;by("quarter").onchange=update;by("metric").onchange=update;
 table(by("sat-history"),["Quarter","NDVI mean","NBR mean","Valid NDVI samples","CDR","Scenes"],quarters.map(p=>{const e=manifest.periods[p];return [p,fmt(e.summary?.all.ndvi.mean),fmt(e.summary?.all.nbr.mean),e.summary?.all.ndvi.n??"—",fmt(e.cdr?.["0.6/0.4"]?.all.mean),e.scenes.length];}));
 await update();
 }catch(err){by("sat-status").textContent="Satellite archive not yet available. Run the Watershed satellite archive workflow; no values have been fabricated.";}
})();
