"use strict";
const dir="data/cdr-map/clear-creek/";
const el=id=>document.getElementById(id);
const finite=Number.isFinite;
const fmt=(v,n=4)=>finite(v)?v.toFixed(n):"—";
const count=v=>Number.isInteger(v)?v.toLocaleString():"—";
const get=async url=>{const r=await fetch(url);if(!r.ok)throw Error("Unavailable: "+url);return r.json();};
const node=(tag,text)=>{const x=document.createElement(tag);if(text!==undefined)x.textContent=text;return x;};
function selectValues(id,values,preferred){
 const sel=el(id),old=sel.value;
 sel.replaceChildren(...values.map(([key,label])=>{const o=node("option",label);o.value=key;return o;}));
 if(values.some(([k])=>k===old))sel.value=old;
 else if(values.some(([k])=>k===preferred))sel.value=preferred;
 sel.disabled=!values.length;
}
function readBlock(p,support,key,metric){
 const prefix=support+"_"+key;
 const v=p[prefix+(metric==="change"?"_change":"_r")];
 const n=p[prefix+(metric==="change"?"_change_n":"_n")];
 if(!finite(v)||!Number.isInteger(n)||n<=0)return null;
 return {value:metric==="deficit"?1-v:v,n};
}
function difference(p,a,b){
 const x=readBlock(p,"common",a,"r"),y=readBlock(p,"common",b,"r");
 return x&&y&&x.n===y.n?{value:x.value-y.value,n:x.n}:null;
}
function rgb(a,b,t){return "rgb("+a.map((v,i)=>Math.round(v+(b[i]-v)*t)).join(",")+")";}
function ramp(v,signed,extent,deficit=false){
 if(signed){const t=Math.max(-1,Math.min(1,v/extent));return t<0?rgb([248,246,235],[166,60,47],-t):rgb([248,246,235],[17,112,98],t);}
 const t=Math.max(0,Math.min(1,deficit?1-v:v));return t<.5?rgb([161,57,45],[239,223,151],t*2):rgb([239,223,151],[28,117,86],(t-.5)*2);
}
function weightedSummary(values){
 let n=0,sum=0;for(const v of values){if(v){n+=v.n;sum+=v.value*v.n;}}
 return {n,mean:n?sum/n:null};
}
let report,maps=[],layers=[],boundary,streams,stations,seq=0,current=null,exported=null;
function label(id){const w=report.config.windows.find(w=>w.id===id);return w?w.start+"–"+w.end:id;}
function toggleLink(id,path){const a=el(id);a.hidden=!path;if(path)a.href=dir+path;else a.removeAttribute("href");}
function legends(id,signed,extent,deficit){
 const parent=el(id);parent.replaceChildren();
 const ticks=signed?[-extent,-extent/2,0,extent/2,extent]:[0,.25,.5,.75,1];
 for(const v of ticks){const span=node("span");const i=node("i");i.style.background=ramp(v,signed,extent,deficit);span.append(i,document.createTextNode(fmt(v,2)));parent.append(span);}
 if(signed&&extent<1)parent.append(node("span","Colors clipped at ±"+extent.toFixed(2)+"; numeric values unchanged."));
}
function initMap(id,i){
 const map=L.map(id,{preferCanvas:true}).setView([29.57,-95.2],10);
 L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png",{attribution:"© OpenStreetMap contributors",maxZoom:18}).addTo(map);
 // Separate layer groups keep contextual features above the data.
 map.createPane("cdrBlocks");map.getPane("cdrBlocks").style.zIndex=350;
 layers[i]={data:L.layerGroup().addTo(map),boundary:L.layerGroup().addTo(map),streams:L.layerGroup().addTo(map),stations:L.layerGroup().addTo(map)};
 if(boundary){const b=L.geoJSON(boundary,{style:{color:"#193d36",weight:2,fill:false}}).addTo(layers[i].boundary);map.fitBounds(b.getBounds(),{padding:[15,15]});}
 if(streams)L.geoJSON(streams,{style:{color:"#267eac",weight:1.2,opacity:.65}}).addTo(layers[i].streams);
 if(stations)L.geoJSON(stations,{pointToLayer:(f,ll)=>{
  const p=f.properties||{},tip=node("span",(p.MonitoringLocationName||"Monitoring station")+" · "+(p.MonitoringLocationIdentifier||""));
  return L.circleMarker(ll,{radius:5,color:"#153d38",weight:1.7,fillColor:"#fff",fillOpacity:.95}).bindTooltip(tip);
 }}).addTo(layers[i].stations);
 map.on("moveend",()=>{
  if(el("map-view").value==="single")return;
  const other=maps[1-i];if(!other)return;
  if(other.getZoom()!==map.getZoom()||other.getCenter().distanceTo(map.getCenter())>1)other.setView(map.getCenter(),map.getZoom(),{animate:false});
 });return map;
}
function overlays(){
 maps.forEach((map,i)=>{for(const [name,id] of [["stations","map-stations"],["streams","map-streams"]]){
  if(el(id).checked)map.addLayer(layers[i][name]);else map.removeLayer(layers[i][name]);
 }});
}
function readyTable(q){
 const body=el("map-ready");body.replaceChildren();
 for(const w of report.config.windows){const r=report.readiness[q]?.[w.id],tr=node("tr");
  for(const val of [label(w.id),r?r.resolved+"/"+r.total:"—",r?.sampled??"—",w.min_obs,count(r?.eligible_centers),r?.status?.replaceAll("_"," ")||"unavailable"])tr.append(node("td",String(val)));
  body.append(tr);
 }
}
function draw(i,features,access,signed,extent,deficit,caption){
 if(layers[i])layers[i].data.clearLayers();
 const values=features.map(f=>access(f.properties));
 if(maps[i]){
 const layer=L.geoJSON({type:"FeatureCollection",features},{pane:"cdrBlocks",filter:f=>!!access(f.properties),
 style:f=>{const v=access(f.properties);return {color:ramp(v.value,signed,extent,deficit),fillColor:ramp(v.value,signed,extent,deficit),weight:.6,fillOpacity:.78};},
 onEachFeature:(f,l)=>{const v=access(f.properties);l.bindTooltip(node("span",caption+" "+fmt(v.value)+" · "+count(v.n)+"/"+count(f.properties.candidate_n)+" centers"));}});
 layer.addTo(layers[i].data);}
 const summary=weightedSummary(values);
 el("map-summary-"+(i?"b":"a")).textContent=summary.n?caption+": "+fmt(summary.mean)+" · "+count(summary.n)+" valid sample centers":"No eligible map samples for this selection.";
}
function viewSettings(){
 const mode=el("map-view").value;
 el("map-b").disabled=mode==="single";el("map-support").disabled=mode!=="single";
 if(mode!=="single")el("map-support").value="common";
 el("map-metric").disabled=mode==="difference";if(mode==="difference")el("map-metric").value="r";
 el("map-scale").disabled=mode!=="difference"&&el("map-metric").value!=="change";
 const single=mode==="single";el("map-right-panel").hidden=single;el("map-pair").classList.toggle("single",single);
 requestAnimationFrame(()=>{maps.forEach((map,i)=>{if(!i||!single)map.invalidateSize({pan:false});});if(!single&&maps.length===2)maps[1].setView(maps[0].getCenter(),maps[0].getZoom(),{animate:false});});
}
function quarterChoices(){
 const y=el("map-year").value;
 selectValues("map-quarter",Object.keys(report.periods).filter(p=>p.startsWith(y+"-")).sort().reverse().map(p=>[p,p.slice(-2)]));render();
}
async function render(){
 viewSettings();
 const token=++seq,p=el("map-quarter").value,a=el("map-a").value,b=el("map-b").value,mode=el("map-view").value,
 metric=el("map-metric").value,support=el("map-support").value,extent=Number(el("map-scale").value);
 const entry=report.periods[p];current=null;exported=null;el("map-export").disabled=true;toggleLink("map-raster",null);toggleLink("map-raw",null);
 const signed=metric==="change",deficit=metric==="deficit",title=metric==="change"?"Same-season ΔR":deficit?"Normalized deficit":"Resistance R";
 el("map-title-a").textContent=label(a)+" · "+title;
 el("map-title-b").textContent=mode==="difference"?label(a)+" minus "+label(b)+" · ΔR":label(b)+" · "+title;
 legends("map-legend-a",signed,extent,deficit);legends("map-legend-b",signed||mode==="difference",extent,deficit);
 draw(0,[],()=>null,signed,extent,deficit,title);
 draw(1,[],()=>null,signed,extent,deficit,title);
 readyTable(p.slice(-1));
 if(!entry){el("map-status").textContent="No post-2013 archived target quarters yet.";return;}
 if(!entry.map){el("map-status").textContent=p+" · "+entry.status.replaceAll("_"," ") +". Map estimates are withheld until eligible reference years exist.";return;}
 el("map-status").textContent="Loading "+p+"…";
 try{
 const data=await get(dir+entry.map);if(token!==seq)return;
 const left=f=>readBlock(f,support,a,metric);
 const right=f=>mode==="difference"?difference(f,a,b):readBlock(f,support,b,metric);
 draw(0,data.features,left,signed,extent,deficit,title);
 if(mode!=="single")draw(1,data.features,right,signed||mode==="difference",extent,deficit,mode==="difference"?"A − B":title);
 const filtered=data.features.flatMap(f=>{const v=left(f.properties),w=mode==="single"?null:right(f.properties);return v||w?[{type:"Feature",geometry:f.geometry,
 properties:{block_id:f.properties.block_id,candidate_n:f.properties.candidate_n,quarter:p,previous:entry.previous,metric,view:mode,support,reference_a:a,reference_b:mode==="single"?null:b,left_value:v?.value??null,left_n:v?.n??0,right_value:w?.value??null,right_n:w?.n??0}}]:[];});
 exported={type:"FeatureCollection",features:filtered,metadata:{source_manifest_sha256:report.manifest_sha256,quarter:p,previous:entry.previous,metric,view:mode,support,reference_a:a,reference_b:mode==="single"?null:b}};current=p;
 const detail=mode==="single"?support+" reference support":"all-four common support";
 el("map-status").textContent=p+" · "+detail+(metric==="change"?" · compared with "+(entry.previous||"no earlier archived same-season quarter"):"")+(filtered.length?" · "+count(filtered.length)+" displayed blocks.":" · No eligible blocks for selected reference or comparison.");
 if(filtered.length)el("map-export").disabled=false;
 toggleLink("map-raster",entry.raster);toggleLink("map-raw",entry.map);
 }catch(e){if(token===seq)el("map-status").textContent="Map file unavailable. No numeric values have been displayed.";}
}
async function start(){
 try{
 const [m,b,s,f]=await Promise.all([get(dir+"manifest.json"),get("data/watersheds/clear-creek/boundary.geojson").catch(()=>null),
 get("data/watersheds/clear-creek/stations.geojson").catch(()=>null),get("data/satellite/clear-creek/flowlines.geojson").catch(()=>null)]);
 report=m;boundary=b;streams=f;
 if(s)stations={type:"FeatureCollection",features:s.features.filter(x=>x.properties?.plan_priority)};
 if(window.L){el("map-right-panel").hidden=false;el("map-pair").classList.remove("single");maps=[initMap("map-left",0),initMap("map-right",1)];overlays();}
 else {el("map-left").textContent="Map tiles unavailable; data and export controls remain available.";el("map-right").textContent="Map tiles unavailable.";}
 const windows=report.config.windows.map(w=>[w.id,label(w.id)]);
 selectValues("map-a",windows,windows[0][0]);selectValues("map-b",windows,report.config.primary);
 selectValues("map-year",[...new Set(Object.keys(report.periods).map(p=>p.slice(0,4)))].sort().reverse().map(y=>[y,y]));
 el("map-year").onchange=quarterChoices;
 for(const id of ["map-quarter","map-view","map-metric","map-a","map-b","map-support","map-scale"])el(id).onchange=render;
 for(const id of ["map-stations","map-streams"])el(id).onchange=overlays;
 el("map-export").onclick=()=>{if(!exported||!current)return;const u=URL.createObjectURL(new Blob([JSON.stringify(exported)],{type:"application/geo+json"}));const a=node("a");a.href=u;a.download="cdr-"+current+"-display.geojson";a.click();setTimeout(()=>URL.revokeObjectURL(u),1000);};
 quarterChoices();
 }catch(err){el("map-status").textContent="CDR map archive unavailable. It is generated automatically after archive publication.";}
}
if(typeof document!=="undefined")start();
if(typeof module!=="undefined")module.exports={readBlock,difference,ramp,weightedSummary};
