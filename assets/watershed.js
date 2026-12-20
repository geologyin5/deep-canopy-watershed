'use strict';
const $ = id => document.getElementById(id);
const base = 'data/watersheds/clear-creek/';
let manifest, stations, boundary, map, markers, selected, rows = [], generation=0;
const read = async (path, type='json') => {
  const response = await fetch(base+path,{cache:'no-cache'});
  if (!response.ok) throw Error('Archive unavailable: '+path);
  return response[type]();
};
function parseCSV(text) {
  const records=[]; let record=[], value='', quoted=false;
  for(let i=0;i<text.length;i++){
    const c=text[i];
    if(c==='"'){
      if(quoted&&text[i+1]==='"'){value+='"';i++;}
      else quoted=!quoted;
    } else if(c===','&&!quoted){record.push(value);value='';}
    else if(c==='\n'&&!quoted){record.push(value.replace(/\r$/,''));records.push(record);record=[];value='';}
    else value+=c;
  }
  if(quoted)throw Error('Malformed CSV');
  if(record.length||value){record.push(value);records.push(record);}
  const header=records.shift()||[];
  return records.filter(r=>r.length===header.length).map(r=>Object.fromEntries(header.map((h,i)=>[h,r[i]])));
}
function element(tag,text,attrs={}){const n=document.createElement(tag);n.textContent=text;for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);return n;}
function options(select,items){select.replaceChildren(...items.map(([v,label])=>element('option',label,{value:v})));}
function stationName(f){return f.properties.MonitoringLocationName+' · '+f.properties.MonitoringLocationIdentifier;}
function renderStations(){
  const visible=stations.features.filter(f=>!$('priority').checked||f.properties.plan_priority);
  $('station-count').textContent=visible.length.toLocaleString();
  const old=selected;
  options($('station'),visible.map(f=>[f.properties.MonitoringLocationIdentifier,stationName(f)]));
  if(visible.some(f=>f.properties.MonitoringLocationIdentifier===old)) $('station').value=old;
  if(markers){
    markers.clearLayers();
    visible.forEach(f=>{
      const [x,y]=f.geometry.coordinates;
      const p=f.properties;
      const marker=L.circleMarker([y,x],{radius:p.plan_priority?7:4,color:p.plan_priority?'#18483d':'#6b7778',fillColor:p.plan_priority?'#f1b86b':'#a9bcb6',fillOpacity:.85,weight:2});
      marker.bindTooltip(element('span',stationName(f)));
      marker.on('click',()=>{$('station').value=p.MonitoringLocationIdentifier;renderStation();});
      marker.addTo(markers);
    });
  }
  renderStation();
}
function renderStation(){
  selected=$('station').value;
  const f=stations.features.find(f=>f.properties.MonitoringLocationIdentifier===selected);
  if(!f){$('station-name').textContent='No station selected';return;}
  const p=f.properties;
  $('station-name').textContent=p.MonitoringLocationName;
  $('station-meta').textContent=[selected,p.OrganizationFormalName,p.MonitoringLocationTypeName,p.HorizontalCoordinateReferenceSystemDatumName||'Datum unspecified'].join(' · ');
  $('station-source').href='https://waterqualitydata.epa.gov/provider/'+encodeURIComponent(p.ProviderName)+'/'+encodeURIComponent(p.OrganizationIdentifier)+'/'+encodeURIComponent(selected)+'/';
  $('station-scope').textContent=p.plan_priority?'Priority station listed in the H-GAC modeling QAPP; included in the pilot result archive.':'Regional surface-water station; not yet included in the pilot historical result archive.';
  if(map){const [x,y]=f.geometry.coordinates;map.panTo([y,x]);}
  const old=$('year').value, available=Object.entries(manifest.years).filter(([y,a])=>a.groups.some(g=>g.station===selected)).sort((a,b)=>b[0]-a[0]);
  options($('year'),available.map(([year])=>[year,year]));
  if(available.some(([year])=>year===old))$('year').value=old;
  loadYear();
}
function group(r){return JSON.stringify([r.CharacteristicName,r.ResultSampleFractionText,r['ResultMeasure/MeasureUnitCode']]);}
async function loadYear(){
  const id=++generation, y=$('year').value, station=selected;
  rows=[];$('results').replaceChildren();$('record-count').textContent='—';$('parameter').replaceChildren();
  $('result-download').hidden=true;
  if(!y){$('result-status').textContent='No archived source results for this station.';return;}
  $('result-status').textContent='Loading source records…';
  try{
    const entry=manifest.years[y];
    const raw=await read(entry.file,'text');
    if(id!==generation)return;
    rows=parseCSV(raw).filter(r=>r.MonitoringLocationIdentifier===station);
    const groups=[...new Set(rows.map(group))].sort();
    options($('parameter'),groups.map(g=>[g,JSON.parse(g).map((s,i)=>s||['Unspecified characteristic','unspecified fraction','unspecified unit'][i]).join(' · ')]));
    $('result-download').href=base+entry.file;$('result-download').hidden=false;
    renderResults();
  }catch(e){if(id===generation)$('result-status').textContent=e.message;}
}
function renderResults(){
  const filtered=rows.filter(r=>group(r)===$('parameter').value).sort((a,b)=>b.ActivityStartDate.localeCompare(a.ActivityStartDate));
  $('record-count').textContent=filtered.length.toLocaleString();
  $('result-status').textContent=filtered.length?'Showing '+Math.min(100,filtered.length)+' of '+filtered.length+' source records (most recent first). Download the full year CSV for research.':'No data for this selection.';
  $('results').replaceChildren(...filtered.slice(0,100).map(r=>{
    const row=document.createElement('tr');
    for(const value of [r.ActivityStartDate,r.ResultMeasureValue||'Not reported',r['ResultMeasure/MeasureUnitCode']||'Unspecified',r.ResultDetectionConditionText||'Not reported',r.MeasureQualifierCode||'Not reported',r.ResultStatusIdentifier||'Not reported',r.ActivityMediaName||'Not reported']) row.append(element('td',value));
    return row;
  }));
}
async function init(){
  try{
    [manifest,stations,boundary]=await Promise.all([read('manifest.json'),read('stations.geojson'),read('boundary.geojson')]);
    $('coverage').textContent=Object.keys(manifest.years).length+' retrieved calendar years · '+manifest.priority_station_ids.length+' priority stations · updated '+manifest.updated_utc.slice(0,10)+' UTC';
    $('boundary-name').textContent=boundary.features[0].properties.name+' (HUC10 '+manifest.huc10+')';
    $('station').addEventListener('change',renderStation);
    $('priority').addEventListener('change',renderStations);
    $('year').addEventListener('change',loadYear);
    $('parameter').addEventListener('change',renderResults);
    if(window.L){
      map=L.map('map',{scrollWheelZoom:false});
      L.tileLayer('https://tile.openstreetmap.org/{z}/{x}/{y}.png',{maxZoom:19,attribution:'© OpenStreetMap contributors'}).addTo(map);
      const shape=L.geoJSON(boundary,{style:{color:'#23695e',weight:2,fillOpacity:.07}}).addTo(map);
      markers=L.layerGroup().addTo(map);
      map.fitBounds(shape.getBounds(),{padding:[12,12]});
      $('reset').addEventListener('click',()=>map.fitBounds(shape.getBounds(),{padding:[12,12]}));
    } else {$('map').textContent='Map library unavailable. Station and result selectors remain usable.';}
    renderStations();
  }catch(e){$('coverage').textContent=e.message+'. Run the Watershed station and water-quality archive workflow.';$('map').textContent='No verified geographic archive available yet.';$('result-status').textContent='No source results available.';}
}
init();
