'use strict';
const $=id=>document.getElementById(id);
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
const envBase='data/environment/clear-creek/', wqBase='data/watersheds/clear-creek/';
let env, wq, gauges, hydro=[],rain=[],quality=[],token=0,pairs=[];
const read=async(path,type='json')=>{const r=await fetch(path,{cache:'no-cache'});if(!r.ok)throw Error('Unavailable: '+path);return r[type]();};
const key=(...a)=>JSON.stringify(a);
const finite=s=>s!==null&&s!==undefined&&String(s).trim()!==''&&Number.isFinite(Number(s));
const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
function options(el,items){const old=el.value;el.replaceChildren(...items.map(([v,l])=>{const o=document.createElement('option');o.value=v;o.textContent=l;return o;}));if(items.some(([v])=>v===old))el.value=old;}
function csvLink(id,url){$(id).hidden=!url;if(url)$(id).href=url;}
function aggregate(rows,getDate,getValue){const by=new Map();for(const r of rows){const d=getDate(r),v=getValue(r);if(!finite(v))continue;if(!by.has(d))by.set(d,[]);by.get(d).push(Number(v));}return [...by].sort((a,b)=>a[0].localeCompare(b[0])).map(([date,v])=>({date,value:mean(v),n:v.length}));}
function completeRain(rows,cell,expected){
  const by=new Map();for(const r of rows){if(!finite(r.precipitation_mm)||Number(r.precipitation_mm)<0)continue;if(cell!=='regional'&&r.cell!==cell)continue;if(!by.has(r.date))by.set(r.date,new Map());by.get(r.date).set(r.cell,Number(r.precipitation_mm));}
  return [...by].filter(([,m])=>m.size===(cell==='regional'?expected:1)).sort((a,b)=>a[0].localeCompare(b[0])).map(([date,m])=>({date,value:mean([...m.values()])}));
}
function antecedent(samples,rainDays){const m=new Map(rainDays.map(d=>[d.date,d.value]));return samples.flatMap(s=>{const d=new Date(s.date+'T00:00:00Z');let sum=0;for(let i=1;i<=7;i++){const past=new Date(d.getTime()-i*86400000).toISOString().slice(0,10);if(!m.has(past))return [];sum+=m.get(past);}return [{date:s.date,rain:sum,value:s.value,n:s.n}];});}
function pearson(data){if(data.length<3)return null;const x=mean(data.map(d=>d.rain)),y=mean(data.map(d=>d.value));let xy=0,xx=0,yy=0;for(const d of data){xy+=(d.rain-x)*(d.value-y);xx+=(d.rain-x)**2;yy+=(d.value-y)**2;}return xx>0&&yy>0?xy/Math.sqrt(xx*yy):null;}
function plot(id,data,{scatter=false,bar=false,unit='',year=null}={}){
 const holder=$(id);holder.replaceChildren();if(!data.length){holder.textContent='No eligible observations for this selection.';return;}
 const ns='http://www.w3.org/2000/svg',s=document.createElementNS(ns,'svg');s.setAttribute('viewBox','0 0 760 255');s.setAttribute('role','img');s.setAttribute('aria-label',scatter?'Rainfall vs water-quality scatterplot':'Historical time series');holder.append(s);
 const add=(tag,attrs,label)=>{const n=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,String(v));if(label!==undefined)n.textContent=label;s.append(n);return n;};
 const ys=data.map(d=>d.value),xs=data.map(d=>scatter?d.rain:Date.parse(d.date+'T00:00:00Z'));
 let lo=bar?0:Math.min(...ys),hi=Math.max(...ys);if(lo===hi){lo-=1;hi+=1;}
 let xmin=scatter?0:Date.UTC(Number(year),0,1),xmax=scatter?Math.max(1,...xs):Date.UTC(Number(year)+1,0,1);
 const x=v=>63+(v-xmin)/(xmax-xmin)*680,y=v=>208-(v-lo)/(hi-lo)*182;
 for(let i=0;i<=4;i++){const val=lo+(hi-lo)*i/4;add('line',{x1:63,x2:743,y1:y(val),y2:y(val),stroke:'#dce6df'});add('text',{x:55,y:y(val)+4,'text-anchor':'end',fill:'#587168','font-size':11},Number(val.toPrecision(4)).toString());}
 add('text',{x:63,y:15,fill:'#587168','font-size':11},unit);
 for(let i=0;i<=4;i++){const val=xmin+(xmax-xmin)*i/4;add('text',{x:x(val),y:235,'text-anchor':i===0?'start':i===4?'end':'middle',fill:'#587168','font-size':11},scatter?val.toFixed(1):new Date(val).toISOString().slice(0,10));}
 if(scatter)add('text',{x:403,y:250,'text-anchor':'middle',fill:'#587168','font-size':11},'Previous 7-day rainfall (mm)');
 data.forEach((d,i)=>{const cx=x(xs[i]),cy=y(d.value);let n=bar?add('rect',{x:cx,y:cy,width:Math.max(1,680/366),height:Math.max(.3,208-cy),fill:'#347e75'}):add('circle',{cx,cy,r:scatter?4:2.3,fill:'#347e75','fill-opacity':.85});const title=document.createElementNS(ns,'title');title.textContent=d.date+' · '+d.value.toPrecision(5)+' '+unit+(scatter?' · '+d.rain.toFixed(2)+' mm':'');n.append(title);});
}
const hk=r=>key(r.location,r.parameter,r.series,r.unit);
const qk=r=>key(r.CharacteristicName,r.ResultSampleFractionText,r['ResultMeasure/MeasureUnitCode'],r.ActivityMediaName);
function good(r){return r.ResultStatusIdentifier==='Final'&&!r.ResultDetectionConditionText&&!r.MeasureQualifierCode&&finite(r.ResultMeasureValue);}
function renderQualityOptions(){const rows=quality.filter(r=>r.MonitoringLocationIdentifier===$('quality-station').value&&good(r));let series=[...new Set(rows.map(qk))].sort();options($('quality-series'),series.map(k=>[k,JSON.parse(k).map(v=>v||'Unspecified').join(' · ')]));}
function render(){
 const year=$('analysis-year').value, rainDays=completeRain(rain,$('rain-cell').value,env.rain_cells.length);
 plot('rain-chart',rainDays,{bar:true,unit:'mm/day',year});
 $('rain-summary').textContent=rainDays.length+' complete daily estimates'+(rainDays.length?' · '+rainDays.reduce((a,d)=>a+d.value,0).toFixed(1)+' mm across available days':'')+'.';
 const h=hydro.filter(r=>hk(r)===$('hydro-series').value&&(!$('approved-only').checked||r.approval==='Approved')&&finite(r.value));
 const ha=aggregate(h,r=>r.date,r=>r.value),hu=h[0]?.unit||'';
 plot('hydro-chart',ha,{unit:hu,year});$('hydro-summary').textContent=ha.length+' eligible days · '+h.length+' source records.';
 const q=quality.filter(r=>r.MonitoringLocationIdentifier===$('quality-station').value&&qk(r)===$('quality-series').value&&good(r)),qa=aggregate(q,r=>r.ActivityStartDate,r=>r.ResultMeasureValue),qu=q[0]?.['ResultMeasure/MeasureUnitCode']||'';
 plot('quality-chart',qa,{unit:qu,year});$('quality-summary').textContent=qa.length+' sampled days · '+q.length+' eligible source results.';
 pairs=antecedent(qa,rainDays);
 plot('relationship-chart',pairs,{scatter:true,unit:qu});const r=pearson(pairs);$('correlation').textContent=r===null?'—':r.toFixed(3);$('pair-summary').textContent=pairs.length+' complete paired dates'+(r===null?' · insufficient or constant data for correlation.':'. Descriptive only; no causal or significance inference.');$('pair-download').disabled=!pairs.length;
}
async function loadYear(){
 const current=++token,year=$('analysis-year').value,e=env.years[year],q=wq.years[year];$('analysis-status').textContent='Loading '+year+'…';hydro=[];rain=[];quality=[];pairs=[];$('pair-download').disabled=true;
 for(const id of ['rain-chart','hydro-chart','quality-chart','relationship-chart'])$(id).textContent='Loading…';
 for(const id of ['rain-download','hydro-download','quality-download'])csvLink(id,null);
 $('correlation').textContent='—';$('pair-summary').textContent='';
 try{
  const [h,r,v]=await Promise.all([read(envBase+e.hydrology.file,'text'),read(envBase+e.rainfall.file,'text'),q?read(wqBase+q.file,'text'):Promise.resolve('')]);if(current!==token)return;
  hydro=parseCSV(h);rain=parseCSV(r);quality=v?parseCSV(v):[];
  const gaugeNames=new Map(gauges.features.map(f=>[f.properties.id,f.properties.monitoring_location_name]));
  const hs=[...new Set(hydro.map(hk))].sort();options($('hydro-series'),hs.map(k=>{const [site,parameter,series,unit]=JSON.parse(k);return [k,(gaugeNames.get(site)||site)+' · '+(env.configuration.parameters[parameter]||parameter)+' · '+unit+' · '+series.slice(0,8)]}));
  const qs=[...new Set(quality.map(r=>r.MonitoringLocationIdentifier))].sort();options($('quality-station'),qs.map(s=>[s,s]));renderQualityOptions();
  csvLink('rain-download',envBase+e.rainfall.file);csvLink('hydro-download',envBase+e.hydrology.file);csvLink('quality-download',q?wqBase+q.file:null);
  $('analysis-status').textContent='Retrieved through '+e.through+' · '+(q?'water-quality archive available':'no water-quality archive for this year');render();
 }catch(e){if(current===token){$('analysis-status').textContent=e.message;for(const id of ['rain-chart','hydro-chart','quality-chart','relationship-chart'])$(id).textContent='Archive unavailable.';}}
}
async function init(){
 try{
  [env,wq,gauges]=await Promise.all([read(envBase+'manifest.json'),read(wqBase+'manifest.json'),read(envBase+'gauges.geojson')]);
  const years=Object.keys(env.years).sort().reverse();options($('analysis-year'),years.map(y=>[y,y]));$('analysis-year').disabled=false;
  options($('rain-cell'),[['regional','Mean of all distinct sampled grid cells'],...env.rain_cells.map(c=>[c.id,c.id+' (returned ERA5 cell)'])]);$('archive-scope').textContent=env.rain_cells.length+' distinct returned ERA5 sample cells · '+gauges.features.length+' verified regional USGS gauges.';
  $('analysis-year').onchange=loadYear;for(const id of ['rain-cell','hydro-series','approved-only','quality-series'])$(id).onchange=render;
  $('quality-station').onchange=()=>{renderQualityOptions();render();};
  $('pair-download').onclick=()=>{const context=[$('quality-station').value,...JSON.parse($('quality-series').value),$('rain-cell').value];const quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';const data=['date,antecedent_7day_rain_mm,mean_result,source_record_count,station,characteristic,fraction,unit,media,rain_cell',...pairs.map(p=>[p.date,p.rain,p.value,p.n,...context].map(quote).join(','))].join('\n');const u=URL.createObjectURL(new Blob([data],{type:'text/csv'}));const a=document.createElement('a');a.href=u;a.download='paired-'+$('analysis-year').value+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(u),1000);};
  await loadYear();
 }catch(e){$('analysis-status').textContent=e.message;}
}
if(typeof document!=='undefined')init();
if(typeof module!=='undefined')module.exports={parseCSV,aggregate,completeRain,antecedent,pearson,good};
