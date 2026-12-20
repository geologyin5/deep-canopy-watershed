const {test}=require('node:test');
const assert=require('node:assert/strict');
const {parseCSV,aggregate,completeRain,antecedent,pearson,good}=require('../assets/analysis.js');
test('CSV quotes and escaped quotes',()=>assert.deepEqual(parseCSV('a,b\n"x,y","a""b"\n'),[{a:'x,y',b:'a"b'}]));
test('missing regional cell is not zero',()=>assert.deepEqual(completeRain([{date:'2023-01-01',cell:'a',precipitation_mm:'0'},{date:'2023-01-01',cell:'b',precipitation_mm:'4'},{date:'2023-01-02',cell:'a',precipitation_mm:'1'}],'regional',2),[{date:'2023-01-01',value:2}]));
test('preceding seven days excludes sample day and requires full coverage',()=>{const r=Array.from({length:8},(_,i)=>({date:'2023-01-0'+(i+1),value:i===7?100:1}));const s=[{date:'2023-01-08',value:5,n:1}];assert.equal(antecedent(s,r)[0].rain,7);assert.deepEqual(antecedent(s,r.slice(1)),[]);});
test('same-date replicates aggregated, blank not zero',()=>assert.deepEqual(aggregate([{date:'a',v:'2'},{date:'a',v:'4'},{date:'b',v:''}],r=>r.date,r=>r.v),[{date:'a',value:3,n:2}]));
test('correlation rejects constant and small samples',()=>{assert.equal(pearson([{rain:1,value:2}]),null);assert.equal(pearson([{rain:1,value:2},{rain:1,value:3},{rain:1,value:4}]),null);assert.equal(pearson([{rain:1,value:2},{rain:2,value:4},{rain:3,value:6}]),1);});
test('qualified result excluded',()=>{const r={ResultStatusIdentifier:'Final',ResultMeasureValue:'0',ResultDetectionConditionText:'',MeasureQualifierCode:''};assert.equal(good(r),true);assert.equal(good({...r,MeasureQualifierCode:'<'}),false);assert.equal(good({...r,ResultMeasureValue:''}),false);});
