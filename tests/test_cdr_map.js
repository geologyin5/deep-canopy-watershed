const {test}=require("node:test"),assert=require("node:assert/strict");
const {readBlock,difference,ramp,weightedSummary}=require("../assets/cdr-map.js");
test("missing is null; zero is valid",()=>{
 assert.equal(readBlock({},"common","baseline","r"),null);
 assert.deepEqual(readBlock({common_baseline_r:0,common_baseline_n:2},"common","baseline","r"),{value:0,n:2});
 assert.deepEqual(readBlock({common_baseline_r:.75,common_baseline_n:2},"common","baseline","deficit"),{value:.25,n:2});
});
test("difference uses common support and correct sign",()=>{
 const p={common_a_r:.8,common_a_n:2,common_b_r:.5,common_b_n:2,individual_a_r:1,individual_a_n:5};
 assert.ok(Math.abs(difference(p,"a","b").value-.3)<1e-12);
 assert.equal(difference({...p,common_b_n:1},"a","b"),null);
 assert.equal(difference(p,"a","absent"),null);
});
test("change count independent of static count; weighted mean and palette clipping",()=>{
 const p={common_baseline_change:-.2,common_baseline_change_n:2,common_baseline_n:4};
 assert.deepEqual(readBlock(p,"common","baseline","change"),{value:-.2,n:2});
 assert.deepEqual(weightedSummary([{value:1,n:3},{value:0,n:1},null]),{mean:.75,n:4});
 assert.equal(ramp(.7,true,.1),ramp(.1,true,.1));
});
