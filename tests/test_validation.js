const {test}=require("node:test"),assert=require("node:assert/strict");
const {rank,rho}=require("../assets/validation.js");
test("rank averages ties",()=>assert.deepEqual(rank([3,1,1]),[3,1.5,1.5]));
test("spearman monotone and constant",()=>{assert.equal(rho([1,2,3],[3,2,1]),-1);assert.equal(rho([1,1],[2,3]),null);});
