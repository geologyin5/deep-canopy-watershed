"use strict";
const test=require("node:test"),assert=require("node:assert/strict");
const {selectRows,eligible,segments,csv}=require("../assets/research-workbench.js");
const row=(quarter,extra={})=>({quarter,zone:"all",reference:"ref",support:"individual",status:"ready",n:10,mean:.9,...extra});
test("filters reference, season, zone, support and years",()=>{const rows=[row("2020-Q3"),row("2021-Q3"),row("2020-Q2"),row("2020-Q3",{zone:"within_100m"}),row("2020-Q3",{support:"common"}),row("2020-Q3",{reference:"other"})];assert.deepEqual(selectRows({rows},{reference:"ref",quarter:"3",zone:"all",support:"individual",from:2020,to:2020}),[rows[0]]);});
test("missing and invalid values cannot become resistance",()=>{assert.equal(eligible(row("2020-Q3",{mean:null})),false);assert.equal(eligible(row("2020-Q3",{status:"pending"})),false);assert.equal(eligible(row("2020-Q3",{n:0})),false);assert.equal(eligible(row("2020-Q3",{mean:0})),true);});
test("does not connect across unavailable or missing years",()=>{const r=[row("2020-Q3"),row("2021-Q3",{mean:null}),row("2022-Q3"),row("2024-Q3"),row("2025-Q3")];assert.deepEqual(segments(r).map(s=>s.length),[1,1,2]);});
test("CSV preserves nulls and zero separately",()=>{const text=csv([row("2020-Q3",{mean:0}),row("2021-Q3",{n:0,mean:null,status:"pending"})]);assert.match(text,/"10","0",,,/);assert.match(text,/"pending","0",,,,/);});
