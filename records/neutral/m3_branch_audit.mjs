#!/usr/bin/env node
// Evidence only; no production solver or dependency.
// Reproduce from compact archived inputs:
//   node records/neutral/m3_branch_audit.mjs
// Also rescan/hash the original /private/tmp .dat files, if retained:
//   node records/neutral/m3_branch_audit.mjs --raw
// Consolidated from the already executed read-only awk/functions.exec audit.
// Parent reran --raw successfully after the audit; see m3_branch_audit.md.
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
import assert from "node:assert/strict";

const input = JSON.parse(readFileSync(new URL("./m3_branch_audit_inputs.json", import.meta.url), "utf8"));
const raw = process.argv.includes("--raw");
assert(process.argv.slice(2).every(x => x === "--raw"), "Unknown option");

function plgndr(l, m, x) {
  let pmm = 1, fact = 1;
  const ss = Math.sqrt((1-x)*(1+x));
  for (let i=1; i<=m; i++) { pmm *= -fact*ss; fact += 2; }
  if (l === m) return pmm;
  let pmp1 = x*(2*m+1)*pmm;
  if (l === m+1) return pmp1;
  let pll;
  for (let ll=m+2; ll<=l; ll++) {
    pll = ((2*ll-1)*x*pmp1-(ll+m-1)*pmm)/(ll-m);
    pmm = pmp1; pmp1 = pll;
  }
  return pll;
}
function binom(n, k) {
  let a=1;
  for (let i=1; i<=k; i++) a=a*(n-i+1)/i;
  return a;
}
function splitBernstein(b) {
  const a=b.slice(), left=[a[0]], right=[a[a.length-1]];
  for (let n=b.length-1; n>=1; n--) {
    for (let j=0; j<n; j++) a[j]=0.5*(a[j]+a[j+1]);
    left.push(a[0]); right.push(a[n-1]);
  }
  return [left,right.reverse()];
}
function positiveBernstein(b, depth=0) {
  const lo=Math.min(...b), hi=Math.max(...b);
  if (lo>0) return {lower:lo,depth,failed:false};
  if (hi<=0 || depth>=24) return {lower:lo,depth,failed:true};
  const [l,r]=splitBernstein(b);
  const x=positiveBernstein(l,depth+1), y=positiveBernstein(r,depth+1);
  return {lower:Math.min(x.lower,y.lower),depth:Math.max(x.depth,y.depth),failed:x.failed||y.failed};
}
function firstFluidReconstruction(model) {
  const [m,,,jmax,kmax]=model.meta;
  const [r,mu,written]=model.firstFluid, x=r/model.re;
  let value=0;
  for (let k=0; k<=kmax; k++)
    for (let j=0; j<=jmax; j++)
      value += model.coefficients[k*(jmax+1)+j]*Math.pow(x,m+2*(j+k))
        *plgndr(m+2*k,m,mu)/plgndr(m,m,0);
  return Math.abs(value/written-1);
}
function radialCertificate(model) {
  const [m,,,jmax,kmax]=model.meta, degree=jmax+kmax;
  const c0=model.coefficients[0], norm=plgndr(m,m,0);
  let lower=Infinity, depth=0, failures=0;
  assert(c0>0 && Number.isFinite(c0));
  for (const [mu,,outer] of model.rays) {
    assert(outer>0 && model.re>0, "Missing first-vacuum bound");
    const a=Array(degree+1).fill(0);
    for (let k=0; k<=kmax; k++) {
      const angular=plgndr(m+2*k,m,mu)/(norm*Math.pow(1-mu*mu,m/2));
      for (let j=0; j<=jmax; j++)
        a[j+k] += model.coefficients[k*(jmax+1)+j]*angular/c0;
    }
    // delta_U = c0*x^m*(1-mu^2)^(m/2)*Q(t), t=x^2.
    // On [0,T], power coefficients a_k become Bernstein coefficients
    // b_j = sum_{k<=j} a_k*T^k*C(j,k)/C(degree,k).
    const T=Math.pow(outer/model.re,2), b=[];
    for (let j=0; j<=degree; j++) {
      let z=0;
      for (let k=0; k<=j; k++) z += a[k]*Math.pow(T,k)*binom(j,k)/binom(degree,k);
      b.push(z);
    }
    const result=positiveBernstein(b);
    lower=Math.min(lower,result.lower); depth=Math.max(depth,result.depth);
    if (result.failed) failures++;
  }
  return {lowerBound:lower,depth,failures};
}
function rawScan(model) {
  const bytes=readFileSync(model.path);
  assert.equal(createHash("sha256").update(bytes).digest("hex"),model.sourceSha256,"Raw file changed");
  let fluid=0,lo=Infinity,hi=-Infinity,bad=0,changes=0,lastMu=-1,previous=0;
  for (const line of bytes.toString("utf8").split("\n")) {
    if (line.startsWith("#") || !line.trim()) continue;
    const x=line.trim().split(/\s+/).map(Number);
    if (x.length!==9 || !(x[2]>0)) continue;
    fluid++; lo=Math.min(lo,x[3]); hi=Math.max(hi,x[3]); if (x[3]<=0) bad++;
    if (x[1]!==lastMu) {previous=0; lastMu=x[1];}
    if (previous*x[3]<0) changes++;
    previous=x[3];
  }
  assert.equal(fluid,model.nodalScan.fluidPoints);
  assert.equal(bad,0); assert.equal(changes,0);
  assert(Math.abs(lo/model.nodalScan.minDeltaU-1)<1e-8);
  assert(Math.abs(hi/model.nodalScan.maxDeltaU-1)<1e-8);
  return {fluidPoints:fluid,minDeltaU:lo,maxDeltaU:hi,nonpositive:bad,radialSignChanges:changes};
}
let maximumReconstructionError=0;
for (const model of input.models) {
  const certificate=radialCertificate(model), error=firstFluidReconstruction(model);
  assert.equal(certificate.failures,0);
  assert(certificate.lowerBound>0, "Lost positive radial-polynomial bound");
  assert(Math.abs(certificate.lowerBound-model.positivity.lowerBound)<5e-12);
  assert(error<1e-11, "Eq94 reconstruction disagrees with saved field");
  maximumReconstructionError=Math.max(maximumReconstructionError,error);
  const nodal=raw?rawScan(model):model.nodalScan;
  console.log(JSON.stringify({
    path:model.path,
    nodalSource:raw?"raw file hash checked and rescanned":"recorded nodal scan",
    ...nodal,
    rays:model.rays.length,
    ...certificate,
    basisReconstructionRelativeError:error
  }));
}
console.log(JSON.stringify({maximumReconstructionError,scope:input.scope}));
