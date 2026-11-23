import { readFileSync } from 'node:fs';
import { join } from 'node:path';

const [, , subject, first, second] = process.argv;
const format = value => value.toExponential(15);
const delta = (x, y) => Math.hypot(x[0] - y[0], x[1] - y[1]);
const apply = (numbers, f) => numbers.map(f).join(' ');
const readLog = name => readFileSync(name, 'utf8').split('\n');
function select(lines, prefix) {
  return lines.filter(line => line.startsWith(prefix)).map(line =>
    line.slice(prefix.length).trim().split(/\s+/).map(Number));
}
function pencil() {
  for (const [name, operators] of [['sphere',3],['mpa1',5],['displacement',3],['dirac',1]]) {
    for (let op = 1; op <= operators; op++) {
      const a = readFileSync(join(first, `${name}-${op}.pencil`));
      const b = readFileSync(join(second, `${name}-${op}.pencil`));
      if (a.length !== b.length || a.readBigUInt64LE() !== b.readBigUInt64LE()) throw Error('Pencil shape mismatch');
      const dim = a.readInt32LE() * a.readInt32LE(4);
      const real = name === 'dirac';
      const stride = real ? 8 : 16;
      const matrices = real ? 2 : 3;
      if (a.length !== 8 + stride * dim * matrices) throw Error('Pencil byte count');
      const norms = [];
      const gaps = [];
      let pos = 8;
      for (let m = 0; m < matrices; m++) {
        let norm = 0;
        let change = 0;
        for (let entry = 0; entry < dim; entry++, pos += stride) {
          const original = a.readDoubleLE(pos);
          const current = b.readDoubleLE(pos);
          const oldImag = real ? 0 : a.readDoubleLE(pos+8);
          const newImag = real ? 0 : b.readDoubleLE(pos+8);
          change = Math.max(change, Math.hypot(current-original, newImag-oldImag));
          norm = Math.max(norm, Math.hypot(original, oldImag));
        }
        norms.push(norm);
        gaps.push(change);
      }
      const relative = gaps.map((gap,m) => gap/norms[m]);
      if (real) relative.push(Math.max(...gaps)/Math.max(...norms));
      console.log('PENCIL', name, op, apply(relative, format), relative.every(gap => gap <= 5e-13) ? 'PASS' : 'MISS');
    }
  }
}
function dirac() {
  const load = name => select(readLog(name), 'DIRAC_EIGEN ').filter(row => row[1] >= 0.3 && row[1] < 11.536535939662851);
  const a = load(first);
  const b = load(second);
  if (a.length !== b.length || a.length === 0) throw Error('Dirac spectrum count');
  let largest = 0;
  for (let i = 0; i < a.length; i++) {
    const [index, re, im, eigRe, eigIm, eq, pole] = a[i];
    const [indexNew, reNew, imNew, eigReNew, eigImNew, eqNew, poleNew] = b[i];
    const change = delta([eigRe,eigIm],[eigReNew,eigImNew])/Math.hypot(eigRe,eigIm);
    largest = Math.max(largest, change);
    const sameClass = eq === eqNew && pole === poleNew;
    console.log('DIRAC',index,indexNew,eq,pole,eqNew,poleNew,format(change),format(Math.abs(imNew-im)),
      sameClass ? 'SAME_CLASS' : 'CLASS_CHANGE', change <= 1e-12 ? 'PASS' : 'MISS');
    if (!sameClass) process.exitCode = 81;
  }
  console.log('DIRAC_WORST', a.length, format(largest));
}
function survey() {
  const disp = first === 'disp';
  const a = readLog(join(second,`base-${first}-survey.log`));
  const b = readLog(join(second,`final-${first}-survey.log`));
  const rootLabel = disp ? 'ROOT ' : 'PQNM_SURVEY_ROOT ';
  function root(row) {
    if (disp) {
      const [re,im,estimate,tol,eq,pole] = row;
      return { m:0, re, im, estimate, tol, eq, pole };
    }
    const [m,re,im,eq,pole,estimate,tol] = row;
    return { m, re, im, estimate, tol, eq, pole };
  }
  const aRoots = select(a,rootLabel).map(root);
  const bRoots = select(b,rootLabel).map(root);
  if (aRoots.length !== bRoots.length || (disp && aRoots.length !== 32) || !aRoots.length) {
    console.log('ROOT_COUNT_CHANGE',aRoots.length,bRoots.length);
    process.exit(81);
  }
  const remaining = [...bRoots];
  let maxRe = 0, maxIm = 0, maxComplex = 0, maxRatio = 0;
  for (const x of aRoots) {
    let nearest = -1;
    let distance = Infinity;
    for (let i = 0; i < remaining.length; i++) {
      const y = remaining[i];
      if (x.m !== y.m) continue;
      const gap = delta([x.re,x.im],[y.re,y.im]);
      if (gap < distance) {
        nearest = i;
        distance = gap;
      }
    }
    if (nearest < 0) {
      console.log('BRANCH_COUNT_CHANGE',x.m);
      process.exit(81);
    }
    const [y] = remaining.splice(nearest,1);
    const reGap = Math.abs(x.re-y.re)/Math.hypot(x.re,x.im);
    const imGap = Math.abs(x.im-y.im);
    const complexGap = distance/Math.hypot(x.re,x.im);
    const bar = disp ? x.estimate+y.estimate : 1e-11;
    const ratio = (disp ? complexGap : reGap)/bar;
    const sameClass = x.eq === y.eq && x.pole === y.pole;
    console.log('ROOT_GAP', x.m, apply([x.re,x.im,y.re,y.im,reGap,imGap,complexGap,bar,ratio],format),
      x.eq,x.pole,y.eq,y.pole, sameClass ? 'SAME_CLASS' : 'CLASS_CHANGE', ratio <= 1 ? 'PASS' : 'MISS');
    if (!sameClass) process.exitCode = 81;
    maxRe = Math.max(maxRe,reGap);
    maxIm = Math.max(maxIm,imGap);
    maxComplex = Math.max(maxComplex,complexGap);
    maxRatio = Math.max(maxRatio,ratio);
  }
  console.log('ROOT_WORST',aRoots.length,apply([maxRe,maxIm,maxComplex,maxRatio],format));
  for (const [label, log] of [['BASE',a],['FINAL',b]]) {
    for (const pattern of ['PQNM_SURVEY_BAND','PQNM_SURVEY_INCOMPLETE','PQNM_SURVEY_COST','PQNM_SURVEY_WALL','RESULT ','INCOMPLETE ','LUS ','WALL ']) {
      for (const line of log.filter(line => line.startsWith(pattern))) console.log(label,line);
    }
    const times = select(log,'LU_SECONDS ');
    const sum = times.reduce((total,row) => total + row[0],0);
    console.log(label,'LU_CENSUS',times.length, times.filter(row => row[1] !== 0).length, format(sum),format(sum/times.length));
  }
}
switch (subject) {
case 'pencil': pencil(); break;
case 'dirac': dirac(); break;
case 'survey': survey(); break;
default: throw Error('Choose pencil, dirac or survey');
}
