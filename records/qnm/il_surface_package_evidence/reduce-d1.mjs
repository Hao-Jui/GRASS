// Disposable D1 evidence reducer (IL surface package): survey census at 201 against the own 401 list and rotating
// N1 axis 0.99 f errors against each version's own frozen-801 root. Criteria copied from the trial-jet lane's
// reduce-jets.mjs (1% complex gap, equal node counts, one-to-one assignment).
import fs from 'node:fs';

const base = '/tmp/grass-il-trial-jets.1WcOLi/logs';
function parse(path) {
  const source = fs.readFileSync(path, 'utf8');
  if (!/^HOST_SWAPOUT_DELTA 0$/m.test(source) || /ERROR STOP/i.test(source)) throw Error('invalid log ' + path);
  const data = { survey: {}, roots: {} };
  for (const line of source.split('\n')) {
    const [tag, ...fields] = line.trim().split(/\s+/);
    const a = fields.map(Number);
    if (tag === 'SURVEY') data.survey[a[0]] = { status: a[1], count: a[2], incomplete: a[3] };
    if (tag === 'SURVEY_ROOT') (data.roots[a[0]] ??= []).push({ nodes: a.slice(1,3), z: a.slice(3,5) });
    if (tag === 'IL') data.root = { nodes: a.slice(1,3), z: a.slice(4,6) };
  }
  return data;
}
const gap = (ref, a) => Math.hypot(ref.z[0]-a.z[0], ref.z[1]-a.z[1]) / Math.hypot(...ref.z);
const sameNodes = (a,b) => a.nodes[0] === b.nodes[0] && a.nodes[1] === b.nodes[1];
function census(reference, coarse) {
  const options = reference.map(ref => coarse.map((root, index) => ({root, index, gap: gap(ref, root)}))
    .filter(x => sameNodes(ref, x.root) && x.gap <= .01).sort((a,b) => a.gap-b.gap));
  const assignment = new Map();
  function assign(index, visited) {
    for (const candidate of options[index]) {
      if (visited.has(candidate.index)) continue;
      visited.add(candidate.index);
      const current = assignment.get(candidate.index);
      if (current === undefined || assign(current, visited)) { assignment.set(candidate.index,index); return true; }
    }
    return false;
  }
  options.forEach((_, index) => assign(index, new Set()));
  return [assignment.size, reference.length-assignment.size, coarse.length-assignment.size].join('/');
}
for (const [label, read] of [['base', p => parse(base+'/fixed-survey-'+p+'.log')],
                             ['package', p => parse('logs/v4-survey-'+p+'.log')], ['revision', p => parse('logs/rev-survey-'+p+'.log')]]) {
  const fine = read(401), coarse = read(201);
  const out = [2, -2].map(m => {
    if (coarse.survey[m].status !== 0 || coarse.survey[m].count !== coarse.roots[m].length) throw Error('survey '+m);
    return census(fine.roots[m], coarse.roots[m]) + ' incomplete ' + coarse.survey[m].incomplete;
  });
  console.log('SURVEY201', label, 'm=+2', out[0], 'm=-2', out[1]);
}
const relative = (a, b) => a.map((value, i) => (value - b[i]) / Math.abs(b[i]));
for (const [label, read] of [['base', p => parse(base+'/fixed-rotroot-'+p+'.log')],
                             ['package', p => parse('logs/v4-rot-'+p+'.log')], ['node_phase', p => parse('logs/vb-rot-'+p+'.log')], ['revision', p => parse('logs/rev-rot-'+p+'.log')]]) {
  const reference = read(801).root.z;
  for (const p of [201, 401]) {
    const e = relative(read(p).root.z, reference);
    console.log('ROT', label, p, e.map(v => (100*v).toExponential(4)).join(' / '), 'nodes', read(p).root.nodes.join(','));
  }
}
const cross = relative(parse('logs/v4-rot-801.log').root.z, parse(base+'/fixed-rotroot-801.log').root.z);
console.log('ROT801 package minus base (relative %)', cross.map(v => (100*v).toExponential(4)).join(' / '));
