// node web/static/cp_engine.test.mjs
// Asserts the JS port (cp_engine.js, cp_stats.js, cp_dataset.js) reproduces the Python analyses (web/analysis.py,
// which calls the toolkit's src/ modules and scipy) on tests/fixtures/engine_fixture.json
// (regenerate with: python scripts/make_engine_fixture.py).
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { analyze, enrichment, orthogroups } from './cp_engine.js';
import { parseTable, orthogroupsToTable } from './cp_dataset.js';
import { mannWhitneyGreater, pearson, normSf } from './cp_stats.js';

const RTOL = 1e-9, ATOL = 1e-12;
const fx = JSON.parse(readFileSync(new URL('../../tests/fixtures/engine_fixture.json', import.meta.url)));
let worst = 0, worstAt = "", nvals = 0;

function close(got, exp, path) {
  if (typeof exp === 'number' && typeof got === 'number') {
    const d = Math.abs(got - exp);
    if (Math.abs(exp) > 1e-9 && d / Math.abs(exp) > worst) { worst = d / Math.abs(exp); worstAt = `${path}: ${got} vs ${exp}`; }
    nvals++;
    assert.ok(d <= ATOL + RTOL * Math.abs(exp), `${path}: JS ${got} vs Python ${exp}`);
    return;
  }
  if (Array.isArray(exp)) {
    assert.ok(Array.isArray(got), `${path}: not an array`);
    assert.equal(got.length, exp.length, `${path}: length`);
    exp.forEach((e, i) => close(got[i], e, `${path}[${i}]`));
    return;
  }
  if (exp && typeof exp === 'object') {
    assert.deepEqual(Object.keys(got).sort(), Object.keys(exp).sort(), `${path}: keys`);
    for (const k of Object.keys(exp)) close(got[k], exp[k], `${path}.${k}`);
    return;
  }
  assert.equal(got, exp, path);
}

for (const c of fx.cases) close(analyze(c.dataset, c.params, fx.reference), c.expected, c.name);
for (const c of fx.enrichment) close(enrichment(c.expanded, c.all_families, c.categories), c.expected, 'enrichment ' + c.name);
for (const c of fx.orthogroups) close(orthogroups(c.text), c.expected, 'orthogroups ' + c.name);

// The Data page's parser reads the demo CSV exactly as Python built the demo dataset.
const parsed = parseTable(fx.demo.csv);
for (const k of ['species', 'clade', 'families', 'numeric']) assert.deepEqual(parsed[k], fx.demo.dataset[k], 'demo ' + k);

// Orthogroups -> table -> dataset keeps copy numbers (absent species become 0).
const og = orthogroups(fx.orthogroups[0].text);
const t = parseTable(orthogroupsToTable(og));
assert.equal(t.families.OG0000000.ARATH, 3);
assert.equal(t.families.OG0000000.CHLRE, 0);

// Parser conventions: blank = missing (not 0), errors are explained.
const ds = parseTable('species\tclade\tCPK\ttrait_x\nA\tMonocots\t3\t\nB\t\t\t1.5\n');
assert.deepEqual(ds.families.CPK, { A: 3 });
assert.deepEqual(ds.numeric.trait_x, { B: 1.5 });
assert.deepEqual(ds.clade, { A: 'Monocots' });
assert.throws(() => parseTable('species,CPK\nA,2.5\n'), /whole numbers/);
assert.throws(() => parseTable('name,CPK\nA,2\n'), /species/);
assert.throws(() => parseTable('species,CPK\nA,2\nA,3\n'), /twice/);

// Spot checks against values printed by scipy 1.18 (see scripts/make_engine_fixture.py for the full comparison).
assert.ok(Math.abs(mannWhitneyGreater([28, 31, 34], [2, 15, 18, 25]).pvalue - 0.02857142857142857) < 1e-15);
assert.ok(Math.abs(normSf(1.959963984540054) - 0.025) < 1e-15);
assert.equal(pearson([1, 2], [3, 1]).p, 1);

console.log(`cp_engine: ${fx.cases.length} analysis + ${fx.enrichment.length} enrichment + ${fx.orthogroups.length} TSV cases, ` +
  `${nvals} values (worst at ${worstAt.split(":")[0]}), worst relative |JS - Python| = ${worst.toExponential(2)} (rtol ${RTOL}, atol ${ATOL}) ok`);

