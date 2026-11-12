// Static-site data layer: answers api() calls without the Python server.
// GET paths come from the JSON exported by scripts/build_static.py; the POST analyses run the JS port (cp_engine.js),
// which cp_engine.test.mjs checks against the Python toolkit (tests/fixtures/engine_fixture.json).
import { analyze, enrichment, orthogroups } from './cp_engine.js';

const files = new Map();
function file(rel) {
  if (!files.has(rel)) files.set(rel, fetch('api/' + rel + '.json').then(r => { if (!r.ok) throw new Error(`${r.status} ${rel}`); return r.json(); }));
  return files.get(rel);
}

export async function staticApi(path, body) {
  const clean = path.split('?')[0].replace(/^\/+/, '');
  if (clean === 'analyze') return analyze(body.dataset, body.params, await file('reference'));
  if (clean === 'enrichment') return enrichment(body.expanded || [], body.all_families || [], body.categories || {});
  if (clean === 'orthogroups') return orthogroups(body.text || '');
  return file(clean);
}
