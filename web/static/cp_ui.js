// Shared page helpers: the current dataset and analysis parameters, the "illustrative" banner, number formatting,
// parameter controls and the analysis call (Python API locally, JS port on the static site).
import { api, esc } from './core.js';
import { currentDataset } from './cp_dataset.js';

let params = null;          // analysis parameters shared by the analysis pages (this browser tab)
let paramsFor = null;       // dataset they belong to

export async function loadCurrent() {
  const cur = await currentDataset(api);
  if (paramsFor !== cur.ds) { params = defaultParams(cur); paramsFor = cur.ds; }
  return { ...cur, params };
}

function defaultParams(cur) {
  const ds = cur.ds, num = Object.keys(ds.numeric);
  const p = cur.params || {};
  const pick = (v, ok, fb) => (v !== undefined && ok(v) ? v : fb);
  return {
    family: pick(p.family, f => f in ds.families, Object.keys(ds.families)[0]),
    ancestral_count: p.ancestral_count ?? 1,
    fold_change_threshold: p.fold_change_threshold ?? 2.0,
    grouping: p.grouping || 'clade',
    time_column: pick(p.time_column, c => c === null || num.includes(c),
      num.includes('branch_length') ? 'branch_length' : num.includes('divergence_time') ? 'divergence_time' : null),
    trait: pick(p.trait, c => c === null || num.includes(c), num.find(c => c.startsWith('trait_')) || null),
  };
}

export function resetParams() { params = null; paramsFor = null; }

export async function runAnalysis(cur) {
  return api('/analyze', { body: { dataset: cur.ds, params: cur.params } });
}

// Banner shown wherever the illustrative demo data are in use, or the user's dataset name otherwise.
export function dataBanner(cur) {
  if (cur.demo) {
    return `<div class="callout illus" role="note"><b>Illustrative, not results.</b> ${esc(cur.demo.note.replace(/^Illustrative, not results:\s*/, '').replace(/^./, c => c.toUpperCase()))}
      <a href="#/data">Use your own data</a>.</div>`;
  }
  return `<p class="small mute">Dataset: <b>${esc(cur.ds.name)}</b> · ${cur.ds.species.length} species ·
    ${Object.keys(cur.ds.families).length} families · <a href="#/data">change</a></p>`;
}

export function fmt(v, digits = 3) {
  if (v === null || v === undefined) return '–';
  if (v === 'inf') return '∞';
  if (v === '-inf') return '−∞';
  if (typeof v === 'boolean') return v ? 'yes' : 'no';
  if (typeof v !== 'number') return esc(v);
  if (Number.isInteger(v)) return String(v);
  const a = Math.abs(v);
  return a !== 0 && (a < 1e-3 || a >= 1e6) ? v.toExponential(2) : v.toFixed(digits).replace(/\.?0+$/, '') || '0';
}
export const fmtP = p => (p === null || p === undefined ? 'n/a' : p < 1e-4 ? p.toExponential(2) : p.toFixed(4));

const LABELS = {
  clade: 'Each clade vs the rest', land_plant: 'Land plants vs the rest (TaxonomyHelper.is_land_plant)',
  angiosperm: 'Angiosperms vs the rest (TaxonomyHelper.is_angiosperm)',
};

// Parameter controls; `show` picks which ones a page needs. onChange() re-runs the page's analysis.
export function paramControls(host, cur, show, onChange) {
  const ds = cur.ds, p = cur.params, num = Object.keys(ds.numeric);
  const opt = (v, label, sel) => `<option value="${esc(v)}"${sel ? ' selected' : ''}>${esc(label)}</option>`;
  const parts = [];
  if (show.includes('family')) parts.push(`<div><label for="p-family">Gene family</label><select id="p-family">
    ${Object.keys(ds.families).map(f => opt(f, f, f === p.family)).join('')}</select></div>`);
  if (show.includes('ancestral')) parts.push(`<div><label for="p-anc">Ancestral copy number</label>
    <input id="p-anc" type="number" min="0" step="1" value="${esc(p.ancestral_count)}"></div>`);
  if (show.includes('fold')) parts.push(`<div><label for="p-fold">Fold-change threshold</label>
    <input id="p-fold" type="number" min="0" step="0.1" value="${esc(p.fold_change_threshold)}"></div>`);
  if (show.includes('grouping')) parts.push(`<div><label for="p-group">Groups for the clade test</label><select id="p-group">
    ${Object.entries(LABELS).map(([k, l]) => opt(k, l, k === p.grouping)).join('')}</select></div>`);
  if (show.includes('time')) parts.push(`<div><label for="p-time">Branch length / time column</label><select id="p-time">
    ${opt('', '(none)', !p.time_column)}${num.filter(c => !c.startsWith('trait_')).map(c => opt(c, c, c === p.time_column)).join('')}</select></div>`);
  if (show.includes('trait')) parts.push(`<div><label for="p-trait">Trait column</label><select id="p-trait">
    ${opt('', '(none)', !p.trait)}${num.map(c => opt(c, c, c === p.trait)).join('')}</select></div>`);
  host.innerHTML = `<div class="row">${parts.join('')}</div>`;
  const bind = (id, key, conv) => {
    const el = host.querySelector('#' + id);
    if (el) el.addEventListener('change', () => { p[key] = conv(el.value); onChange(); });
  };
  bind('p-family', 'family', v => v);
  bind('p-anc', 'ancestral_count', v => Math.max(0, Math.trunc(Number(v) || 0)));
  bind('p-fold', 'fold_change_threshold', v => Math.max(0, Number(v) || 0));
  bind('p-group', 'grouping', v => v);
  bind('p-time', 'time_column', v => v || null);
  bind('p-trait', 'trait', v => v || null);
}

export const errorBox = e => `<p class="err">${esc(e.message || e)}</p>`;

export function table(head, rows) {
  return `<div class="scroll"><table><thead><tr>${head.map(h => `<th>${h}</th>`).join('')}</tr></thead>
    <tbody>${rows.map(r => `<tr>${r.map(c => `<td>${c}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
}
