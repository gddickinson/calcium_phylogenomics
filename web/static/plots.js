// Plots page: the toolkit's visualisations of a copy-number matrix (visualization.py GeneFamilyPlotter /
// PresenceAbsencePlotter): copy-number heatmap, presence/absence matrix and family-size distribution.
import { route, app, esc } from './core.js';
import { loadCurrent, dataBanner } from './cp_ui.js';
import { heatmap, histogram } from './cp_charts.js';

const MAX_FAMILIES = 40, MAX_SPECIES = 60;

route('plots', async () => {
  const cur = await loadCurrent();
  const ds = cur.ds;
  const total = f => Object.values(ds.families[f]).reduce((s, n) => s + n, 0);
  const famsAll = Object.keys(ds.families);
  const fams = famsAll.length > MAX_FAMILIES ? [...famsAll].sort((a, b) => total(b) - total(a)).slice(0, MAX_FAMILIES) : famsAll;
  const species = ds.species.slice(0, MAX_SPECIES);
  const value = (f, sp) => ds.families[f][sp];
  const hm = heatmap({ rows: fams, cols: species, value, aria: 'Copy-number heatmap: families by species' });
  const pa = heatmap({ rows: fams, cols: species, value, mode: 'pa', aria: 'Presence/absence matrix: families by species' });
  const sizes = famsAll.map(total);
  const capped = [famsAll.length > MAX_FAMILIES ? `the ${MAX_FAMILIES} largest of ${famsAll.length} families` : '',
    ds.species.length > MAX_SPECIES ? `the first ${MAX_SPECIES} of ${ds.species.length} species` : ''].filter(Boolean).join(' and ');
  app().innerHTML = `<h1>Plots</h1>${dataBanner(cur)}
    ${capped ? `<p class="small mute">Matrices show ${capped}.</p>` : ''}
    <h2>Copy-number heatmap</h2>
    <div class="legend"><span><i class="lo"></i>few copies</span><span><i class="hi"></i>${hm.max} copies (maximum)</span><span><i class="na"></i>no data</span></div>
    <div class="scroll">${hm.svg}</div>
    <h2>Presence / absence</h2>
    <div class="legend"><span><i class="hi"></i>present (≥ 1 copy)</span><span><i class="abs"></i>absent (0)</span><span><i class="na"></i>no data</span></div>
    <div class="scroll">${pa.svg}</div>
    <h2>Family-size distribution</h2>
    ${sizes.length >= 5 ? histogram({ values: sizes, bins: Math.min(30, Math.max(5, sizes.length)), xLabel: 'Family size (genes summed over species)',
      aria: 'Distribution of gene-family sizes' }) : `<p class="mute">A distribution needs at least five families (this dataset has ${sizes.length}: ${famsAll.map(f => `${esc(f)} ${total(f)} genes`).join(', ')}).</p>`}
    <p class="small mute">Family size = genes summed over the species with data, as the GUI computes it from orthogroups (n_genes).</p>`;
});
