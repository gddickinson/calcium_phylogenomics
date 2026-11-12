// Rates page: EvolutionaryRateAnalyzer.calculate_birth_death_rates and ExpansionContractionAnalyzer.calculate_expansion_rate
// against a branch-length or time column of the dataset.
import { route, app, esc, $ } from './core.js';
import { loadCurrent, dataBanner, paramControls, runAnalysis, fmt, errorBox, table } from './cp_ui.js';
import { barChart } from './cp_charts.js';

function render(r, cur) {
  if (!r.rates) return '<p class="mute">Choose a branch length / time column (add <code>branch_length</code> or <code>divergence_time</code> to your table on the Data page).</p>';
  const bd = r.rates.birth_death, col = esc(r.rates.time_column), per = Object.entries(r.rates.per_species);
  const unit = `genes per unit ${col}`;
  const missing = r.counts.filter(([sp]) => !(sp in r.rates.per_species)).map(([sp]) => sp);
  return `<div class="stat-grid"><div><b>${fmt(bd.birth_rate)}</b><span>birth rate (${unit})</span></div>
      <div><b>${fmt(bd.death_rate)}</b><span>death rate</span></div><div><b>${fmt(bd.net_rate)}</b><span>net rate</span></div>
      <div><b>${fmt(bd.total_change)}</b><span>total |change| (genes)</span></div><div><b>${fmt(bd.total_time)}</b><span>total ${col}</span></div></div>
    <p class="small mute">The toolkit's simple model: rate = Σ|copies − ancestral| / Σ ${col} over species with a value; it is split into
      births and deaths by the share of those species above vs below the ancestral count.</p>
    <h2>Per-species expansion rate</h2>
    ${per.length ? barChart({ items: per.map(([sp, v]) => ({ label: sp, value: v, cls: v > 0 ? 'exp' : v < 0 ? 'con' : 'neu',
      title: `${sp}: ${fmt(v)} ${unit}` })), xLabel: `(copies − ancestral) / ${r.rates.time_column}`, aria: 'Expansion rate per species' }) : ''}
    ${table(['Species', 'Copies', esc(r.rates.time_column), 'Rate'], r.counts.map(([sp, n]) => [esc(sp), n,
      fmt(cur.ds.numeric[r.rates.time_column][sp]), sp in r.rates.per_species ? fmt(r.rates.per_species[sp]) : '<span class="mute">no value or ≤ 0</span>']))}
    ${missing.length ? `<p class="small mute">Not in the rates (no ${col} value, or ≤ 0 for the per-species rate): ${missing.map(esc).join(', ')}.</p>` : ''}`;
}

route('rates', async () => {
  const cur = await loadCurrent();
  app().innerHTML = `<h1>Birth-death rates</h1>${dataBanner(cur)}
    <p class="lead">Gene gain and loss relative to an ancestral copy number, per unit of branch length or time.</p>
    <div class="panel" id="ctl"></div><div id="out"><p class="mute">Running…</p></div>`;
  const go = async () => {
    try { $('#out').innerHTML = render(await runAnalysis(cur), cur); } catch (e) { $('#out').innerHTML = errorBox(e); }
  };
  paramControls($('#ctl'), cur, ['family', 'ancestral', 'time'], go);
  await go();
});
