// Expansion page: GeneFamilyProfile statistics, ExpansionContractionAnalyzer (expanded / contracted lineages) and
// CladSpecificAnalyzer.test_clade_expansion (one-sided Mann-Whitney U per group).
import { route, app, esc, $ } from './core.js';
import { loadCurrent, dataBanner, paramControls, runAnalysis, fmt, fmtP, errorBox, table } from './cp_ui.js';
import { barChart } from './cp_charts.js';

function render(r, cur) {
  const p = cur.params, thr = p.ancestral_count * p.fold_change_threshold;
  const exp = new Set(r.expansions.map(e => e[0])), con = new Set(r.contractions.map(e => e[0]));
  const items = r.counts.map(([sp, n]) => ({ label: sp, value: n, cls: exp.has(sp) ? 'exp' : con.has(sp) ? 'con' : 'neu',
    title: `${sp} (${cur.ds.clade[sp] || 'no clade'}): ${n} copies${exp.has(sp) ? ', expanded' : con.has(sp) ? ', contracted' : ''}` }));
  const pr = r.profile;
  const tests = r.clade_tests.map(t => [esc(t.clade), `${t.n_in} vs ${t.n_out}`, `<span class="num">${fmt(t.mean_in_clade, 2)}</span>`,
    `<span class="num">${fmt(t.mean_out_clade, 2)}</span>`, t.fold_change === undefined ? '–' : fmt(t.fold_change, 2),
    t.statistic === undefined ? '–' : fmt(t.statistic), t.p_value === null ? '<span class="mute">needs ≥ 2 species in and out</span>' : fmtP(t.p_value),
    t.p_value === null ? '–' : t.significant ? '<span class="yes">yes</span>' : '<span class="no">no</span>']);
  return `<div class="stat-grid"><div><b>${pr.n}</b><span>species with data</span></div>
      <div><b>${fmt(pr.mean, 2)}</b><span>mean copies</span></div><div><b>${fmt(pr.variance, 2)}</b><span>variance (population)</span></div>
      <div><b>${esc(pr.max_species)} · ${pr.max_count}</b><span>maximum</span></div>
      <div><b>${fmt(pr.expansion_score, 2)}</b><span>expansion score (max / mean)</span></div></div>
    <h2>Copy numbers</h2>
    <div class="legend"><span><i class="exp"></i>expanded (≥ ${fmt(thr, 2)} copies)</span><span><i class="con"></i>contracted (&lt; ${p.ancestral_count})</span><span><i class="neu"></i>neither</span></div>
    ${barChart({ items, refs: [{ value: p.ancestral_count, label: 'ancestral' }, { value: thr, label: 'threshold' }],
      xLabel: `${r.family} copies per species`, aria: `${r.family} copy numbers per species` })}
    <div class="two"><div><h3>Expanded (${r.expansions.length})</h3><p class="mono">${r.expansions.map(([s, n]) => `${esc(s)} ${n} (${fmt(n / (p.ancestral_count || 1), 2)}×)`).join('<br>') || '–'}</p></div>
      <div><h3>Contracted (${r.contractions.length})</h3><p class="mono">${r.contractions.map(([s, n]) => `${esc(s)} ${n}`).join('<br>') || '–'}</p></div></div>
    <h2>Clade test</h2>
    <p class="small mute">Is ${esc(r.family)} larger in the group than outside it? One-sided Mann-Whitney U (scipy, alternative
      “greater”); exact for small samples without ties, normal approximation otherwise. Species without a clade are left out.</p>
    ${tests.length ? table(['Group', 'n in vs out', 'Mean in', 'Mean out', 'Fold', 'U', 'p', 'p < 0.05'], tests) : '<p class="mute">No clades in this dataset: add a <code>clade</code> column on the Data page.</p>'}`;
}

route('expansion', async () => {
  const cur = await loadCurrent();
  app().innerHTML = `<h1>Expansion &amp; clade tests</h1>${dataBanner(cur)}
    <p class="lead">A lineage counts as expanded when its copy number is at least ancestral count × fold-change threshold,
      and contracted when it is below the ancestral count (ExpansionContractionAnalyzer).</p>
    <div class="panel" id="ctl"></div><div id="out"><p class="mute">Running…</p></div>`;
  const go = async () => {
    try { $('#out').innerHTML = render(await runAnalysis(cur), cur); } catch (e) { $('#out').innerHTML = errorBox(e); }
  };
  paramControls($('#ctl'), cur, ['family', 'ancestral', 'fold', 'grouping'], go);
  await go();
});
