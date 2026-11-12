// Traits page: copy number vs a numeric trait, as the toolkit's TraitCorrelationPlotter does
// (scipy.stats.pearsonr and a numpy.polyfit least-squares line when there are more than two points).
import { route, app, esc, $ } from './core.js';
import { loadCurrent, dataBanner, paramControls, runAnalysis, fmt, fmtP, errorBox } from './cp_ui.js';
import { scatter } from './cp_charts.js';

function render(r) {
  const t = r.trait;
  if (!t) return '<p class="mute">Choose a trait column (numeric columns named <code>trait_…</code> on the Data page).</p>';
  if (t.n < 2) return `<p class="mute">Only ${t.n} species have both a ${esc(r.family)} count and a ${esc(t.name)} value: need at least 2.</p>`;
  const pts = t.points.map(([sp, x, y]) => ({ label: sp, x, y }));
  const rTxt = t.r === null ? 'undefined (a column is constant)' : fmt(t.r);
  return `<div class="stat-grid"><div><b>${t.n}</b><span>species with both values</span></div>
      <div><b>${rTxt}</b><span>Pearson r</span></div><div><b>${t.p_value === null ? 'n/a' : fmtP(t.p_value)}</b><span>p (two-sided)</span></div>
      <div><b>${t.slope === null ? '–' : fmt(t.slope)}</b><span>slope (trait per copy)</span></div></div>
    ${scatter({ points: pts, line: t.slope === null ? null : t, xLabel: `${r.family} copy number`, yLabel: t.name,
      aria: `${r.family} copy number against ${t.name}` })}
    <p class="small mute">A correlation across species is not corrected for shared ancestry (species are not independent
      samples), and with few species it is very uncertain.</p>`;
}

route('traits', async () => {
  const cur = await loadCurrent();
  app().innerHTML = `<h1>Trait correlation</h1>${dataBanner(cur)}
    <p class="lead">Does the copy number of a family track a trait across species?</p>
    <div class="panel" id="ctl"></div><div id="out"><p class="mute">Running…</p></div>`;
  const go = async () => {
    try { $('#out').innerHTML = render(await runAnalysis(cur)); } catch (e) { $('#out').innerHTML = errorBox(e); }
  };
  paramControls($('#ctl'), cur, ['family', 'trait'], go);
  await go();
});
