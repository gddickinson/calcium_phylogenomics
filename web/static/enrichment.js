// Enrichment page: FunctionalEnrichmentAnalyzer.test_enrichment, a one-sided Fisher's exact test per functional
// category of whether the families you mark as expanded are over-represented in it.
import { route, app, api, esc, $, $$ } from './core.js';
import { fmt, fmtP, errorBox, table } from './cp_ui.js';

const splitList = s => [...new Set(s.split(/[\s,;]+/).map(x => x.trim()).filter(Boolean))];
const catText = cats => Object.entries(cats).map(([c, f]) => `${c}: ${f.join(', ')}`).join('\n');
function parseCats(text) {
  const out = {};
  text.split('\n').map(l => l.trim()).filter(Boolean).forEach((l, i) => {
    const k = l.indexOf(':');
    if (k < 1) throw new Error(`Category line ${i + 1}: write “Name: FAM1, FAM2”.`);
    out[l.slice(0, k).trim()] = splitList(l.slice(k + 1));
  });
  return out;
}

route('enrichment', async (args, query) => {
  const [ref, demo] = await Promise.all([api('/reference'), api('/demo')]);
  const illus = query.example === '1';
  const st = illus
    ? { universe: demo.enrichment.all_families, expanded: new Set(demo.enrichment.expanded), cats: demo.enrichment.categories }
    : { universe: ref.families.map(f => f.id), expanded: new Set(), cats: ref.categories };
  app().innerHTML = `<h1>Functional enrichment</h1>
    ${illus ? `<div class="callout illus" role="note"><b>Illustrative, not results.</b> The toolkit's example family lists
      (src/example_data.py): which families are “expanded” here is an example, not a finding. <a href="#/enrichment">Start from the catalogue instead</a>.</div>`
      : `<p class="small mute">Starts from the built-in catalogue of ${ref.families.length} Ca²⁺ families and its four categories.
      <a href="#/enrichment?example=1">Load the illustrative example</a>.</p>`}
    <p class="lead">Tick the families you found expanded (for instance on the Expansion page). For each category, Fisher's exact
      test (one-sided, “greater”) asks whether expanded families fall in it more often than chance, within the families listed below.</p>
    <div class="panel"><label for="uni">All families tested (the universe)</label><textarea id="uni" rows="3">${esc(st.universe.join(', '))}</textarea>
      <label for="cats">Categories (one per line: Name: FAM, FAM)</label><textarea id="cats" rows="5">${esc(catText(st.cats))}</textarea>
      <h3>Expanded families</h3><div class="checks" id="chk"></div>
      <button id="run">Test enrichment</button></div><div id="out"></div>`;
  const drawChecks = () => {
    st.universe = splitList($('#uni').value);
    $('#chk').innerHTML = st.universe.map(f => `<label><input type="checkbox" value="${esc(f)}"${st.expanded.has(f) ? ' checked' : ''}>${esc(f)}</label>`).join('');
  };
  const run = async () => {
    try {
      st.expanded = new Set($$('#chk input:checked').map(i => i.value));
      const rows = await api('/enrichment', { body: { expanded: [...st.expanded], all_families: st.universe, categories: parseCats($('#cats').value) } });
      $('#out').innerHTML = `<h2>Results</h2><p class="small mute">${st.expanded.size} of ${st.universe.length} families marked expanded.
        Categories are restricted to the families in the universe.</p>` +
        table(['Category', 'Expanded in category', 'Category size', 'Odds ratio', 'p', 'p < 0.05'],
          rows.map(r => [esc(r.category), r.n_expanded, r.n_category, fmt(r.odds_ratio, 2), fmtP(r.p_value),
            r.enriched ? '<span class="yes">yes</span>' : '<span class="no">no</span>']));
    } catch (e) { $('#out').innerHTML = errorBox(e); }
  };
  $('#uni').addEventListener('change', drawChecks);
  $('#run').addEventListener('click', run);
  drawChecks();
  await run();
});
