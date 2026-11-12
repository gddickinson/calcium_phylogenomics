// Data page: the copy-number table in use, pasting/uploading your own, importing an OrthoFinder Orthogroups.tsv
// (parsed by orthology.py locally, by the JS port on the static site) and returning to the illustrative example.
import { route, app, api, esc, $, download } from './core.js';
import { parseTable, orthogroupsToTable, saveDataset, clearDataset } from './cp_dataset.js';
import { loadCurrent, dataBanner, resetParams, errorBox, table } from './cp_ui.js';

function summary(ds) {
  const fams = Object.keys(ds.families), num = Object.keys(ds.numeric);
  const clades = [...new Set(Object.values(ds.clade))];
  const rows = ds.species.slice(0, 40).map(sp => [esc(sp), esc(ds.clade[sp] || '–'),
    ...fams.slice(0, 8).map(f => (sp in ds.families[f] ? ds.families[f][sp] : '<span class="mute">·</span>'))]);
  return `<div class="stat-grid"><div><b>${ds.species.length}</b><span>species</span></div>
      <div><b>${fams.length}</b><span>gene families</span></div><div><b>${clades.length}</b><span>clades</span></div>
      <div><b>${num.length}</b><span>numeric columns</span></div></div>
    <p class="small mute">Numeric columns: ${num.length ? num.map(esc).join(', ') : 'none'}.
      ${fams.length > 8 ? `Showing the first 8 of ${fams.length} families.` : ''} ${ds.species.length > 40 ? `First 40 of ${ds.species.length} species.` : ''}
      “·” = no data (not 0 copies).</p>
    ${table(['Species', 'Clade', ...fams.slice(0, 8).map(esc)], rows)}`;
}

route('data', async () => {
  const cur = await loadCurrent();
  app().innerHTML = `<h1>Data</h1><div id="banner">${dataBanner(cur)}</div>
    <p class="lead">One row per species. Columns: <code>species</code>, optional <code>clade</code>, optional
      <code>branch_length</code> / <code>divergence_time</code>, numeric traits named <code>trait_…</code>, and every other
      column is a gene family (copy numbers). Blank or NA = no data. CSV or tab-separated.</p>
    <div class="panel"><label for="tbl">Table</label><textarea id="tbl" class="data" spellcheck="false">${esc(cur.text || '')}</textarea>
      <div class="row"><div><label for="nm">Dataset name</label><input id="nm" value="${esc(cur.demo ? 'my data' : cur.ds.name)}"></div>
        <div><label for="up">Load a table file (.csv, .tsv, .txt)</label><input id="up" type="file" accept=".csv,.tsv,.txt,text/csv,text/tab-separated-values"></div></div>
      <button id="use">Use this table</button><button class="alt" id="dl">Download table</button>
      <button class="alt" id="demo">Back to the illustrative example</button>
      <div id="msg" role="status"></div></div>
    <div class="panel"><h3>Import OrthoFinder orthogroups</h3>
      <p class="small mute">Orthogroups.tsv (Orthogroup, then one column per species with comma-separated gene ids) is
        turned into copy numbers per orthogroup with the toolkit's parser. Add <code>clade</code> and <code>trait_…</code>
        columns to the table afterwards for the clade and trait analyses. Up to 500 orthogroups are kept as columns.</p>
      <label for="og">Orthogroups.tsv</label><input id="og" type="file" accept=".tsv,.txt,.csv">
      <div id="ogmsg" role="status"></div></div>
    <h2>In use now</h2><div id="sum">${summary(cur.ds)}</div>`;

  const msg = (html, id = '#msg') => { $(id).innerHTML = html; };
  $('#up').addEventListener('change', async e => {
    const f = e.target.files[0]; if (!f) return;
    $('#tbl').value = await f.text();
    $('#nm').value = f.name.replace(/\.[^.]+$/, '');
    msg('<p class="small mute">Loaded into the box: press “Use this table”.</p>');
  });
  $('#use').addEventListener('click', () => {
    try {
      const ds = parseTable($('#tbl').value, $('#nm').value.trim() || 'my data');
      saveDataset(ds, $('#tbl').value);
      resetParams();
      msg(`<p class="ok">Using “${esc(ds.name)}”: ${ds.species.length} species, ${Object.keys(ds.families).length} families.</p>`);
      $('#sum').innerHTML = summary(ds);
      $('#banner').innerHTML = dataBanner({ ds });
    } catch (e) { msg(errorBox(e)); }
  });
  $('#dl').addEventListener('click', () => download('copy_numbers.csv', $('#tbl').value, 'text/csv'));
  $('#demo').addEventListener('click', () => { clearDataset(); resetParams(); location.hash = '#/data?r=' + Date.now(); });
  $('#og').addEventListener('change', async e => {
    const f = e.target.files[0]; if (!f) return;
    msg('<p class="small mute">Parsing…</p>', '#ogmsg');
    try {
      const parsed = await api('/orthogroups', { body: { text: await f.text() } });
      const s = parsed.stats;
      $('#tbl').value = orthogroupsToTable(parsed);
      $('#nm').value = f.name.replace(/\.[^.]+$/, '');
      msg(`<p class="ok">${s.n_orthogroups} orthogroups, ${s.n_species} species, ${s.single_copy_orthologs} single-copy,
        ${s.core_orthologs} in every species. Table placed in the box above: add columns if you like, then “Use this table”.</p>`, '#ogmsg');
    } catch (err) { msg(errorBox(err), '#ogmsg'); }
  });
});
