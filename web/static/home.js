// Home page: hero, counts from the toolkit's code, and links to the pages.
import { route, app, api, esc, isStatic } from './core.js';
import { loadCurrent } from './cp_ui.js';

route('home', async () => {
  const [info, cur] = await Promise.all([api('/info'), loadCurrent()]);
  app().innerHTML = `<section class="hero"><p class="kicker">Ca²⁺ signalling · plant gene families · phylogenomics</p>
    <h1 class="glow">Calcium Phylogenomics</h1>
    <p class="lead">${esc(info.description)} Bring a table of gene copy numbers per species (or an OrthoFinder
      Orthogroups.tsv) and run the toolkit's analyses here.</p>
    <a class="btn" href="#/data">Load your data</a><a class="btn alt" href="#/expansion">Explore the illustrative example</a></section>
    <div class="tiles">
      <div class="tile"><b>${info.n_families}</b><span>Ca²⁺ signalling families in the built-in catalogue</span></div>
      <div class="tile"><b>${info.n_clades}</b><span>plant clades the taxonomy helper knows</span></div>
      <div class="tile"><b>6</b><span>analyses: profile, expansion, clade test, rates, trait, enrichment</span></div>
      <div class="tile"><b>${isStatic() ? 'JS' : 'Python'}</b><span>engine on this ${isStatic() ? 'site' : 'app'}</span></div></div>
    <div class="callout illus" role="note"><b>No results are published here.</b> The repository is a toolkit; it holds no
      genome-scale analysis yet. The built-in example (${info.n_demo_families} families × ${info.n_demo_species} species) is
      <b>illustrative, not results</b>: hand-typed values that show how the analyses work.
      ${cur.demo ? '' : `You are currently using your own dataset (<i>${esc(cur.ds.name)}</i>).`}</div>
    <div class="grid">
      <a class="card" href="#/data"><b>Data</b><span>Paste or upload a copy-number table (CSV/TSV), import an OrthoFinder Orthogroups.tsv, or go back to the example.</span></a>
      <a class="card" href="#/expansion"><b>Expansion &amp; clade tests</b><span>Family profile, expanded and contracted lineages against an ancestral count, and a Mann-Whitney test per clade.</span></a>
      <a class="card" href="#/rates"><b>Birth-death rates</b><span>Gene gain/loss per unit branch length or time, overall and per species.</span></a>
      <a class="card" href="#/traits"><b>Trait correlation</b><span>Copy number against a numeric trait: Pearson r, p-value and the least-squares line.</span></a>
      <a class="card" href="#/enrichment"><b>Functional enrichment</b><span>Are expanded families over-represented in channels, pumps, sensors or signalling? Fisher's exact test.</span></a>
      <a class="card" href="#/plots"><b>Plots</b><span>Copy-number heatmap, presence/absence matrix and family-size distribution.</span></a>
      <a class="card" href="#/reference"><b>Families &amp; clades</b><span>The Ca²⁺ family catalogue, clade definitions and the example species database.</span></a>
      <a class="card" href="#/about"><b>About</b><span>What the toolkit is, how to run the desktop GUI and this web app, and credits.</span></a>
    </div>`;
});
