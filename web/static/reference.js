// Families page: the Ca2+ family catalogue (genome_data.Ca2SignalingGenes), the clade helper
// (TaxonomyHelper) and the example species database (create_example_database), as coded in the toolkit.
import { route, app, api, esc } from './core.js';
import { fmt, table } from './cp_ui.js';

route('reference', async () => {
  const ref = await api('/reference');
  const byCat = Object.entries(ref.categories).map(([cat, ids]) => `<div class="panel"><h3>${esc(cat)} (${ids.length})</h3>
    ${table(['Id', 'Name'], ref.families.filter(f => f.category === cat).map(f => [`<b>${esc(f.id)}</b>`, esc(f.name)]))}</div>`).join('');
  app().innerHTML = `<h1>Families &amp; clades</h1>
    <p class="lead">The reference lists built into the toolkit (src/genome_data.py): ${ref.families.length} Ca²⁺ signalling gene
      families in four categories, the plant clades the taxonomy helper recognises, and the example species database.</p>
    <h2>Ca²⁺ signalling families</h2><div class="grid wide">${byCat}</div>
    <h2>Clades</h2>
    <p class="small mute">Used by the “land plants” and “angiosperms” groupings of the clade test. A clade name not listed here
      counts as neither.</p>
    ${table(['Clade', 'Example genera (for inferring a clade from a genus)', 'Land plant', 'Angiosperm'],
      ref.clades.map(c => [esc(c.name), esc(c.genera.join(', ')), c.land_plant ? '<span class="yes">yes</span>' : '<span class="no">no</span>',
        c.angiosperm ? '<span class="yes">yes</span>' : '<span class="no">no</span>']))}
    <h2>Example species database</h2>
    <p class="small mute">create_example_database(): ${ref.example_species.length} representative species with the genome sizes and gene counts as
      typed into the code (not checked here against the genome papers; check them before relying on these numbers).
      The example dataset's species come from here.</p>
    ${table(['Id', 'Species', 'Common name', 'Clade', 'Genes', 'Genome (Mb)', 'Traits'],
      ref.example_species.map(s => [`<b>${esc(s.id)}</b>`, `<i>${esc(s.scientific_name)}</i>`, esc(s.common_name || ''), esc(s.clade || ''),
        `<span class="num">${fmt(s.n_genes)}</span>`, `<span class="num">${fmt(s.genome_size_mb)}</span>`,
        esc(Object.entries(s.traits).filter(([, v]) => v === true).map(([k]) => k.replace(/_/g, ' ')).join(', '))]))}`;
});
