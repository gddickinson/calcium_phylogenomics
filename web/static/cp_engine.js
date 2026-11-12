// JS port of the toolkit's analyses for the static site: web/analysis.py calling src/gene_family_evolution.py
// (GeneFamilyProfile, ExpansionContractionAnalyzer, CladSpecificAnalyzer, EvolutionaryRateAnalyzer,
// FunctionalEnrichmentAnalyzer) and src/orthology.py (Orthogroups.tsv parsing, OrthologyDatabase statistics).
// Output has the same shape as the Python API after clean(); cp_engine.test.mjs checks it against
// tests/fixtures/engine_fixture.json (regenerate with: python scripts/make_engine_fixture.py).
import { mannWhitneyGreater, fisherGreater, pearson, polyfit1, mean } from './cp_stats.js';

// JSON-safe copy, as web/analysis.py clean(): NaN -> null, +/-Infinity -> 'inf'/'-inf'.
export function clean(v) {
  if (Array.isArray(v)) return v.map(clean);
  if (v && typeof v === 'object') return Object.fromEntries(Object.entries(v).map(([k, x]) => [k, clean(x)]));
  if (typeof v === 'number') return Number.isNaN(v) ? null : v === Infinity ? 'inf' : v === -Infinity ? '-inf' : v;
  return v;
}

const variance = v => { const m = mean(v); return v.reduce((s, x) => s + (x - m) ** 2, 0) / v.length; };

export function groupMap(ds, grouping, ref) {
  const rules = {
    clade: null,
    land_plant: [new Set(ref.land_plant_clades), 'Land plants', 'Not land plants'],
    angiosperm: [new Set(ref.angiosperm_clades), 'Angiosperms', 'Not angiosperms'],
  };
  if (!(grouping in rules)) throw new Error(`unknown grouping '${grouping}'`);
  const rule = rules[grouping], out = {};
  for (const sp of ds.species) {
    const clade = ds.clade[sp];
    if (!clade) continue;
    out[sp] = rule === null ? clade : (rule[0].has(clade) ? rule[1] : rule[2]);
  }
  return out;
}

export function familyCounts(ds, family) {
  const col = ds.families[family];
  if (!col) throw new Error(`family '${family}' is not in the dataset`);
  const out = {};
  for (const sp of ds.species) if (sp in col) out[sp] = Math.trunc(col[sp]);
  return out;
}

// CladSpecificAnalyzer.test_clade_expansion
export function testCladeExpansion(counts, groups, label) {
  const inC = [], outC = [];
  for (const [sp, n] of Object.entries(counts)) {
    const g = groups[sp];
    if (g === label) inC.push(n); else if (g) outC.push(n);
  }
  if (inC.length < 2 || outC.length < 2) {
    return { test: 'Mann-Whitney U', clade: label, p_value: null, significant: false,
      mean_in_clade: inC.length ? mean(inC) : 0, mean_out_clade: outC.length ? mean(outC) : 0 };
  }
  const { statistic, pvalue } = mannWhitneyGreater(inC, outC);
  const mi = mean(inC), mo = mean(outC);
  return { test: 'Mann-Whitney U', clade: label, statistic, p_value: pvalue, significant: pvalue < 0.05,
    mean_in_clade: mi, mean_out_clade: mo, fold_change: mo > 0 ? mi / mo : Infinity };
}

// EvolutionaryRateAnalyzer.calculate_birth_death_rates
export function birthDeath(counts, lengths, anc) {
  const measured = Object.entries(counts).filter(([sp]) => sp in lengths);
  let totalChange = 0, totalTime = 0;
  for (const [sp, n] of measured) { totalChange += Math.abs(n - anc); totalTime += lengths[sp]; }
  if (totalTime === 0) return { birth_rate: 0, death_rate: 0, net_rate: 0, total_change: totalChange, total_time: totalTime };
  const rate = totalChange / totalTime;
  const exp = measured.filter(([, n]) => n > anc).length, con = measured.filter(([, n]) => n < anc).length;
  let birth = 0, death = 0;
  if (exp + con > 0) { const f = exp / (exp + con); birth = rate * f; death = rate * (1 - f); }
  return { birth_rate: birth, death_rate: death, net_rate: birth - death, total_change: totalChange, total_time: totalTime };
}

export function traitCorrelation(counts, trait) {
  const pts = Object.entries(counts).filter(([sp]) => sp in trait).map(([sp, n]) => [sp, n, Number(trait[sp])]);
  const res = { n: pts.length, points: pts, r: null, p_value: null, slope: null, intercept: null };
  if (pts.length < 2) return res;
  const x = pts.map(p => p[1]), y = pts.map(p => p[2]);
  const { r, p } = pearson(x, y);
  res.r = r; res.p_value = p;
  if (pts.length > 2 && new Set(x).size > 1) [res.slope, res.intercept] = polyfit1(x, y);
  return res;
}

// web/analysis.py analyze(): all per-family analyses for one family.
export function analyze(ds, params, ref) {
  const family = params.family;
  const anc = Math.trunc(Number(params.ancestral_count ?? 1));
  const fold = Number(params.fold_change_threshold ?? 2.0);
  const counts = familyCounts(ds, family);
  const entries = Object.entries(counts);
  if (!entries.length) throw new Error(`family '${family}' has no copy numbers`);
  const vals = entries.map(e => e[1]);
  const m = mean(vals);
  let best = entries[0];
  for (const e of entries) if (e[1] > best[1]) best = e;
  const groups = groupMap(ds, params.grouping || 'clade', ref);
  const labels = [...new Set(entries.filter(([sp]) => sp in groups).map(([sp]) => groups[sp]))];
  const tests = labels.map(label => ({ ...testCladeExpansion(counts, groups, label),
    n_in: entries.filter(([sp]) => groups[sp] === label).length,
    n_out: entries.filter(([sp]) => sp in groups && groups[sp] !== label).length }));
  const out = {
    family,
    counts: entries,
    profile: { n: entries.length, mean: m, variance: variance(vals), max_species: best[0], max_count: best[1],
      expansion_score: m === 0 ? 0 : Math.max(...vals) / m },
    expansions: entries.filter(([, n]) => n >= anc * fold),
    contractions: entries.filter(([, n]) => n < anc),
    groups, clade_tests: tests, rates: null, trait: null,
  };
  const tcol = params.time_column;
  if (tcol) {
    const times = ds.numeric[tcol];
    if (!times) throw new Error(`column '${tcol}' is not in the dataset`);
    const per = {};
    for (const [sp, n] of entries) if (sp in times && times[sp] > 0) per[sp] = (n - anc) / times[sp];
    out.rates = { time_column: tcol, per_species: per, birth_death: birthDeath(counts, times, anc) };
  }
  if (params.trait) {
    if (!ds.numeric[params.trait]) throw new Error(`column '${params.trait}' is not in the dataset`);
    out.trait = { name: params.trait, ...traitCorrelation(counts, ds.numeric[params.trait]) };
  }
  return clean(out);
}

// FunctionalEnrichmentAnalyzer.test_enrichment (rows sorted by p-value, stable like pandas sort_values).
export function enrichment(expandedList, allFamilies, categories) {
  if (!categories || !Object.keys(categories).length) throw new Error('give at least one category');
  const universe = new Set(allFamilies);
  const expanded = new Set(expandedList.filter(f => universe.has(f)));
  const nExp = expanded.size, nTot = universe.size;
  const rows = Object.entries(categories).map(([category, fams]) => {
    const cat = new Set(fams.filter(f => universe.has(f)));
    const a = [...cat].filter(f => expanded.has(f)).length, b = cat.size - a;
    const c = nExp - a, d = nTot - nExp - b;
    const { oddsratio, pvalue } = fisherGreater([[a, b], [c, d]]);
    return { category, n_expanded: a, n_category: cat.size, odds_ratio: oddsratio, p_value: pvalue, enriched: pvalue < 0.05 };
  });
  rows.sort((r1, r2) => r1.p_value - r2.p_value);
  return clean(rows);
}

// OrthoFinderInterface.parse_orthogroups + OrthologyDatabase statistics (web/analysis.py orthogroups()).
export function orthogroups(text) {
  const lines = text.split(/\r\n|\r|\n/).filter(l => l.trim());
  if (lines.length < 2) throw new Error('expected a header line and at least one orthogroup');
  const speciesIds = lines[0].trim().split('\t').slice(1);
  const all = new Set(), groups = [];
  for (const line of lines.slice(1)) {
    const parts = line.trim().split('\t');
    const genes = {};
    speciesIds.forEach((sp, i) => { if (i + 1 < parts.length && parts[i + 1]) genes[sp] = parts[i + 1].split(', '); });
    Object.keys(genes).forEach(sp => all.add(sp));
    const lens = Object.values(genes).map(g => g.length);
    groups.push({ id: parts[0], counts: Object.fromEntries(Object.entries(genes).map(([s, g]) => [s, g.length])),
      n_genes: lens.reduce((s, n) => s + n, 0), n_species: lens.length, single_copy: lens.every(n => n === 1) });
  }
  const byId = new Map(groups.map(g => [g.id, g]));
  const unique = [...byId.values()];
  return clean({
    species: [...all].sort(),
    groups,
    stats: { n_orthogroups: unique.length, n_species: all.size,
      single_copy_orthologs: unique.filter(g => g.single_copy).length,
      core_orthologs: unique.filter(g => g.n_species === all.size).length },
  });
}
