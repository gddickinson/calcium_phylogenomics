// Dataset handling in the browser: parse the CSV/TSV table the Data page accepts into the dataset JSON that the
// analyses take (format documented in web/reference.py), turn parsed orthogroups into a table, and keep the
// current dataset for the session (localStorage, with the illustrative demo as the fallback).
//
// Table format: one row per species. Columns: species (or species_id), optional clade, optional branch_length and
// divergence_time, trait_* numeric trait columns, and every other column is a gene family (copy numbers,
// non-negative integers). A blank cell (or NA) means "no data", which is different from 0 copies.

const RESERVED_NUMERIC = ['branch_length', 'divergence_time'];
const MISSING = new Set(['', 'na', 'nan', 'n/a', '-']);

function splitLine(line, sep) {
  if (sep === '\t' || !line.includes('"')) return line.split(sep).map(s => s.trim());
  const out = []; let cur = '', q = false;
  for (let i = 0; i < line.length; i++) {
    const ch = line[i];
    if (q) { if (ch === '"' && line[i + 1] === '"') { cur += '"'; i++; } else if (ch === '"') q = false; else cur += ch; }
    else if (ch === '"') q = true; else if (ch === sep) { out.push(cur.trim()); cur = ''; } else cur += ch;
  }
  out.push(cur.trim());
  return out;
}

export function parseTable(text, name = 'my data') {
  const lines = String(text).split(/\r\n|\r|\n/).filter(l => l.trim() && !l.trim().startsWith('#'));
  if (lines.length < 2) throw new Error('Need a header row and at least one species row.');
  const sep = lines[0].includes('\t') ? '\t' : lines[0].includes(';') && !lines[0].includes(',') ? ';' : ',';
  const header = splitLine(lines[0], sep);
  const lower = header.map(h => h.toLowerCase());
  const spCol = lower.findIndex(h => h === 'species' || h === 'species_id');
  if (spCol < 0) throw new Error('The header needs a "species" (or "species_id") column.');
  const cladeCol = lower.indexOf('clade');
  const ds = { name, source: 'user', species: [], clade: {}, families: {}, numeric: {} };
  const roles = header.map((h, i) => {
    if (i === spCol) return ['species'];
    if (i === cladeCol) return ['clade'];
    if (!h) throw new Error(`Column ${i + 1} has no name.`);
    if (RESERVED_NUMERIC.includes(lower[i])) return ['numeric', lower[i]];
    if (lower[i].startsWith('trait_')) return ['numeric', h];
    return ['family', h];
  });
  const seen = new Set();
  for (const [i, r] of roles.entries()) {
    const key = r[0] + ':' + (r[1] || '');
    if (r[1] && seen.has(key)) throw new Error(`Column "${header[i]}" appears twice.`);
    seen.add(key);
    if (r[0] === 'numeric') ds.numeric[r[1]] = {};
    if (r[0] === 'family') ds.families[r[1]] = {};
  }
  if (!Object.keys(ds.families).length) throw new Error('No gene-family columns found (columns other than species, clade, branch_length, divergence_time and trait_*).');
  lines.slice(1).forEach((line, li) => {
    const cells = splitLine(line, sep);
    const sp = cells[spCol];
    if (!sp) throw new Error(`Row ${li + 2}: no species id.`);
    if (ds.species.includes(sp)) throw new Error(`Row ${li + 2}: species "${sp}" appears twice.`);
    ds.species.push(sp);
    roles.forEach((r, i) => {
      const raw = cells[i] ?? '';
      if (r[0] === 'clade') { if (raw) ds.clade[sp] = raw; return; }
      if (r[0] === 'species' || MISSING.has(raw.toLowerCase())) return;
      const v = Number(raw);
      if (!Number.isFinite(v)) throw new Error(`Row ${li + 2}, column "${header[i]}": "${raw}" is not a number.`);
      if (r[0] === 'family') {
        if (!Number.isInteger(v) || v < 0) throw new Error(`Row ${li + 2}, column "${header[i]}": copy numbers must be whole numbers >= 0.`);
        ds.families[r[1]][sp] = v;
      } else ds.numeric[r[1]][sp] = v;
    });
  });
  return ds;
}

// Parsed orthogroups (cp_engine.orthogroups / POST api/orthogroups) -> table text, one family column per orthogroup.
// Species absent from an orthogroup get 0 copies (OrthologyDatabase.get_gene_count_matrix does the same).
export function orthogroupsToTable(parsed, maxGroups = 500) {
  const groups = parsed.groups.slice(0, maxGroups);
  const head = ['species', ...groups.map(g => g.id)];
  const rows = parsed.species.map(sp => [sp, ...groups.map(g => g.counts[sp] || 0)].join('\t'));
  return [head.join('\t'), ...rows].join('\n') + '\n';
}

// --- current dataset (per browser) ------------------------------------------------------------------
const KEY = 'cp-dataset-v1';
let current = null;

export function saveDataset(ds, text, params = null) {
  current = { ds, text, params };
  try { localStorage.setItem(KEY, JSON.stringify(current)); } catch { /* storage unavailable: session only */ }
}

export function clearDataset() {
  current = null;
  try { localStorage.removeItem(KEY); } catch { /* ignore */ }
}

// The dataset in use: the user's saved table if any, else the illustrative demo (from api('/demo')).
export async function currentDataset(api) {
  if (!current) {
    try { const s = JSON.parse(localStorage.getItem(KEY) || 'null'); if (s && s.ds && s.ds.species) current = s; } catch { /* ignore */ }
  }
  if (current) return current;
  const d = await api('/demo');
  return { ds: d.dataset, text: d.csv, params: d.params, demo: d };
}
