// Small SVG charts (no libraries): horizontal bars, scatter with a fitted line, heatmap and histogram.
// Colours come from CSS classes in style_app.css; every mark has a <title> tooltip and charts have aria labels.
import { esc } from './core.js';

const ticks = (lo, hi, n = 5) => {
  if (hi === lo) return [lo];
  const step0 = (hi - lo) / n, mag = 10 ** Math.floor(Math.log10(step0));
  const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => s >= step0);
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9 * step; v += step) out.push(+v.toPrecision(12));
  return out;
};
const num = v => (Math.abs(v) >= 1e5 || (Math.abs(v) < 1e-2 && v !== 0) ? v.toExponential(1) : String(+v.toPrecision(4)));

// items: [{label, value, cls, title}]; refs: [{value, label}] drawn as dashed vertical lines.
export function barChart({ items, refs = [], xLabel = '', aria = 'Bar chart' }) {
  const rowH = 22, left = 92, right = 46, top = 10 + refs.length * 12, W = 640;
  const H = top + items.length * rowH + 40;
  const max = Math.max(1e-9, ...items.map(i => i.value), ...refs.map(r => r.value));
  const lo = Math.min(0, ...items.map(i => i.value));
  const x = v => left + ((v - lo) / (max - lo)) * (W - left - right);
  const grid = ticks(lo, max).map(t => `<line class="grid-l" x1="${x(t)}" x2="${x(t)}" y1="${top}" y2="${H - 30}"/>
    <text x="${x(t)}" y="${H - 16}" text-anchor="middle">${num(t)}</text>`).join('');
  const bars = items.map((it, i) => {
    const y = top + i * rowH, x0 = x(0), x1 = x(it.value), w = Math.abs(x1 - x0);
    return `<g><title>${esc(it.title || `${it.label}: ${it.value}`)}</title>
      <text x="${left - 6}" y="${y + rowH / 2 + 4}" text-anchor="end">${esc(it.label)}</text>
      <rect class="bar ${it.cls || ''}" x="${Math.min(x0, x1)}" y="${y + 3}" width="${w}" height="${rowH - 6}" rx="3"/>
      <text class="val" x="${Math.max(x0, x1) + 5}" y="${y + rowH / 2 + 4}">${esc(num(it.value))}</text></g>`;
  }).join('');
  const refL = refs.map((r, k) => `<g><title>${esc(r.label)}: ${r.value}</title><line class="ref-l" x1="${x(r.value)}" x2="${x(r.value)}"
    y1="${top - 6 - (refs.length - 1 - k) * 12}" y2="${H - 30}"/><text class="ref-t" x="${x(r.value) + 3}" y="${top - 8 - (refs.length - 1 - k) * 12}">${esc(r.label)}</text></g>`).join('');
  const zero = lo < 0 ? `<line class="ref-l" x1="${x(0)}" x2="${x(0)}" y1="${top}" y2="${H - 30}"/>` : '';
  return `<svg class="plot" viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(aria)}">${grid}${zero}${bars}${refL}
    <text class="axis-label" x="${(left + W - right) / 2}" y="${H - 2}" text-anchor="middle">${esc(xLabel)}</text></svg>`;
}

// points: [{x, y, label}]; line: {slope, intercept} or null.
export function scatter({ points, line = null, xLabel = '', yLabel = '', aria = 'Scatter plot' }) {
  const W = 560, H = 380, l = 64, r = 20, t = 14, b = 46;
  const xs = points.map(p => p.x), ys = points.map(p => p.y);
  const pad = (lo, hi) => (hi === lo ? [lo - 1, hi + 1] : [lo - (hi - lo) * 0.08, hi + (hi - lo) * 0.08]);
  const [x0, x1] = pad(Math.min(...xs), Math.max(...xs)), [y0, y1] = pad(Math.min(...ys), Math.max(...ys));
  const X = v => l + (v - x0) / (x1 - x0) * (W - l - r), Y = v => H - b - (v - y0) / (y1 - y0) * (H - t - b);
  const gx = ticks(x0, x1).map(v => `<line class="grid-l" x1="${X(v)}" x2="${X(v)}" y1="${t}" y2="${H - b}"/><text x="${X(v)}" y="${H - b + 16}" text-anchor="middle">${num(v)}</text>`).join('');
  const gy = ticks(y0, y1).map(v => `<line class="grid-l" x1="${l}" x2="${W - r}" y1="${Y(v)}" y2="${Y(v)}"/><text x="${l - 6}" y="${Y(v) + 4}" text-anchor="end">${num(v)}</text>`).join('');
  const fit = line && line.slope !== null ? `<line class="fit-l" x1="${X(Math.min(...xs))}" y1="${Y(line.slope * Math.min(...xs) + line.intercept)}"
    x2="${X(Math.max(...xs))}" y2="${Y(line.slope * Math.max(...xs) + line.intercept)}"/>` : '';
  const dots = points.map(p => `<g><title>${esc(p.label)}: ${p.x}, ${p.y}</title><circle class="dot" cx="${X(p.x)}" cy="${Y(p.y)}" r="6"/>
    ${points.length <= 12 ? `<text class="lab" x="${X(p.x) + 9}" y="${Y(p.y) - 7}">${esc(p.label)}</text>` : ''}</g>`).join('');
  return `<svg class="plot sc" viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(aria)}">${gx}${gy}
    <rect class="axis-box" x="${l}" y="${t}" width="${W - l - r}" height="${H - t - b}"/>${fit}${dots}
    <text class="axis-label" x="${(l + W - r) / 2}" y="${H - 6}" text-anchor="middle">${esc(xLabel)}</text>
    <text class="axis-label" transform="translate(14 ${(t + H - b) / 2}) rotate(-90)" text-anchor="middle">${esc(yLabel)}</text></svg>`;
}

// rows: family ids; cols: species ids; value(row, col) -> number or undefined (no data). mode 'count' or 'pa'.
export function heatmap({ rows, cols, value, mode = 'count', aria = 'Heatmap' }) {
  const cell = Math.max(14, Math.min(34, Math.floor(560 / Math.max(cols.length, 1))));
  const left = 96, top = 74, W = left + cols.length * cell + 10, H = top + rows.length * cell + 10;
  let max = 0;
  rows.forEach(r => cols.forEach(c => { const v = value(r, c); if (v !== undefined) max = Math.max(max, v); }));
  const cells = rows.map((r, i) => cols.map((c, j) => {
    const v = value(r, c), x = left + j * cell, y = top + i * cell;
    const tip = `${r} · ${c}: ${v === undefined ? 'no data' : mode === 'pa' ? (v > 0 ? 'present' : 'absent') : v + ' copies'}`;
    if (v === undefined) return `<g><title>${esc(tip)}</title><rect class="hm-na" x="${x + 1}" y="${y + 1}" width="${cell - 2}" height="${cell - 2}"/></g>`;
    const op = mode === 'pa' ? (v > 0 ? 1 : 0) : max ? 0.12 + 0.88 * v / max : 0.12;
    return `<g><title>${esc(tip)}</title><rect class="hm ${mode === 'pa' && !(v > 0) ? 'hm-abs' : ''}" x="${x + 1}" y="${y + 1}"
      width="${cell - 2}" height="${cell - 2}" fill-opacity="${op.toFixed(3)}"/></g>`;
  }).join('')).join('');
  const rl = rows.map((r, i) => `<text x="${left - 6}" y="${top + i * cell + cell / 2 + 4}" text-anchor="end">${esc(r)}</text>`).join('');
  const cl = cols.map((c, j) => `<text transform="translate(${left + j * cell + cell / 2 + 4} ${top - 6}) rotate(-60)">${esc(c)}</text>`).join('');
  return { svg: `<svg class="plot hmap" viewBox="0 0 ${W} ${H}" style="max-width:${W}px" role="img" aria-label="${esc(aria)}">${cells}${rl}${cl}</svg>`, max };
}

// Histogram with `bins` equal-width bins (like matplotlib's hist) and a dashed median line.
export function histogram({ values, bins = 30, xLabel = '', aria = 'Histogram' }) {
  const W = 600, H = 300, l = 50, r = 16, t = 14, b = 46;
  const lo = Math.min(...values), hi = Math.max(...values), span = hi - lo || 1;
  const counts = new Array(bins).fill(0);
  values.forEach(v => { counts[Math.min(bins - 1, Math.floor((v - lo) / span * bins))]++; });
  const maxC = Math.max(...counts);
  const X = v => l + (v - lo) / span * (W - l - r), Y = c => H - b - c / maxC * (H - t - b);
  const bw = (W - l - r) / bins;
  const s = [...values].sort((a, c) => a - c), m = s.length % 2 ? s[(s.length - 1) / 2] : (s[s.length / 2 - 1] + s[s.length / 2]) / 2;
  const bars = counts.map((c, i) => `<g><title>${num(lo + i * span / bins)}–${num(lo + (i + 1) * span / bins)}: ${c}</title>
    <rect class="bar" x="${l + i * bw + 1}" y="${Y(c)}" width="${Math.max(bw - 2, 1)}" height="${H - b - Y(c)}" rx="2"/></g>`).join('');
  const gy = ticks(0, maxC).filter(Number.isInteger).map(v => `<line class="grid-l" x1="${l}" x2="${W - r}" y1="${Y(v)}" y2="${Y(v)}"/><text x="${l - 6}" y="${Y(v) + 4}" text-anchor="end">${num(v)}</text>`).join('');
  const gx = ticks(lo, hi).map(v => `<text x="${X(v)}" y="${H - b + 16}" text-anchor="middle">${num(v)}</text>`).join('');
  return `<svg class="plot" viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(aria)}">${gy}${bars}${gx}
    <g><title>median ${num(m)}</title><line class="ref-l" x1="${X(m)}" x2="${X(m)}" y1="${t}" y2="${H - b}"/>
    <text class="ref-t" x="${X(m) + 4}" y="${t + 10}">median ${num(m)}</text></g>
    <text class="axis-label" x="${(l + W - r) / 2}" y="${H - 6}" text-anchor="middle">${esc(xLabel)}</text></svg>`;
}
