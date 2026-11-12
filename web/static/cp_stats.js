// Statistics used by the toolkit, ported from scipy.stats / numpy for the static site (no dependencies):
// Mann-Whitney U (alternative 'greater', scipy's method='auto'), Fisher's exact test (2x2, 'greater'),
// Pearson r with its two-sided p-value, and a degree-1 least-squares fit (numpy.polyfit).
// Checked against scipy through tests/fixtures/engine_fixture.json (cp_engine.test.mjs).

const LANCZOS = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
  -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];

export function lgamma(x) {
  if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
  x -= 1;
  let a = LANCZOS[0];
  const t = x + 7.5;
  for (let i = 1; i < 9; i++) a += LANCZOS[i] / (x + i);
  return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
}

const EPS = 1e-16, FPMIN = 1e-300;

// Regularised upper incomplete gamma Q(a, x) (series / Lentz continued fraction).
function gammaQ(a, x) {
  if (x <= 0) return 1;
  const lg = lgamma(a);
  if (x < a + 1) {
    let ap = a, sum = 1 / a, del = sum;
    for (let n = 0; n < 1000; n++) { ap += 1; del *= x / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * EPS) break; }
    return 1 - sum * Math.exp(-x + a * Math.log(x) - lg);
  }
  let b = x + 1 - a, c = 1 / FPMIN, d = 1 / b, h = d;
  for (let i = 1; i < 1000; i++) {
    const an = -i * (i - a); b += 2;
    d = an * d + b; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = b + an / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; const del = d * c; h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return Math.exp(-x + a * Math.log(x) - lg) * h;
}

export function erfc(x) { return x >= 0 ? gammaQ(0.5, x * x) : 2 - gammaQ(0.5, x * x); }
export const normSf = z => 0.5 * erfc(z / Math.SQRT2);

// Regularised incomplete beta I_x(a, b).
function betacf(a, b, x) {
  const qab = a + b, qap = a + 1, qam = a - 1;
  let c = 1, d = 1 - qab * x / qap; if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d;
  let h = d;
  for (let m = 1; m <= 3000; m++) {
    const m2 = 2 * m;
    let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; const del = d * c; h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}
export function betainc(a, b, x) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
}

const mean = v => v.reduce((s, x) => s + x, 0) / v.length;

// Average ranks (1-based) with tie group sizes, like scipy's _rankdata(..., 'average', return_ties=True).
function rankAverage(v) {
  const idx = v.map((x, i) => i).sort((i, j) => v[i] - v[j]);
  const ranks = new Array(v.length), ties = [];
  for (let i = 0; i < idx.length;) {
    let j = i; while (j + 1 < idx.length && v[idx[j + 1]] === v[idx[i]]) j++;
    const r = (i + j) / 2 + 1;
    for (let k = i; k <= j; k++) ranks[idx[k]] = r;
    ties.push(j - i + 1); i = j + 1;
  }
  return { ranks, ties };
}

// Null distribution of U for sample sizes m, n: coefficients of the Gaussian binomial [m+n choose m]_q.
function uCounts(m, n) {
  if (m > n) [m, n] = [n, m];
  const len = m * n + 1;
  let c = new Float64Array(len); c[0] = 1;
  for (let i = 1; i <= m; i++) {
    const up = n + i;                                     // multiply by (1 - q^(n+i))
    for (let k = len - 1; k >= up; k--) c[k] -= c[k - up];
    for (let k = i; k < len; k++) c[k] += c[k - i];       // divide by (1 - q^i)
  }
  return c;
}

// scipy.stats.mannwhitneyu(x, y, alternative='greater') with the default method='auto' and continuity correction.
export function mannWhitneyGreater(x, y) {
  const n1 = x.length, n2 = y.length;
  const { ranks, ties } = rankAverage([...x, ...y]);
  const R1 = ranks.slice(0, n1).reduce((s, r) => s + r, 0);
  const U1 = R1 - n1 * (n1 + 1) / 2;
  const anyTies = ties.some(t => t > 1);
  const exact = !(n1 > 8 && n2 > 8) && !anyTies;
  let p;
  if (exact) {
    const c = uCounts(n1, n2);
    const total = c.reduce((s, v) => s + v, 0);
    let tail = 0;
    for (let k = Math.round(U1); k < c.length; k++) tail += c[k];
    p = tail / total;
  } else {
    const n = n1 + n2;
    const tieTerm = ties.reduce((s, t) => s + t ** 3 - t, 0);
    const s = Math.sqrt(n1 * n2 / 12 * ((n + 1) - tieTerm / (n * (n - 1))));
    const z = (U1 - n1 * n2 / 2 - 0.5) / s;
    p = normSf(z);
  }
  return { statistic: U1, pvalue: Math.min(Math.max(p, 0), 1), method: exact ? 'exact' : 'asymptotic' };
}

function lchoose(n, k) { return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1); }

// scipy.stats.fisher_exact(table, alternative='greater') for a 2x2 table [[a, b], [c, d]].
export function fisherGreater([[a, b], [c, d]]) {
  if (a + c === 0 || b + d === 0 || a + b === 0 || c + d === 0) return { oddsratio: NaN, pvalue: 1 };
  const oddsratio = c > 0 && b > 0 ? (a * d) / (c * b) : Infinity;
  const n1 = a + b, n2 = c + d, N = n1 + n2, draws = b + d;
  const lo = Math.max(0, draws - n2);
  let p = 0;
  for (let k = lo; k <= b; k++) p += Math.exp(lchoose(n1, k) + lchoose(n2, draws - k) - lchoose(N, draws));
  return { oddsratio, pvalue: Math.min(p, 1) };
}

// scipy.stats.pearsonr(x, y): r and the two-sided p-value. NaN for constant input; p = 1 for n = 2.
export function pearson(x, y) {
  const n = x.length;
  if (n < 2) throw new Error('need at least 2 points');
  const mx = mean(x), my = mean(y);
  const xm = x.map(v => v - mx), ym = y.map(v => v - my);
  const nx = Math.hypot(...xm), ny = Math.hypot(...ym);
  if (nx === 0 || ny === 0) return { r: NaN, p: NaN };
  let r = 0;
  for (let i = 0; i < n; i++) r += (xm[i] / nx) * (ym[i] / ny);
  r = Math.max(-1, Math.min(1, r));
  if (n === 2) return { r, p: 1 };
  const p = Math.abs(r) === 1 ? 0 : betainc((n - 2) / 2, 0.5, 1 - r * r);
  return { r, p };
}

// numpy.polyfit(x, y, 1) -> [slope, intercept]
export function polyfit1(x, y) {
  const mx = mean(x), my = mean(y);
  let sxy = 0, sxx = 0;
  for (let i = 0; i < x.length; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; }
  const slope = sxy / sxx;
  return [slope, my - slope * mx];
}

export { mean };
