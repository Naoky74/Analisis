/* ============================================================
   ANÁLISIS NUMÉRICO — MÉTODOS DE BÚSQUEDA DE RAÍCES
   Capítulo 6 — Chapra & Canale
   Estudiante: Juan David Vasquez
   ============================================================ */

'use strict';

// ============================================================
// UTILIDADES GENERALES
// ============================================================
const fmt = (v, d = 8) => {
  if (v === null || v === undefined) return '—';
  if (!isFinite(v)) return '±∞';
  return parseFloat(v.toFixed(d)).toString();
};
const fmtE = (v, d = 4) => {
  if (v === null || v === undefined || !isFinite(v)) return '—';
  return v.toExponential(d);
};
const pct = (v) => {
  if (v === null || v === undefined || !isFinite(v)) return '—';
  return fmt(v, 6) + '%';
};

// Configuración adaptada al tema Modern Lab (Claro)
const plotLayout = (title, xLabel = 'x', yLabel = 'f(x)') => ({
  title: { text: title, font: { color: '#0f172a', family: 'Inter, sans-serif', size: 16 } },
  paper_bgcolor: '#ffffff',
  plot_bgcolor: '#f8fafc',
  font: { color: '#475569', family: 'JetBrains Mono, Courier New, monospace', size: 11 },
  xaxis: {
    title: { text: xLabel, font: { color: '#475569' } },
    gridcolor: '#e2e8f0', zerolinecolor: '#94a3b8', zerolinewidth: 2,
    color: '#475569', tickfont: { color: '#475569' }
  },
  yaxis: {
    title: { text: yLabel, font: { color: '#475569' } },
    gridcolor: '#e2e8f0', zerolinecolor: '#94a3b8', zerolinewidth: 2,
    color: '#475569', tickfont: { color: '#475569' }
  },
  legend: { font: { color: '#475569' }, bgcolor: 'rgba(255,255,255,0.8)' },
  margin: { l: 60, r: 30, t: 50, b: 50 },
  autosize: true
});

const plotConfig = { responsive: true, displaylogo: false, modeBarButtonsToRemove: ['sendDataToCloud'] };

function linspace(a, b, n) {
  const arr = [];
  for (let i = 0; i < n; i++) arr.push(a + (b - a) * i / (n - 1));
  return arr;
}

// ============================================================
// MÉTODOS NUMÉRICOS
// ============================================================

function fixedPoint(g, f, x0, tol, maxIter = 100) {
  const rows = [];
  let xPrev = x0;
  rows.push({ n: 0, x: x0, fx: f(x0), ea: null, stop: '—' });
  for (let i = 1; i <= maxIter; i++) {
    const xNew = g(xPrev);
    const ea = Math.abs((xNew - xPrev) / xNew) * 100;
    const stopped = ea <= tol;
    rows.push({ n: i, x: xNew, fx: f(xNew), ea, stop: pct(ea), converged: stopped });
    if (stopped) break;
    xPrev = xNew;
  }
  return rows;
}

function newtonRaphson(f, df, x0, tol, maxIter = 50, fixedN = false) {
  const rows = [];
  rows.push({ n: 0, x: x0, fx: f(x0), dfx: df(x0), ea: null, stop: '—' });
  let x = x0;
  for (let i = 1; i <= maxIter; i++) {
    const dfVal = df(x);
    if (Math.abs(dfVal) < 1e-15) {
      rows.push({ n: i, x, fx: f(x), dfx: dfVal, ea: null, stop: '⚠️ f\'(x)≈0', diverged: true });
      break;
    }
    const xNew = x - f(x) / dfVal;
    const ea = Math.abs((xNew - x) / xNew) * 100;
    const stopped = !fixedN && tol !== null && ea <= tol;
    rows.push({ n: i, x: xNew, fx: f(xNew), dfx: df(xNew), ea, stop: pct(ea), converged: stopped, diverged: !isFinite(xNew) });
    if (!isFinite(xNew) || Math.abs(xNew) > 1e10) {
      rows[rows.length - 1].diverged = true;
      break;
    }
    if (stopped) break;
    x = xNew;
  }
  return rows;
}

function secant(f, x0, x1, tol, maxIter = 50, fixedN = false) {
  const rows = [];
  rows.push({ n: 0, x: x0, fx: f(x0), ea: null, stop: '—' });
  rows.push({ n: 1, x: x1, fx: f(x1), ea: null, stop: '—' });
  let xPrev = x0, xCurr = x1;
  for (let i = 2; i <= maxIter + 1; i++) {
    const fPrev = f(xPrev), fCurr = f(xCurr);
    if (Math.abs(fCurr - fPrev) < 1e-15) {
      rows.push({ n: i, x: xCurr, fx: fCurr, ea: null, stop: '⚠️ f(xi)=f(xi-1)', diverged: true });
      break;
    }
    const xNew = xCurr - fCurr * (xCurr - xPrev) / (fCurr - fPrev);
    const ea = Math.abs((xNew - xCurr) / xNew) * 100;
    const stopped = !fixedN && tol !== null && ea <= tol;
    rows.push({ n: i, x: xNew, fx: f(xNew), ea, stop: pct(ea), converged: stopped, diverged: !isFinite(xNew) });
    if (!isFinite(xNew) || Math.abs(xNew) > 1e10) { rows[rows.length-1].diverged = true; break; }
    if (stopped || (fixedN && i - 1 >= maxIter)) break;
    xPrev = xCurr;
    xCurr = xNew;
  }
  return rows;
}

function modSecant(f, x0, delta, tol, maxIter = 50, fixedN = false) {
  const rows = [];
  rows.push({ n: 0, x: x0, fx: f(x0), ea: null, stop: '—' });
  let x = x0;
  for (let i = 1; i <= maxIter; i++) {
    const fx = f(x);
    const fxd = f(x + delta * x);
    const denom = fxd - fx;
    if (Math.abs(denom) < 1e-15) {
      rows.push({ n: i, x, fx, ea: null, stop: '⚠️ denominador≈0', diverged: true });
      break;
    }
    const xNew = x - (delta * x * fx) / denom;
    const ea = Math.abs((xNew - x) / xNew) * 100;
    const stopped = !fixedN && tol !== null && ea <= tol;
    rows.push({ n: i, x: xNew, fx: f(xNew), ea, stop: pct(ea), converged: stopped });
    if (!isFinite(xNew)) { rows[rows.length-1].diverged = true; break; }
    if (stopped || (fixedN && i >= maxIter)) break;
    x = xNew;
  }
  return rows;
}

// ============================================================
// CONSTRUCCIÓN DE TABLAS HTML
// ============================================================
function buildTable(rows, columns) {
  const headers = columns.map(c => `<th>${c.label}</th>`).join('');
  const body = rows.map((r, idx) => {
    const cls = r.diverged ? 'diverge-row' : r.converged ? 'converged' : (idx === rows.length - 1 ? 'highlight-row' : '');
    const cells = columns.map(c => {
      let val = r[c.key];
      let display;
      if (c.key === 'n') display = val;
      else if (c.key === 'stop') display = val || '—';
      else if (c.key === 'ea' && (val === null || val === undefined)) display = '—';
      else display = c.fmt ? c.fmt(val) : fmt(val, c.dec || 8);
      const cellCls = r.diverged && c.key !== 'n' ? 'warning-cell' : '';
      return `<td class="${cellCls}">${display}</td>`;
    }).join('');
    return `<tr class="${cls}">${cells}</tr>`;
  }).join('');
  return `<table><thead><tr>${headers}</tr></thead><tbody>${body}</tbody></table>`;
}

const colsBase = [
  { key: 'n', label: 'n' },
  { key: 'x', label: 'xₙ', dec: 8 },
  { key: 'fx', label: 'f(xₙ)', dec: 8 },
  { key: 'ea', label: 'εa (%)', dec: 6 },
  { key: 'stop', label: 'Criterio' }
];

const colsNR = [
  { key: 'n', label: 'n' },
  { key: 'x', label: 'xₙ', dec: 8 },
  { key: 'fx', label: 'f(xₙ)', dec: 8 },
  { key: 'dfx', label: "f'(xₙ)", dec: 8 },
  { key: 'ea', label: 'εa (%)', dec: 6 },
  { key: 'stop', label: 'Criterio' }
];

function buildResult(rows, name, extra = '') {
  const last = rows[rows.length - 1];
  const x = last.x;
  const fx = last.fx;
  const ea = last.ea;
  const note = last.diverged ? '<span style="color:#ef4444">⚠️ No convergió</span>' : '<span style="color:#10b981">✓ Convergió</span>';
  return `
    <div class="result-box">
      <span style="font-weight:700; color:var(--primary); display:block; margin-bottom:0.5rem">${name}</span>
      <div style="font-size:1.2rem; font-weight:600;">x* ≈ ${fmt(x, 10)}</div>
      <div style="margin-top:0.4rem;font-family:'JetBrains Mono', monospace;font-size:0.8rem;color:var(--text-muted)">
        f(x*) = ${fmt(fx, 8)} &nbsp;|&nbsp; Iteraciones: ${last.n} &nbsp;|&nbsp; ${note}
        ${ea !== null ? `&nbsp;|&nbsp; εa final = ${pct(ea)}` : ''}
      </div>
      ${extra ? `<div style="margin-top:0.5rem;font-size:0.85rem;color:var(--text-muted)">${extra}</div>` : ''}
    </div>`;
}

// ============================================================
// EJERCICIOS ESPECÍFICOS
// ============================================================
function setupEx61() {
  const f = x => Math.sin(Math.sqrt(x)) - x;
  const g = x => Math.sin(Math.sqrt(x));
  const gp = x => Math.cos(Math.sqrt(x)) / (2 * Math.sqrt(x));

  const rows = fixedPoint(g, f, 0.5, 0.01, 200);

  if(document.getElementById('table61')) document.getElementById('table61').innerHTML = buildTable(rows, colsBase);
  if(document.getElementById('result61')) document.getElementById('result61').innerHTML = buildResult(rows, 'Raíz aproximada — Punto Fijo',
    `La convergencia es <strong>lineal</strong> porque la razón εa(n)/εa(n-1) tiende a una constante &asymp; |g'(x*)| = ${fmt(Math.abs(gp(rows[rows.length-1].x)), 4)}.`
  );

  const xs = linspace(0.01, 1.5, 400);
  const ys = xs.map(f);
  const root = rows[rows.length - 1].x;
  if(document.getElementById('plot61')) Plotly.newPlot('plot61', [
    { x: xs, y: ys, mode: 'lines', name: 'f(x) = sin(√x) − x', line: { color: '#3b82f6', width: 2.5 } },
    { x: xs, y: xs.map(g), mode: 'lines', name: 'g(x) = sin(√x)', line: { color: '#f59e0b', width: 2, dash: 'dash' } },
    { x: [0, 1.5], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } },
    { x: [root], y: [f(root)], mode: 'markers', name: `Raíz ≈ ${fmt(root, 6)}`, marker: { color: '#10b981', size: 10, line: { width: 2, color: 'white' } } }
  ], plotLayout('f(x) = sin(√x) − x y g(x) = sin(√x)'), plotConfig);
}

function setupEx62() {
  const f = x => 2*x**3 - 11.7*x**2 + 17.7*x - 5;
  const df = x => 6*x**2 - 23.4*x + 17.7;
  const xs = linspace(-0.5, 5, 500);
  const roots62 = findRootsNR(f, df, [0.3, 2.0, 3.6]);
  
  if(document.getElementById('plot62')) Plotly.newPlot('plot62', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#3b82f6', width: 2.5 } },
    { x: [-0.5, 5], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } },
    { x: roots62, y: roots62.map(r => f(r)), mode: 'markers', name: 'Raíces', marker: { color: '#10b981', size: 10 } }
  ], plotLayout('f(x) = 2x³ − 11.7x² + 17.7x − 5'), plotConfig);

  const rowsNR = newtonFixed(f, df, 3, 3);
  if(document.getElementById('table62')) document.getElementById('table62').innerHTML = buildTable(rowsNR, colsNR);
  if(document.getElementById('result62')) document.getElementById('result62').innerHTML = buildResult(rowsNR, 'Newton-Raphson (3 iteraciones)');
}

function setupEx63() {
  const f = x => -0.9*x**2 + 1.7*x + 2.5;
  const df = x => -1.8*x + 1.7;
  
  const rowsNR = newtonRaphson(f, df, 5, 0.01, 200);
  if(document.getElementById('table63')) document.getElementById('table63').innerHTML = buildTable(rowsNR, colsNR);
  const root = rowsNR[rowsNR.length - 1].x;
  if(document.getElementById('result63')) document.getElementById('result63').innerHTML = buildResult(rowsNR, 'Newton-Raphson', `Comprobación: f(${fmt(root,6)}) = ${fmt(f(root),10)}`);

  const xs = linspace(-2, 6, 400);
  if(document.getElementById('plot63')) Plotly.newPlot('plot63', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#8b5cf6', width: 2.5 } },
    { x: [-2, 6], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } },
    { x: [root, -0.971], y: [f(root), f(-0.971)], mode: 'markers', name: 'Raíces', marker: { color: '#10b981', size: 10 } }
  ], plotLayout('f(x) = −0.9x² + 1.7x + 2.5'), plotConfig);
}

function setupEx64() {
  const f = x => -1 + 5.5*x - 4*x**2 + 0.5*x**3;
  const df = x => 5.5 - 8*x + 1.5*x**2;
  const xs = linspace(-0.5, 8, 500);
  const roots64 = findRootsNR(f, df, [0.2, 3.0, 6.0]);
  
  if(document.getElementById('plot64')) Plotly.newPlot('plot64', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#10b981', width: 2.5 } },
    { x: [-0.5, 8], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } },
    { x: roots64, y: roots64.map(r => f(r)), mode: 'markers', name: 'Raíces', marker: { color: '#f59e0b', size: 10 } }
  ], plotLayout('f(x) = 0.5x³ − 4x² + 5.5x − 1'), plotConfig);

  const rows = newtonRaphson(f, df, 6.0, 0.01);
  if(document.getElementById('table64')) document.getElementById('table64').innerHTML = buildTable(rows, colsNR);
  if(document.getElementById('result64')) document.getElementById('result64').innerHTML = buildResult(rows, 'Newton-Raphson (Raíz mayor)');
}

function setupEx65() {
  const f = x => -1 + 5.5*x - 4*x**2 + 0.5*x**3;
  const df = x => 5.5 - 8*x + 1.5*x**2;
  const rows452 = newtonRaphson(f, df, 4.52, 0.01, 30);
  
  if(document.getElementById('table65')) document.getElementById('table65').innerHTML = buildTable(rows452, colsNR);
  if(document.getElementById('result65')) document.getElementById('result65').innerHTML = buildResult(rows452, 'NR con x₀ = 4.52');

  const xs = linspace(-0.5, 8, 600);
  if(document.getElementById('plot65')) Plotly.newPlot('plot65', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#10b981', width: 2.5 } },
    { x: xs, y: xs.map(df), mode: 'lines', name: "f'(x)", line: { color: '#f59e0b', width: 1.5, dash: 'dash' } },
    { x: [-0.5, 8], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } }
  ], plotLayout("Sensibilidad en NR"), plotConfig);
}

function setupEx66() {
  const f = x => -12 - 21*x + 18*x**2 - 2.4*x**3;
  const rowsSE = secant(f, -1, 0, 0.05, 30);
  if(document.getElementById('table66')) document.getElementById('table66').innerHTML = buildTable(rowsSE, colsBase);
  if(document.getElementById('result66')) document.getElementById('result66').innerHTML = buildResult(rowsSE, 'Secante (3 cifras sig.)');
  
  const xs = linspace(-1.5, 8, 600);
  if(document.getElementById('plot66')) Plotly.newPlot('plot66', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#f43f5e', width: 2.5 } },
    { x: [-1.5, 8], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } }
  ], plotLayout('f(x) = −2.4x³ + 18x² − 21x − 12'), plotConfig);
}

function setupEx67() {
  const f = x => Math.sin(x) + Math.cos(1 + x**2) - 1;
  const rows = secantFixed(f, 1.0, 3.0, 4);
  if(document.getElementById('table67')) document.getElementById('table67').innerHTML = buildTable(rows, colsBase);
  if(document.getElementById('result67')) document.getElementById('result67').innerHTML = buildResult(rows, `Secante (1.0, 3.0) — 4 iteraciones`);
  
  const xs = linspace(0, 5, 1000);
  const root67 = findRoot(f, 0.1, 2.0);
  if(document.getElementById('plot67')) Plotly.newPlot('plot67', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#f59e0b', width: 2.5 } },
    { x: [0, 5], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } },
    { x: [root67], y: [f(root67)], mode: 'markers', name: `Raíz ≈ ${fmt(root67, 6)}`, marker: { color: '#10b981', size: 10 } }
  ], plotLayout('f(x) = sin(x) + cos(1+x²) − 1'), plotConfig);
}

function setupEx68() {
  const f = x => Math.pow(x, 3.5) - 80;
  const rows = modSecant(f, 3.5, 0.01, 0.1, 50);
  if(document.getElementById('table68')) document.getElementById('table68').innerHTML = buildTable(rows, colsBase);
  if(document.getElementById('result68')) document.getElementById('result68').innerHTML = buildResult(rows, 'Secante Modificada');
  
  const xs = linspace(2, 5, 400);
  const root68 = rows[rows.length - 1].x;
  if(document.getElementById('plot68')) Plotly.newPlot('plot68', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#c084fc', width: 2.5 } },
    { x: [2, 5], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } },
    { x: [root68], y: [f(root68)], mode: 'markers', name: `Raíz`, marker: { color: '#f59e0b', size: 10 } }
  ], plotLayout('f(x) = x^3.5 − 80'), plotConfig);
}

function setupEx69() {
  const f = x => x**3 - 6*x**2 + 11*x - 6.1;
  const df = x => 3*x**2 - 12*x + 11;
  const rowsNR = newtonFixed(f, df, 3.5, 3);
  if(document.getElementById('table69')) document.getElementById('table69').innerHTML = buildTable(rowsNR, colsNR);
  if(document.getElementById('result69')) document.getElementById('result69').innerHTML = buildResult(rowsNR, 'Newton-Raphson (3 iter)');
  
  const xs = linspace(0, 4.5, 500);
  if(document.getElementById('plot69')) Plotly.newPlot('plot69', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#38bdf8', width: 2.5 } },
    { x: [0, 4.5], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } }
  ], plotLayout('f(x) = x³ − 6x² + 11x − 6.1'), plotConfig);
}

function setupEx610() {
  const f = x => 7 * Math.sin(x) * Math.exp(x) - 1;
  const df = x => 7 * Math.exp(x) * (Math.sin(x) + Math.cos(x));
  const rowsNR = newtonFixed(f, df, 0.3, 3);
  if(document.getElementById('table610')) document.getElementById('table610').innerHTML = buildTable(rowsNR, colsNR);
  if(document.getElementById('result610')) document.getElementById('result610').innerHTML = buildResult(rowsNR, 'Newton-Raphson (3 iter)');
  
  const xs = linspace(0, 4, 500);
  const root610 = findRoot(f, 0.01, 0.5);
  if(document.getElementById('plot610')) Plotly.newPlot('plot610', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#f97316', width: 2.5 } },
    { x: [0, 4], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } },
    { x: [root610], y: [f(root610)], mode: 'markers', name: `Raíz`, marker: { color: '#10b981', size: 10 } }
  ], plotLayout('f(x) = 7sin(x)eˣ − 1'), plotConfig);
}

function setupEx611() {
  const f = x => Math.exp(-0.5 * x) * (4 - x) - 2;
  const df = x => Math.exp(-0.5 * x) * (0.5 * x - 3);
  const rows = newtonRaphson(f, df, 2, 0.01, 50);
  
  if(document.getElementById('table611a')) document.getElementById('table611a').innerHTML = buildTable(rows, colsNR);
  if(document.getElementById('result611a')) document.getElementById('result611a').innerHTML = buildResult(rows, `x₀ = 2 → resultado`);
  
  const xs = linspace(-1, 12, 500);
  if(document.getElementById('plot611')) Plotly.newPlot('plot611', [
    { x: xs, y: xs.map(f), mode: 'lines', name: 'f(x)', line: { color: '#3b82f6', width: 2.5 } },
    { x: xs, y: xs.map(df), mode: 'lines', name: "f'(x)", line: { color: '#f59e0b', width: 1.5, dash: 'dash' } },
    { x: [-1, 12], y: [0, 0], mode: 'lines', showlegend: false, line: { color: '#94a3b8', width: 1 } }
  ], plotLayout("NR con divergencia potencial"), plotConfig);
}

// Helpers extra
function newtonFixed(f, df, x0, n) {
  const rows = [];
  rows.push({ n: 0, x: x0, fx: f(x0), dfx: df(x0), ea: null, stop: '—' });
  let x = x0;
  for (let i = 1; i <= n; i++) {
    const dfVal = df(x);
    const xNew = x - f(x) / dfVal;
    const ea = Math.abs((xNew - x) / xNew) * 100;
    rows.push({ n: i, x: xNew, fx: f(xNew), dfx: df(xNew), ea, stop: pct(ea), converged: i === n });
    x = xNew;
  }
  return rows;
}
function secantFixed(f, x0, x1, n) {
  const rows = [];
  rows.push({ n: 0, x: x0, fx: f(x0), ea: null, stop: '—' });
  rows.push({ n: 1, x: x1, fx: f(x1), ea: null, stop: '—' });
  let xPrev = x0, xCurr = x1;
  for (let i = 2; i <= n + 1; i++) {
    const fP = f(xPrev), fC = f(xCurr);
    const xNew = xCurr - fC * (xCurr - xPrev) / (fC - fP);
    const ea = Math.abs((xNew - xCurr) / xNew) * 100;
    rows.push({ n: i, x: xNew, fx: f(xNew), ea, stop: pct(ea), converged: i === n+1 });
    xPrev = xCurr; xCurr = xNew;
    if (i - 1 >= n) break;
  }
  return rows;
}
function findRootsNR(f, df, guesses) {
  return guesses.map(x0 => {
    let x = x0;
    for (let i = 0; i < 100; i++) {
      const dfv = df(x);
      if (Math.abs(dfv) < 1e-12) break;
      const xn = x - f(x) / dfv;
      if (Math.abs(xn - x) < 1e-12) { x = xn; break; }
      x = xn;
    }
    return x;
  });
}
function findRoot(f, a, b, tol = 1e-10) {
  if (f(a) * f(b) > 0) return a;
  for (let i = 0; i < 200; i++) {
    const m = (a + b) / 2;
    if (Math.abs(b - a) < tol) return m;
    if (f(m) * f(a) < 0) b = m; else a = m;
  }
  return (a + b) / 2;
}

// ============================================================
// ACTIVE NAV HIGHLIGHT (Adaptado para las secciones HTML)
// ============================================================
function setupIntersectionObserver() {
  const sections = document.querySelectorAll('.exercise-section'); // Corregido para que coincida con tu HTML
  const links = document.querySelectorAll('.nav-link');
  if (!('IntersectionObserver' in window)) return;
  const obs = new IntersectionObserver((entries) => {
    entries.forEach(entry => {
      if (entry.isIntersecting) {
        links.forEach(l => l.classList.remove('active'));
        const link = document.querySelector(`.nav-link[href="#${entry.target.id}"]`);
        if (link) link.classList.add('active');
      }
    });
  }, { threshold: 0.1, rootMargin: '-80px 0px -60% 0px' });
  sections.forEach(s => obs.observe(s));
}

// ============================================================
// INIT
// ============================================================
document.addEventListener('DOMContentLoaded', () => {
  try { setupEx61(); } catch(e) { console.error('6.1:', e); }
  try { setupEx62(); } catch(e) { console.error('6.2:', e); }
  try { setupEx63(); } catch(e) { console.error('6.3:', e); }
  try { setupEx64(); } catch(e) { console.error('6.4:', e); }
  try { setupEx65(); } catch(e) { console.error('6.5:', e); }
  try { setupEx66(); } catch(e) { console.error('6.6:', e); }
  try { setupEx67(); } catch(e) { console.error('6.7:', e); }
  try { setupEx68(); } catch(e) { console.error('6.8:', e); }
  try { setupEx69(); } catch(e) { console.error('6.9:', e); }
  try { setupEx610(); } catch(e) { console.error('6.10:', e); }
  try { setupEx611(); } catch(e) { console.error('6.11:', e); }

  setupIntersectionObserver();
});