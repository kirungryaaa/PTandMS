/* Потыкай в выборку · РГР №1, вариант A-2.
   Всё считается в браузере по тем же формулам, что code/analysis.py. Без зависимостей. */
"use strict";
(() => {
  document.documentElement.classList.add("js");

  const DATA = window.RGR_DATA;
  const COLS = ["X1", "X2", "X3", "X4"];
  const COLOR = { X1: "#3b82f6", X2: "#0e9f6e", X3: "#f2600c", X4: "#c026d3" };
  const MODEL_OF = { X1: "N", X2: "U", X3: "E" };
  const MODELS = ["N", "U", "E"];
  const MNAME = { N: "нормальное", U: "равномерное", E: "экспоненциальное" };
  const MSHORT = { N: "N(a, σ)", U: "U(a, b)", E: "Exp(λ, c)" };
  const RULES = { St: "Стерджес", Sc: "Скотт", FD: "Ф–Д" };
  const INK = "#2b1a07", BAD = "#d92d20", SOFT = "#e6dace", CLU = ["#c026d3", "#0e9f6e"];
  const NS = "http://www.w3.org/2000/svg";
  const REDUCED = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const $ = (s, r = document) => r.querySelector(s);

  // ================================================================ форматирование
  function fmt(v, d = 2) {
    if (v === Infinity) return "+∞";
    if (v === -Infinity) return "−∞";
    if (!Number.isFinite(v)) return "·";
    const s = Math.abs(v).toFixed(d);
    return (v < 0 && Number(s) !== 0 ? "−" : "") + s.replace(".", ",");
  }
  const fmtS = (v, d = 2) => (v > 0 && Number(Math.abs(v).toFixed(d)) !== 0 ? "+" : "") + fmt(v, d);
  const clamp = (v, a, b) => Math.min(b, Math.max(a, v));
  const XB = '<span class="xbar">x</span>';
  function plural(n, one, few, many) {
    const m10 = n % 10, m100 = n % 100;
    if (m10 === 1 && m100 !== 11) return one;
    if (m10 >= 2 && m10 <= 4 && (m100 < 12 || m100 > 14)) return few;
    return many;
  }
  const hat = (c) => `<span class="hat">${c}</span>`;

  // ================================================================ спецфункции
  function erf(x) { // Абрамовиц–Стиган 7.1.26
    const s = Math.sign(x); x = Math.abs(x);
    const t = 1 / (1 + 0.3275911 * x);
    const y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
    return s * y;
  }
  const Phi = (z) => 0.5 * (1 + erf(z / Math.SQRT2));
  function PhiInv(p) { // Акклам
    const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239];
    const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
    const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
    const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
    const pl = 0.02425;
    let q, r;
    if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    if (p > 1 - pl) { q = Math.sqrt(-2 * Math.log(1 - p)); return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    q = p - 0.5; r = q * q;
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  }
  function lgamma(z) { // Ланцош
    const C = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
      12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - lgamma(1 - z);
    z -= 1;
    let x = C[0];
    for (let i = 1; i < 9; i++) x += C[i] / (z + i);
    const t = z + 7.5;
    return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
  }
  function betacf(a, b, x) {
    const FP = 1e-300;
    const qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FP) d = FP;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= 300; m++) {
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FP) d = FP;
      c = 1 + aa / c; if (Math.abs(c) < FP) c = FP;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FP) d = FP;
      c = 1 + aa / c; if (Math.abs(c) < FP) c = FP;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < 3e-14) break;
    }
    return h;
  }
  function ibeta(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  function tcdf(t, df) {
    const p = 0.5 * ibeta(df / (df + t * t), df / 2, 0.5);
    return t > 0 ? 1 - p : p;
  }
  function tinv(p, df) { // p > 0,5; бисекция
    let lo = 0, hi = 200;
    for (let i = 0; i < 80; i++) { const m = (lo + hi) / 2; if (tcdf(m, df) < p) lo = m; else hi = m; }
    return (lo + hi) / 2;
  }

  // ================================================================ описательная статистика
  function quant(s, p) { // как numpy, method="linear"
    const h = (s.length - 1) * p, lo = Math.floor(h);
    return s[lo] + (h - lo) * (s[Math.min(lo + 1, s.length - 1)] - s[lo]);
  }
  function describe(x) {
    const n = x.length;
    const sorted = Float64Array.from(x).sort();
    const mean = x.reduce((a, b) => a + b, 0) / n;
    let m2 = 0, m3 = 0, m4 = 0;
    for (const v of x) { const d = v - mean, d2 = d * d; m2 += d2; m3 += d2 * d; m4 += d2 * d2; }
    m2 /= n; m3 /= n; m4 /= n;
    const q1 = quant(sorted, 0.25), q3 = quant(sorted, 0.75);
    return {
      n, x, sorted, mean, S2: m2, S: Math.sqrt(m2), sigma2: m2 * n / (n - 1), sigma: Math.sqrt(m2 * n / (n - 1)),
      median: quant(sorted, 0.5), q1, q3, iqr: q3 - q1, min: sorted[0], max: sorted[n - 1],
      skew: m3 / Math.pow(m2, 1.5), kurt: m4 / (m2 * m2) - 3,
    };
  }

  // ================================================================ законы
  const DIST = {
    N: {
      pdf: (x, p) => Math.exp(-((x - p.a) ** 2) / (2 * p.s * p.s)) / (p.s * Math.sqrt(2 * Math.PI)),
      cdf: (x, p) => Phi((x - p.a) / p.s),
      ppf: (u, p) => p.a + p.s * PhiInv(u),
      ll: (d, p) => -d.n / 2 * Math.log(2 * Math.PI * p.s * p.s) - d.x.reduce((s, v) => s + (v - p.a) ** 2, 0) / (2 * p.s * p.s),
      outside: () => 0,
    },
    U: {
      pdf: (x, p) => (x >= p.a && x <= p.b ? 1 / (p.b - p.a) : 0),
      cdf: (x, p) => clamp((x - p.a) / (p.b - p.a), 0, 1),
      ppf: (u, p) => p.a + u * (p.b - p.a),
      ll: (d, p) => (d.min < p.a || d.max > p.b ? -Infinity : -d.n * Math.log(p.b - p.a)),
      outside: (v, p) => v < p.a || v > p.b,
    },
    E: {
      pdf: (x, p) => (x >= p.c ? p.lam * Math.exp(-p.lam * (x - p.c)) : 0),
      cdf: (x, p) => (x < p.c ? 0 : 1 - Math.exp(-p.lam * (x - p.c))),
      ppf: (u, p) => p.c - Math.log(1 - u) / p.lam,
      ll: (d, p) => (d.min < p.c ? -Infinity : d.n * Math.log(p.lam) - p.lam * (d.mean - p.c) * d.n),
      outside: (v, p) => v < p.c,
    },
  };
  function fits(d) {
    const r3 = Math.sqrt(3);
    return {
      N: { MM: { a: d.mean, s: d.S }, ML: { a: d.mean, s: d.S } },
      U: { MM: { a: d.mean - r3 * d.S, b: d.mean + r3 * d.S }, ML: { a: d.min, b: d.max } },
      E: { MM: { lam: 1 / d.S, c: d.mean - d.S }, ML: { lam: 1 / (d.mean - d.min), c: d.min } },
    };
  }
  function ks(d, cdf) {
    let D = 0, at = 0, y0 = 0, y1 = 0;
    const s = d.sorted, n = d.n;
    for (let i = 0; i < n; i++) {
      const F = cdf(s[i]);
      if ((i + 1) / n - F > D) { D = (i + 1) / n - F; at = s[i]; y0 = F; y1 = (i + 1) / n; }
      if (F - i / n > D) { D = F - i / n; at = s[i]; y0 = F; y1 = i / n; }
    }
    return { D, at, y0, y1 };
  }

  // ================================================================ интервалы
  const N_OBS = DATA.X1.length;
  function ruleK(d, rule) {
    const range = d.max - d.min, c = Math.pow(d.n, -1 / 3);
    if (rule === "St") return 1 + Math.floor(Math.log2(d.n));
    if (rule === "Sc") return Math.ceil(range / (3.5 * d.sigma * c));
    return Math.max(1, Math.ceil(range / (2 * d.iqr * c)));
  }
  function bins(d, k) {
    const h = (d.max - d.min) / k;
    const counts = new Array(k).fill(0), sums = new Array(k).fill(0);
    for (const v of d.sorted) {
      let j = Math.floor((v - d.min) / h);
      if (j >= k) j = k - 1;
      counts[j]++; sums[j] += v;
    }
    const edges = Array.from({ length: k + 1 }, (_, i) => d.min + i * h);
    const mids = Array.from({ length: k }, (_, i) => d.min + (i + 0.5) * h);
    let gm = 0;
    for (let i = 0; i < k; i++) gm += counts[i] * mids[i];
    gm /= d.n;
    let gv = 0;
    for (let i = 0; i < k; i++) gv += counts[i] * (mids[i] - gm) ** 2;
    gv /= d.n - 1;
    return { k, h, counts, sums, edges, mids, gmean: gm, gvar: gv };
  }

  // ================================================================ подготовка
  const S = {};
  for (const c of COLS) {
    const d = describe(DATA[c]);
    const F = fits(d);
    const ll = {}, kd = {};
    for (const m of MODELS) {
      ll[m] = DIST[m].ll(d, F[m].ML);
      kd[m] = ks(d, (x) => DIST[m].cdf(x, F[m].ML));
    }
    const best = MODELS.reduce((a, b) => (ll[b] > ll[a] ? b : a));
    const K = { St: ruleK(d, "St"), Sc: ruleK(d, "Sc"), FD: ruleK(d, "FD") };
    S[c] = { d, F, ll, kd, best, K };
  }

  // ================================================================ svg-помощники
  function el(tag, attrs, parent) {
    const e = document.createElementNS(NS, tag);
    if (attrs) for (const k in attrs) if (attrs[k] !== undefined && attrs[k] !== null) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function frame(host, m) {
    host.textContent = "";
    const W = Math.max(240, host.clientWidth), H = host.clientHeight;
    const s = el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H }, host);
    return { s, W, H, l: m.l, r: W - m.r, t: m.t, b: H - m.b };
  }
  function lin(d0, d1, r0, r1) {
    const k = (r1 - r0) / (d1 - d0 || 1);
    const f = (v) => r0 + (v - d0) * k;
    f.inv = (p) => d0 + (p - r0) / k;
    return f;
  }
  function ticks(lo, hi, count = 5) {
    const raw = (hi - lo) / count, mag = Math.pow(10, Math.floor(Math.log10(raw))), e = raw / mag;
    const step = (e >= 7.5 ? 10 : e >= 3.5 ? 5 : e >= 1.5 ? 2 : 1) * mag;
    const out = [];
    for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
    return out;
  }
  const decOf = (vals) => {
    const step = vals.length > 1 ? Math.abs(vals[1] - vals[0]) : 1;
    return step >= 1 ? 0 : Math.min(4, Math.ceil(-Math.log10(step) - 1e-9));
  };
  function xAxis(F, sx, lo, hi, count) {
    const g = el("g", null, F.s);
    el("line", { x1: F.l, x2: F.r, y1: F.b + 0.5, y2: F.b + 0.5, class: "axis" }, g);
    const tv = ticks(lo, hi, count || Math.max(3, Math.round((F.r - F.l) / 70)));
    const dec = decOf(tv);
    for (const v of tv) {
      const x = sx(v);
      if (x < F.l - 1 || x > F.r + 1) continue;
      el("line", { x1: x, x2: x, y1: F.b, y2: F.b + 4, class: "axis" }, g);
      el("text", { x, y: F.b + 17, "text-anchor": "middle" }, g).textContent = fmt(v, dec);
    }
    return g;
  }
  function yGrid(F, sy, lo, hi, count, fmtFn) {
    const g = el("g", null, F.s);
    const tv = ticks(lo, hi, count || 4);
    const dec = decOf(tv);
    for (const v of tv) {
      const y = sy(v);
      if (y < F.t - 1 || y > F.b + 1) continue;
      el("line", { x1: F.l, x2: F.r, y1: y, y2: y, class: "grid" }, g);
      el("text", { x: F.l - 6, y: y + 4, "text-anchor": "end" }, g).textContent = fmtFn ? fmtFn(v) : fmt(v, dec);
    }
    return g;
  }
  const P = (pts) => "M" + pts.map((p) => p[0].toFixed(1) + "," + p[1].toFixed(1)).join("L");
  function curve(g, pts, color, o = {}) {
    const p = el("path", { d: P(pts), class: "curve", stroke: color, "stroke-width": o.w, "stroke-dasharray": o.dash, opacity: o.op }, g);
    if (o.anim && !REDUCED && !o.dash) {
      const len = p.getTotalLength();
      p.style.setProperty("--len", len);
      p.classList.add("draw");
    }
    return p;
  }
  function barPath(x, y, w, h, r = 4) {
    if (h <= 0.3 || w <= 0) return "";
    r = Math.min(r, w / 2, h);
    return `M${x},${y + h}V${y + r}Q${x},${y} ${x + r},${y}H${x + w - r}Q${x + w},${y} ${x + w},${y + r}V${y + h}Z`;
  }
  // точки кривой плотности с честными краями носителя
  function pdfPoints(m, p, lo, hi, sx, sy, kind = "pdf") {
    const pts = [];
    const f = kind === "pdf" ? (x) => DIST[m].pdf(x, p) : kind === "cdf" ? (x) => DIST[m].cdf(x, p) : (x) => 1 - DIST[m].cdf(x, p);
    const edges = m === "U" ? [p.a, p.b] : m === "E" ? [p.c] : [];
    const xs = [];
    for (let i = 0; i <= 240; i++) xs.push(lo + (hi - lo) * i / 240);
    for (const e of edges) if (e > lo && e < hi) xs.push(e - 1e-9, e + 1e-9);
    xs.sort((a, b) => a - b);
    for (const x of xs) pts.push([sx(x), sy(f(x))]);
    return pts;
  }

  // ================================================================ подсказка
  const tip = $("#tooltip");
  let tipOwner = null;
  function showTip(e, html, owner) {
    tip.innerHTML = html;
    const x = clamp(e.clientX, 130, window.innerWidth - 130);
    tip.style.left = x + "px";
    tip.style.top = e.clientY + "px";
    tip.classList.add("is-on");
    tipOwner = owner;
  }
  function hideTip() { tip.classList.remove("is-on"); tipOwner = null; }
  document.addEventListener("pointerdown", (e) => { if (tipOwner && !e.target.closest(".hit")) hideTip(); });
  window.addEventListener("scroll", hideTip, { passive: true });
  function hoverable(node, html) {
    node.classList.add("hit");
    node.addEventListener("pointerenter", (e) => { if (e.pointerType === "mouse") showTip(e, html(), node); });
    node.addEventListener("pointermove", (e) => { if (e.pointerType === "mouse") showTip(e, html(), node); });
    node.addEventListener("pointerleave", (e) => { if (e.pointerType === "mouse") hideTip(); });
    node.addEventListener("pointerdown", (e) => { if (e.pointerType !== "mouse") showTip(e, html(), node); });
  }

  // ================================================================ элементы управления
  function seg(name, options, value, onChange) {
    const host = document.querySelector(`[data-seg="${name}"]`);
    let current = value;
    function render(opts) {
      options = opts || options;
      host.textContent = "";
      options.forEach((o) => {
        const b = document.createElement("button");
        b.type = "button";
        b.setAttribute("role", "radio");
        b.setAttribute("aria-checked", String(o.value === current));
        b.innerHTML = (o.color ? `<b class="dot" style="--c:${o.color}"></b>` : "") + o.label;
        b.addEventListener("click", () => { set(o.value); onChange(o.value); });
        host.appendChild(b);
      });
    }
    function set(v) {
      current = v;
      [...host.children].forEach((b, i) => b.setAttribute("aria-checked", String(options[i] && options[i].value === v)));
    }
    render();
    return { set, render };
  }
  function paintRange(r) {
    const pct = ((r.value - r.min) / (r.max - r.min)) * 100;
    r.style.setProperty("--fill", pct + "%");
  }
  function tween(from, to, ms, step, done) {
    if (REDUCED) { step(to, 1); if (done) done(); return; }
    const t0 = performance.now();
    function f(t) {
      const k = Math.min(1, (t - t0) / ms), e = 1 - Math.pow(1 - k, 3);
      step(from + (to - from) * e, k);
      if (k < 1) requestAnimationFrame(f); else if (done) done();
    }
    requestAnimationFrame(f);
  }
  const colOpts = (list) => list.map((c) => ({ value: c, label: c, color: COLOR[c] }));

  // отрисовка по готовности и при изменении ширины
  const charts = [];
  function chartHost(id, draw) {
    const host = document.getElementById(id);
    const entry = { host, draw, w: 0, ready: false };
    charts.push(entry);
    return entry;
  }
  const ro = new ResizeObserver((items) => {
    for (const it of items) {
      const c = charts.find((x) => x.host === it.target);
      if (!c || !c.ready) continue;
      const w = Math.round(it.contentRect.width);
      if (Math.abs(w - c.w) > 2) { c.w = w; c.draw({ anim: false }); }
    }
  });

  // ================================================================ ГЛАВА I. Какой закон?
  const c1 = { col: "X1", view: "hist", rule: "St", k: S.X1.K.St, model: null, guessed: {} };
  const c1Chart = chartHost("c1-chart", drawC1);
  const c1Col = seg("c1-col", colOpts(COLS), c1.col, (v) => {
    c1.col = v;
    c1.k = c1.rule ? S[v].K[c1.rule] : clamp(c1.k, 3, 40);
    c1.model = c1.guessed[v] ? c1.guessed[v].shown : null;
    syncC1(true);
  });
  seg("c1-view", [{ value: "hist", label: "гистограмма" }, { value: "ecdf", label: "ЭФР" }, { value: "qq", label: "Q–Q" }], c1.view, (v) => {
    c1.view = v; syncC1(true);
  });
  const c1Rule = seg("c1-rule", ruleOpts("X1"), c1.rule, (v) => { c1.rule = v; c1.k = S[c1.col].K[v]; syncC1(true); });
  const c1Range = $("#c1-kr");
  c1Range.addEventListener("input", () => { c1.k = +c1Range.value; c1.rule = null; c1Rule.set(null); syncC1(false); });
  function ruleOpts(c) { return Object.keys(RULES).map((r) => ({ value: r, label: `${RULES[r]} · ${S[c].K[r]}` })); }

  function syncC1(anim) {
    c1Rule.render(ruleOpts(c1.col));
    c1Rule.set(c1.rule);
    c1Range.value = c1.k; paintRange(c1Range);
    $("#c1-k").textContent = c1.k;
    $("#c1-bins").style.display = c1.view === "hist" ? "" : "none";
    renderC1Stats();
    renderC1Table();
    if (c1Chart.ready) drawC1({ anim });
  }
  function renderC1Stats() {
    const d = S[c1.col].d;
    const items = [[XB, fmt(d.mean)], ["медиана", fmt(d.median)], [hat("σ"), fmt(d.sigma)], ["асимметрия", fmt(d.skew, 2)], ["эксцесс", fmt(d.kurt, 2)]];
    $("#c1-stats").innerHTML = items.map(([k, v]) => `<div><p class="stat-label">${k}</p><p class="stat-value">${v}</p></div>`).join("");
  }
  function renderC1Table() {
    const st = S[c1.col], g = c1.guessed[c1.col];
    const body = $("#c1-models tbody");
    body.textContent = "";
    const bestKs = MODELS.reduce((a, b) => (st.kd[b].D < st.kd[a].D ? b : a));
    for (const m of MODELS) {
      const tr = document.createElement("tr");
      if (c1.model === m) tr.classList.add("is-on");
      const hidden = g ? "" : " hidden-num";
      const isBest = g && c1.col !== "X4" && m === st.best;
      tr.innerHTML = `<td class="m-name">${MSHORT[m]}</td>` +
        `<td class="${hidden}${g && m === st.best ? " num-best" : ""}">${fmt(st.ll[m], 1)}</td>` +
        `<td class="${hidden}${g && m === bestKs ? " num-best" : ""}">${fmt(st.kd[m].D, 3)}</td>` +
        `<td>${isBest ? '<span class="best">наш выбор ✓</span>' : ""}</td>`;
      tr.tabIndex = 0;
      tr.setAttribute("role", "button");
      tr.setAttribute("aria-label", `Модель ${MNAME[m]}`);
      const act = () => pickC1(m);
      tr.addEventListener("click", act);
      tr.addEventListener("keydown", (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); act(); } });
      body.appendChild(tr);
    }
    const v = $("#c1-verdict");
    if (!g) v.textContent = "сначала ставка, потом цифры";
    else if (c1.col === "X4") v.textContent = "тут мимо все три → глава VI";
    else v.textContent = g.first === st.best ? `угадал! это ${MNAME[st.best]}` : `мимо, смотри на ℓ и Dₙ`;
  }
  function pickC1(m) {
    const g = c1.guessed[c1.col];
    if (!g) c1.guessed[c1.col] = { first: m, shown: m };
    c1.model = c1.model === m && g ? null : m;
    if (c1.guessed[c1.col]) c1.guessed[c1.col].shown = c1.model;
    renderC1Table();
    drawC1({ anim: true });
  }

  function drawC1({ anim }) {
    const host = c1Chart.host;
    const st = S[c1.col], d = st.d, color = COLOR[c1.col];
    if (c1.view === "hist") return drawHist(host, st, color, anim);
    if (c1.view === "ecdf") return drawEcdf(host, st, color, anim);
    return drawQQ(host, st, color, anim);
  }
  function drawHist(host, st, color, anim) {
    const d = st.d, B = bins(d, c1.k);
    const F = frame(host, { l: 44, r: 10, t: 14, b: 26 });
    const pad = (d.max - d.min) * 0.04;
    const lo = d.min - pad, hi = d.max + pad;
    const sx = lin(lo, hi, F.l, F.r);
    const dens = B.counts.map((c) => c / (d.n * B.h));
    let ymax = Math.max(...dens);
    const m = c1.model, p = m ? st.F[m].ML : null;
    if (m) {
      let pm = 0;
      for (let i = 0; i <= 200; i++) pm = Math.max(pm, DIST[m].pdf(lo + (hi - lo) * i / 200, p));
      if (m === "E") pm = Math.max(pm, p.lam);
      ymax = Math.max(ymax, Math.min(pm, ymax * 1.6));
    }
    ymax *= 1.08;
    const sy = lin(0, ymax, F.b, F.t);
    yGrid(F, sy, 0, ymax, 4, (v) => fmt(v, v === 0 ? 0 : 3));
    const g = el("g", null, F.s);
    B.counts.forEach((c, i) => {
      const x = sx(B.edges[i]) + 1, w = sx(B.edges[i + 1]) - sx(B.edges[i]) - 2;
      const y = sy(dens[i]);
      const path = el("path", { d: barPath(x, y, w, F.b - y), fill: color, "fill-opacity": 0.78, class: "bar" + (anim && !REDUCED ? " grow" : "") }, g);
      path.style.setProperty("--d", i * Math.min(30, 500 / B.k) + "ms");
      const hit = el("rect", { x, y: F.t, width: Math.max(w, 1), height: F.b - F.t }, g);
      const last = i === B.k - 1;
      hoverable(hit, () => `<b>[${fmt(B.edges[i])}; ${fmt(B.edges[i + 1])}${last ? "]" : ")"}</b><br>n<sub>k</sub> = ${c} (${fmt(100 * c / d.n, 1)} %)`);
    });
    xAxis(F, sx, lo, hi);
    if (m) curve(F.s, pdfPoints(m, p, lo, hi, sx, (v) => sy(Math.min(v, ymax))), INK, { anim, w: 2.6 });
    // пометка: если в одном столбце больше 45 % выборки
    const share = Math.max(...B.counts) / d.n;
    if (share > 0.45) {
      const i = B.counts.indexOf(Math.max(...B.counts));
      const x = sx(B.mids[i]), y = sy(dens[i]);
      const t = el("text", { x: Math.min(x + 28, F.r - 150), y: Math.max(F.t + 16, y + 10), class: "t-hand fade-in" }, F.s);
      t.textContent = `${fmt(100 * share, 0)} % в одном столбце!`;
      t.style.setProperty("--d", "450ms");
    }
  }
  function drawEcdf(host, st, color, anim) {
    const d = st.d;
    const F = frame(host, { l: 40, r: 10, t: 14, b: 26 });
    const pad = (d.max - d.min) * 0.04, lo = d.min - pad, hi = d.max + pad;
    const sx = lin(lo, hi, F.l, F.r), sy = lin(0, 1, F.b, F.t);
    yGrid(F, sy, 0, 1, 4);
    const pts = [[sx(lo), sy(0)]];
    d.sorted.forEach((v, i) => { pts.push([sx(v), sy(i / d.n)], [sx(v), sy((i + 1) / d.n)]); });
    pts.push([sx(hi), sy(1)]);
    curve(F.s, pts, color, { anim, w: 2.4 });
    xAxis(F, sx, lo, hi);
    const m = c1.model;
    if (m) {
      const p = st.F[m].ML;
      curve(F.s, pdfPoints(m, p, lo, hi, sx, sy, "cdf"), INK, { anim, w: 2.2 });
      const k = st.kd[m];
      const x = sx(k.at);
      el("line", { x1: x, x2: x, y1: sy(k.y0), y2: sy(k.y1), stroke: "#ff6f1e", "stroke-width": 4, "stroke-linecap": "round", class: "pop-in" }, F.s);
      const right = x < (F.l + F.r) / 2;
      const t = el("text", { x: right ? x + 10 : x - 10, y: (sy(k.y0) + sy(k.y1)) / 2 + 6, "text-anchor": right ? "start" : "end", class: "t-hand fade-in" }, F.s);
      t.textContent = `Dₙ = ${fmt(k.D, 3)}`;
    } else {
      el("text", { x: F.r - 4, y: sy(0.12), "text-anchor": "end", class: "t-hand" }, F.s).textContent = "выбери модель ниже ↓";
    }
  }
  function drawQQ(host, st, color, anim) {
    const d = st.d, m = c1.model || "N", p = st.F[m].ML;
    const F = frame(host, { l: 44, r: 12, t: 14, b: 30 });
    const th = Array.from(d.sorted, (_, i) => DIST[m].ppf((i + 0.5) / d.n, p));
    const lo = Math.min(th[0], d.min), hi = Math.max(th[th.length - 1], d.max);
    const pad = (hi - lo) * 0.04;
    const sx = lin(lo - pad, hi + pad, F.l, F.r), sy = lin(lo - pad, hi + pad, F.b, F.t);
    yGrid(F, sy, lo - pad, hi + pad, 4);
    xAxis(F, sx, lo - pad, hi + pad);
    el("line", { x1: sx(lo - pad), y1: sy(lo - pad), x2: sx(hi + pad), y2: sy(hi + pad), stroke: INK, "stroke-width": 1.6, "stroke-dasharray": "5 5" }, F.s);
    const g = el("g", null, F.s);
    th.forEach((t, i) => {
      const c = el("circle", { cx: sx(t), cy: sy(d.sorted[i]), r: 3.6, fill: color, stroke: "#fffcf9", "stroke-width": 1.2, class: anim && !REDUCED ? "pop-in" : null }, g);
      if (anim) c.style.setProperty("--d", Math.round(i * 3) + "ms");
    });
    el("text", { x: F.r, y: F.b - 8, "text-anchor": "end" }, F.s).textContent = `квантили ${MSHORT[m]} →`;
    el("text", { x: F.l + 6, y: F.t + 10 }, F.s).textContent = "↑ выборка";
  }

  // ================================================================ ГЛАВА II. Правдоподобие руками
  const PSPEC = {
    N: [{ k: "a", label: "a", lo: (d) => d.mean - 8, hi: (d) => d.mean + 8, step: 0.01, dec: 2 },
      { k: "s", label: "σ", lo: (d) => d.S * 0.45, hi: (d) => d.S * 2, step: 0.01, dec: 2 }],
    U: [{ k: "a", label: "a", lo: (d) => d.min - 14, hi: (d) => d.min + 8, step: 0.01, dec: 2 },
      { k: "b", label: "b", lo: (d) => d.max - 8, hi: (d) => d.max + 14, step: 0.01, dec: 2 }],
    E: [{ k: "lam", label: "λ", lo: (d) => 0.45 / (d.mean - d.min), hi: (d) => 2 / (d.mean - d.min), step: 0.00001, dec: 5 },
      { k: "c", label: "c", lo: (d) => d.min - 16, hi: (d) => d.min + 8, step: 0.01, dec: 2 }],
  };
  const c2 = { col: "X2", p: { ...S.X2.F.U.MM } };
  const c2Chart = chartHost("c2-chart", drawC2);
  const c2Prof = chartHost("c2-profile", drawC2Profile);
  let c2Inputs = [];
  seg("c2-col", colOpts(["X1", "X2", "X3"]), c2.col, (v) => {
    c2.col = v;
    c2.p = { ...S[v].F[MODEL_OF[v]].MM };
    buildC2Sliders();
    syncC2(true);
  });
  function buildC2Sliders() {
    const m = MODEL_OF[c2.col], d = S[c2.col].d, host = $("#c2-sliders");
    host.textContent = "";
    c2Inputs = PSPEC[m].map((sp) => {
      const lab = document.createElement("label");
      lab.className = "slider";
      lab.innerHTML = `<span class="slider-label">${sp.label} = <b>${fmt(c2.p[sp.k], sp.dec)}</b></span>`;
      const r = document.createElement("input");
      r.type = "range"; r.min = sp.lo(d); r.max = sp.hi(d); r.step = sp.step; r.value = c2.p[sp.k];
      r.setAttribute("aria-label", `Параметр ${sp.label}`);
      r.addEventListener("input", () => { c2.p[sp.k] = +r.value; syncC2(false); });
      lab.appendChild(r);
      host.appendChild(lab);
      return { r, sp, b: lab.querySelector("b") };
    });
    const MT = { N: "нормальная модель N(a, σ)", U: "равномерная модель U(a, b)", E: "экспоненциальная модель Exp(λ, c)" };
    $("#c2-model").innerHTML = `${c2.col}: <b>${MT[m]}</b>`;
    $("#c2-ptitle").textContent = `Профиль ℓ по параметру ${PSPEC[m][1].label} (${PSPEC[m][0].label} зафиксирован)`;
    const NOTE = {
      N: `Тут всё гладко: у профиля обычная вершина при σ = S = ${fmt(S.X1.d.S)}. Оба метода дают одно и то же.`,
      U: `Пока все точки внутри [a, b], ℓ = −n·ln(b − a) и растёт, когда отрезок сжимается. Стоит отрезать хоть одну точку, и ℓ = −∞. Поэтому максимум ровно на краю: b = x₍ₙ₎ = ${fmt(S.X2.d.max)}.`,
      E: `ℓ растёт вместе с c, пока сдвиг не упрётся в x₍₁₎ = ${fmt(S.X3.d.min)}. Дальше обрыв в −∞: самая маленькая точка оказалась бы левее носителя.`,
    };
    $("#c2-note").textContent = NOTE[m];
  }
  let c2Prev = null;
  function syncC2(anim) {
    const m = MODEL_OF[c2.col], st = S[c2.col];
    c2Inputs.forEach(({ r, sp, b }) => { r.value = c2.p[sp.k]; paintRange(r); b.textContent = fmt(c2.p[sp.k], sp.dec); });
    const ll = DIST[m].ll(st.d, c2.p), llMax = st.ll[m];
    const out = $("#c2-ll"), heat = $("#c2-heat");
    out.textContent = fmt(ll, 2);
    out.classList.toggle("is-inf", ll === -Infinity);
    heat.classList.remove("is-cold", "is-bad");
    const gap = llMax - ll;
    if (ll === -Infinity) { heat.textContent = "−∞: точки вне модели!"; heat.classList.add("is-bad"); }
    else if (gap < 0.02) heat.textContent = "в точку! это максимум";
    else if (gap < 1) heat.textContent = "горячо";
    else if (gap < 8) heat.textContent = "тепло";
    else { heat.textContent = "холодно"; heat.classList.add("is-cold"); }
    if (c2Chart.ready) { drawC2({ anim: anim || c2Prev !== c2.col }); drawC2Profile({ anim: false }); }
    c2Prev = c2.col;
  }
  function drawC2({ anim }) {
    const st = S[c2.col], d = st.d, m = MODEL_OF[c2.col], p = c2.p, color = COLOR[c2.col];
    const F = frame(c2Chart.host, { l: 44, r: 10, t: 12, b: 40 });
    const sp = PSPEC[m];
    let lo = d.min - (d.max - d.min) * 0.06, hi = d.max + (d.max - d.min) * 0.06;
    if (m === "U") { lo = Math.min(lo, sp[0].lo(d)); hi = Math.max(hi, sp[1].hi(d)); }
    if (m === "E") lo = Math.min(lo, sp[1].lo(d));
    const sx = lin(lo, hi, F.l, F.r);
    const B = bins(d, st.K.Sc);
    const dens = B.counts.map((c) => c / (d.n * B.h));
    const ymax = Math.max(...dens) * 1.5;
    const sy = lin(0, ymax, F.b - 14, F.t);
    yGrid(F, sy, 0, ymax, 3, (v) => fmt(v, v === 0 ? 0 : 3));
    const g = el("g", null, F.s);
    B.counts.forEach((c, i) => {
      const x = sx(B.edges[i]) + 1, w = sx(B.edges[i + 1]) - sx(B.edges[i]) - 2, y = sy(dens[i]);
      const pth = el("path", { d: barPath(x, y, w, sy(0) - y), fill: SOFT, class: "bar" + (anim && !REDUCED ? " grow" : "") }, g);
      pth.style.setProperty("--d", i * 25 + "ms");
    });
    curve(F.s, pdfPoints(m, p, lo, hi, sx, (v) => sy(Math.min(v, ymax * 0.98))), color, { anim, w: 3 });
    // коврик точек
    let bad = 0;
    const rug = el("g", null, F.s);
    for (const v of d.sorted) {
      const out = DIST[m].outside(v, p);
      if (out) bad++;
      el("line", { x1: sx(v), x2: sx(v), y1: out ? F.b - 22 : F.b - 10, y2: F.b - 1, stroke: out ? BAD : INK, "stroke-width": out ? 2.4 : 1, opacity: out ? 1 : 0.35 }, rug);
    }
    xAxis(F, sx, lo, hi);
    if (bad) {
      const t = el("text", { x: F.r - 2, y: F.t + 14, "text-anchor": "end", class: "t-hand" }, F.s);
      t.textContent = `${bad} ${plural(bad, "точка", "точки", "точек")} вне модели → f = 0`;
      t.style.fill = BAD;
    }
  }
  function drawC2Profile() {
    const st = S[c2.col], d = st.d, m = MODEL_OF[c2.col], sp = PSPEC[m][1];
    const F = frame(c2Prof.host, { l: 52, r: 12, t: 12, b: 26 });
    const lo = sp.lo(d), hi = sp.hi(d);
    const sx = lin(lo, hi, F.l, F.r);
    const vals = [];
    const N = 260;
    const xs = [];
    for (let i = 0; i <= N; i++) xs.push(lo + (hi - lo) * i / N);
    const edge = m === "U" ? d.max : m === "E" ? d.min : null;
    if (edge !== null) xs.push(edge, edge - 1e-6, edge + 1e-6);
    xs.sort((a, b) => a - b);
    for (const x of xs) vals.push([x, DIST[m].ll(d, { ...c2.p, [sp.k]: x })]);
    const fin = vals.filter((v) => Number.isFinite(v[1])).map((v) => v[1]);
    const top = Math.max(...fin, st.ll[m]);
    const bottom = Math.max(Math.min(...fin), top - 70);
    const ymax = top + (top - bottom) * 0.12;
    const sy = lin(bottom, ymax, F.b, F.t);
    yGrid(F, sy, bottom, ymax, 3, (v) => fmt(v, 0));
    // зона −∞
    if (edge !== null) {
      const x0 = m === "U" ? sx(lo) : sx(edge), x1 = m === "U" ? sx(edge) : sx(hi);
      el("rect", { x: Math.min(x0, x1), y: F.t, width: Math.abs(x1 - x0), height: F.b - F.t, fill: "#fde4df", opacity: 0.7 }, F.s);
      el("text", { x: (x0 + x1) / 2, y: F.t + 16, "text-anchor": "middle", class: "t-hand" }, F.s).textContent = "ℓ = −∞";
    }
    const pts = [];
    for (const [x, v] of vals) pts.push([sx(x), Number.isFinite(v) ? sy(Math.max(v, bottom)) : F.b]);
    el("path", { d: P(pts), class: "curve", stroke: COLOR[c2.col], "stroke-width": 2.4 }, F.s);
    xAxis(F, sx, lo, hi);
    const cur = c2.p[sp.k], cv = DIST[m].ll(d, c2.p);
    el("line", { x1: sx(cur), x2: sx(cur), y1: F.t, y2: F.b, stroke: INK, "stroke-width": 1.2, "stroke-dasharray": "3 4" }, F.s);
    el("circle", { cx: sx(cur), cy: Number.isFinite(cv) ? sy(Math.max(cv, bottom)) : F.b, r: 6.5, fill: Number.isFinite(cv) ? "#fffcf9" : BAD, stroke: INK, "stroke-width": 2.4 }, F.s);
    el("text", { x: F.l - 6, y: F.t - 2, "text-anchor": "end" }, F.s).textContent = "ℓ";
  }
  function snapC2(kind) {
    const m = MODEL_OF[c2.col], target = S[c2.col].F[m][kind], from = { ...c2.p };
    tween(0, 1, 700, (e) => {
      for (const k in target) c2.p[k] = from[k] + (target[k] - from[k]) * e;
      syncC2(false);
    });
  }
  $("#c2-mm").addEventListener("click", () => snapC2("MM"));
  $("#c2-ml").addEventListener("click", () => snapC2("ML"));

  // ================================================================ ГЛАВА III. Хвост за порогом
  const c3 = { col: "X1", k: 1 };
  const c3Chart = chartHost("c3-chart", drawC3);
  const c3Range = $("#c3-k");
  seg("c3-col", colOpts(["X1", "X2", "X3"]), c3.col, (v) => { c3.col = v; syncC3(true); });
  c3Range.addEventListener("input", () => { c3.k = +c3Range.value; syncC3(false); });
  function c3Calc() {
    const st = S[c3.col], d = st.d, m = MODEL_OF[c3.col];
    const x0 = d.mean + c3.k * d.sigma;
    const cnt = d.sorted.reduce((s, v) => s + (v > x0 ? 1 : 0), 0);
    const p = cnt / d.n, se = Math.sqrt(p * (1 - p) / d.n), z = PhiInv(0.975);
    const ml = 1 - DIST[m].cdf(x0, st.F[m].ML), mm = 1 - DIST[m].cdf(x0, st.F[m].MM);
    return { x0, cnt, p, lo: Math.max(0, p - z * se), hi: Math.min(1, p + z * se), ml, mm, m };
  }
  const ICON_OK = '<svg viewBox="0 0 24 24"><path d="M4 13l5 5L20 6"/></svg>';
  const ICON_NO = '<svg viewBox="0 0 24 24"><path d="M6 6l12 12M18 6L6 18"/></svg>';
  function syncC3(anim) {
    const r = c3Calc();
    c3Range.value = c3.k; paintRange(c3Range);
    $("#c3-kv").textContent = fmt(c3.k, 2);
    $("#c3-x0").textContent = fmt(r.x0, 2);
    const inside = r.ml >= r.lo && r.ml <= r.hi;
    $("#c3-nums").innerHTML =
      `<div><p class="stat-label">доля в выборке</p><p class="stat-value">${fmt(r.p, 3)}</p><p class="fine">${r.cnt} из ${N_OBS}</p></div>` +
      `<div><p class="stat-label">модель, ММП</p><p class="stat-value">${fmt(r.ml, 3)}</p></div>` +
      `<div><p class="stat-label">модель, ММ</p><p class="stat-value">${fmt(r.mm, 3)}</p></div>` +
      `<div><p class="stat-label">95 % ДИ доли</p><p class="stat-value">[${fmt(r.lo, 3)}; ${fmt(r.hi, 3)}]</p></div>` +
      `<div class="wide"><span class="verdict ${inside ? "ok" : "no"}">${inside ? ICON_OK : ICON_NO}${inside ? "модель попадает в ДИ доли: расхождение случайное" : "модель вне ДИ доли: тут модель и выборка расходятся"}</span></div>`;
    const color = COLOR[c3.col];
    $("#c3-legend").innerHTML =
      `<span><i style="--c:${INK}"></i>выборка</span><span><i style="--c:${color}"></i>модель, ММП</span>` +
      `<span><i class="dash" style="--c:${color}"></i>модель, ММ</span><span><i class="band" style="--c:#f6b38c"></i>95 % ДИ доли</span>`;
    if (c3Chart.ready) drawC3({ anim });
  }
  function drawC3({ anim }) {
    const st = S[c3.col], d = st.d, m = MODEL_OF[c3.col], color = COLOR[c3.col], r = c3Calc();
    const F = frame(c3Chart.host, { l: 40, r: 12, t: 14, b: 26 });
    const pad = (d.max - d.min) * 0.03, lo = d.min - pad, hi = d.max + pad;
    const sx = lin(lo, hi, F.l, F.r), sy = lin(0, 1, F.b, F.t);
    yGrid(F, sy, 0, 1, 4);
    const z = PhiInv(0.975);
    // ступени выборочной функции выживания и полоса ДИ
    const steps = [];
    let prev = lo;
    for (let i = 0; i <= d.n; i++) {
      const next = i < d.n ? d.sorted[i] : hi;
      steps.push([prev, next, (d.n - i) / d.n]);
      prev = next;
    }
    const up = [], dn = [], line = [];
    for (const [a, b, p] of steps) {
      const se = Math.sqrt(p * (1 - p) / d.n);
      up.push([sx(a), sy(Math.min(1, p + z * se))], [sx(b), sy(Math.min(1, p + z * se))]);
      dn.push([sx(a), sy(Math.max(0, p - z * se))], [sx(b), sy(Math.max(0, p - z * se))]);
      line.push([sx(a), sy(p)], [sx(b), sy(p)]);
    }
    el("path", { d: P(up.concat(dn.reverse())) + "Z", fill: "#f6b38c", opacity: 0.45 }, F.s);
    curve(F.s, line, INK, { anim, w: 2 });
    curve(F.s, pdfPoints(m, st.F[m].MM, lo, hi, sx, sy, "sf"), color, { w: 2, dash: "6 5", op: 0.9 });
    curve(F.s, pdfPoints(m, st.F[m].ML, lo, hi, sx, sy, "sf"), color, { anim, w: 2.8 });
    xAxis(F, sx, lo, hi);
    // порог
    const x = sx(r.x0);
    el("line", { x1: x, x2: x, y1: F.t, y2: F.b, stroke: INK, "stroke-width": 1.4, "stroke-dasharray": "4 4" }, F.s);
    el("text", { x: x + 6, y: F.t + 12, class: "t-big" }, F.s).textContent = "x₀";
    el("circle", { cx: x, cy: sy(r.p), r: 6, fill: INK, stroke: "#fffcf9", "stroke-width": 2 }, F.s);
    el("circle", { cx: x, cy: sy(r.ml), r: 6, fill: color, stroke: "#fffcf9", "stroke-width": 2 }, F.s);
    // перетаскивание по графику
    const drag = el("rect", { x: F.l, y: F.t, width: F.r - F.l, height: F.b - F.t, fill: "transparent", style: "cursor:ew-resize;touch-action:pan-y" }, F.s);
    let on = false;
    const move = (e) => {
      const bb = F.s.getBoundingClientRect();
      const v = sx.inv(e.clientX - bb.left);
      c3.k = clamp(Math.round(((v - d.mean) / d.sigma) / 0.05) * 0.05, +c3Range.min, +c3Range.max);
      syncC3(false);
    };
    drag.addEventListener("pointerdown", (e) => { on = true; drag.setPointerCapture(e.pointerId); move(e); });
    drag.addEventListener("pointermove", (e) => { if (on) move(e); });
    drag.addEventListener("pointerup", () => { on = false; });
    el("text", { x: F.r, y: F.t + 12, "text-anchor": "end" }, F.s).textContent = "P(X > x)";
  }

  // ================================================================ ГЛАВА IV. Группировка
  const c4 = { col: "X3", k: S.X3.K.St, rule: "St" };
  const c4Chart = chartHost("c4-chart", drawC4);
  const c4Curve = chartHost("c4-curve", drawC4Curve);
  const c4Range = $("#c4-k");
  seg("c4-col", colOpts(["X1", "X2", "X3"]), c4.col, (v) => { c4.col = v; c4.k = c4.rule ? S[v].K[c4.rule] : c4.k; syncC4(true); });
  const c4Rule = seg("c4-rule", ruleOpts("X3"), c4.rule, (v) => { c4.rule = v; c4.k = S[c4.col].K[v]; syncC4(true); });
  c4Range.addEventListener("input", () => { c4.k = +c4Range.value; c4.rule = null; c4Rule.set(null); syncC4(false); });
  function syncC4(anim) {
    const st = S[c4.col], d = st.d, B = bins(d, c4.k);
    c4Rule.render(ruleOpts(c4.col)); c4Rule.set(c4.rule);
    c4Range.value = c4.k; paintRange(c4Range);
    $("#c4-kv").textContent = c4.k;
    $("#c4-h").textContent = fmt(B.h, 2);
    const dm = B.gmean - d.mean, dv = 100 * (B.gvar - d.sigma2) / d.sigma2;
    const i = B.counts.indexOf(Math.max(...B.counts));
    const inner = B.sums[i] / B.counts[i];
    const last = i === B.k - 1;
    $("#c4-nums").innerHTML =
      `<div><p class="stat-label">${XB} по исходным</p><p class="stat-value">${fmt(d.mean)}</p></div>` +
      `<div><p class="stat-label">${XB}<sub>g</sub> по серединам</p><p class="stat-value">${fmt(B.gmean)}</p></div>` +
      `<div><p class="stat-label">сдвиг среднего</p><p class="stat-value">${fmtS(dm)}</p></div>` +
      `<div><p class="stat-label">сдвиг ${hat("σ")}²</p><p class="stat-value">${fmtS(dv, 1)} %</p></div>` +
      `<div class="wide"><p class="fine">Самый населённый интервал [${fmt(B.edges[i])}; ${fmt(B.edges[i + 1])}${last ? "]" : ")"}: ${B.counts[i]} точек. Их настоящее среднее ${fmt(inner)}, а считаем мы их по середине ${fmt(B.mids[i])}.</p></div>`;
    $("#c4-note").textContent = c4.col === "X3"
      ? "У X3 точки внутри широких интервалов прижаты к левому краю, поэтому середина всегда правее настоящего среднего. Ошибки не гасят друг друга, и сдвиг уходит в плюс."
      : "У симметричных X1 и X2 ошибки внутри интервалов разного знака и почти гасят друг друга, так что сдвиг крошечный при любом k.";
    if (c4Chart.ready) { drawC4({ anim }); drawC4Curve({ anim: false }); }
  }
  function drawC4({ anim }) {
    const st = S[c4.col], d = st.d, B = bins(d, c4.k), color = COLOR[c4.col];
    const F = frame(c4Chart.host, { l: 40, r: 10, t: 14, b: 46 });
    const pad = (d.max - d.min) * 0.03, lo = d.min - pad, hi = d.max + pad;
    const sx = lin(lo, hi, F.l, F.r);
    const ymax = Math.max(...B.counts) * 1.1;
    const sy = lin(0, ymax, F.b - 20, F.t);
    yGrid(F, sy, 0, ymax, 4);
    const g = el("g", null, F.s);
    B.counts.forEach((c, i) => {
      const x = sx(B.edges[i]) + 1, w = sx(B.edges[i + 1]) - sx(B.edges[i]) - 2, y = sy(c);
      const pth = el("path", { d: barPath(x, y, w, sy(0) - y), fill: color, "fill-opacity": 0.7, class: "bar" + (anim && !REDUCED ? " grow" : "") }, g);
      pth.style.setProperty("--d", i * Math.min(30, 500 / B.k) + "ms");
      const hit = el("rect", { x, y: F.t, width: Math.max(w, 1), height: sy(0) - F.t }, g);
      const last = i === B.k - 1;
      hoverable(hit, () => c
        ? `<b>[${fmt(B.edges[i])}; ${fmt(B.edges[i + 1])}${last ? "]" : ")"}</b><br>n<sub>k</sub> = ${c}<br>середина ${fmt(B.mids[i])}<br>среднее внутри ${fmt(B.sums[i] / c)}`
        : `<b>[${fmt(B.edges[i])}; ${fmt(B.edges[i + 1])})</b><br>пусто`);
    });
    // полоса «середина ↔ настоящее среднее»
    const yl = F.b - 8;
    el("line", { x1: F.l, x2: F.r, y1: yl, y2: yl, stroke: "#efe6dd", "stroke-width": 10, "stroke-linecap": "round" }, F.s);
    B.counts.forEach((c, i) => {
      if (!c) return;
      const xm = sx(B.mids[i]), xa = sx(B.sums[i] / c);
      el("line", { x1: xa, x2: xm, y1: yl, y2: yl, stroke: INK, "stroke-width": 2 }, F.s);
      el("circle", { cx: xm, cy: yl, r: 3.4, fill: "#fffcf9", stroke: INK, "stroke-width": 1.6 }, F.s);
      el("circle", { cx: xa, cy: yl, r: 3, fill: INK }, F.s);
    });
    el("line", { x1: F.l, x2: F.r, y1: sy(0) + 0.5, y2: sy(0) + 0.5, class: "axis" }, F.s);
    const tv = ticks(lo, hi, Math.max(3, Math.round((F.r - F.l) / 70)));
    const dec = decOf(tv);
    for (const v of tv) el("text", { x: sx(v), y: F.b + 14, "text-anchor": "middle" }, F.s).textContent = fmt(v, dec);
    el("text", { x: F.l, y: F.b + 32 }, F.s).textContent = "● среднее внутри интервала   ○ середина";
  }
  function drawC4Curve() {
    const st = S[c4.col], d = st.d;
    const F = frame(c4Curve.host, { l: 44, r: 14, t: 16, b: 26 });
    const ks = [];
    for (let k = 3; k <= 40; k++) ks.push([k, bins(d, k).gmean - d.mean]);
    const ext = Math.max(0.3, ...ks.map((v) => Math.abs(v[1]))) * 1.15;
    const sx = lin(3, 40, F.l, F.r), sy = lin(-ext, ext, F.b, F.t);
    yGrid(F, sy, -ext, ext, 4, (v) => fmtS(v, Math.abs(ext) < 2 ? 1 : 0));
    el("line", { x1: F.l, x2: F.r, y1: sy(0), y2: sy(0), stroke: INK, "stroke-width": 1, opacity: 0.6 }, F.s);
    curve(F.s, ks.map(([k, v]) => [sx(k), sy(v)]), COLOR[c4.col], { w: 2.2 });
    const g = el("g", null, F.s);
    const SHORT = { St: "Ст", Sc: "Ск", FD: "ФД" };
    let lastX = -1e9, flip = false;
    for (const r of ["St", "Sc", "FD"].sort((a, b) => st.K[a] - st.K[b])) {
      const k = st.K[r];
      if (k < 3 || k > 40) continue;
      const v = bins(d, k).gmean - d.mean;
      el("circle", { cx: sx(k), cy: sy(v), r: 4, fill: "#fffcf9", stroke: INK, "stroke-width": 1.6 }, g);
      flip = sx(k) - lastX < 34 ? !flip : false;
      lastX = sx(k);
      const above = v >= 0 ? !flip : flip;
      el("text", { x: sx(k), y: sy(v) + (above ? -10 : 19), "text-anchor": "middle", class: "t-ink halo" }, g).textContent = SHORT[r];
    }
    const cv = bins(d, c4.k).gmean - d.mean;
    el("circle", { cx: sx(c4.k), cy: sy(cv), r: 7, fill: COLOR[c4.col], stroke: INK, "stroke-width": 2.2 }, F.s);
    xAxis(F, sx, 3, 40, 6);
    el("text", { x: F.r, y: F.b - 6, "text-anchor": "end" }, F.s).textContent = "число интервалов k";
  }

  // ================================================================ ГЛАВА V. Сто интервалов
  const POP = {
    N: { label: `как X1: N(${fmt(S.X1.d.mean)}; ${fmt(S.X1.d.S)})`, mu: S.X1.d.mean, color: COLOR.X1,
      gen: (() => { const a = S.X1.d.mean, s = S.X1.d.S; return () => a + s * gauss(); })() },
    E: { label: `как X3: Exp(${fmt(S.X3.F.E.ML.lam, 4)}; ${fmt(S.X3.F.E.ML.c)})`, mu: S.X3.F.E.ML.c + 1 / S.X3.F.E.ML.lam, color: COLOR.X3,
      gen: (() => { const l = S.X3.F.E.ML.lam, c = S.X3.F.E.ML.c; return () => c - Math.log(1 - Math.random()) / l; })() },
  };
  function gauss() {
    let u = 0, v = 0;
    while (u === 0) u = Math.random();
    while (v === 0) v = Math.random();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }
  const c5 = { pop: "N", method: "z", n: 200, g: 0.95, batch: null, hit: 0, tot: 0, span: 0 };
  const c5Chart = chartHost("c5-chart", drawC5);
  seg("c5-pop", [{ value: "N", label: POP.N.label, color: COLOR.X1 }, { value: "E", label: POP.E.label, color: COLOR.X3 }], c5.pop, (v) => { c5.pop = v; resetC5(true); });
  seg("c5-method", [{ value: "z", label: "z (ЦПТ)" }, { value: "t", label: "t Стьюдента" }], c5.method, (v) => { c5.method = v; resetC5(true); });
  const c5n = $("#c5-n"), c5g = $("#c5-g");
  c5n.addEventListener("input", () => { c5.n = +c5n.value; $("#c5-nv").textContent = c5.n; paintRange(c5n); });
  c5g.addEventListener("input", () => { c5.g = +c5g.value; $("#c5-gv").textContent = fmt(c5.g, 2); paintRange(c5g); });
  c5n.addEventListener("change", () => resetC5(true));
  c5g.addEventListener("change", () => resetC5(true));
  $("#c5-run").addEventListener("click", () => runC5());
  $("#c5-reset").addEventListener("click", () => resetC5(false));
  function resetC5(run) {
    c5.hit = 0; c5.tot = 0; c5.span = 0; c5.batch = null;
    if (run) runC5(); else { scoreC5(); drawC5({ anim: false }); }
  }
  function runC5() {
    const pop = POP[c5.pop], n = c5.n;
    const q = c5.method === "z" ? PhiInv((1 + c5.g) / 2) : tinv((1 + c5.g) / 2, n - 1);
    const rows = [];
    for (let j = 0; j < 100; j++) {
      let s = 0, s2 = 0;
      for (let i = 0; i < n; i++) { const v = pop.gen(); s += v; s2 += v * v; }
      const m = s / n, sd = Math.sqrt(Math.max(0, (s2 - n * m * m) / (n - 1)));
      const hw = q * sd / Math.sqrt(n);
      rows.push({ lo: m - hw, hi: m + hw, m, ok: Math.abs(m - pop.mu) <= hw });
    }
    c5.batch = rows;
    c5.hit += rows.filter((r) => r.ok).length;
    c5.tot += 100;
    c5.span = Math.max(c5.span, ...rows.map((r) => Math.max(Math.abs(r.lo - pop.mu), Math.abs(r.hi - pop.mu))));
    scoreC5();
    if (c5Chart.ready) drawC5({ anim: true });
  }
  function scoreC5() {
    const b = c5.batch ? c5.batch.filter((r) => r.ok).length : null;
    $("#c5-batch").innerHTML = b === null ? "·" : `${b}<small>/100</small>`;
    $("#c5-total").innerHTML = c5.tot ? `${fmt(100 * c5.hit / c5.tot, 1)} %<small>${c5.tot} ${plural(c5.tot, "интервал", "интервала", "интервалов")}</small>` : "·";
    const note = $("#c5-note");
    if (c5.pop === "E" && c5.method === "z" && c5.n <= 15)
      note.textContent = "Видишь? Маленькая выборка из скошенного закона, и z-интервал накрывает заметно реже обещанного: ЦПТ ещё не успела сработать.";
    else if (c5.method === "z" && c5.n <= 15)
      note.textContent = "При маленьком n z-интервал узковат: квантиль Стьюдента заметно больше 1,96. Переключи на t и сравни.";
    else
      note.textContent = `Каждая черта: интервал по одной выборке из ${c5.n}. Красные промахнулись мимо истинного среднего. В среднем промахов должно быть около ${fmt(100 * (1 - c5.g), 0)} из 100.`;
  }
  function drawC5({ anim }) {
    const pop = POP[c5.pop];
    const F = frame(c5Chart.host, { l: 12, r: 12, t: 30, b: 26 });
    const span = c5.span || 3 * (c5.pop === "N" ? S.X1.d.S : 1 / S.X3.F.E.ML.lam) / Math.sqrt(c5.n);
    const lo = pop.mu - span * 1.05, hi = pop.mu + span * 1.05;
    const sx = lin(lo, hi, F.l, F.r);
    xAxis(F, sx, lo, hi);
    const xm = sx(pop.mu);
    el("line", { x1: xm, x2: xm, y1: F.t - 8, y2: F.b, stroke: pop.color, "stroke-width": 2.4 }, F.s);
    el("text", { x: xm, y: F.t - 14, "text-anchor": "middle", class: "t-big" }, F.s).textContent = `истинное среднее ${fmt(pop.mu)}`;
    if (!c5.batch) return;
    const rh = (F.b - F.t - 6) / 100;
    const g = el("g", null, F.s);
    c5.batch.forEach((r, i) => {
      const y = F.t + 4 + i * rh + rh / 2;
      const ln = el("line", { x1: sx(r.lo), x2: sx(r.hi), y1: y, y2: y, stroke: r.ok ? INK : BAD, "stroke-width": r.ok ? Math.max(1.4, rh * 0.45) : Math.max(2.4, rh * 0.7), "stroke-linecap": "round", opacity: r.ok ? 0.42 : 1, class: anim && !REDUCED ? "fade-in" : null }, g);
      if (anim) ln.style.setProperty("--d", i * 11 + "ms");
    });
  }

  // ================================================================ ГЛАВА VI. k-средних для X4
  const X4 = S.X4.d;
  const jit = X4.x.map((_, i) => { const s = Math.sin(i * 12.9898 + 78.233) * 43758.5453; return s - Math.floor(s); });
  const c6 = { mu: [X4.min, X4.max], assign: null, phase: "init", iter: 0, done: false, start: "paper" };
  const c6Chart = chartHost("c6-chart", drawC6);
  let c6Nodes = null;
  function c6Assign() {
    const a = X4.x.map((v) => (Math.abs(v - c6.mu[0]) <= Math.abs(v - c6.mu[1]) ? 0 : 1));
    const same = c6.assign && a.every((v, i) => v === c6.assign[i]);
    c6.assign = a;
    return same;
  }
  function c6Groups() {
    const g = [[], []];
    X4.x.forEach((v, i) => g[c6.assign[i]].push(v));
    return g;
  }
  function c6Step() {
    if (c6.done) return;
    if (c6.phase === "init" || c6.phase === "updated") {
      const same = c6Assign();
      if (same) { c6.done = true; c6.phase = "done"; }
      else c6.phase = "assigned";
    } else {
      const g = c6Groups();
      c6.mu = c6.mu.map((m, k) => (g[k].length ? g[k].reduce((a, b) => a + b, 0) / g[k].length : m));
      c6.iter++;
      c6.phase = "updated";
    }
    syncC6();
  }
  function c6Reset(kind) {
    c6.start = kind;
    if (kind === "paper") c6.mu = [X4.min, X4.max];
    else {
      let i = 0, j = 0;
      while (X4.x[i] === X4.x[j]) { i = Math.floor(Math.random() * X4.n); j = Math.floor(Math.random() * X4.n); }
      c6.mu = [X4.x[i], X4.x[j]].sort((a, b) => a - b);
    }
    c6.assign = null; c6.phase = "init"; c6.iter = 0; c6.done = false;
    stopRun();
    syncC6(true);
  }
  let runTimer = null;
  function stopRun() { clearInterval(runTimer); runTimer = null; $("#c6-run .face").textContent = "до конца"; }
  $("#c6-step").addEventListener("click", () => { stopRun(); c6Step(); });
  $("#c6-run").addEventListener("click", () => {
    if (runTimer) return stopRun();
    if (c6.done) c6Reset(c6.start);
    $("#c6-run .face").textContent = "пауза";
    c6Step();
    runTimer = setInterval(() => { c6Step(); if (c6.done) stopRun(); }, REDUCED ? 200 : 750);
  });
  $("#c6-rand").addEventListener("click", () => c6Reset("rand"));
  $("#c6-paper").addEventListener("click", () => c6Reset("paper"));

  function syncC6(rebuild) {
    const [m1, m2] = c6.mu;
    const ph = $("#c6-phase");
    const thr = (m1 + m2) / 2;
    if (c6.phase === "init") ph.textContent = c6.start === "paper"
      ? `Старт как в отчёте: центры в крайних точках, μ₁ = ${fmt(m1)} и μ₂ = ${fmt(m2)}.`
      : `Случайный старт: центры μ₁ = ${fmt(m1)} и μ₂ = ${fmt(m2)}.`;
    else if (c6.phase === "assigned") ph.textContent = `Итерация ${c6.iter + 1}, шаг 1: каждую точку отдаём ближайшему центру. Граница посередине между ними: ${fmt(thr)}.`;
    else if (c6.phase === "updated") ph.textContent = `Итерация ${c6.iter}, шаг 2: переносим центры в средние своих групп: μ₁ = ${fmt(m1)}, μ₂ = ${fmt(m2)}.`;
    else {
      const g = c6Groups();
      const it = c6.iter + 1;
      ph.textContent = `Сошлось за ${it} ${plural(it, "итерацию", "итерации", "итераций")}: μ₁ = ${fmt(m1)} (${g[0].length} ${plural(g[0].length, "точка", "точки", "точек")}), μ₂ = ${fmt(m2)} (${g[1].length} ${plural(g[1].length, "точка", "точки", "точек")}). На последнем проходе ни одна точка не сменила группу.`;
    }
    $("#c6-step").disabled = c6.done;
    // разложение дисперсии
    const bar = $("#c6-bar"), lab = $("#c6-barl");
    if (c6.assign) {
      const g = c6Groups();
      let within = 0, between = 0;
      for (const grp of g) {
        if (!grp.length) continue;
        const mm = grp.reduce((a, b) => a + b, 0) / grp.length;
        const w = grp.length / X4.n;
        within += w * grp.reduce((s, v) => s + (v - mm) ** 2, 0) / grp.length;
        between += w * (mm - X4.mean) ** 2;
      }
      const tot = within + between;
      bar.children[0].style.flexGrow = within / tot;
      bar.children[1].style.flexGrow = between / tot;
      lab.innerHTML = `<span>внутри групп <b>${fmt(100 * within / tot, 1)} %</b></span><span>между группами <b>${fmt(100 * between / tot, 1)} %</b></span>`;
    } else {
      bar.children[0].style.flexGrow = 1;
      bar.children[1].style.flexGrow = 0;
      lab.innerHTML = `<span>пока не разделили: вся дисперсия <b>${fmt(X4.S2, 1)}</b> одной кучей</span>`;
    }
    const near = X4.x.filter((v) => Math.abs(v - X4.mean) < 10).length;
    $("#c6-nums").innerHTML =
      `<div><p class="stat-label">общее среднее</p><p class="stat-value">${fmt(X4.mean)}</p><p class="fine">точек в ±10: ${near}</p></div>` +
      `<div><p class="stat-label">пустой промежуток</p><p class="stat-value">${fmt(c6Gap[0])} … ${fmt(c6Gap[1])}</p></div>` +
      `<div><p class="stat-label">бимодальность BC</p><p class="stat-value">${fmt(c6BC, 3)}</p><p class="fine">порог 5/9 ≈ 0,556</p></div>` +
      `<div><p class="stat-label">асимметрия · эксцесс</p><p class="stat-value">${fmt(X4.skew, 2)} · ${fmt(X4.kurt, 2)}</p></div>`;
    if (c6Chart.ready) { if (rebuild || !c6Nodes) drawC6({ anim: !!rebuild }); else updateC6(); }
  }
  const c6Gap = (() => {
    let best = [0, 0];
    for (let i = 1; i < X4.n; i++) if (X4.sorted[i] - X4.sorted[i - 1] > best[1] - best[0]) best = [X4.sorted[i - 1], X4.sorted[i]];
    return best;
  })();
  const c6BC = (() => {
    const n = X4.n;
    return (X4.skew ** 2 + 1) / (X4.kurt + 3 * (n - 1) ** 2 / ((n - 2) * (n - 3)));
  })();
  let c6Scale = null;
  function drawC6({ anim }) {
    const F = frame(c6Chart.host, { l: 10, r: 10, t: 50, b: 26 });
    const lo = X4.min - 6, hi = X4.max + 6;
    const sx = lin(lo, hi, F.l, F.r);
    c6Scale = { sx, F };
    // пустой промежуток
    el("rect", { x: sx(c6Gap[0]) + 6, y: F.t - 6, width: sx(c6Gap[1]) - sx(c6Gap[0]) - 12, height: F.b - F.t + 6, rx: 10, fill: "#f7efe9" }, F.s);
    xAxis(F, sx, lo, hi);
    // общее среднее
    const xm = sx(X4.mean);
    el("line", { x1: xm, x2: xm, y1: F.t - 6, y2: F.b, stroke: INK, "stroke-width": 1.6, "stroke-dasharray": "5 5" }, F.s);
    const tm = el("text", { x: xm, y: F.b - 8, "text-anchor": "middle", class: "t-big halo" }, F.s);
    el("tspan", { "text-decoration": "overline" }, tm).textContent = "x";
    el("tspan", null, tm).textContent = ` = ${fmt(X4.mean)}`;
    el("text", { x: (sx(c6Gap[0]) + sx(c6Gap[1])) / 2, y: F.t + 22, "text-anchor": "middle", class: "t-hand halo" }, F.s).textContent = "тут пусто";
    // точки
    const g = el("g", null, F.s);
    const ph = F.b - F.t - 30;
    const dots = X4.x.map((v, i) => {
      const c = el("circle", { cx: sx(v), cy: F.t + 4 + jit[i] * ph, r: 4.4, stroke: "#fffcf9", "stroke-width": 1.2, class: anim && !REDUCED ? "pop-in" : null }, g);
      c.style.transition = "fill .45s var(--ease)";
      if (anim) c.style.setProperty("--d", Math.round(jit[i] * 300) + "ms");
      return c;
    });
    // граница
    const thr = el("line", { y1: F.t - 6, y2: F.b, stroke: INK, "stroke-width": 1.4, "stroke-dasharray": "2 5", opacity: 0 }, F.s);
    thr.style.transition = "opacity .3s";
    // центры
    const cents = [0, 1].map((k) => {
      const grp = el("g", null, F.s);
      grp.style.transition = REDUCED ? "none" : "transform .7s cubic-bezier(.2,.8,.2,1)";
      el("line", { x1: 0, x2: 0, y1: F.t - 26, y2: F.b, stroke: CLU[k], "stroke-width": 2.4 }, grp);
      el("circle", { cx: 0, cy: F.t - 34, r: 15, fill: "#fffcf9", stroke: INK, "stroke-width": 2.4 }, grp);
      el("circle", { cx: 0, cy: F.t - 34, r: 10, fill: CLU[k] }, grp);
      el("text", { x: 0, y: F.t - 29.5, "text-anchor": "middle", style: "font:600 12px var(--sans);fill:#fff" }, grp).textContent = "μ" + (k ? "₂" : "₁");
      return grp;
    });
    c6Nodes = { dots, cents, thr };
    $("#c6-legend").innerHTML = `<span><i class="round" style="--c:${CLU[0]}"></i>группа 1</span><span><i class="round" style="--c:${CLU[1]}"></i>группа 2</span><span><i class="dash" style="--c:${INK}"></i>общее среднее</span>`;
    updateC6();
  }
  function updateC6() {
    if (!c6Nodes || !c6Scale) return;
    const { sx } = c6Scale;
    c6Nodes.dots.forEach((c, i) => { c.style.fill = c6.assign ? CLU[c6.assign[i]] : "#bfae9c"; });
    c6Nodes.cents.forEach((g, k) => { g.style.transform = `translateX(${sx(c6.mu[k])}px)`; });
    const t = sx((c6.mu[0] + c6.mu[1]) / 2);
    c6Nodes.thr.setAttribute("x1", t); c6Nodes.thr.setAttribute("x2", t);
    c6Nodes.thr.style.opacity = c6.phase === "assigned" || c6.phase === "done" ? 0.8 : 0;
  }

  // ================================================================ обложка: тетрадь с силуэтами
  (function notebookHists() {
    const host = document.getElementById("nb-hists");
    const pos = [[118, 240], [222, 240], [118, 330], [222, 330]];
    COLS.forEach((c, j) => {
      const d = S[c].d, B = bins(d, 12), mx = Math.max(...B.counts);
      const [x0, y0] = pos[j], w = 88, h = 60, bw = w / 12;
      B.counts.forEach((v, i) => {
        const bh = (v / mx) * h;
        el("path", { d: barPath(x0 + i * bw + 0.8, y0 + h - bh, bw - 1.6, bh, 2), fill: COLOR[c] }, host);
      });
      el("line", { x1: x0, x2: x0 + w, y1: y0 + h + 1, y2: y0 + h + 1, stroke: INK, "stroke-width": 1.5 }, host);
      el("text", { x: x0, y: y0 + h + 20, style: "font:600 14px var(--sans);fill:#2b1a07" }, host).textContent = c;
    });
  })();

  // ================================================================ надписи по буквам
  document.querySelectorAll("[data-lettering]").forEach((node) => {
    let i = 0;
    const walk = (n) => {
      [...n.childNodes].forEach((ch) => {
        if (ch.nodeType === 3) {
          const frag = document.createDocumentFragment();
          for (const t of ch.textContent) {
            if (t === " ") { frag.appendChild(document.createTextNode(" ")); continue; }
            const s = document.createElement("span");
            s.className = "ch";
            s.textContent = t;
            const r = ((i * 37) % 7) - 3;
            s.style.setProperty("--r", r * 0.9 + "deg");
            s.style.setProperty("--sx", 1 + (((i * 53) % 5) - 2) * 0.012);
            s.style.setProperty("--y", (((i * 29) % 3) - 1) * 0.02 + "em");
            s.style.setProperty("--d", 120 + i * 45 + "ms");
            frag.appendChild(s);
            i++;
          }
          ch.replaceWith(frag);
        } else if (ch.nodeType === 1 && ch.tagName !== "BR") walk(ch);
      });
    };
    walk(node);
  });

  // финальное слово во всю ширину
  const sculpt = $(".sculpture");
  function fitSculpture() {
    if (!sculpt) return;
    sculpt.style.fontSize = "100px";
    const cs = getComputedStyle(sculpt.parentElement);
    const avail = sculpt.parentElement.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight);
    sculpt.style.fontSize = Math.min(360, 0.98 * 100 * avail / sculpt.getBoundingClientRect().width) + "px";
  }
  document.fonts.ready.then(fitSculpture);
  window.addEventListener("resize", fitSculpture);

  // ================================================================ прокрутка, появление, навигация
  const nav = $("#nav");
  const nb = $(".notebook");
  let ticking = false;
  function onScroll() {
    if (ticking) return;
    ticking = true;
    requestAnimationFrame(() => {
      const y = window.scrollY;
      nav.classList.toggle("is-scrolled", y > window.innerHeight * 0.6);
      if (!REDUCED && nb && y < window.innerHeight * 1.5) {
        nb.style.setProperty("--lift", -y * 0.12 + "px");
        nb.style.setProperty("--tilt", y * 0.008 + "deg");
      }
      ticking = false;
    });
  }
  window.addEventListener("scroll", onScroll, { passive: true });
  onScroll();

  const CH_INIT = {
    ch1: () => { c1Chart.ready = true; syncC1(true); },
    ch2: () => { c2Chart.ready = true; c2Prof.ready = true; syncC2(true); },
    ch3: () => { c3Chart.ready = true; syncC3(true); },
    ch4: () => { c4Chart.ready = true; c4Curve.ready = true; syncC4(true); },
    ch5: () => { c5Chart.ready = true; runC5(); },
    ch6: () => { c6Chart.ready = true; syncC6(true); },
  };
  const io = new IntersectionObserver((items) => {
    for (const it of items) {
      if (!it.isIntersecting) continue;
      it.target.classList.add("is-in");
      const ch = it.target.closest(".chapter");
      if (ch && it.target.classList.contains("paper") && CH_INIT[ch.id]) {
        const f = CH_INIT[ch.id];
        delete CH_INIT[ch.id];
        f();
        charts.forEach((c) => { if (c.ready && !c.w) { c.w = Math.round(c.host.clientWidth); ro.observe(c.host); } });
      }
      io.unobserve(it.target);
    }
  }, { threshold: 0.12, rootMargin: "0px 0px -6% 0px" });
  document.querySelectorAll(".reveal, .sheet").forEach((n) => io.observe(n));

  // подсветка текущей главы в оглавлении
  const rows = [...document.querySelectorAll(".index-rows li")];
  const chio = new IntersectionObserver((items) => {
    for (const it of items) {
      if (!it.isIntersecting) continue;
      const idx = ["ch1", "ch2", "ch3", "ch4", "ch5", "ch6"].indexOf(it.target.id);
      rows.forEach((r, i) => r.classList.toggle("is-active", i === idx));
    }
  }, { rootMargin: "-45% 0px -50% 0px" });
  document.querySelectorAll(".chapter").forEach((c) => chio.observe(c));

  // начальное состояние подписей (до первой отрисовки)
  buildC2Sliders();
  renderC1Stats();
  renderC1Table();
  [c1Range, c3Range, c4Range, c5n, c5g].forEach(paintRange);

  // для самопроверки из консоли
  window.RGR = { S, bins, tinv, PhiInv };
})();
