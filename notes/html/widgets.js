// Interactive illustrations of the HTML version of the lecture notes (html.typ).
// A widget is placed in the notes with #widget("name", caption: [...]), which
// produces <div class="widget-body" data-widget="name">; the functions in
// `widgets` below fill these elements. No dependencies.

(() => {
  "use strict";

  // ── DOM helpers ───────────────────────────────────────────────────────────
  const SVGNS = "http://www.w3.org/2000/svg";
  function build(make, tag, attrs, children) {
    const node = make(tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (v === undefined || v === null || v === false) continue;
      if (k.startsWith("on")) node.addEventListener(k.slice(2), v);
      else if (k === "text") node.textContent = v;
      else if (k === "html") node.innerHTML = v;
      else node.setAttribute(k, v === true ? "" : v);
    }
    for (const c of children.flat()) {
      if (c === null || c === undefined || c === false) continue;
      node.append(c instanceof Node ? c : document.createTextNode(String(c)));
    }
    return node;
  }
  const h = (tag, attrs, ...children) => build(t => document.createElement(t), tag, attrs, children);
  const s = (tag, attrs, ...children) => build(t => document.createElementNS(SVGNS, t), tag, attrs, children);
  const fmt = (x, digits = 4) => {
    if (!isFinite(x)) return String(x);
    if (x === 0) return "0";
    const a = Math.abs(x);
    if (a >= 1e-3 && a < 1e5) return String(+x.toPrecision(digits));
    return x.toExponential(digits - 1).replace("e", "e");
  };
  const sup = (k) => h("sup", {}, String(k));
  const reducedMotion = () => window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  // ── Exact rational arithmetic with BigInt ─────────────────────────────────
  const B = BigInt;
  const babs = (a) => (a < 0n ? -a : a);
  function gcd(a, b) { a = babs(a); b = babs(b); while (b) [a, b] = [b, a % b]; return a; }
  function Q(n, d = 1n) {
    if (d < 0n) { n = -n; d = -d; }
    const g = gcd(n, d) || 1n;
    return { n: n / g, d: d / g };
  }
  const qadd = (a, b) => Q(a.n * b.d + b.n * a.d, a.d * b.d);
  const qsub = (a, b) => Q(a.n * b.d - b.n * a.d, a.d * b.d);
  const qmul = (a, b) => Q(a.n * b.n, a.d * b.d);
  const qdiv = (a, b) => Q(a.n * b.d, a.d * b.n);
  const qpow2 = (k) => (k >= 0 ? Q(1n << B(k)) : Q(1n, 1n << B(-k)));
  const bitlen = (n) => (n === 0n ? 0 : n.toString(2).length);
  const qtoNumber = (q) => {
    // Accurate enough for display, also for huge numerators and denominators
    const shift = Math.max(0, bitlen(q.n) - 1000, bitlen(q.d) - 1000);
    return Number(q.n >> B(shift)) / Number(q.d >> B(shift));
  };

  // floor(log2(q)) for q > 0
  function qlog2(q) {
    let e = bitlen(q.n) - bitlen(q.d);
    const ge = e >= 0 ? q.n >= q.d << B(e) : q.n << B(-e) >= q.d;
    return ge ? e : e - 1;
  }

  // Parse "0.1", "-2.5e-3", "1/3", "2^-13", "3*2^-13", "3×2^(-13)" exactly
  function parseExact(str) {
    str = str.replace(/\s+/g, "").replace(/[×·]/g, "*").replace(/−/g, "-").replace(/[()]/g, "");
    if (!str) return null;
    let sign = 1n;
    if (str[0] === "-") { sign = -1n; str = str.slice(1); } else if (str[0] === "+") str = str.slice(1);
    let result = Q(1n);
    for (const factor of str.split("*")) {
      let q;
      let m;
      if ((m = factor.match(/^(\d+)\^([+-]?\d+)$/))) {
        const base = B(m[1]), k = parseInt(m[2], 10);
        if (Math.abs(k) > 5000) return null;
        q = k >= 0 ? Q(base ** B(k)) : Q(1n, base ** B(-k));
      } else if ((m = factor.match(/^(\d+)\/(\d+)$/))) {
        if (B(m[2]) === 0n) return null;
        q = Q(B(m[1]), B(m[2]));
      } else if ((m = factor.match(/^(\d*)(?:\.(\d*))?(?:e([+-]?\d+))?$/i)) && (m[1] || m[2])) {
        const digits = (m[1] || "") + (m[2] || "");
        let exp10 = -(m[2] || "").length + (m[3] ? parseInt(m[3], 10) : 0);
        if (Math.abs(exp10) > 5000) return null;
        q = exp10 >= 0 ? Q(B(digits) * 10n ** B(exp10)) : Q(B(digits), 10n ** B(-exp10));
      } else return null;
      result = qmul(result, q);
    }
    return Q(sign * result.n, result.d);
  }

  // Round q to the format (p, emin, emax), round to nearest, ties to even.
  // Result: { kind: "zero" | "finite" | "inf", sign, M, E, exact } with
  // value = sign × M × 2^(E - p + 1), and 2^(p-1) <= M < 2^p unless subnormal.
  function roundQ(q, f) {
    const sign = q.n < 0n ? -1 : 1;
    const n = babs(q.n), d = q.d;
    if (n === 0n) return { kind: "zero", sign, M: 0n, E: f.emin, exact: true };
    let E = Math.max(qlog2({ n, d }), f.emin);
    const shift = f.p - 1 - E;
    const num = shift >= 0 ? n << B(shift) : n;
    const den = shift >= 0 ? d : d << B(-shift);
    let M = num / den;
    const rem = num - M * den;
    if (2n * rem > den || (2n * rem === den && M % 2n === 1n)) M += 1n;
    if (M === 1n << B(f.p)) { M >>= 1n; E += 1; }
    if (E > f.emax) return { kind: "inf", sign, M: 0n, E, exact: false };
    if (M === 0n) return { kind: "zero", sign, M, E: f.emin, exact: false };
    return { kind: "finite", sign, M, E, exact: rem === 0n };
  }
  const roundedToQ = (r, f) => (r.kind === "finite" ? qmul(Q(B(r.sign) * r.M), qpow2(r.E - f.p + 1)) : Q(0n));

  // Exact decimal expansion of a dyadic rational (denominator a power of 2)
  function dyadicDecimal(q, maxDigits = 1200) {
    const neg = q.n < 0n;
    let n = babs(q.n), d = q.d;
    const k = bitlen(d) - 1; // d = 2^k
    if (d !== 1n << B(k)) return null;
    const scaled = (n * 5n ** B(k)).toString().padStart(k + 1, "0");
    let int = scaled.slice(0, scaled.length - k), frac = scaled.slice(scaled.length - k).replace(/0+$/, "");
    let out = int + (frac ? "." + frac : "");
    if (out.length > maxDigits) out = out.slice(0, maxDigits) + "…";
    return (neg ? "−" : "") + out;
  }

  // Binary digits of q > 0 in scientific form: { E, bits } with q = (b0.b1b2...)_2 × 2^E
  function binarySci(q, maxBits = 80) {
    const E = qlog2(q);
    let x = qmul(q, qpow2(-E)); // in [1, 2)
    let bits = "";
    for (let i = 0; i < maxBits && x.n !== 0n; i++) {
      const b = x.n >= x.d ? 1n : 0n;
      bits += b;
      x = Q(2n * (x.n - b * x.d), x.d);
    }
    return { E, bits, truncated: x.n !== 0n };
  }

  const FORMATS = {
    Float16: { name: "Float16", p: 11, emin: -14, emax: 15, ebits: 5, bits: 16 },
    Float32: { name: "Float32", p: 24, emin: -126, emax: 127, ebits: 8, bits: 32 },
    Float64: { name: "Float64", p: 53, emin: -1022, emax: 1023, ebits: 11, bits: 64 },
  };

  // ── Small plotting helper ─────────────────────────────────────────────────
  function scale(domain, range, log = false) {
    const [d0, d1] = log ? domain.map(Math.log10) : domain;
    const f = (x) => range[0] + ((log ? Math.log10(x) : x) - d0) / (d1 - d0) * (range[1] - range[0]);
    f.invert = (y) => { const t = d0 + (y - range[0]) / (range[1] - range[0]) * (d1 - d0); return log ? 10 ** t : t; };
    return f;
  }
  function svgPoint(svg, event) {
    const pt = svg.createSVGPoint();
    const touch = event.touches ? event.touches[0] : event;
    pt.x = touch.clientX; pt.y = touch.clientY;
    return pt.matrixTransform(svg.getScreenCTM().inverse());
  }
  function dragOn(svg, handler) {
    let active = false;
    const move = (e) => { if (!active) return; e.preventDefault(); handler(svgPoint(svg, e)); };
    svg.addEventListener("pointerdown", (e) => { active = true; svg.setPointerCapture(e.pointerId); move(e); });
    svg.addEventListener("pointermove", move);
    svg.addEventListener("pointerup", () => { active = false; });
    svg.addEventListener("pointercancel", () => { active = false; });
  }

  const widgets = {};

  // ── 1. Algorithm 1: conversion of a number in [0, 1) to binary ────────────
  widgets["binary-conversion"] = (root) => {
    const input = h("input", { type: "text", value: "0.1", "aria-label": "Number x in [0, 1)" });
    const stepBtn = h("button", { class: "w-button", type: "button" }, "Step");
    const playBtn = h("button", { class: "w-button primary", type: "button" }, "Play");
    const resetBtn = h("button", { class: "w-button", type: "button" }, "Reset");
    const presets = ["0.1", "1/3", "0.625", "2/7", "0.2"].map((v) =>
      h("button", { class: "w-button", type: "button", onclick: () => { input.value = v; reset(); } }, v));
    const result = h("div", { class: "w-readout" });
    const tbody = h("tbody");
    const table = h("table", { class: "w-table" },
      h("thead", {}, h("tr", {}, h("th", {}, "i"), h("th", {}, "x (start)"), h("th", {}, "2x"), h("th", {}, "bᵢ"), h("th", {}, "x ← 2x − bᵢ"))),
      tbody);
    const message = h("div", { class: "w-note" });
    root.append(
      h("div", { class: "w-controls" }, h("label", {}, "x =", input), stepBtn, playBtn, resetBtn),
      h("div", { class: "w-controls" }, h("span", { class: "w-note" }, "Try:"), presets),
      result, h("div", { class: "w-scroll" }, table), message);

    let x, x0, bits, seen, done, repeatFrom, timer = null;
    const frac = (q) => (q.d === 1n ? String(q.n) : `${q.n}/${q.d}`);
    const dec = (q) => fmt(qtoNumber(q), 6);
    function reset() {
      stop();
      tbody.replaceChildren();
      bits = ""; seen = new Map(); done = false; repeatFrom = -1; message.textContent = "";
      x0 = parseExact(input.value);
      if (!x0 || x0.n < 0n || x0.n >= x0.d) {
        x = null; done = true;
        result.replaceChildren("Please enter a number x with 0 ≤ x < 1, e.g. 0.1 or 2/7.");
        return;
      }
      x = x0;
      render();
    }
    function render(newBit = false) {
      const digits = h("span", { class: "digits" }, "0.");
      if (repeatFrom >= 0) {
        digits.append(bits.slice(0, repeatFrom), h("span", { class: "repeat" }, bits.slice(repeatFrom)));
      } else {
        digits.append(bits.slice(0, bits.length - (newBit ? 1 : 0)));
        if (newBit) digits.append(h("span", { class: "new" }, bits.slice(-1)));
        if (!done) digits.append("…");
      }
      result.replaceChildren(h("span", { class: "label" }, "Bits so far:"), "(", digits, ")₂",
        h("br"), h("span", { class: "label" }, "Current x:"), x ? `${frac(x)} ≈ ${dec(x)}` : "");
    }
    function step() {
      if (done) return false;
      const key = `${x.n}/${x.d}`;
      if (seen.has(key)) {
        repeatFrom = seen.get(key);
        done = true;
        message.textContent = `x is back to the value it had at the start of iteration ${repeatFrom + 1}: ` +
          `from now on, the bits repeat with period ${bits.length - repeatFrom}, and the binary expansion is infinite.`;
        render();
        return false;
      }
      seen.set(key, bits.length);
      const i = bits.length + 1;
      const x2 = Q(2n * x.n, x.d);
      const b = x2.n >= x2.d ? 1n : 0n;
      const next = Q(x2.n - b * x2.d, x2.d);
      for (const row of tbody.children) row.classList.remove("current");
      tbody.append(h("tr", { class: "current" }, h("td", {}, i), h("td", {}, frac(x)), h("td", {}, frac(x2)), h("td", {}, String(b)), h("td", {}, frac(next))));
      tbody.parentElement.parentElement.scrollTop = 1e6;
      bits += b;
      x = next;
      if (x.n === 0n) {
        done = true;
        message.textContent = "x = 0: the algorithm terminates, and the binary expansion is finite.";
      } else if (bits.length >= 64) {
        done = true;
        message.textContent = "Stopped after 64 iterations.";
      }
      render(true);
      return !done;
    }
    function stop() { if (timer) clearInterval(timer); timer = null; playBtn.textContent = "Play"; }
    stepBtn.addEventListener("click", () => { stop(); step(); });
    resetBtn.addEventListener("click", reset);
    input.addEventListener("change", reset);
    playBtn.addEventListener("click", () => {
      if (timer) return stop();
      if (done) reset();
      playBtn.textContent = "Pause";
      timer = setInterval(() => { if (!step()) stop(); }, reducedMotion() ? 50 : 650);
    });
    reset();
  };

  // ── 2. The set F(p, Emin, Emax) on the real line, and rounding ────────────
  widgets["float-line"] = (root) => {
    const ctl = (label, min, max, value) => {
      const el = h("input", { type: "range", min, max, value, step: 1 });
      const out = h("output", {}, value);
      el.addEventListener("input", () => { out.textContent = el.value; update(); });
      return { el, wrap: h("label", {}, label, el, out) };
    };
    const P = ctl("p", 1, 5, 3), EMIN = ctl("Eₘᵢₙ", -3, 0, -1), EMAX = ctl("Eₘₐₓ", 0, 3, 2);
    const sub = h("input", { type: "checkbox", checked: true });
    const logBox = h("input", { type: "checkbox" });
    sub.addEventListener("change", () => update());
    logBox.addEventListener("change", () => update());
    const W = 640, H = 250, left = 40, right = 620;
    const svg = s("svg", { class: "w-svg", viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Floating point numbers on the real line" });
    const readout = h("div", { class: "w-readout" });
    root.append(
      h("div", { class: "w-controls" }, P.wrap, EMIN.wrap, EMAX.wrap,
        h("label", {}, sub, "subnormal numbers"), h("label", {}, logBox, "log scale")),
      svg, readout,
      h("div", { class: "w-note" }, "Click or drag on the figure to choose x; the bottom panel shows the relative error |x − fl(x)|/|x|."));

    let xsel = null, state;
    function numbers(p, emin, emax, subnormal) {
      const list = [{ v: 0, M: 0, sub: true }];
      if (subnormal) for (let M = 1; M < 2 ** (p - 1); M++) list.push({ v: M * 2 ** (emin - p + 1), M, sub: true });
      for (let E = emin; E <= emax; E++)
        for (let M = 2 ** (p - 1); M < 2 ** p; M++) list.push({ v: M * 2 ** (E - p + 1), M, sub: false });
      return list;
    }
    function round(x) {
      const { list, p, emax } = state;
      const xmax = list[list.length - 1].v;
      if (x >= 2 ** emax * (2 - 2 ** -p)) return { v: Infinity };
      if (x >= xmax) return list[list.length - 1];
      let i = list.findIndex((a) => a.v > x); // list[i-1].v <= x < list[i].v
      const lo = list[i - 1], hi = list[i];
      if (x - lo.v < hi.v - x) return lo;
      if (x - lo.v > hi.v - x) return hi;
      return lo.M % 2 === 0 ? lo : hi;
    }
    function update() {
      const p = +P.el.value, emin = +EMIN.el.value, emax = +EMAX.el.value;
      const list = numbers(p, emin, emax, sub.checked);
      const xmax = list[list.length - 1].v;
      const log = logBox.checked;
      const xminPlot = log ? (sub.checked ? list[1].v : 2 ** emin) / 2 : 0;
      const xmaxPlot = xmax * 1.12;
      const X = scale([xminPlot, xmaxPlot], [left, right], log);
      state = { p, emin, emax, list, X, log, xminPlot, xmaxPlot };
      if (xsel === null || xsel > xmaxPlot || xsel < xminPlot || xsel <= 0) xsel = 2 ** emin * 1.3 + 0.37 * (xmax - 2 ** emin);
      draw();
    }
    function draw() {
      const { p, emin, emax, list, X, log, xminPlot, xmaxPlot } = state;
      const eps = 2 ** -(p - 1);
      const y0 = 70; // number line
      const top = 120, bottom = 225; // error panel
      const Y = scale([0, eps * 1.5], [bottom, top]);
      svg.replaceChildren();
      // Number line
      svg.append(s("line", { class: "axis", x1: left - 10, x2: right + 10, y1: y0, y2: y0 }));
      for (let E = emin; E <= emax + 1; E++) {
        const x = X(2 ** E);
        svg.append(s("line", { class: "grid", x1: x, x2: x, y1: y0 + 8, y2: bottom }),
          s("text", { x, y: y0 + 24, "text-anchor": "middle" }, "2", s("tspan", { dy: -5, "font-size": 9 }, E)));
      }
      for (const a of list) {
        if (log && a.v === 0) continue;
        const x = X(a.v);
        svg.append(s("line", { x1: x, x2: x, y1: y0 - 9, y2: y0 + 9, stroke: a.sub ? "var(--w-orange)" : "var(--w-blue)", "stroke-width": 2 }));
      }
      if (!log) svg.append(s("text", { x: X(0), y: y0 + 24, "text-anchor": "middle" }, "0"));
      // Relative error panel
      svg.append(s("line", { class: "axis", x1: left, x2: right, y1: bottom, y2: bottom }),
        s("line", { class: "axis", x1: left, x2: left, y1: top - 5, y2: bottom }),
        s("line", { x1: left, x2: right, y1: Y(eps / 2), y2: Y(eps / 2), stroke: "var(--w-red)", "stroke-dasharray": "5 4" }),
        s("text", { x: right + 4, y: Y(eps / 2) + 4, fill: "var(--w-red)" }, "ε/2"),
        s("text", { x: left - 6, y: bottom + 4, "text-anchor": "end", class: "muted" }, "0"),
        s("text", { x: left - 6, y: Y(eps) + 4, "text-anchor": "end", class: "muted" }, "ε"),
        s("line", { class: "grid", x1: left, x2: right, y1: Y(eps), y2: Y(eps) }));
      let path = "";
      for (let i = 0; i <= 600; i++) {
        const px = left + (right - left) * i / 600;
        const x = X.invert(px);
        if (x <= 0) continue;
        const r = round(x);
        let err = isFinite(r.v) ? Math.abs(x - r.v) / x : NaN;
        if (!isFinite(err)) { path += ""; continue; }
        path += (path && !path.endsWith(" ") ? "L" : "M") + px.toFixed(1) + "," + Y(Math.min(err, eps * 1.5)).toFixed(1);
      }
      svg.append(s("path", { d: path, fill: "none", stroke: "var(--w-green)", "stroke-width": 1.5 }));
      // Selected x and fl(x)
      const r = round(xsel);
      const px = X(xsel);
      svg.append(s("line", { x1: px, x2: px, y1: y0 - 30, y2: bottom, stroke: "var(--fg)", "stroke-width": 1, "stroke-dasharray": "2 3" }),
        s("circle", { cx: px, cy: y0 - 30, r: 5, fill: "var(--fg)" }),
        s("text", { x: px, y: y0 - 40, "text-anchor": "middle" }, "x"));
      if (isFinite(r.v)) {
        const pr = X(r.v);
        svg.append(s("path", { d: `M${px},${y0 - 30} Q${(px + pr) / 2},${y0 - 52} ${pr},${y0 - 13}`, fill: "none", stroke: "var(--w-red)", "stroke-width": 1.5 }),
          s("circle", { cx: pr, cy: y0, r: 5, fill: "var(--w-red)" }));
      }
      const relErr = isFinite(r.v) ? Math.abs(xsel - r.v) / xsel : NaN;
      readout.replaceChildren(
        h("span", { class: "label" }, "Format:"), `F(${p}, ${emin}, ${emax}): ${list.length - 1} positive numbers, ε = 2^${-(p - 1)} = ${fmt(eps)}`, h("br"),
        h("span", { class: "label" }, "x:"), fmt(xsel, 5), h("br"),
        h("span", { class: "label" }, "fl(x):"), isFinite(r.v) ? `${fmt(r.v, 5)}${r.sub && r.v ? " (subnormal)" : ""}` : "Inf (overflow)", h("br"),
        h("span", { class: "label" }, "relative error:"), isFinite(relErr) ? `${fmt(relErr, 3)}  ${relErr <= eps / 2 + 1e-15 ? "≤" : ">"} ε/2 = ${fmt(eps / 2)}` : "—");
    }
    dragOn(svg, (pt) => { const x = state.X.invert(Math.min(Math.max(pt.x, left), right)); if (x > 0) { xsel = x; draw(); } });
    update();
  };

  // ── 3. Machine arithmetic: exact result, then rounding ────────────────────
  widgets["float-arithmetic"] = (root) => {
    const fmtSel = h("select", {}, Object.keys(FORMATS).map((k) => h("option", { value: k, selected: k === "Float16" }, k)));
    const xIn = h("input", { type: "text", value: "1", "aria-label": "x" });
    const yIn = h("input", { type: "text", value: "3*2^-13", "aria-label": "y" });
    const opSel = h("select", { "aria-label": "operation" }, ["+", "−", "×", "/"].map((o) => h("option", { value: o }, o)));
    const out = h("div", { class: "w-readout" });
    const preset = (label, f, x, op, y) => h("button", {
      class: "w-button", type: "button",
      onclick: () => { fmtSel.value = f; xIn.value = x; opSel.value = op; yIn.value = y; update(); },
    }, label);
    root.append(
      h("div", { class: "w-controls" }, h("label", {}, "Format", fmtSel), h("label", {}, "x =", xIn), opSel, h("label", {}, "y =", yIn)),
      h("div", { class: "w-controls" }, h("span", { class: "w-note" }, "Examples:"),
        preset("1 + 3·2⁻¹³", "Float16", "1", "+", "3*2^-13"),
        preset("1 + 3·2⁻¹²", "Float16", "1", "+", "3*2^-12"),
        preset("0.1 + 0.2", "Float64", "0.1", "+", "0.2"),
        preset("0.1 × 10 (Float32)", "Float32", "0.1", "×", "10"),
        preset("1 − 2⁻¹¹", "Float16", "1", "−", "2^-11")),
      out);
    [fmtSel, opSel].forEach((el) => el.addEventListener("change", update));
    [xIn, yIn].forEach((el) => el.addEventListener("input", update));

    function sci(q, f, keep) {
      // Binary scientific representation, with the bits beyond the precision in red
      if (q.n === 0n) return h("span", { class: "digits" }, "0");
      const sign = q.n < 0n ? "−" : "";
      const aq = Q(babs(q.n), q.d);
      let { E, bits, truncated } = binarySci(aq, 90);
      // In the subnormal range, write with exponent Emin
      if (E < f.emin) { bits = "0" + "0".repeat(f.emin - E - 1) + bits; E = f.emin; }
      const lead = bits[0], rest = bits.slice(1);
      const kept = rest.slice(0, keep - 1).padEnd(keep - 1, "0");
      const lost = rest.slice(keep - 1);
      return h("span", { class: "digits" }, `${sign}(`, h("span", { class: "kept" }, lead + "." + kept),
        lost ? h("span", { class: "lost" }, lost + (truncated ? "…" : "")) : "", `)₂ × 2`, sup(E));
    }
    function describe(label, q, f, note) {
      return [h("span", { class: "label" }, label), sci(q, f, f.p), note ? h("span", { class: "w-note" }, "  " + note) : "", h("br")];
    }
    function update() {
      const f = FORMATS[fmtSel.value];
      const x = parseExact(xIn.value), y = parseExact(yIn.value);
      if (!x || !y) { out.replaceChildren("Enter numbers such as 0.1, 1/3, 2^-10 or 3*2^-13."); return; }
      const rx = roundQ(x, f), ry = roundQ(y, f);
      if (rx.kind === "inf" || ry.kind === "inf") { out.replaceChildren("x or y overflows in this format."); return; }
      const fx = roundedToQ(rx, f), fy = roundedToQ(ry, f);
      const op = opSel.value;
      if (op === "/" && fy.n === 0n) { out.replaceChildren("Division by zero: the result is ±Inf."); return; }
      const exact = op === "+" ? qadd(fx, fy) : op === "−" ? qsub(fx, fy) : op === "×" ? qmul(fx, fy) : qdiv(fx, fy);
      const r = roundQ(exact, f);
      const fr = roundedToQ(r, f);
      const lines = [];
      lines.push(...describe("fl(x):", fx, f, rx.exact ? "x is in the format" : "x was rounded"));
      lines.push(...describe("fl(y):", fy, f, ry.exact ? "y is in the format" : "y was rounded"));
      lines.push(...describe(`exact fl(x) ${op} fl(y):`, exact, f, ""));
      if (r.kind === "inf") {
        lines.push(h("span", { class: "label" }, "rounded result:"), (r.sign < 0 ? "−" : "") + "Inf (overflow)");
      } else {
        lines.push(...describe(`fl(x) ${op}̂ fl(y):`, fr, f, r.exact ? "exact, no rounding error" : "rounded to nearest"));
        lines.push(h("span", { class: "label" }, "in decimal:"), dyadicDecimal(fr, 80), h("br"));
        if (exact.n !== 0n) {
          const rel = Math.abs(qtoNumber(qdiv(qsub(fr, exact), exact)));
          const u = 2 ** -f.p;
          lines.push(h("span", { class: "label" }, "relative error:"), `${fmt(rel, 3)}   (ε/2 = 2^${-f.p} ≈ ${fmt(u, 3)})`);
        }
      }
      out.replaceChildren(...lines,
        h("div", { class: "w-note" }, `Blue: the ${f.p} bits of the significand that fit in ${f.name}. Red: the bits that do not fit, which are lost by rounding to nearest.`));
    }
    update();
  };

  // ── 4. Encoding of floating point numbers: click on the bits ──────────────
  widgets["float-bits"] = (root) => {
    let f = FORMATS.Float32;
    let bits = []; // array of 0/1, most significant first
    const tabs = Object.keys(FORMATS).map((k) => h("button", {
      class: "w-button", type: "button", "aria-pressed": k === f.name ? "true" : "false",
      onclick: () => { f = FORMATS[k]; tabs.forEach((t) => t.setAttribute("aria-pressed", t.textContent === k ? "true" : "false")); setValue(input.value); },
    }, k));
    const input = h("input", { type: "text", value: "0.1", "aria-label": "Value" });
    const bitsDiv = h("div", { class: "bits", role: "group", "aria-label": "Bits; click to toggle" });
    const out = h("div", { class: "w-readout" });
    const step = (delta) => {
      // Next or previous bit pattern, seen as an integer
      let n = BigInt("0b" + bits.join(""));
      const max = (1n << B(f.bits)) - 1n;
      n = n + B(delta);
      if (n < 0n || n > max) return;
      bits = n.toString(2).padStart(f.bits, "0").split("").map(Number);
      render(true);
    };
    const presets = [["1", "1"], ["0.1", "0.1"], ["−2.5", "-2.5"], ["smallest > 0", "min"], ["largest", "max"], ["Inf", "inf"], ["NaN", "nan"]]
      .map(([label, v]) => h("button", { class: "w-button", type: "button", onclick: () => setValue(v) }, label));
    root.append(
      h("div", { class: "w-controls" }, tabs, h("label", {}, "value =", input),
        h("button", { class: "w-button", type: "button", onclick: () => step(-1) }, "− 1 (previous)"),
        h("button", { class: "w-button", type: "button", onclick: () => step(1) }, "+ 1 (next)")),
      h("div", { class: "w-controls" }, h("span", { class: "w-note" }, "Presets:"), presets),
      h("div", { class: "bits-legend w-note" },
        h("span", { style: "background:#bfe9ee" }, "sign s"), h("span", { style: "background:#b9e8c4" }, "encoded exponent e"),
        h("span", { style: "background:#f6c6c9" }, "fraction b₁ … bₚ₋₁")),
      bitsDiv, out);
    input.addEventListener("change", () => setValue(input.value));

    function setValue(v) {
      const nb = f.bits, eb = f.ebits, fb = f.p - 1;
      const pattern = (sgn, e, frac) => [sgn, ...e.toString(2).padStart(eb, "0").split("").map(Number), ...frac.toString(2).padStart(fb, "0").split("").map(Number)];
      const emax = (1n << B(eb)) - 1n;
      const lower = String(v).trim().toLowerCase();
      if (lower === "inf" || lower === "-inf") bits = pattern(lower[0] === "-" ? 1 : 0, emax, 0n);
      else if (lower === "nan") bits = pattern(0, emax, 1n << B(fb - 1));
      else if (lower === "min") bits = pattern(0, 0n, 1n);
      else if (lower === "max") bits = pattern(0, emax - 1n, (1n << B(fb)) - 1n);
      else {
        const q = parseExact(String(v));
        if (!q) { out.replaceChildren("Could not read this number."); return; }
        const r = roundQ(q, f);
        const sgn = r.sign < 0 ? 1 : 0;
        if (r.kind === "inf") bits = pattern(sgn, emax, 0n);
        else if (r.kind === "zero") bits = pattern(sgn, 0n, 0n);
        else if (r.M < 1n << B(fb)) bits = pattern(sgn, 0n, r.M); // subnormal
        else bits = pattern(sgn, B(r.E - f.emin + 1), r.M - (1n << B(fb)));
      }
      render(false);
    }
    function render(updateInput) {
      bitsDiv.replaceChildren(...bits.map((b, i) => {
        const cls = i === 0 ? "sign" : i <= f.ebits ? "exponent" : "fraction";
        const gap = i === 1 || i === f.ebits + 1 ? " gap" : "";
        return h("button", { class: `bit ${cls}${gap}`, type: "button", title: `bit ${i}`, onclick: () => { bits[i] ^= 1; render(true); } }, String(b));
      }));
      const sgn = bits[0];
      const eStr = bits.slice(1, 1 + f.ebits).join(""), fStr = bits.slice(1 + f.ebits).join("");
      const e = parseInt(eStr, 2);
      const frac = BigInt("0b" + fStr);
      const emaxCode = 2 ** f.ebits - 1, bias = 2 ** (f.ebits - 1) - 1;
      const L = (t) => h("span", { class: "label" }, t);
      const lines = [L("sign:"), `s = ${sgn}`, h("br"), L("encoded exponent:"), `e = (${eStr})₂ = ${e}`, h("br")];
      let value, kind;
      if (e === emaxCode) {
        kind = frac === 0n ? (sgn ? "−Inf" : "Inf") : "NaN";
        lines.push(L("value:"), kind, frac === 0n ? "  (e is maximal and the fraction is zero)" : "  (e is maximal and the fraction is nonzero)");
        value = kind;
      } else {
        const sub = e === 0;
        const E = sub ? f.emin : e - bias;
        const M = (sub ? 0n : 1n << B(f.p - 1)) + frac;
        const q = qmul(Q((sgn ? -1n : 1n) * M), qpow2(E - f.p + 1));
        kind = sub ? (frac === 0n ? "zero" : "subnormal") : "normal";
        lines.push(L("exponent:"), sub ? `E = Eₘᵢₙ = ${f.emin}  (e = 0: subnormal, leading bit 0)` : `E = e − ${bias} = ${E}`, h("br"),
          L("significand:"), h("span", { class: "digits" }, `(${sub ? 0 : 1}.${fStr.replace(/0+$/, "") || "0"})₂`), h("br"),
          L("value:"), `(−1)`, sup(sgn), ` × 2`, sup(E), ` × (${sub ? 0 : 1}.${fStr.replace(/0+$/, "") || "0"})₂`, h("br"),
          L("exact decimal value:"), h("span", { style: "word-break: break-all" }, dyadicDecimal(q)), h("br"),
          L("category:"), kind);
        value = sgn && M === 0n ? "-0.0" : String(qtoNumber(q));
      }
      if (updateInput) input.value = value;
      out.replaceChildren(...lines);
    }
    setValue("0.1");
  };

  // ── 5. Numerical differentiation: truncation and round-off errors ─────────
  widgets["finite-differences"] = (root) => {
    const W = 640, H = 340, m = { l: 62, r: 20, t: 14, b: 44 };
    const svg = s("svg", { class: "w-svg", viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Error of finite difference approximations" });
    const f32 = h("input", { type: "checkbox" });
    const centered = h("input", { type: "checkbox" });
    const bound = h("input", { type: "checkbox", checked: true });
    const readout = h("div", { class: "w-readout" });
    root.append(
      h("div", { class: "w-controls" }, h("label", {}, f32, "single precision (Float32)"),
        h("label", {}, centered, "centered difference"), h("label", {}, bound, "error model")),
      svg, readout,
      h("div", { class: "w-note" }, "Drag on the figure to choose δ. The approximation of f′(0) = 1, with f = exp, is computed in your browser in the chosen format."));
    [f32, centered, bound].forEach((el) => el.addEventListener("change", draw));
    const X = scale([1e-20, 1], [m.l, W - m.r], true);
    const Y = scale([1e-17, 10], [H - m.b, m.t], true);
    let delta = 1e-8;

    function approx(d) {
      const r = f32.checked ? Math.fround : (x) => x;
      const dd = r(d);
      if (dd === 0) return NaN;
      const ex = (x) => r(Math.exp(x));
      if (centered.checked) return r(r(r(ex(dd) - ex(r(-dd))) / r(2 * dd)));
      return r(r(ex(dd) - 1) / dd);
    }
    function draw() {
      svg.replaceChildren();
      const eps = f32.checked ? 2 ** -23 : 2 ** -52;
      for (let k = -20; k <= 0; k += 2) {
        const x = X(10 ** k);
        svg.append(s("line", { class: "grid", x1: x, x2: x, y1: m.t, y2: H - m.b }),
          s("text", { x, y: H - m.b + 18, "text-anchor": "middle" }, "10", s("tspan", { dy: -5, "font-size": 9 }, k)));
      }
      for (let k = -16; k <= 0; k += 2) {
        const y = Y(10 ** k);
        svg.append(s("line", { class: "grid", x1: m.l, x2: W - m.r, y1: y, y2: y }),
          s("text", { x: m.l - 8, y: y + 4, "text-anchor": "end" }, "10", s("tspan", { dy: -5, "font-size": 9 }, k)));
      }
      svg.append(s("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: "none", class: "axis" }),
        s("text", { x: (m.l + W - m.r) / 2, y: H - 6, "text-anchor": "middle" }, "δ"),
        s("text", { x: 14, y: (m.t + H - m.b) / 2, "text-anchor": "middle", transform: `rotate(-90 14 ${(m.t + H - m.b) / 2})` }, "error |approximation − f′(0)|"));
      if (bound.checked) {
        // Truncation error δ/2 (or δ²/6), and round-off error ε/δ
        const model = (d) => (centered.checked ? d * d / 6 : d / 2) + eps / d;
        let path = "";
        for (let i = 0; i <= 300; i++) {
          const d = 10 ** (-20 + 20 * i / 300);
          const e = model(d);
          if (e > 10 || e < 1e-17) continue;
          path += (path ? "L" : "M") + X(d).toFixed(1) + "," + Y(e).toFixed(1);
        }
        svg.append(s("path", { d: path, fill: "none", stroke: "var(--w-orange)", "stroke-width": 2, "stroke-dasharray": "6 4" }));
      }
      const clip = (e) => Math.min(Math.max(e, 1e-17), 10);
      for (let i = 0; i <= 400; i++) {
        const d = 10 ** (-20 + 20 * i / 400);
        const a = approx(d);
        const err = Math.abs(a - 1);
        if (!isFinite(err)) continue;
        svg.append(s("circle", { cx: X(d), cy: Y(clip(err === 0 ? 1e-17 : err)), r: 1.8, fill: err === 0 ? "var(--w-green)" : "var(--w-blue)" }));
      }
      const px = X(delta), a = approx(delta), err = Math.abs(a - 1);
      svg.append(s("line", { x1: px, x2: px, y1: m.t, y2: H - m.b, stroke: "var(--w-red)", "stroke-width": 1.5 }));
      if (isFinite(err)) svg.append(s("circle", { cx: px, cy: Y(clip(err || 1e-17)), r: 5, fill: "var(--w-red)" }));
      const best = centered.checked ? Math.cbrt(3 * eps) : Math.sqrt(2 * eps);
      readout.replaceChildren(
        h("span", { class: "label" }, "δ:"), fmt(delta, 3), h("br"),
        h("span", { class: "label" }, "approximation:"), isFinite(a) ? String(a) : "— (δ rounds to 0)", h("br"),
        h("span", { class: "label" }, "error:"), isFinite(err) ? fmt(err, 3) : "—", h("br"),
        h("span", { class: "label" }, "error model:"), centered.checked ? "δ²/6 + ε/δ" : "δ/2 + ε/δ",
        `, minimal for δ ≈ ${fmt(best, 2)}  (ε = ${f32.checked ? "2^-23" : "2^-52"})`);
    }
    dragOn(svg, (pt) => { delta = X.invert(Math.min(Math.max(pt.x, m.l), W - m.r)); draw(); });
    draw();
  };

  // ── Page behavior: theme toggle and current section in the table of contents
  function setupTheme() {
    const button = document.querySelector(".theme-toggle");
    const rootEl = document.documentElement;
    try { const saved = localStorage.getItem("notes-theme"); if (saved) rootEl.dataset.theme = saved; } catch (e) { /* no storage */ }
    if (!button) return;
    button.innerHTML = '<svg viewBox="0 0 16 16" width="16" height="16" aria-hidden="true"><circle cx="8" cy="8" r="6.5" fill="none" stroke="currentColor" stroke-width="1.5"/><path d="M8 1.5a6.5 6.5 0 0 1 0 13z" fill="currentColor"/></svg>';
    button.addEventListener("click", () => {
      const dark = rootEl.dataset.theme ? rootEl.dataset.theme === "dark" : window.matchMedia("(prefers-color-scheme: dark)").matches;
      rootEl.dataset.theme = dark ? "light" : "dark";
      try { localStorage.setItem("notes-theme", rootEl.dataset.theme); } catch (e) { /* no storage */ }
    });
  }
  function setupScrollSpy() {
    const links = [...document.querySelectorAll(".minitoc a[href^='#']")];
    const targets = links.map((a) => document.getElementById(a.getAttribute("href").slice(1))).filter(Boolean);
    if (!targets.length) return;
    const update = () => {
      let current = 0;
      targets.forEach((t, i) => { if (t.getBoundingClientRect().top < 120) current = i; });
      links.forEach((a, i) => a.classList.toggle("active", i === current));
    };
    document.addEventListener("scroll", update, { passive: true });
    update();
  }

  setupTheme();
  document.addEventListener("DOMContentLoaded", () => {
    setupScrollSpy();
    for (const el of document.querySelectorAll("[data-widget]")) {
      const make = widgets[el.dataset.widget];
      if (!make) continue;
      try { make(el); } catch (err) { el.textContent = "This illustration could not be loaded."; console.error(err); }
    }
  });
})();
