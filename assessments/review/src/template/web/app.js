/* Synoptique de correction (version générique) — frontend vanilla JS.
   L'examen (parties, exercices, barème, échelle) vient de data.json.
   Routage par hash : #/ = récapitulatif, #/student/<index> = page élève. */

"use strict";

const state = {
  data: null,        // data.json (lecture seule)
  grades: null,      // grades.json (mutable)
  qcmAnswers: null,  // réponses QCM corrigées manuellement {sid: {q: ans}}
  correctionFormula: "",  // formule de correction de la note (string)
  comments: null,    // commentaires par question {sid: {leaf: texte}}
  tfAnswers: null,   // réponses vrai/faux saisies {sid: {leaf: {item: "T"|"F"|""}}}
  proposed: null,    // notes proposées, à vérifier {sid: {leaf: true}}
  saveTimer: null,
};

// Adaptateurs d'échelle (paramétrés ; affectés dans boot() une fois data lu)
let SCALE_MAX = 20;
let ROUNDING = 0.25;
const noteOf = (t) => t.scaled;     // note ramenée à l'échelle
const rawTotalOf = (t) => t.raw;    // total brut

// ─── Structure de l'examen ───────────────────────────────────────────

function allExercises() {
  return state.data.parts.flatMap(p => p.exercises);
}

function leafList() {
  const out = [];
  for (const ex of allExercises()) {
    if (ex.subs) out.push(...ex.subs.map(s => ({ ...s, parent: ex })));
    else out.push(ex);
  }
  return out;
}

function exerciseScore(ex, g) {
  if (!ex.subs) return g[ex.id];
  let sum = 0;
  for (const sub of ex.subs) {
    const v = g[sub.id];
    if (v === null || v === undefined) {
      if (sub.bonus) continue;   // bonus non noté : compte 0
      return null;
    }
    sum += v;
  }
  return sum;
}

function totals(g) {
  const { total_max, scale } = state.data;
  let sum = 0, missing = 0;
  for (const leaf of leafList()) {
    const v = g[leaf.id];
    if ((v === null || v === undefined) && leaf.bonus) continue;
    if (v === null || v === undefined) missing++;
    else sum += v;
  }
  const raw = Math.round(sum * 100) / 100;
  const scaled = Math.round((raw / total_max * scale.max) / scale.rounding)
                 * scale.rounding;
  return { raw, scaled, complete: missing === 0 };
}

function fmt(v) {
  if (v === null || v === undefined) return "—";
  return String(Math.round(v * 100) / 100);
}

function fmtFixed(v, digits = 2) {
  return v === null || v === undefined ? "—" : v.toFixed(digits);
}

// ─── Statistiques & formule de correction ─────────────────────────────

function meanStd(values) {
  // Moyenne et écart-type d'ÉCHANTILLON (÷(n-1)).
  const n = values.length;
  if (n === 0) return { n: 0, mean: null, std: null };
  const mean = values.reduce((a, b) => a + b, 0) / n;
  if (n < 2) return { n, mean, std: null };  // écart-type non défini
  const varr = values.reduce((a, b) => a + (b - mean) ** 2, 0) / (n - 1);
  return { n, mean, std: Math.sqrt(varr) };
}

function compileCorrection(formula) {
  // Compile la formule de correction. Vide → identité. Variables : x, m, s, n.
  // new Function avec préambule destructurant Math (sûr en mode strict).
  const src = (formula || "").trim();
  if (!src) return { fn: (x) => x, error: null };
  try {
    const fn = new Function("x", "m", "s", "n",
      "const {sqrt,cbrt,min,max,abs,pow,exp,log,log2,log10,round,floor,"
      + "ceil,sign,trunc,hypot}=Math; const PI=Math.PI,E=Math.E;"
      + "return (" + src + ");");
    return { fn, error: null };
  } catch (e) {
    return { fn: null, error: e.message };
  }
}

function applyCorrection(fn, x, m, s, n) {
  // m,s peuvent être null (n<2 ou aucun complet) → NaN pour que toute formule
  // les utilisant donne NaN → "—". Résultat borné [0, SCALE_MAX] puis arrondi.
  if (fn === null) return null;
  let r;
  try {
    r = fn(x, m === null ? NaN : m, s === null ? NaN : s, n);
  } catch (_) { return null; }
  if (typeof r !== "number" || !Number.isFinite(r)) return null;
  r = Math.min(SCALE_MAX, Math.max(0, r));
  return Math.round(r / ROUNDING) * ROUNDING;
}

function classNoteStats() {
  // Moyenne/écart-type des notes /SCALE_MAX sur les élèves entièrement notés.
  const notes = state.data.students
    .map(s => totals(state.grades[s.id]))
    .filter(t => t.complete)
    .map(t => noteOf(t));
  return meanStd(notes);
}

function buildColumns(exs, corr) {
  // Descripteurs ordonnés (ordre du thead). value(g, t) → nombre ou null.
  // corr = { fn, m, s, n } pour la colonne corrigée.
  const cols = [];
  for (const ex of exs) {
    if (ex.subs) {
      cols.push({ id: ex.id, completeOnly: false,
        value: (g) => exerciseScore(ex, g) });
    } else {
      cols.push({ id: ex.id, completeOnly: false,
        value: (g) => { const v = g[ex.id];
          return (v === null || v === undefined) ? null : v; } });
    }
  }
  cols.push({ id: "__total", completeOnly: true,
    value: (g, t) => t.complete ? rawTotalOf(t) : null });
  cols.push({ id: "__note", completeOnly: true,
    value: (g, t) => t.complete ? noteOf(t) : null });
  cols.push({ id: "__corr", completeOnly: true,
    value: (g, t) => t.complete
      ? applyCorrection(corr.fn, noteOf(t), corr.m, corr.s, corr.n) : null });
  return cols;
}

function el(tag, attrs = {}, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === "class") node.className = v;
    else if (k.startsWith("on")) node.addEventListener(k.slice(2), v);
    else node.setAttribute(k, v);
  }
  for (const c of children) {
    if (c === null || c === undefined) continue;
    node.append(c.nodeType ? c : document.createTextNode(c));
  }
  return node;
}

// ─── Sauvegarde automatique ───────────────────────────────────────────

function setStatus(text, cls = "") {
  const s = document.getElementById("save-status");
  if (s) { s.textContent = text; s.className = cls; }
}

function scheduleSave() {
  clearTimeout(state.saveTimer);
  setStatus("modifié…");
  state.saveTimer = setTimeout(saveGrades, 400);
}

async function saveGrades() {
  try {
    const resp = await fetch("/api/grades", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ grades: state.grades,
                             qcm_answers: state.qcmAnswers,
                             correction_formula: state.correctionFormula,
                             comments: state.comments,
                             tf_answers: state.tfAnswers,
                             proposed: state.proposed }),
    });
    const out = await resp.json();
    if (!resp.ok || !out.ok) throw new Error(out.error || resp.statusText);
    setStatus("✓ enregistré " + out.updated.slice(11, 19), "ok");
  } catch (e) {
    setStatus("✗ erreur : " + e.message, "err");
  }
}

// ─── Notes proposées (à vérifier) ─────────────────────────────────────

function isProposed(sid, leafId) {
  return Boolean(state.proposed[sid] && state.proposed[sid][leafId]);
}

function clearProposed(sid, leafId) {
  if (!isProposed(sid, leafId)) return;
  delete state.proposed[sid][leafId];
  document.querySelectorAll(
    `[data-proposed="${sid}/${leafId}"]`).forEach(e => e.remove());
  document.querySelectorAll(
    `input.grade[data-student="${sid}"][data-leaf="${leafId}"]`)
    .forEach(e => e.classList.remove("proposed"));
  scheduleSave();
}

function proposedCount() {
  return Object.values(state.proposed)
    .reduce((n, per) => n + Object.keys(per).length, 0);
}

// ─── Saisie de note ───────────────────────────────────────────────────

function gradeInput(student, leaf, { onchange = null } = {}) {
  const g = state.grades[student.id];
  const isQcm = leaf.id === state.data.qcm_id;
  const input = el("input", {
    class: "grade",
    type: "number",
    step: isQcm ? "0.01" : "0.25",
    max: String(leaf.max),
    ...(isQcm ? {} : { min: "0" }),
    "data-student": student.id,
    "data-leaf": leaf.id,
  });
  if (g[leaf.id] !== null && g[leaf.id] !== undefined) input.value = g[leaf.id];
  else input.classList.add("empty");
  input.classList.toggle("proposed", isProposed(student.id, leaf.id));
  input.addEventListener("input", () => {
    clearProposed(student.id, leaf.id);   // modifiée par le correcteur
    const raw = input.value.trim();
    if (raw === "") {
      g[leaf.id] = null;
      input.classList.add("empty");
      input.classList.remove("invalid");
    } else {
      const v = Number(raw);
      const bad = Number.isNaN(v) || v > leaf.max || (!isQcm && v < 0);
      input.classList.toggle("invalid", bad);
      input.classList.remove("empty");
      if (bad) return;
      g[leaf.id] = v;
    }
    scheduleSave();
    if (onchange) onchange();
  });
  return input;
}

// ─── Export CSV ───────────────────────────────────────────────────────

function exportCsv() {
  const sep = ";";
  const { total_max, scale } = state.data;
  const leaves = leafList();
  const rollups = allExercises().filter(ex => ex.subs);
  const head = ["id", "nom", "prenom", "email",
                ...leaves.map(l => l.id),
                ...rollups.map(ex => ex.id + "_total"),
                `total_${total_max}`, `note_${scale.max}`, "note_corrigee"];
  const cs = classNoteStats();
  const corr = compileCorrection(state.correctionFormula);
  const lines = [head.join(sep)];
  for (const stu of state.data.students) {
    const g = state.grades[stu.id];
    const { raw, scaled, complete } = totals(g);
    const cv = complete
      ? applyCorrection(corr.fn, scaled, cs.mean, cs.std, cs.n) : null;
    const row = [stu.id, stu.last_name, stu.first_name, stu.email,
                 ...leaves.map(l => g[l.id] ?? ""),
                 ...rollups.map(ex => exerciseScore(ex, g) ?? ""),
                 complete ? raw : "", complete ? scaled.toFixed(2) : "",
                 cv === null ? "" : cv.toFixed(2)];
    lines.push(row.join(sep));
  }
  const blob = new Blob(["﻿" + lines.join("\r\n")],
                        { type: "text/csv;charset=utf-8" });
  const a = el("a", { href: URL.createObjectURL(blob),
                      download: `notes_${state.data.session}.csv` });
  a.click();
  URL.revokeObjectURL(a.href);
}

// ─── Export des PDF annotés ───────────────────────────────────────────

async function exportPdf() {
  clearTimeout(state.saveTimer);
  await saveGrades();               // exporte l'état courant
  setStatus("export des PDF…");
  try {
    const resp = await fetch("/api/export-pdf", { method: "POST" });
    const out = await resp.json();
    if (!resp.ok || !out.ok) throw new Error(out.error || resp.statusText);
    setStatus(`✓ ${out.files.length} PDF → ${out.folder}`, "ok");
  } catch (e) {
    setStatus("✗ export : " + e.message, "err");
  }
}

// ─── Vue récapitulative ───────────────────────────────────────────────

function renderSummary(app) {
  const exs = allExercises();
  const { total_max, scale } = state.data;
  const nCols = exs.length + 3;  // exercices + Total + Note + Corrigée
  let compiled = compileCorrection(state.correctionFormula);  // muté par la box

  const thead = el("tr", {},
    el("th", {}, "#"), el("th", {}, "Élève"),
    ...exs.map(ex => {
      const label = ex.is_qcm ? "QCM" : ex.id;
      return el("th", { title: ex.label }, label, el("br"),
                el("small", {}, `/${ex.max}`));
    }),
    el("th", {}, "Total", el("br"), el("small", {}, `/${total_max}`)),
    el("th", {}, "Note", el("br"), el("small", {}, `/${scale.max}`)),
    el("th", {}, "Note", el("br"), el("small", {}, "corrigée")));

  const tbody = el("tbody");
  const totalCells = new Map();

  // Pied : moyenne / écart-type par colonne (mises à jour en place)
  const statCells = new Map(); // colId → {mean: <td>, std: <td>}
  const colsTemplate = buildColumns(exs, { fn: (x) => x, m: null, s: null, n: 0 });
  const meanRow = el("tr", {}, el("td", { colspan: "2", class: "stat-label" }, "Moyenne"));
  const stdRow = el("tr", {}, el("td", { colspan: "2", class: "stat-label" }, "Écart-type"));
  for (const c of colsTemplate) {
    const mtd = el("td", { class: "stat" });
    const std = el("td", { class: "stat" });
    meanRow.append(mtd);
    stdRow.append(std);
    statCells.set(c.id, { mean: mtd, std });
  }
  const infoCell = el("td", { colspan: String(nCols + 2), class: "stat-info" });
  const infoRow = el("tr", {}, infoCell);

  const refreshFooter = () => {
    const cs = classNoteStats();
    const corr = { fn: compiled.fn, m: cs.mean, s: cs.std, n: cs.n };
    const cols = buildColumns(exs, corr);
    const rows = state.data.students.map(s => {
      const g = state.grades[s.id];
      return { g, t: totals(g) };
    });
    for (const c of cols) {
      const vals = [];
      for (const { g, t } of rows) {
        if (c.completeOnly && !t.complete) continue;
        const v = c.value(g, t);
        if (v !== null && v !== undefined && Number.isFinite(v)) vals.push(v);
      }
      const { mean, std } = meanStd(vals);
      const sc = statCells.get(c.id);
      sc.mean.textContent = mean === null ? "—" : mean.toFixed(2);
      sc.std.textContent = std === null ? "—" : std.toFixed(2);
    }
    const done = rows.filter(r => r.t.complete).map(r => noteOf(r.t));
    if (!done.length) {
      infoCell.textContent = "Aucun élève entièrement noté pour l'instant.";
    } else {
      infoCell.textContent =
        `${done.length}/${state.data.students.length} élèves notés — ` +
        `min ${Math.min(...done).toFixed(2)}, ` +
        `max ${Math.max(...done).toFixed(2)} (/${SCALE_MAX})`;
    }
  };

  const refreshRow = (stu) => {
    const cells = totalCells.get(stu.index);
    const g = state.grades[stu.id];
    const t = totals(g);
    const { raw, scaled, complete } = t;
    cells.raw.textContent = fmtFixed(raw);
    cells.scaled.textContent = complete ? scaled.toFixed(2) : fmtFixed(scaled);
    cells.raw.classList.toggle("partial", !complete);
    cells.scaled.classList.toggle("partial", !complete);
    const cs = classNoteStats();
    const cv = complete
      ? applyCorrection(compiled.fn, noteOf(t), cs.mean, cs.std, cs.n) : null;
    cells.corr.textContent = cv === null ? "—" : cv.toFixed(2);
    cells.corr.classList.toggle("partial", !complete);
    for (const [exId, td] of cells.rollups) {
      const ex = exs.find(e => e.id === exId);
      const v = exerciseScore(ex, g);
      td.firstChild.textContent = v === null ? "—" : fmt(v);
      td.classList.toggle("proposed",
        ex.subs.some(sub => isProposed(stu.id, sub.id)));
    }
    refreshFooter();
  };

  for (const stu of state.data.students) {
    const cells = { rollups: new Map() };
    const tr = el("tr", {},
      el("td", {}, String(stu.index + 1)),
      el("td", { class: "name" },
        el("a", { href: `#/student/${stu.index}` },
          `${stu.last_name} ${stu.first_name}`)));
    for (const ex of exs) {
      if (ex.subs) {
        const a = el("a", { href: `#/student/${stu.index}`,
                            title: "noter les sous-questions sur la page de l'élève" }, "—");
        const td = el("td", { class: "rollup" }, a);
        cells.rollups.set(ex.id, td);
        tr.append(td);
      } else {
        tr.append(el("td", {}, gradeInput(stu, ex,
                                          { onchange: () => refreshRow(stu) })));
      }
    }
    cells.raw = el("td", { class: "total" });
    cells.scaled = el("td", { class: "total" });
    cells.corr = el("td", { class: "total corr" });
    tr.append(cells.raw, cells.scaled, cells.corr);
    totalCells.set(stu.index, cells);
    tbody.append(tr);
  }

  // Barre de saisie de la formule de correction
  const formulaInput = el("input", {
    type: "text", id: "corr-formula", class: "formula",
    placeholder: "ex. : min(20, x+2)  •  x+(12-m)  •  20*sqrt(x/20)",
    value: state.correctionFormula,
  });
  const formulaErr = el("span", { class: "formula-err" });
  let formulaTimer = null;
  formulaInput.addEventListener("input", () => {
    state.correctionFormula = formulaInput.value;
    compiled = compileCorrection(state.correctionFormula);
    formulaErr.textContent = compiled.error ? ("⚠ " + compiled.error) : "";
    formulaInput.classList.toggle("invalid", !!compiled.error);
    const cs = classNoteStats();
    for (const stu of state.data.students) {
      const cells = totalCells.get(stu.index);
      const t = totals(state.grades[stu.id]);
      const cv = t.complete
        ? applyCorrection(compiled.fn, noteOf(t), cs.mean, cs.std, cs.n) : null;
      cells.corr.textContent = cv === null ? "—" : cv.toFixed(2);
      cells.corr.classList.toggle("partial", !t.complete);
    }
    refreshFooter();
    clearTimeout(formulaTimer);
    formulaTimer = setTimeout(scheduleSave, 400);
  });
  const formulaBar = el("div", { class: "formula-bar" },
    el("label", { for: "corr-formula" }, `Note corrigée = f(x) :`),
    formulaInput,
    el("span", { class: "formula-help",
      title: `x = note /${SCALE_MAX}, m = moyenne classe, `
        + "s = écart-type, n = effectif" }, "?"),
    formulaErr);

  app.append(
    el("div", { class: "topbar" },
      el("h1", {}, `Correction — ${state.data.title}`),
      el("span", { class: "spacer" }),
      proposedCount()
        ? el("span", { class: "proposed-badge" },
            `${proposedCount()} notes proposées à vérifier`)
        : null,
      el("span", { id: "save-status" }),
      el("button", { onclick: exportCsv }, "Exporter CSV"),
      el("button", { onclick: exportPdf,
                     title: "Copies avec notes et commentaires en annotations PDF" },
         "Exporter les PDF annotés")),
    formulaBar,
    el("table", { class: "summary" },
      el("thead", {}, thead), tbody,
      el("tfoot", {}, meanRow, stdRow, infoRow)));

  for (const stu of state.data.students) refreshRow(stu);
}

// ─── Vue élève ────────────────────────────────────────────────────────

function lightbox(src) {
  const box = document.getElementById("lightbox");
  box.querySelector("img").src = src;
  box.classList.remove("hidden");
}

function quickGrades(leaf, input) {
  // Petits boutons discrets : 0, 1, 2, …, Max-1, Max. Un clic remplit la
  // boîte de note (et déclenche la sauvegarde via son événement « input »).
  const wrap = el("div", { class: "quickgrades" });
  const vals = [];
  const step = leaf.max <= 5 ? 0.5 : 1;   // demi-points pour les petites questions
  for (let v = 0; v <= leaf.max + 1e-9; v += step) vals.push(v);
  if (Math.abs(vals[vals.length - 1] - leaf.max) > 1e-9) vals.push(leaf.max);
  const btns = [];
  const setActive = () => {
    const cur = input.value.trim() === "" ? null : Number(input.value);
    for (const b of btns)
      b.classList.toggle("active",
        cur !== null && Math.abs(Number(b.dataset.v) - cur) < 1e-9);
  };
  for (const v of vals) {
    const label = String(Math.round(v * 100) / 100);
    const isMax = Math.abs(v - leaf.max) < 1e-9;
    const b = el("button", {
      class: "qg" + (v === 0 || isMax ? " edge" : ""), type: "button",
      "data-v": String(v),
      title: v === 0 ? "Note 0" : (isMax ? "Note maximale" : `Note ${label}`),
      onclick: () => {
        input.value = label;
        input.dispatchEvent(new Event("input", { bubbles: true }));
        setActive();
      },
    }, label);
    btns.push(b);
    wrap.append(b);
  }
  input.addEventListener("input", setActive);
  setActive();
  return wrap;
}

function comparePanel(stu, leaf) {
  const sImg = el("img", { src: "/" + stu.crops[leaf.id], loading: "lazy",
                           onclick: () => lightbox("/" + stu.crops[leaf.id]) });
  const cSrc = "/" + state.data.corrige.crops[leaf.id];
  const cImg = el("img", { src: cSrc, loading: "lazy",
                           onclick: () => lightbox(cSrc) });
  const pageLinks = (paths) => el("span", {},
    ...paths.map((p, i) =>
      el("a", { href: "/" + p, target: "_blank" }, `p.${i + 1}`)));
  return el("div", { class: "panel", id: `ex-${leaf.id}` },
    el("div", { class: "head" },
      el("span", { class: "title" }, leaf.label),
      isProposed(stu.id, leaf.id)
        ? el("span", { class: "proposed-badge", "data-proposed": `${stu.id}/${leaf.id}` },
            "Note proposée — à vérifier ",
            el("button", { type: "button", class: "qg",
                           title: "Garder la note et le commentaire proposés",
                           onclick: () => clearProposed(stu.id, leaf.id) }, "✓ Accepter"))
        : null,
      el("span", { class: "spacer" }),
      el("span", { class: "max" }, `[${leaf.max} pts]`)),
    leaf.bareme ? el("div", { class: "bareme" }, "Barème — " + leaf.bareme) : null,
    el("div", { class: "compare" },
      el("figure", {},
        el("figcaption", {}, "Copie de l'élève"),
        sImg,
        el("div", { class: "fallback-links" },
          el("span", {}, "Pages complètes élève : "),
          pageLinks(stu.pages))),
      el("figure", {},
        el("figcaption", {}, "Corrigé"),
        cImg,
        el("div", { class: "fallback-links" },
          el("span", {}, "Corrigé complet : "),
          pageLinks(state.data.corrige.pages)))),
    (() => {
      const input = gradeInput(stu, leaf);
      return el("div", {},
        leaf.truefalse ? trueFalsePanel(stu, leaf, input) : null,
        el("div", { class: "gradebox" },
          "Note : ", input, ` / ${leaf.max}`, quickGrades(leaf, input)),
        commentBox(stu, leaf));
    })());
}

// ─── Commentaire par question (repris dans les PDF exportés) ─────────

function commentBox(stu, leaf) {
  const per = state.comments[stu.id] || {};
  const ta = el("textarea", {
    class: "comment", rows: "2",
    placeholder: "Commentaire pour l'élève (ajouté au PDF exporté)",
  });
  ta.value = per[leaf.id] || "";
  ta.addEventListener("input", () => {
    if (!state.comments[stu.id]) state.comments[stu.id] = {};
    if (ta.value.trim() === "") delete state.comments[stu.id][leaf.id];
    else state.comments[stu.id][leaf.id] = ta.value;
    scheduleSave();
  });
  return ta;
}

// ─── Vrai/faux saisi à la main (pré-rempli, modifiable) ──────────────
// leaf.truefalse = {items: [...], solutions: ["T"|"F", ...], points}
// Modifier une réponse recalcule la note (points par bonne réponse) ;
// la note reste modifiable à la main ensuite.

function trueFalsePanel(stu, leaf, input) {
  const tf = leaf.truefalse;
  const pts = tf.points ?? 1;
  if (!state.tfAnswers[stu.id]) state.tfAnswers[stu.id] = {};
  const answers = () => state.tfAnswers[stu.id][leaf.id] || {};
  const summary = el("span", { class: "tf-summary" });
  const cells = [];

  const refresh = () => {
    const a = answers();
    let ok = 0;
    tf.items.forEach((item, i) => {
      const good = a[item] === tf.solutions[i];
      if (good) ok++;
      cells[i].classList.toggle("tf-ok", good);
      cells[i].classList.toggle("tf-bad", !good);
    });
    summary.textContent = `${ok} / ${tf.items.length} correctes → ${ok * pts} pts`;
    return ok;
  };

  const heads = [], answerRow = [], solRow = [];
  tf.items.forEach((item, i) => {
    heads.push(el("th", {}, item));
    const sel = el("select", { class: "tf-answer" });
    for (const [v, txt] of [["", "–"], ["T", "V"], ["F", "F"]]) {
      const o = el("option", { value: v }, txt);
      if ((answers()[item] || "") === v) o.selected = true;
      sel.append(o);
    }
    sel.addEventListener("change", () => {
      const a = { ...answers() };
      if (sel.value === "") delete a[item]; else a[item] = sel.value;
      state.tfAnswers[stu.id][leaf.id] = a;
      const ok = refresh();
      input.value = String(ok * pts);
      input.dispatchEvent(new Event("input", { bubbles: true }));
    });
    const td = el("td", {}, sel);
    cells.push(td);
    answerRow.push(td);
    solRow.push(el("td", { class: "tf-sol" }, tf.solutions[i] === "T" ? "V" : "F"));
  });

  const panel = el("div", { class: "tf-panel" },
    el("div", { class: "tf-title" }, "Vrai/faux — réponses lues sur la copie ",
      el("small", {}, "(modifier une réponse recalcule la note)")),
    el("table", { class: "tf" },
      el("thead", {}, el("tr", {}, el("th", {}, ""), ...heads)),
      el("tbody", {},
        el("tr", {}, el("th", {}, "Élève"), ...answerRow),
        el("tr", {}, el("th", {}, "Corrigé"), ...solRow))),
    summary);
  refresh();
  return panel;
}

function qcmAnswerDropdown(student, qnum, ex, qdata, { onchange = null, rowElement = null } = {}) {
  const qcm = student.qcm;
  const types = state.data.qcm_config?.types || [];
  const sols = state.data.qcm_config?.solutions || [];
  const qtype = types[qnum - 1];

  // Assure que raw_answers existe
  if (!qcm.raw_answers) qcm.raw_answers = {};

  // Détermine les options possibles :
  //   ""      → "?"      : à trancher par le correcteur (indécidable)
  //   "NONE"  → "aucune" : aucune case cochée, vérifié (0 pt)
  //   labels  → V/F ou a, b, c… (minuscules)
  //   "MULTI" → plusieurs cases cochées (0 pt)
  const choices = qtype === "vf"
    ? ["V", "F"]
    : Array.from({length: qtype}, (_, i) => String.fromCharCode(97 + i));
  const opts = ["", "NONE", ...choices, "MULTI"];
  const LABELS = { "": "?", "NONE": "aucune", "MULTI": "MULTI" };

  const select = el("select", {
    class: "qcm-answer",
    "data-student": student.id,
    "data-qnum": String(qnum),
  });

  let current = qcm.raw_answers[String(qnum)] || "";
  // "" décidable = grille vraiment vide → « aucune » (0 pt) ;
  // "" indécidable = ambigu → « ? » à trancher
  if (current === "" && qdata.decidable) current = "NONE";

  for (const opt of opts) {
    const optEl = document.createElement("option");
    optEl.value = opt;
    optEl.textContent = LABELS[opt] ?? opt;
    if (opt === current) optEl.selected = true;
    select.append(optEl);
  }

  select.addEventListener("change", () => {
    const newAns = select.value;
    qcm.raw_answers[String(qnum)] = newAns;
    const dOld = qcm.detail[qnum - 1];
    if (!state.qcmAnswers[student.id]) state.qcmAnswers[student.id] = {};
    if (newAns === "") {
      // Retour à « ? » : la question redevient à trancher
      delete state.qcmAnswers[student.id][String(qnum)];
      if (dOld) dOld.decidable = false;
    } else {
      // Mémorise la correction manuelle (persistée dans grades.json)
      state.qcmAnswers[student.id][String(qnum)] = newAns;
      if (dOld) dOld.decidable = true;
    }
    // Recalcule la note QCM
    const graded = gradeQcm(qcm);
    qcm.weighted = graded.weighted;
    qcm.raw = graded.raw;
    qcm.detail = graded.detail;
    // Mets à jour la note QCM dans grades.json
    state.grades[student.id][ex.id] = graded.weighted;

    // Mets à jour la ligne du tableau en temps réel
    if (rowElement) {
      const detail = qcm.detail[qnum - 1];
      // Mets à jour la cellule de la bonne réponse (4e colonne)
      const cells = rowElement.querySelectorAll('td');
      if (cells[3]) cells[3].textContent = detail.expected;

      // Mets à jour la cellule de status (5e colonne)
      if (cells[4]) {
        cells[4].textContent = detail.status;
        cells[4].className = detail.status === "✓" ? "s-ok" : (detail.status === "✗" ? "s-bad" : "");
      }

      // Mets à jour la cellule des points (6e colonne)
      if (cells[5]) cells[5].textContent = detail.points.toFixed(2);

      // Badge ⚠ : présent uniquement si la question reste à trancher
      const badge = select.nextElementSibling;
      if (newAns === "") {
        if (!badge || !badge.classList.contains("undecidable")) {
          select.after(el("span", { class: "undecidable",
            title: "Réponse indécidable — vérifier visuellement" }, " ⚠"));
        }
      } else if (badge && badge.classList.contains("undecidable")) {
        badge.remove();
      }
    }

    // Recalcule et sauvegarde
    scheduleSave();
    // Demande au caller de rafraîchir l'affichage
    if (onchange) onchange();
  });

  return select;
}

function gradeQcm(qcmData) {
  const types = state.data.qcm_config?.types || [];
  const sols = state.data.qcm_config?.solutions || [];
  const answers = qcmData.raw_answers || {};
  const N = types.length;

  let total = 0.0, raw = 0, detail = [];
  for (let q = 1; q <= N; q++) {
    // JSON convert integer keys to strings, so we need to check both
    const ans = answers[q] || answers[String(q)] || "";
    const expected = sols[q - 1];
    const qtype = types[q - 1];
    const nChoices = qtype === "vf" ? 2 : qtype;

    let pt = 0.0, status = "—";
    if (ans === expected && ans !== "" && ans !== "NONE" && ans !== "MULTI") {
      pt = 1.0; status = "✓"; raw++;
    } else if (ans === "" || ans === "NONE" || ans === "MULTI") {
      pt = 0.0; status = ans === "MULTI" ? "M" : "—";
    } else {
      pt = -1.0 / (nChoices - 1); status = "✗";
    }

    total += pt;
    detail.push({
      q, expected,
      type: qtype === "vf" ? "VF" : String(qtype),
      n: nChoices,
      given: ans,
      points: Math.round(pt * 100) / 100,
      status,
      decidable: qcmData.detail?.[q - 1]?.decidable || false,
    });
  }

  return { weighted: Math.round(total * 100) / 100, raw, detail };
}

// Réapplique les réponses QCM corrigées manuellement (depuis grades.json)
function applyQcmOverrides() {
  for (const stu of state.data.students) {
    if (!stu.qcm) continue;
    const ov = state.qcmAnswers[stu.id];
    if (!ov || !Object.keys(ov).length) continue;
    if (!stu.qcm.raw_answers) stu.qcm.raw_answers = {};
    for (const [q, ans] of Object.entries(ov)) {
      stu.qcm.raw_answers[q] = ans;
      const d = stu.qcm.detail[Number(q) - 1];
      if (d) d.decidable = true;  // tranché par le correcteur
    }
    const graded = gradeQcm(stu.qcm);
    stu.qcm.weighted = graded.weighted;
    stu.qcm.raw = graded.raw;
    stu.qcm.detail = graded.detail;
  }
}

function qcmSection(stu, ex) {
  const nq = stu.qcm.detail.length;
  const half = Math.ceil(nq / 2);
  let noteDisplay = null;  // référence à l'élément affichant la note

  const updateNoteDisplay = () => {
    if (noteDisplay) {
      noteDisplay.replaceChildren(
        "Note QCM : ",
        el("strong", {}, `${stu.qcm.weighted.toFixed(2)}`),
        ` / ${nq} pondéré `,
        el("small", {}, `(${stu.qcm.raw}/${nq} brut)`));
    }
  };

  const makeTable = rows => {
    const tbody = el("tbody", {});
    for (const d of rows) {
      const tr = el("tr", {});
      const select = qcmAnswerDropdown(stu, d.q, ex, d,
        { onchange: updateNoteDisplay, rowElement: tr });
      const selectCell = el("td", {});
      selectCell.append(select);
      if (!d.decidable) {
        selectCell.append(el("span", { class: "undecidable", title: "Réponse indécidable — vérifier visuellement" }, " ⚠"));
      }
      tr.append(
        el("td", {}, String(d.q)),
        el("td", {}, d.type === "VF" ? "V/F" : `${d.n} choix`),
        selectCell,
        el("td", {}, d.expected),
        el("td", { class: d.status === "✓" ? "s-ok" : (d.status === "✗" ? "s-bad" : "") }, d.status),
        el("td", {}, d.points.toFixed(2)));
      tbody.append(tr);
    }
    return el("table", { class: "qcm" },
      el("thead", {}, el("tr", {},
        ...["Q", "Type", "Réponse de l'élève", "Bonne réponse", "", "Points"].map(h => el("th", {}, h)))),
      tbody);
  };

  const panelContent = [
    el("div", { class: "head" },
      el("span", { class: "title" }, ex.label),
      el("span", { class: "spacer" }),
      el("span", { class: "max" }, `[${ex.max} pts]`)),
    ex.bareme ? el("div", { class: "bareme" }, "Barème — " + ex.bareme) : null,
  ];

  noteDisplay = el("p", { id: `qcm-note-${stu.id}` });
  updateNoteDisplay();

  // Layout : image à gauche, tableaux + note à droite
  const tablesContainer = el("div", { class: "qcm-tables" },
    el("div", { class: "qcm-grid" },
      makeTable(stu.qcm.detail.slice(0, half)),
      makeTable(stu.qcm.detail.slice(half))));

  const contentContainer = el("div", { class: "qcm-content" });
  contentContainer.append(noteDisplay, tablesContainer);

  if (stu.qcm_image) {
    panelContent.push(
      el("div", { class: "qcm-layout" },
        el("div", { class: "qcm-image-container" },
          el("figure", {},
            el("figcaption", {}, "Image du QCM (page 1)"),
            el("img", { src: "/" + stu.qcm_image, loading: "lazy",
                        class: "qcm-image",
                        onclick: () => lightbox("/" + stu.qcm_image) }),
            el("div", { class: "fallback-links" },
              el("span", {}, "Pages complètes : "),
              el("a", { href: "/" + stu.pages[0], target: "_blank" }, "élève"),
              el("a", { href: "/" + state.data.corrige.pages[0], target: "_blank" }, "corrigé")))),
        contentContainer));
  } else {
    panelContent.push(contentContainer);
  }

  panelContent.push(
    el("div", { class: "gradebox" },
      "Note saisie : ", gradeInput(stu, ex), ` / ${ex.max}`));

  const panel = el("div", { class: "panel", id: `ex-${ex.id}` });
  for (const content of panelContent) {
    if (content !== null) panel.append(content);
  }
  return panel;
}

function renderStudent(app, index) {
  const stu = state.data.students[index];
  if (!stu) { location.hash = "#/"; return; }
  const n = state.data.students.length;

  app.append(el("div", { class: "topbar student-nav" },
    el("a", { class: "btn secondary", href: "#/" }, "← Tableau"),
    index > 0 ? el("a", { class: "btn secondary",
                          href: `#/student/${index - 1}` }, "◀") : null,
    el("span", { class: "who" }, `${stu.last_name} ${stu.first_name}`),
    el("span", { class: "meta" }, `${index + 1} / ${n} — ${stu.email}`),
    index < n - 1 ? el("a", { class: "btn secondary",
                              href: `#/student/${index + 1}` }, "▶") : null,
    el("span", { class: "spacer" }),
    el("span", { id: "save-status" })));

  // Barre de documents : copie complète de l'élève + énoncé / corrigé détaillé
  const docs = state.data.docs || {};
  const docBar = el("div", { class: "doc-bar" });
  if (stu.pdf) docBar.append(el("a", { class: "btn doc", href: "/" + stu.pdf,
    target: "_blank" }, "📄 PDF de la copie"));
  if (docs.exam) docBar.append(el("a", { class: "btn doc secondary",
    href: "/" + docs.exam, target: "_blank" }, "📘 Énoncé"));
  if (docs.detailed) docBar.append(el("a", { class: "btn doc secondary",
    href: "/" + docs.detailed, target: "_blank" }, "📗 Corrigé détaillé"));
  if (docBar.childNodes.length) app.append(docBar);

  for (const part of state.data.parts) {
    app.append(el("h2", {}, part.title));
    for (const ex of part.exercises) {
      if (ex.is_qcm && stu.qcm) {
        app.append(qcmSection(stu, ex));
      } else if (ex.subs) {
        for (const sub of ex.subs) app.append(comparePanel(stu, sub));
      } else {
        app.append(comparePanel(stu, ex));
      }
    }
  }
}

// ─── Routage ──────────────────────────────────────────────────────────

function render() {
  const app = document.getElementById("app");
  app.replaceChildren();
  const m = location.hash.match(/^#\/student\/(\d+)$/);
  if (m) renderStudent(app, Number(m[1]));
  else renderSummary(app);
  window.scrollTo(0, 0);
}

async function boot() {
  const [data, gradesDoc] = await Promise.all([
    fetch("/api/data").then(r => r.json()),
    fetch("/api/grades").then(r => r.json()),
  ]);
  state.data = data;
  state.grades = gradesDoc.grades;
  state.qcmAnswers = gradesDoc.qcm_answers || {};
  state.correctionFormula = typeof gradesDoc.correction_formula === "string"
    ? gradesDoc.correction_formula : "";
  state.comments = gradesDoc.comments || {};
  state.tfAnswers = gradesDoc.tf_answers || {};
  state.proposed = gradesDoc.proposed || {};
  SCALE_MAX = data.scale.max;
  ROUNDING = data.scale.rounding;
  applyQcmOverrides();
  document.title = `Correction — ${data.session}`;
  document.getElementById("lightbox").addEventListener("click", e =>
    e.currentTarget.classList.add("hidden"));
  window.addEventListener("hashchange", render);
  render();
}

boot().catch(e => {
  document.getElementById("app").innerHTML =
    `<p style="color:#b00020">Erreur de chargement : ${e.message}</p>`;
});
