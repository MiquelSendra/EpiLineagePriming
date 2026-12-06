// EpiLineagePriming data browser. Static page; all data are read from the Hugging Face dataset.
const params = new URLSearchParams(location.search);
const HF = "https://huggingface.co/datasets/MiquelSendra/EpiLineagePriming/resolve/main/";
const DATA = params.get("data") || HF + "browser_data/";
const BIGWIG = params.get("bigwig") || HF + "bigwig/";

const CLUSTER_COLORS = { C0: "#8c6e63", C1: "#347eb4", C2: "#dcbc8c", C3: "#5daa3c", C4: "#ec82b4" };
const PALETTE = ["#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f", "#edc948", "#b07aa1",
                 "#ff9da7", "#9c755f", "#bab0ac"];
const ET = "#1ba6a6", CM = "#f4876b";

const state = { cells: null, peaks: null, offsets: null, knn: null, motifs: null, igv: null,
                epiHighlight: new Set(), embryoHighlight: new Set(), currentPeak: null };

// ---------- utilities ----------
const $ = (s) => document.querySelector(s);
function status(msg, ms = 2500) {
  const el = $("#status"); el.textContent = msg; el.classList.add("show");
  clearTimeout(status.t); if (ms) status.t = setTimeout(() => el.classList.remove("show"), ms);
}
async function getJSON(url) { const r = await fetch(url); if (!r.ok) throw new Error(`${r.status} ${url}`); return r.json(); }
async function getText(url) {
  const r = await fetch(url); if (!r.ok) throw new Error(`${r.status} ${url}`);
  const buf = new Uint8Array(await r.arrayBuffer());
  if (buf[0] === 0x1f && buf[1] === 0x8b) { // still gzip-compressed: inflate in the browser
    const ds = new Blob([buf]).stream().pipeThrough(new DecompressionStream("gzip"));
    return new Response(ds).text();
  }
  return new TextDecoder().decode(buf);
}
async function getBuffer(url) { const r = await fetch(url); if (!r.ok) throw new Error(`${r.status} ${url}`); return r.arrayBuffer(); }
async function getRange(url, start, end) { // [start, end)
  const r = await fetch(url, { headers: { Range: `bytes=${start}-${end - 1}` } });
  if (!r.ok) throw new Error(`${r.status} ${url}`);
  const buf = await r.arrayBuffer();
  return r.status === 206 ? buf : buf.slice(start, end);
}
function parseTSV(text) {
  const lines = text.trim().split("\n"); const head = lines[0].split("\t");
  return lines.slice(1).map((l) => { const v = l.split("\t"); const o = {}; head.forEach((h, i) => (o[h] = v[i])); return o; });
}
function quantile(arr, q) { const s = Float32Array.from(arr).sort(); return s[Math.min(s.length - 1, Math.floor(q * (s.length - 1)))]; }

// colour maps
const VIRIDIS = ["#440154", "#482878", "#3e4989", "#31688e", "#26828e", "#1f9e89", "#35b779", "#6ece58", "#b5de2b", "#fde725"];
function hexToRgb(h) { const n = parseInt(h.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; }
function ramp(stops, t) {
  t = Math.max(0, Math.min(1, t)); const x = t * (stops.length - 1), i = Math.floor(x), f = x - i;
  const a = hexToRgb(stops[i]), b = hexToRgb(stops[Math.min(i + 1, stops.length - 1)]);
  return `rgb(${a.map((v, k) => Math.round(v + (b[k] - v) * f)).join(",")})`;
}
const DIVERGING = ["#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"];

// ---------- scatter ----------
function drawScatter(canvas, xs, ys, colorOf, opts = {}) {
  const dpr = window.devicePixelRatio || 1, w = canvas.clientWidth, h = canvas.clientHeight;
  canvas.width = w * dpr; canvas.height = h * dpr;
  const ctx = canvas.getContext("2d"); ctx.scale(dpr, dpr); ctx.clearRect(0, 0, w, h);
  const x0 = quantile(xs, 0.002), x1 = quantile(xs, 0.998), y0 = quantile(ys, 0.002), y1 = quantile(ys, 0.998);
  const pad = 12, s = Math.min((w - 2 * pad) / (x1 - x0), (h - 2 * pad) / (y1 - y0));
  const ox = (w - s * (x1 - x0)) / 2, oy = (h - s * (y1 - y0)) / 2;
  const r = opts.radius || Math.max(1.6, Math.min(3, w / 260));
  const order = opts.order || [...xs.keys()];
  for (const i of order) {
    ctx.fillStyle = colorOf(i); ctx.beginPath();
    ctx.arc(ox + (xs[i] - x0) * s, h - (oy + (ys[i] - y0) * s), r, 0, 2 * Math.PI); ctx.fill();
  }
  if (opts.colorbar) drawColorbar(ctx, w, h, opts.colorbar);
}
function drawColorbar(ctx, w, h, cb) {
  const bw = 120, bh = 8, x = w - bw - 60, y = 14;
  for (let k = 0; k < bw; k++) { ctx.fillStyle = cb.color(k / (bw - 1)); ctx.fillRect(x + k, y, 1, bh); }
  ctx.fillStyle = getComputedStyle(document.body).color; ctx.font = "11px IBM Plex Sans, sans-serif";
  ctx.textAlign = "left"; ctx.fillText(cb.lo, x, y + bh + 12);
  ctx.textAlign = "right"; ctx.fillText(cb.hi, x + bw, y + bh + 12);
  if (cb.label) { ctx.textAlign = "center"; ctx.fillText(cb.label, x + bw / 2, y + bh + 24); }
}
function legend(el, entries, highlight, redraw) {
  el.innerHTML = "";
  for (const [name, color] of entries) {
    const li = document.createElement("li"); li.innerHTML = `<i style="background:${color}"></i>${name}`;
    li.tabIndex = 0; li.setAttribute("role", "button");
    if (highlight.size && !highlight.has(name)) li.classList.add("dim");
    const toggle = () => { highlight.has(name) ? highlight.delete(name) : highlight.add(name); legend(el, entries, highlight, redraw); redraw(); };
    li.addEventListener("click", toggle); li.addEventListener("keydown", (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); toggle(); } });
    el.appendChild(li);
  }
}

// ---------- clusters tab ----------
function categoricalColors(values, fixed) {
  const levels = [...new Set(values)].sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
  const map = {}; levels.forEach((l, i) => (map[l] = (fixed && fixed[l]) || PALETTE[i % PALETTE.length]));
  return map;
}
function drawEmbryo() {
  const e = state.cells.embryo, key = $("#embryoColor").value, vals = e[key];
  const cmap = categoricalColors(vals); const hl = state.embryoHighlight;
  const order = [...vals.keys()].sort((a, b) => (hl.has(vals[a]) ? 1 : 0) - (hl.has(vals[b]) ? 1 : 0));
  drawScatter($("#umapEmbryo"), e.x, e.y, (i) => (hl.size && !hl.has(vals[i]) ? "rgba(160,170,170,0.25)" : cmap[vals[i]]), { order });
  legend($("#legendEmbryo"), Object.entries(cmap), hl, drawEmbryo);
}
function drawEpi() {
  const e = state.cells.epiblast, hl = state.epiHighlight;
  const order = [...e.cluster.keys()].sort((a, b) => (hl.has(e.cluster[a]) ? 1 : 0) - (hl.has(e.cluster[b]) ? 1 : 0));
  drawScatter($("#umapEpi"), e.x, e.y, (i) => (hl.size && !hl.has(e.cluster[i]) ? "rgba(160,170,170,0.25)" : CLUSTER_COLORS[e.cluster[i]]), { order });
  legend($("#legendEpi"), Object.entries(CLUSTER_COLORS), hl, drawEpi);
}

// ---------- peaks tab ----------
async function ensurePeaks() {
  if (state.peaks) return;
  status("Loading peak table…", 0);
  const [txt, off, knn] = await Promise.all([getText(DATA + "peaks.tsv.gz"), getBuffer(DATA + "peak_offsets.bin"), getBuffer(DATA + "knn.bin")]);
  state.peaks = parseTSV(txt); state.offsets = new Uint32Array(off); state.knn = new Uint16Array(knn);
  state.byGene = new Map();
  state.peaks.forEach((p, j) => {
    const [c, s, e] = p.region.split("-"); p.chrom = c; p.start = +s; p.end = +e; p.idx = j; p.distance = +p.distance;
    if (p.gene) { if (!state.byGene.has(p.gene.toLowerCase())) state.byGene.set(p.gene.toLowerCase(), []); state.byGene.get(p.gene.toLowerCase()).push(p); }
  });
  const dl = $("#geneList"); const genes = [...new Set(state.peaks.filter((p) => p.marker).map((p) => p.gene))].sort();
  dl.innerHTML = genes.map((g) => `<option value="${g}">`).join("");
  status("Peak table loaded", 1200);
}
function findPeaks(q) {
  q = q.trim(); const m = q.replace(/,/g, "").match(/^(chr[\w]+)[:\-](\d+)[\-](\d+)$/i);
  if (m) {
    const c = m[1], s = +m[2], e = +m[3];
    return state.peaks.filter((p) => p.chrom === c && p.end >= s && p.start <= e).slice(0, 300);
  }
  const hits = state.byGene.get(q.toLowerCase()) || [];
  return [...hits].sort((a, b) => Math.abs(a.distance) - Math.abs(b.distance)).slice(0, 300);
}
function renderPeakTable(list) {
  const tb = $("#peakTable tbody");
  if (!list.length) { tb.innerHTML = `<tr><td colspan="4">No peaks found. Check the gene symbol (mouse, e.g. Nfatc1) or give a region as chr:start-end.</td></tr>`; return; }
  tb.innerHTML = list.map((p) => `<tr data-idx="${p.idx}" tabindex="0"><td>${p.chrom}:${p.start.toLocaleString()}-${p.end.toLocaleString()}</td><td><em>${p.gene || ""}</em></td><td>${p.distance === 0 ? "in gene" : (p.distance / 1000).toFixed(1) + " kb"}</td><td>${p.marker ? `<span class="badge" style="background:${CLUSTER_COLORS[p.marker]}">${p.marker}</span>` : ""}</td></tr>`).join("");
  tb.querySelectorAll("tr").forEach((tr) => {
    const go = () => { tb.querySelectorAll("tr").forEach((t) => t.removeAttribute("aria-selected")); tr.setAttribute("aria-selected", "true"); showPeak(+tr.dataset.idx); };
    tr.addEventListener("click", go); tr.addEventListener("keydown", (e) => { if (e.key === "Enter") go(); });
  });
}
async function showPeak(j) {
  const p = state.peaks[j]; state.currentPeak = p;
  $("#peakTitle").innerHTML = `${p.chrom}:${p.start.toLocaleString()}-${p.end.toLocaleString()} <em>${p.gene || ""}</em>${p.marker ? ` <span class="badge" style="background:${CLUSTER_COLORS[p.marker]}">${p.marker} marker, log2FC ${(+p.log2FC).toFixed(2)}</span>` : ""}`;
  $("#peakToGenome").disabled = false;
  const n = state.offsets[j + 1] - state.offsets[j], N = state.cells.epiblast.x.length;
  const counts = new Uint8Array(N);
  if (n > 0) {
    const buf = await getRange(DATA + "peak_counts.bin", state.offsets[j] * 3, state.offsets[j + 1] * 3);
    const idx = new Uint16Array(buf.slice(0, 2 * n)), cnt = new Uint8Array(buf.slice(2 * n));
    for (let k = 0; k < n; k++) counts[idx[k]] = cnt[k];
  }
  state.peakCounts = counts; drawPeak();
}
function drawPeak() {
  const c = state.peakCounts; if (!c) return;
  const e = state.cells.epiblast, N = c.length, K = 30, mode = document.querySelector("input[name=peakMode]:checked").value;
  let val = new Float32Array(N), lo = 0, hi = 1, label = "";
  if (mode === "smooth") {
    for (let i = 0; i < N; i++) { let s = c[i] > 0 ? 1 : 0; for (let k = 0; k < K; k++) s += c[state.knn[i * K + k]] > 0 ? 1 : 0; val[i] = s / (K + 1); }
    hi = Math.max(0.05, quantile(val, 0.99)); label = "fraction of neighbours accessible";
  } else {
    for (let i = 0; i < N; i++) val[i] = c[i]; hi = Math.max(1, quantile(val, 0.99)); label = "fragments in peak";
  }
  const order = [...val.keys()].sort((a, b) => val[a] - val[b]);
  const color = (t) => ramp(VIRIDIS, t);
  drawScatter($("#umapPeak"), e.x, e.y, (i) => (mode === "raw" && val[i] === 0 ? "rgba(170,180,180,0.35)" : color(val[i] / hi)),
              { order, colorbar: { color, lo: "0", hi: mode === "smooth" ? hi.toFixed(2) : String(Math.round(hi)), label } });
  const pct = {}; for (const k of Object.keys(CLUSTER_COLORS)) pct[k] = [0, 0];
  for (let i = 0; i < N; i++) { pct[e.cluster[i]][1]++; if (c[i] > 0) pct[e.cluster[i]][0]++; }
  bars($("#peakBars"), Object.fromEntries(Object.entries(pct).map(([k, [a, b]]) => [k, (100 * a) / b])), (v) => `${v.toFixed(1)}%`);
}
function bars(el, values, fmt, diverging = false) {
  const vs = Object.values(values), max = Math.max(...vs.map(Math.abs), 1e-9);
  el.innerHTML = Object.entries(values).map(([k, v]) => {
    const h = Math.max(2, (Math.abs(v) / max) * 90);
    return `<div class="bar"><b>${fmt(v)}</b><span class="fill" style="height:${h}%;background:${CLUSTER_COLORS[k]};${diverging && v < 0 ? "opacity:.45" : ""}"></span>${k}</div>`;
  }).join("");
}

// ---------- motifs tab ----------
async function ensureMotifs() {
  if (state.motifs) return;
  state.motifs = parseTSV(await getText(DATA + "motifs.tsv"));
  $("#motifList").innerHTML = state.motifs.map((m) => `<option value="${m.name}">`).join("");
}
async function showMotif(q) {
  await ensureMotifs();
  const k = state.motifs.findIndex((m) => m.name.toLowerCase() === q.trim().toLowerCase() || m.id.toLowerCase() === q.trim().toLowerCase());
  if (k < 0) { $("#motifTitle").textContent = `No motif named “${q}”. Pick one from the list as you type.`; return; }
  const e = state.cells.epiblast, N = e.x.length;
  const v = new Float32Array(await getRange(DATA + "chromvar.bin", k * N * 4, (k + 1) * N * 4));
  const lim = Math.max(0.5, quantile(Array.from(v, Math.abs), 0.98));
  const color = (t) => ramp(DIVERGING, t);
  const order = [...v.keys()].sort((a, b) => Math.abs(v[a]) - Math.abs(v[b]));
  drawScatter($("#umapMotif"), e.x, e.y, (i) => color((v[i] + lim) / (2 * lim)), { order, colorbar: { color, lo: (-lim).toFixed(1), hi: lim.toFixed(1), label: "chromVAR deviation" } });
  $("#motifTitle").textContent = `${state.motifs[k].name} (${state.motifs[k].id})`;
  const m = {}; for (const c of Object.keys(CLUSTER_COLORS)) m[c] = [0, 0];
  for (let i = 0; i < N; i++) { m[e.cluster[i]][0] += v[i]; m[e.cluster[i]][1]++; }
  bars($("#motifBars"), Object.fromEntries(Object.entries(m).map(([c, [s, n]]) => [c, s / n])), (x) => x.toFixed(2), true);
}

// ---------- genome tab ----------
async function ensureIGV(locus) {
  if (state.igv) { if (locus) state.igv.search(locus); return; }
  const tracks = Object.keys(CLUSTER_COLORS).map((k) => ({
    name: `E6.5 ${k}`, type: "wig", format: "bigwig", url: `${BIGWIG}E6.5_scATAC_${k}.bw`,
    color: CLUSTER_COLORS[k], autoscaleGroup: "clusters", height: 60,
  }));
  tracks.push({ name: "Marker peaks", type: "annotation", format: "bed", url: DATA + "marker_peaks.bed", displayMode: "EXPANDED", height: 40 });
  tracks.push({ name: "All epiblast peaks", type: "annotation", format: "bed", url: DATA + "all_peaks.bed.gz", height: 30 });
  state.igv = await igv.createBrowser($("#igvDiv"), { genome: "mm10", locus: locus || "chr18:80,600,000-80,660,000", tracks });
}

// ---------- live imaging tab ----------
async function ensureTracks() {
  if (state.three) return;
  const THREE = await import("three");
  const { OrbitControls } = await import("./vendor/OrbitControls.js");
  status("Loading tracks…", 0);
  const data = await getJSON(DATA + "tracks_KM1.json"); status("", 1);
  const el = $("#tracks3d"), W = el.clientWidth, H = el.clientHeight;
  const renderer = new THREE.WebGLRenderer({ antialias: true }); renderer.setPixelRatio(window.devicePixelRatio); renderer.setSize(W, H);
  el.appendChild(renderer.domElement);
  const scene = new THREE.Scene(); scene.background = new THREE.Color("#0f1519");
  const camera = new THREE.PerspectiveCamera(40, W / H, 1, 10000);
  const controls = new OrbitControls(camera, renderer.domElement);
  let cx = 0, cy = 0, cz = 0, n = 0, tmax = 0;
  for (const t of data.tracks) { for (let k = 0; k < t.t.length; k++) { cx += t.xyz[3 * k]; cy += t.xyz[3 * k + 1]; cz += t.xyz[3 * k + 2]; n++; } tmax = Math.max(tmax, ...t.t); }
  cx /= n; cy /= n; cz /= n;
  const objs = [];
  for (const t of data.tracks) {
    const pos = new Float32Array(t.xyz.length);
    for (let k = 0; k < t.t.length; k++) { pos[3 * k] = t.xyz[3 * k] - cx; pos[3 * k + 1] = t.xyz[3 * k + 1] - cy; pos[3 * k + 2] = t.xyz[3 * k + 2] - cz; }
    const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    const color = t.fate === "ET" ? ET : CM;
    const line = new THREE.Line(g, new THREE.LineBasicMaterial({ color, transparent: true, opacity: 0.75 }));
    const head = new THREE.Mesh(new THREE.SphereGeometry(4, 12, 12), new THREE.MeshBasicMaterial({ color }));
    scene.add(line); scene.add(head); objs.push({ t, line, head, pos });
  }
  camera.position.set(0, 0, 900); controls.update();
  const slider = $("#timeSlider"); slider.max = tmax; slider.value = tmax;
  function setTime(T) {
    const showET = $("#showET").checked, showCM = $("#showCM").checked;
    for (const o of objs) {
      const vis = o.t.fate === "ET" ? showET : showCM;
      let k = 0; while (k < o.t.t.length && o.t.t[k] <= T) k++;
      o.line.visible = vis && k > 1; o.line.geometry.setDrawRange(0, k);
      o.head.visible = vis && k > 0 && o.t.t[k - 1] >= T - 1;
      if (k > 0) o.head.position.set(o.pos[3 * (k - 1)], o.pos[3 * (k - 1) + 1], o.pos[3 * (k - 1) + 2]);
    }
    const min = T * data.minutes_per_frame; $("#timeLabel").textContent = `${Math.floor(min / 60)}:${String(min % 60).padStart(2, "0")} h`;
  }
  slider.addEventListener("input", () => setTime(+slider.value));
  $("#showET").addEventListener("change", () => setTime(+slider.value));
  $("#showCM").addEventListener("change", () => setTime(+slider.value));
  let playing = false, last = 0;
  $("#playBtn").addEventListener("click", () => {
    playing = !playing; $("#playBtn").textContent = playing ? "Pause" : "Play"; $("#playBtn").setAttribute("aria-pressed", playing);
    if (playing && +slider.value >= tmax) slider.value = 0;
  });
  setTime(tmax);
  (function loop(ts) {
    requestAnimationFrame(loop);
    if (playing && ts - last > 60) { last = ts; const v = Math.min(tmax, +slider.value + 1); slider.value = v; setTime(v); if (v >= tmax) $("#playBtn").click(); }
    controls.update(); renderer.render(scene, camera);
  })(0);
  new ResizeObserver(() => { const w = el.clientWidth, h = el.clientHeight; renderer.setSize(w, h); camera.aspect = w / h; camera.updateProjectionMatrix(); }).observe(el);
  state.three = true;
}

// ---------- tabs ----------
async function openTab(name) {
  document.querySelectorAll(".tabs button").forEach((b) => b.setAttribute("aria-selected", b.dataset.tab === name));
  document.querySelectorAll(".panel").forEach((p) => (p.hidden = p.id !== name));
  history.replaceState(null, "", `#${name}`);
  try {
    if (name === "overview") { drawEmbryo(); drawEpi(); }
    if (name === "peaks") { await ensurePeaks(); if (!state.currentPeak) { $("#peakQuery").value = "Nfatc1"; $("#peakForm").requestSubmit(); } else drawPeak(); }
    if (name === "motifs") { await ensureMotifs(); if (!$("#motifQuery").value) { $("#motifQuery").value = "GATA4"; showMotif("GATA4"); } }
    if (name === "genome") await ensureIGV();
    if (name === "imaging") await ensureTracks();
  } catch (err) { status(`Could not load data: ${err.message}`, 6000); console.error(err); }
}

async function main() {
  document.querySelectorAll(".tabs button").forEach((b) => b.addEventListener("click", () => openTab(b.dataset.tab)));
  $("#embryoColor").addEventListener("change", () => { state.embryoHighlight.clear(); drawEmbryo(); });
  $("#peakForm").addEventListener("submit", async (e) => {
    e.preventDefault(); await ensurePeaks(); const list = findPeaks($("#peakQuery").value); renderPeakTable(list);
    if (list.length) { const first = list.find((p) => p.marker) || list[0]; const tr = document.querySelector(`#peakTable tr[data-idx="${first.idx}"]`); tr && tr.click(); }
  });
  document.querySelectorAll("input[name=peakMode]").forEach((r) => r.addEventListener("change", drawPeak));
  $("#peakToGenome").addEventListener("click", () => { const p = state.currentPeak; if (!p) return; openTab("genome").then(() => ensureIGV(`${p.chrom}:${Math.max(1, p.start - 20000)}-${p.end + 20000}`)); });
  $("#motifForm").addEventListener("submit", (e) => { e.preventDefault(); showMotif($("#motifQuery").value); });
  let rt; window.addEventListener("resize", () => { clearTimeout(rt); rt = setTimeout(() => {
    const t = location.hash.slice(1) || "overview";
    if (t === "overview") { drawEmbryo(); drawEpi(); } if (t === "peaks") drawPeak(); }, 150); });
  status("Loading nuclei…", 0);
  try { state.cells = await getJSON(DATA + "cells.json"); status("", 1); }
  catch (err) { status(`Could not load data: ${err.message}`, 0); return; }
  const start = location.hash.slice(1);
  openTab(["overview", "peaks", "motifs", "genome", "imaging", "about"].includes(start) ? start : "overview");
}
main();
