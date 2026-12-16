import * as THREE from 'three';
import { MapControls } from 'three/addons/controls/MapControls.js';
import { PointerLockControls } from 'three/addons/controls/PointerLockControls.js';

const $ = (id) => document.getElementById(id);

const BASE = { A: 0x3cb44b, C: 0x4a6fe3, G: 0xf5a623, T: 0xe6194b, N: 0x8a8a8a };
const COL = {
  bg: 0x0d1015, fwd: 0x7d9cc6, rev: 0xc48a90, ins: 0xb04fd8, del: 0xdddddd, skip: 0x2f8f9f,
  cov: 0x6c7380, ground: 0x141920, tick: 0x56606e,
  pairOk: 0x8a94a3, pairInv: 0x2ec4b6, pairFar: 0xff5a5a, pairChrom: 0xe377c2, mateUnmapped: 0xe8d44d,
};
const VOX = 0.9;          // voxel edge, leaving a visible gap between neighbours
const ROW = 1.0;          // z spacing between pileup rows
const REF_Z = -2;
const COV_Z = -7;
const COV_DEPTH = 2;
const COV_H = 30;         // height of the deepest coverage tower
const VARIANT_AF = 0.2;   // split a coverage tower by allele above this non-reference fraction
const FAR_INSERT = 1000;

const state = { info: null, data: null, rows: [], req: 0, selected: null };

// ---------- scene ----------
const canvas = $('c');
const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
const scene = new THREE.Scene();
scene.background = new THREE.Color(COL.bg);
scene.fog = new THREE.Fog(COL.bg, 200, 1200);
const camera = new THREE.PerspectiveCamera(50, 1, 0.1, 100000);
scene.add(new THREE.HemisphereLight(0xdde6ff, 0x202833, 2.2));
const sun = new THREE.DirectionalLight(0xffffff, 1.6);
sun.position.set(0.35, 1, 0.55);
scene.add(sun);

const GEO = new THREE.BoxGeometry(1, 1, 1).translate(0, 0.5, 0); // anchored at its base
const EDGES = new THREE.EdgesGeometry(new THREE.BoxGeometry(1, 1, 1));
const solidMat = new THREE.MeshLambertMaterial();
const ghostMat = new THREE.MeshLambertMaterial({ transparent: true, opacity: 0.3, depthWrite: false });
const groundMat = new THREE.MeshLambertMaterial({ color: COL.ground });
const lineMat = new THREE.LineBasicMaterial({ color: 0xffffff });
const world = new THREE.Group();
const overlay = new THREE.Group();
scene.add(world, overlay);

const controls = new MapControls(camera, canvas);
controls.enableDamping = true;
controls.dampingFactor = 0.12;
controls.zoomToCursor = true;
controls.maxPolarAngle = Math.PI * 0.495;
const walker = new PointerLockControls(camera, document.body);

function resize() {
  renderer.setSize(innerWidth, innerHeight, false);
  camera.aspect = innerWidth / innerHeight;
  camera.updateProjectionMatrix();
}
addEventListener('resize', resize);
resize();

// ---------- colour helpers ----------
const linear = new Map();
function toLinear(hex) {
  let c = linear.get(hex);
  if (!c) linear.set(hex, (c = new THREE.Color().setHex(hex)));
  return c;
}
function mix(a, b, t) {
  const ch = (s) => Math.round(((a >> s) & 255) * (1 - t) + ((b >> s) & 255) * t);
  return (ch(16) << 16) | (ch(8) << 8) | ch(0);
}
const hashed = new Map();
function hashColour(s) {
  if (!hashed.has(s)) {
    let h = 0;
    for (const ch of s) h = (h * 31 + ch.charCodeAt(0)) >>> 0;
    hashed.set(s, new THREE.Color().setHSL((h % 360) / 360, 0.55, 0.62).getHex());
  }
  return hashed.get(s);
}
const bqColour = (q) => mix(0x2a3038, 0xc8d0dc, Math.min(q, 40) / 40);
const hex = (c) => '#' + c.toString(16).padStart(6, '0');

function pairColour(r) {
  if (!(r.f & 1)) return r.f & 16 ? COL.rev : COL.fwd;
  if (r.f & 8) return COL.mateUnmapped;
  if (r.x) return COL.pairChrom;
  if (Math.abs(r.t) > FAR_INSERT) return COL.pairFar;
  const rev = !!(r.f & 16);
  if (rev === !!(r.f & 32) || (!rev && r.t < 0) || (rev && r.t > 0)) return COL.pairInv;
  return COL.pairOk;
}

function readColour(r, mode) {
  let c;
  if (mode === 'mapq') return mix(0xd04040, 0x50c070, Math.min(r.q, 60) / 60);
  if (mode === 'rg') c = hashColour(r.rg ?? '');
  else if (mode === 'pair') c = pairColour(r);
  else c = r.f & 16 ? COL.rev : COL.fwd;
  return r.q === 0 ? mix(c, COL.bg, 0.6) : c;
}

// ---------- instanced voxel buffers ----------
class VoxBuf {
  m = [];
  c = [];
  add(x, y, z, sx, sy, sz, colour) {
    this.m.push(x, y, z, sx, sy, sz);
    this.c.push(colour);
  }
  mesh(material) {
    const n = this.c.length;
    if (!n) return null;
    const mesh = new THREE.InstancedMesh(GEO, material, n);
    const a = mesh.instanceMatrix.array;
    const m = this.m;
    const col = new Float32Array(n * 3);
    for (let i = 0; i < n; i++) {
      const o = i * 16;
      const k = i * 6;
      a[o] = m[k + 3]; a[o + 5] = m[k + 4]; a[o + 10] = m[k + 5];
      a[o + 12] = m[k]; a[o + 13] = m[k + 1]; a[o + 14] = m[k + 2];
      const c = toLinear(this.c[i]);
      col[i * 3] = c.r; col[i * 3 + 1] = c.g; col[i * 3 + 2] = c.b;
    }
    mesh.instanceColor = new THREE.InstancedBufferAttribute(col, 3);
    mesh.frustumCulled = false;
    return mesh;
  }
}

function clearGroup(g) {
  for (const o of g.children) {
    if (o.isInstancedMesh) o.dispose();
    if (o.isSprite) { o.material.map.dispose(); o.material.dispose(); }
    if (o.geometry && o.geometry !== GEO && o.geometry !== EDGES) o.geometry.dispose();
  }
  g.clear();
}

function label(text) {
  const cv = document.createElement('canvas');
  cv.width = 256; cv.height = 64;
  const g = cv.getContext('2d');
  g.font = '600 34px -apple-system, Segoe UI, sans-serif';
  g.fillStyle = '#aab4c3';
  g.textAlign = 'center';
  g.textBaseline = 'bottom';
  g.fillText(text, 128, 60);
  const tex = new THREE.CanvasTexture(cv);
  tex.colorSpace = THREE.SRGBColorSpace;
  const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, sizeAttenuation: false, depthTest: false, fog: false }));
  s.center.set(0.5, 0);
  s.scale.set(0.12, 0.03, 1);
  s.renderOrder = 10;
  return s;
}

// ---------- layout ----------
function pack(reads, start, end, clips) {
  const rowEnd = [];
  const rows = [];
  for (const r of reads) {
    let s = r.s;
    let e = r.e;
    if (clips) for (const c of r.c) { s = Math.min(s, c[0]); e = Math.max(e, c[0] + c[1].length); }
    s = Math.max(s, start);
    e = Math.min(e, end);
    r.row = -1;
    if (e <= s) continue;
    let row = rowEnd.findIndex((x) => x < s);
    if (row < 0) { row = rowEnd.length; rowEnd.push(0); rows.push([]); }
    rowEnd[row] = e;
    rows[row].push(r);
    r.row = row; r.x0 = s; r.x1 = e;
  }
  return rows;
}

function niceStep(x) {
  const p = 10 ** Math.floor(Math.log10(x));
  return [1, 2, 5, 10].map((m) => m * p).find((v) => v >= x);
}

function rebuild() {
  const d = state.data;
  if (!d) return;
  clearGroup(world);
  const mode = $('colour').value;
  const clips = $('clips').checked;
  const hideMatch = $('hideMatch').checked;
  const W = d.end - d.start;
  const solid = new VoxBuf();
  const ghost = new VoxBuf();

  for (let i = 0; i < W; i++) solid.add(i + 0.5, 0, REF_Z, VOX, 0.5, VOX, mix(BASE[d.ref[i]] ?? BASE.N, COL.bg, 0.35));

  const depth = new Int32Array(W);
  let maxD = 1;
  for (let i = 0; i < W; i++) {
    depth[i] = d.counts[0][i] + d.counts[1][i] + d.counts[2][i] + d.counts[3][i];
    maxD = Math.max(maxD, depth[i]);
  }
  state.maxDepth = maxD;
  const k = COV_H / maxD;
  for (let i = 0; i < W; i++) {
    if (!depth[i]) continue;
    const ri = 'ACGT'.indexOf(d.ref[i]);
    const alt = depth[i] - (ri >= 0 ? d.counts[ri][i] : 0);
    if (ri >= 0 && alt / depth[i] >= VARIANT_AF) {
      let y = 0;
      for (const b of [ri, ...[0, 1, 2, 3].filter((b) => b !== ri)]) {
        const h = d.counts[b][i] * k;
        if (!h) continue;
        solid.add(i + 0.5, y, COV_Z, VOX, h, COV_DEPTH, b === ri ? COL.cov : BASE['ACGT'[b]]);
        y += h;
      }
    } else {
      solid.add(i + 0.5, 0, COV_Z, VOX, depth[i] * k, COV_DEPTH, COL.cov);
    }
  }

  state.rows = pack(d.reads, d.start, d.end, clips);
  for (const r of d.reads) {
    if (r.row < 0) continue;
    const z = r.row * ROW;
    const rc = readColour(r, mode);
    for (const [p, n, seq, qual] of r.b) {
      for (let j = 0; j < n; j++) {
        const i = p - d.start + j;
        const ch = seq ? seq[j] : '';
        const bq = qual ? qual.charCodeAt(j) - 33 : 30;
        const rb = d.ref[i];
        if (ch && ch !== rb && ch !== '=' && rb !== 'N') {
          solid.add(i + 0.5, 0, z, VOX, 0.5 + (1.3 * Math.min(bq, 40)) / 40, VOX, BASE[ch] ?? BASE.N);
        } else if (!hideMatch) {
          solid.add(i + 0.5, 0, z, VOX, VOX, VOX, mode === 'bq' ? bqColour(bq) : rc);
        }
      }
    }
    for (const [p, n] of r.d) solid.add(p - d.start + n / 2, 0.38, z, n, 0.14, 0.3, COL.del);
    for (const [p, n] of r.k) solid.add(p - d.start + n / 2, 0.42, z, n, 0.06, 0.12, COL.skip);
    for (const [p, n] of r.i) solid.add(p - d.start, 0, z, 0.28, 1.2 + Math.min(n, 40) * 0.25, 0.28, COL.ins);
    if (clips) {
      for (const [p, seq] of r.c) {
        for (let j = 0; j < seq.length; j++) ghost.add(p - d.start + j + 0.5, 0, z, VOX, VOX * 0.7, VOX, BASE[seq[j]] ?? BASE.N);
      }
    }
  }

  const step = niceStep(W / 8);
  for (let g = Math.ceil((d.start + 1) / step) * step; g <= d.end; g += step) {
    const x = g - 1 - d.start + 0.5;
    solid.add(x, 0, REF_Z - 1.9, 0.25, 0.04, 1.6, COL.tick);
    const s = label(g.toLocaleString('en-US'));
    s.position.set(x, 0.1, REF_Z - 2.8);
    world.add(s);
  }

  const zMin = COV_Z - 4;
  const zMax = Math.max(state.rows.length, 1) * ROW + 3;
  const ground = new THREE.Mesh(new THREE.PlaneGeometry(W + 20, zMax - zMin).rotateX(-Math.PI / 2), groundMat);
  ground.position.set(W / 2, -0.02, (zMin + zMax) / 2);
  world.add(ground);

  for (const m of [solid.mesh(solidMat), ghost.mesh(ghostMat)]) if (m) world.add(m);
  highlight(state.selected);
  renderLegend(mode);
}

function highlight(name) {
  clearGroup(overlay);
  const d = state.data;
  if (!name || !d) return;
  for (const r of d.reads) {
    if (r.n !== name || r.row < 0) continue;
    const box = new THREE.LineSegments(EDGES, lineMat);
    box.scale.set(r.x1 - r.x0 + 0.3, 2, 1.15);
    box.position.set((r.x0 + r.x1) / 2 - d.start, 1, r.row * ROW);
    overlay.add(box);
  }
}

function renderLegend(mode) {
  const sw = (c, t) => `<span><i style="background:${hex(c)}"></i>${t}</span>`;
  const items = {
    strand: [sw(COL.fwd, 'forward'), sw(COL.rev, 'reverse'), sw(mix(COL.fwd, COL.bg, 0.6), 'MAPQ 0')],
    mapq: [sw(0xd04040, 'MAPQ 0'), sw(mix(0xd04040, 0x50c070, 0.5), '30'), sw(0x50c070, '≥60')],
    bq: [sw(bqColour(5), 'BQ 5'), sw(bqColour(20), '20'), sw(bqColour(40), '40')],
    rg: [...new Set(state.data?.reads.map((r) => r.rg ?? ''))].slice(0, 12).map((g) => sw(hashColour(g), g || '(no RG)')),
    pair: [sw(COL.pairOk, 'normal pair'), sw(COL.pairInv, 'unexpected orientation'), sw(COL.pairFar, `insert > ${FAR_INSERT}`),
      sw(COL.pairChrom, 'mate on other contig'), sw(COL.mateUnmapped, 'mate unmapped')],
  }[mode];
  $('modeLegend').innerHTML = items.join('') + '<span class="m">· mismatch height = base quality</span>';
}

// ---------- data ----------
const fmt = (n) => n.toLocaleString('en-US');
const fmtRegion = (c, s, e) => `${c}:${fmt(s + 1)}-${fmt(e)}`;
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
const width = () => +$('width').value;

function status(text, error = false) {
  $('status').textContent = text;
  $('status').classList.toggle('error', error);
}

function contig(name) {
  const c = state.info.contigs.find((c) => c.name === name);
  if (!c) throw new Error(`unknown contig "${name}"`);
  return c;
}

function window1(chrom, centre, w) {
  const c = contig(chrom);
  const start = Math.max(0, Math.min(Math.round(centre - w / 2), c.length - w));
  return { chrom, start, end: Math.min(c.length, start + w) };
}

function parseRegion(text) {
  const m = text.trim().replace(/,/g, '').match(/^([^:\s]+)(?::(\d+)(?:-(\d+))?)?$/);
  if (!m) throw new Error('use chrom, chrom:pos or chrom:start-end');
  const c = contig(m[1]);
  if (m[3]) {
    const start = Math.max(0, +m[2] - 1);
    const end = Math.min(c.length, +m[3], start + state.info.maxWindow);
    if (end <= start) throw new Error('empty region');
    return { chrom: c.name, start, end };
  }
  return window1(c.name, m[2] ? +m[2] - 1 : width() / 2, width());
}

async function load(chrom, start, end, keepView = false) {
  const id = ++state.req;
  const q = new URLSearchParams({
    chrom, start, end, min_mapq: $('mapq').value || 0,
    dup: +$('dup').checked, sec: +$('sec').checked, supp: +$('supp').checked,
  });
  status(`Loading ${fmtRegion(chrom, start, end)}…`);
  try {
    const res = await fetch('/api/region?' + q);
    const d = await res.json();
    if (!res.ok) throw new Error(d.error);
    if (id !== state.req) return;
    const prev = state.data;
    state.data = d;
    $('region').value = fmtRegion(d.chrom, d.start, d.end);
    history.replaceState(null, '', '#' + `${d.chrom}:${d.start + 1}-${d.end}`);
    rebuild();
    if (keepView && prev?.chrom === d.chrom) shiftView(prev.start - d.start);
    else frame();
    const shown = d.reads.length;
    status(`${fmtRegion(d.chrom, d.start, d.end)} · ${fmt(shown)} reads` +
      (d.total > shown ? ` (downsampled from ${fmt(d.total)})` : '') +
      ` · max depth ${fmt(state.maxDepth)} · reference: ${d.refSource}`);
  } catch (e) {
    if (id === state.req) status(e.message, true);
  }
}

const reload = () => state.data && load(state.data.chrom, state.data.start, state.data.end, true);

function step(dir) {
  const d = state.data;
  if (!d) return;
  const w = d.end - d.start;
  const r = window1(d.chrom, (d.start + d.end) / 2 + (dir * w) / 2, w);
  if (r.start !== d.start) load(r.chrom, r.start, r.end, true);
}

function goto(chrom, pos1) {
  try {
    const r = window1(chrom, pos1 - 1, state.data ? state.data.end - state.data.start : width());
    load(r.chrom, r.start, r.end);
  } catch (e) {
    status(e.message, true);
  }
}

// ---------- camera ----------
function frame() {
  const W = state.data.end - state.data.start;
  const cz = (Math.min(state.rows.length, 30) * ROW) / 2;
  const span = Math.min(W, 160);
  controls.target.set(W / 2, 0, cz);
  camera.position.set(W / 2, span * 0.55, cz + span * 0.8);
  controls.update();
}

function shiftView(dx) {
  camera.position.x += dx;
  controls.target.x += dx;
}

// ---------- picking ----------
const raycaster = new THREE.Raycaster();
const topPlane = new THREE.Plane(new THREE.Vector3(0, 1, 0), -VOX);
const covPlane = new THREE.Plane(new THREE.Vector3(0, 0, 1), -(COV_Z + COV_DEPTH / 2));
const groundPlane = new THREE.Plane(new THREE.Vector3(0, 1, 0), 0);
const tmpV = new THREE.Vector3();

function pick(ndc) {
  const d = state.data;
  if (!d) return null;
  const W = d.end - d.start;
  raycaster.setFromCamera(ndc, camera);
  const ray = raycaster.ray;
  if (camera.position.z > COV_Z && ray.intersectPlane(covPlane, tmpV)) {
    const i = Math.floor(tmpV.x);
    if (i >= 0 && i < W && tmpV.y > 0.2) {
      const h = ((d.counts[0][i] + d.counts[1][i] + d.counts[2][i] + d.counts[3][i]) * COV_H) / state.maxDepth;
      if (tmpV.y <= h + 0.2) return { kind: 'cov', i, p: d.start + i };
    }
  }
  if (!ray.intersectPlane(topPlane, tmpV)) return null;
  const i = Math.floor(tmpV.x);
  if (i < 0 || i >= W) return null;
  const p = d.start + i;
  if (Math.abs(tmpV.z - REF_Z) < 0.6) return { kind: 'ref', i, p };
  const r = state.rows[Math.round(tmpV.z / ROW)]?.find((r) => r.x0 <= p && p < r.x1);
  return r ? { kind: 'read', i, p, r } : null;
}

function baseAt(r, p) {
  for (const [s, n, seq, qual] of r.b) {
    if (p >= s && p < s + n) return { what: 'aligned', base: seq[p - s] || '', bq: qual ? qual.charCodeAt(p - s) - 33 : null };
  }
  for (const [s, n] of r.d) if (p >= s && p < s + n) return { what: 'deletion' };
  for (const [s, n] of r.k) if (p >= s && p < s + n) return { what: 'skipped (N)' };
  for (const [s, seq] of r.c) if (p >= s && p < s + seq.length) return { what: 'soft clip', base: seq[p - s] };
  return { what: '' };
}

function tipHtml(hit) {
  const d = state.data;
  const where = `${d.chrom}:${fmt(hit.p + 1)}`;
  const ref = d.ref[hit.i];
  if (hit.kind === 'ref') return `<b>${where}</b> reference <b class="mono">${ref}</b> <span class="m">(${d.refSource})</span>`;
  if (hit.kind === 'cov') {
    const n = [0, 1, 2, 3].map((b) => d.counts[b][hit.i]);
    const tot = n.reduce((a, b) => a + b, 0);
    const parts = n.map((c, b) => `${'ACGT'[b]} ${fmt(c)}${tot ? ` (${Math.round((100 * c) / tot)}%)` : ''}`);
    return `<b>${where}</b> ref <b class="mono">${ref}</b><br>depth ${fmt(tot)}<br><span class="mono">${parts.join('<br>')}</span>`;
  }
  const r = hit.r;
  const b = baseAt(r, hit.p);
  let baseLine = b.what;
  if (b.what === 'aligned') {
    baseLine = b.base && b.base !== ref
      ? `mismatch <b class="mono">${ref}→${b.base}</b>`
      : `match <span class="mono">${b.base || ref}</span>`;
    if (b.bq != null) baseLine += ` · BQ ${b.bq}`;
  } else if (b.what === 'soft clip') baseLine = `soft clip <span class="mono">${b.base}</span>`;
  const ins = r.i.find(([s]) => s === hit.p || s === hit.p + 1);
  return `<b>${esc(r.n)}</b><br>${where} · ${baseLine}` +
    (ins ? `<br>insertion of ${ins[1]} bp <span class="mono">${esc(ins[2])}${ins[1] > ins[2].length ? '…' : ''}</span>` : '') +
    `<br><span class="m">${r.f & 16 ? 'reverse' : 'forward'} · MAPQ ${r.q} · ${esc(r.cg)}${r.rg ? ' · RG ' + esc(r.rg) : ''}</span>`;
}

const pointer = { ndc: new THREE.Vector2(), x: 0, y: 0, dirty: false, down: null };
canvas.addEventListener('pointermove', (e) => {
  pointer.x = e.clientX;
  pointer.y = e.clientY;
  pointer.ndc.set((e.clientX / innerWidth) * 2 - 1, -(e.clientY / innerHeight) * 2 + 1);
  pointer.dirty = true;
});
canvas.addEventListener('pointerleave', () => { $('tip').hidden = true; });
canvas.addEventListener('pointerdown', (e) => { pointer.down = [e.clientX, e.clientY, e.button]; });
canvas.addEventListener('pointerup', (e) => {
  const dn = pointer.down;
  pointer.down = null;
  if (!dn || dn[2] !== 0 || Math.hypot(e.clientX - dn[0], e.clientY - dn[1]) > 4) return;
  select(pick(pointer.ndc));
});
document.addEventListener('mousedown', () => {
  if (walker.isLocked) select(pick(new THREE.Vector2(0, 0)));
});

function showTip(hit, x, y) {
  const tip = $('tip');
  if (!hit) { tip.hidden = true; return; }
  tip.innerHTML = tipHtml(hit);
  tip.hidden = false;
  const w = tip.offsetWidth;
  const h = tip.offsetHeight;
  tip.style.left = Math.min(x + 16, innerWidth - w - 8) + 'px';
  tip.style.top = Math.min(y + 16, innerHeight - h - 8) + 'px';
}

// ---------- read detail ----------
async function select(hit) {
  if (!hit || hit.kind !== 'read') {
    state.selected = null;
    highlight(null);
    $('detail').hidden = true;
    return;
  }
  const r = hit.r;
  state.selected = r.n;
  highlight(r.n);
  const d = state.data;
  const panel = $('detail');
  panel.hidden = false;
  panel.innerHTML = `<h3>${esc(r.n)}</h3><span class="m">loading…</span>`;
  try {
    const q = new URLSearchParams({ chrom: d.chrom, pos: Math.max(r.s, d.start), name: r.n });
    const res = await fetch('/api/read?' + q);
    const recs = await res.json();
    if (!res.ok) throw new Error(recs.error);
    if (state.selected !== r.n) return;
    panel.innerHTML = `<button class="close" data-close>✕</button><h3>${esc(r.n)}</h3>` + recs.map(recordHtml).join('');
  } catch (e) {
    panel.innerHTML = `<h3>${esc(r.n)}</h3><span class="m">${esc(e.message)}</span>`;
  }
}

function recordHtml(x) {
  const d = state.data;
  const row = (k, v) => `<tr><td>${k}</td><td>${v}</td></tr>`;
  const jumps = [];
  if (x.mateChrom && (x.mateChrom !== d.chrom || x.matePos - 1 < d.start || x.matePos > d.end)) {
    jumps.push([`mate ${x.mateChrom}:${fmt(x.matePos)}`, x.mateChrom, x.matePos]);
  }
  const sa = x.tags.find(([t]) => t === 'SA');
  if (sa) {
    for (const part of sa[1].split(';').filter(Boolean)) {
      const [c, p] = part.split(',');
      jumps.push([`split ${c}:${fmt(+p)}`, c, +p]);
    }
  }
  return `<div class="rec"><table>` +
    row('position', `${esc(x.chrom)}:${fmt(x.pos)}-${fmt(x.end ?? x.pos)}`) +
    row('flags', `${x.flag} · ${x.flags.join(', ') || 'none'}`) +
    row('MAPQ', x.mapq) +
    row('CIGAR', `<span class="mono">${esc(x.cigar)}</span>`) +
    row('length', x.length ?? '') +
    (x.mateChrom ? row('mate', `${esc(x.mateChrom)}:${fmt(x.matePos)} · TLEN ${x.tlen}`) : '') +
    x.tags.map(([t, v]) => row(t, `<span class="mono">${esc(v)}</span>`)).join('') +
    `</table>` +
    jumps.map(([t, c, p]) => `<button data-chrom="${esc(c)}" data-pos="${p}">Go to ${esc(t)}</button>`).join('') +
    `</div>`;
}

$('detail').addEventListener('click', (e) => {
  const b = e.target.closest('button');
  if (!b) return;
  if (b.dataset.close != null) return select(null);
  goto(b.dataset.chrom, +b.dataset.pos);
});

// ---------- controls ----------
$('goform').addEventListener('submit', (e) => {
  e.preventDefault();
  try {
    const r = parseRegion($('region').value);
    load(r.chrom, r.start, r.end);
  } catch (err) {
    status(err.message, true);
  }
});
$('prev').onclick = () => step(-1);
$('next').onclick = () => step(1);
$('width').onchange = () => {
  const d = state.data;
  if (!d) return;
  const r = window1(d.chrom, (d.start + d.end) / 2, width());
  load(r.chrom, r.start, r.end);
};
for (const id of ['mapq', 'dup', 'sec', 'supp']) $(id).onchange = reload;
for (const id of ['colour', 'clips', 'hideMatch']) $(id).onchange = rebuild;

$('walk').onclick = () => walker.lock();
walker.addEventListener('lock', () => {
  controls.enabled = false;
  $('crosshair').hidden = false;
  $('walk').classList.add('on');
});
walker.addEventListener('unlock', () => {
  const dir = camera.getWorldDirection(new THREE.Vector3());
  const ray = new THREE.Ray(camera.position, dir);
  const t = ray.intersectPlane(groundPlane, new THREE.Vector3());
  controls.target.copy(t && t.distanceTo(camera.position) < 400 ? t : camera.position.clone().addScaledVector(dir, 40));
  controls.enabled = true;
  $('crosshair').hidden = true;
  $('tip').hidden = true;
  $('walk').classList.remove('on');
  keys.clear();
});

const keys = new Set();
addEventListener('keydown', (e) => {
  if (e.target.matches('input, select')) return;
  if (!walker.isLocked && e.key === '[') return step(-1);
  if (!walker.isLocked && e.key === ']') return step(1);
  keys.add(e.code);
});
addEventListener('keyup', (e) => keys.delete(e.code));
addEventListener('blur', () => keys.clear());

const fwd = new THREE.Vector3();
const right = new THREE.Vector3();
const move = new THREE.Vector3();
function handleKeys(dt) {
  const any = (...c) => c.some((k) => keys.has(k));
  const fast = any('ShiftLeft', 'ShiftRight');
  move.set(0, 0, 0);
  if (walker.isLocked) {
    camera.getWorldDirection(fwd);
    right.crossVectors(fwd, camera.up).normalize();
    if (any('KeyW')) move.add(fwd);
    if (any('KeyS')) move.sub(fwd);
    if (any('KeyD')) move.add(right);
    if (any('KeyA')) move.sub(right);
    if (any('KeyE', 'Space')) move.y += 1;
    if (any('KeyQ')) move.y -= 1;
    camera.position.addScaledVector(move, (fast ? 120 : 30) * dt);
    return;
  }
  if (any('ArrowRight', 'KeyD')) move.x += 1;
  if (any('ArrowLeft', 'KeyA')) move.x -= 1;
  if (any('ArrowDown', 'KeyS')) move.z += 1;
  if (any('ArrowUp', 'KeyW')) move.z -= 1;
  if (!move.lengthSq()) return;
  move.multiplyScalar(camera.position.distanceTo(controls.target) * (fast ? 2.5 : 0.8) * dt);
  camera.position.add(move);
  controls.target.add(move);
}

// ---------- loop ----------
const clock = new THREE.Clock();
renderer.setAnimationLoop(() => {
  const dt = Math.min(clock.getDelta(), 0.1);
  handleKeys(dt);
  if (walker.isLocked) {
    scene.fog.near = 80;
    scene.fog.far = 700;
    showTip(pick(new THREE.Vector2(0, 0)), innerWidth / 2, innerHeight / 2);
  } else {
    controls.update();
    const dist = camera.position.distanceTo(controls.target);
    scene.fog.near = dist * 1.5;
    scene.fog.far = dist * 4 + 300;
    if (pointer.dirty && !pointer.down) {
      pointer.dirty = false;
      showTip(pick(pointer.ndc), pointer.x, pointer.y);
    }
  }
  renderer.render(scene, camera);
});

// ---------- start ----------
async function init() {
  try {
    const res = await fetch('/api/info');
    state.info = await res.json();
    if (!res.ok) throw new Error(state.info.error);
  } catch (e) {
    return status(`Could not reach the server: ${e.message}`, true);
  }
  const info = state.info;
  $('file').textContent = info.file;
  $('file').title = info.file;
  document.title = `${info.file} · 3D BAM Explorer`;
  const list = document.createElement('datalist');
  list.id = 'contigs';
  list.innerHTML = info.contigs.slice(0, 500).map((c) => `<option value="${esc(c.name)}">`).join('');
  document.body.append(list);
  $('region').setAttribute('list', 'contigs');

  let r = null;
  try {
    if (location.hash.length > 1) r = parseRegion(decodeURIComponent(location.hash.slice(1)));
  } catch { /* ignore a stale hash */ }
  r ??= info.start ?? window1(info.contigs[0].name, width() / 2, width());
  load(r.chrom, r.start, r.end);
}
init();
