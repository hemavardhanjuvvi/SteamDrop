// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// The same model as steamdrop/surface.py and steamdrop/wall.py, small enough to run live in a page.
// tests/test_demo.py checks it against the Python code.
(function (root) {
  "use strict";
  const G = 9.80665;
  // Saturated water at 100 degC, from CoolProp.
  const STEAM = {"temperature": 373.15, "liquid_density": 958.3491, "vapour_density": 0.5981698, "latent_heat": 2256404.0, "conductivity": 0.6772105, "viscosity": 0.000281582, "surface_tension": 0.05892059, "gas_constant": 461.5231};

  function surface(o) {
    const f = STEAM, rad = Math.PI / 180;
    const p = Object.assign({ subcooling: 2, advancing: 95, receding: 85, sites: 3e8, jump: Infinity }, o);
    const ca = Math.cos(p.advancing * rad), cr = Math.cos(p.receding * rad);
    const c = (ca + cr) / 2, th = Math.acos(c), s = Math.sin(th);
    const hi = 2 / Math.sqrt(2 * Math.PI * f.gas_constant * f.temperature) * f.vapour_density * f.latent_heat ** 2 / f.temperature;
    const rl = f.liquid_density * f.latent_heat;
    return Object.assign(p, {
      c, s, theta: th,
      cap: Math.PI / 3 * (1 - c) ** 2 * (2 + c),
      critical: 2 * f.temperature * f.surface_tension / (rl * p.subcooling),
      departure: Math.sqrt(6 * (cr - ca) * s * f.surface_tension / (Math.PI * (2 - 3 * c + c ** 3) * f.liquid_density * G)),
      a1: p.subcooling / (rl * (1 - c) ** 2 * (2 + c)),
      a2: th / (4 * f.conductivity * s),
      a3: 1 / (2 * hi * (1 - c)),
      rl,
      film: (h) => 0.943 * (f.liquid_density * (f.liquid_density - f.vapour_density) * G * f.latent_heat * f.conductivity ** 3 /
        (f.viscosity * h * p.subcooling)) ** 0.25 * p.subcooling,
      rose(r) { return (r / this.departure) ** (-2 / 3) / (3 * Math.PI * r * r * this.departure); },
    });
  }

  function random(seed) { // mulberry32
    let a = seed >>> 0;
    return () => { a = (a + 0x6d2b79f5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  }

  class Wall {
    constructor(s, size, seed = 1, dt = 0) {
      const u = random(seed), n = Math.max(10, Math.round(s.sites * size * size));
      this.s = s; this.size = size; this.time = 0; this.n = 0;
      this.sx = Float64Array.from({ length: n }, () => u() * size);
      this.sy = Float64Array.from({ length: n }, () => u() * size);
      this.x = new Float64Array(2 * n + 16); this.y = new Float64Array(2 * n + 16); this.r = new Float64Array(2 * n + 16);
      this.next = new Int32Array(2 * n + 16);
      const re = 0.5 / Math.sqrt(s.sites);
      this.dt = dt || 0.1 * re * (s.a2 * re / 2 + s.a3) / s.a1;
      this.n0 = 1 << Math.max(2, Math.ceil(Math.log2(Math.sqrt(n))));
      this.levels = Math.log2(this.n0) + 1;
      this.off = [0];
      for (let k = 0; k < this.levels; k++) this.off.push(this.off[k] + (this.n0 >> k) ** 2);
      this.head = new Int32Array(this.off[this.levels]); this.count = new Int32Array(this.levels);
      this.condensed = 0; this.shed = 0; this.slid = 0; this.jumped = 0; this.merged = 0;
      this.events = []; // drops that left, for drawing
    }
    reach(r) { return this.s.c > 0 ? r * this.s.s : r; }
    level(r) { const d = 2 * this.reach(r); let l = 0; while (l < this.levels - 1 && this.size / (this.n0 >> l) < d) l++; return l; }
    insert(i) {
      const l = this.level(this.r[i]), n = this.n0 >> l;
      const cx = Math.min(Math.floor(this.x[i] / this.size * n), n - 1);
      const cy = Math.min(Math.max(Math.floor(this.y[i] / this.size * n), 0), n - 1);
      const c = this.off[l] + cy * n + cx;
      this.next[i] = this.head[c]; this.head[c] = i; this.count[l]++;
    }
    find(px, py, pr, me) {
      const { size, s, x, y, r } = this;
      for (let l = this.level(pr); l < this.levels; l++) {
        if (!this.count[l]) continue;
        const n = this.n0 >> l;
        const cx = Math.min(Math.floor(px / size * n), n - 1), cy = Math.min(Math.max(Math.floor(py / size * n), 0), n - 1);
        const wide = n >= 3;
        for (let a = wide ? -1 : 0; a < (wide ? 2 : n); a++) {
          const gx = wide ? (cx + a + n) % n : a;
          for (let gy = Math.max(cy - 1, 0); gy <= Math.min(cy + 1, n - 1); gy++) {
            for (let j = this.head[this.off[l] + gy * n + gx]; j >= 0; j = this.next[j]) {
              if (j === me || r[j] <= 0) continue;
              let dx = px - x[j]; dx -= size * Math.round(dx / size);
              const dy = py - y[j], d2 = dx * dx + dy * dy, sum = pr + r[j];
              if (s.c > 0 ? d2 < (sum * s.s) ** 2 : d2 + (s.c * (pr - r[j])) ** 2 < sum * sum) return j;
            }
          }
        }
      }
      return -1;
    }
    compact() {
      let m = 0;
      for (let i = 0; i < this.n; i++) if (this.r[i] > 0) { this.x[m] = this.x[i]; this.y[m] = this.y[i]; this.r[m++] = this.r[i]; }
      this.n = m; this.head.fill(-1); this.count.fill(0);
      for (let i = 0; i < m; i++) this.insert(i);
    }
    step() {
      const { s, x, y, r, size, dt } = this, rc = s.critical;
      for (let i = 0; i < this.n; i++) {
        const before = r[i], k = before < 30 * rc ? 8 : 1;
        for (let q = 0; q < k; q++) {
          const a = r[i]; let mid = a;
          for (let z = 0; z < 2; z++) {
            const b = s.a2 * a * a / 2 + s.a3 * a + s.a1 * dt / k * (1 - rc / Math.max(mid, 1.0000001 * rc));
            r[i] = (Math.sqrt(s.a3 * s.a3 + 2 * s.a2 * b) - s.a3) / s.a2; mid = 0.5 * (a + r[i]);
          }
        }
        this.condensed += r[i] ** 3 - before ** 3;
      }
      for (let again = true; again;) {
        again = false; this.compact();
        for (let i = 0; i < this.n; i++) {
          if (r[i] <= 0) continue;
          const j = this.find(x[i], y[i], r[i], i);
          if (j < 0) continue;
          again = true; this.merged++;
          const a = r[i] ** 3, b = r[j] ** 3, w = a / (a + b), jumps = Math.min(r[i], r[j]) > s.jump;
          let dx = x[i] - x[j]; dx -= size * Math.round(dx / size);
          x[j] = (x[j] + w * dx + size) % size; y[j] += w * (y[i] - y[j]); r[j] = Math.cbrt(a + b); r[i] = 0;
          if (jumps) { this.shed += a + b; this.jumped++; this.events.push({ kind: "jump", x: x[j], y: y[j], r: r[j], t: this.time }); r[j] = 0; }
        }
      }
      let slid = false;
      for (let i = 0; i < this.n; i++) {
        if (r[i] <= s.departure) continue;
        slid = true;
        let v = r[i] ** 3; const r0 = r[i];
        const path = []; for (let j = 0; j < this.n; j++) if (j !== i && r[j] > 0 && y[j] < y[i]) path.push(j);
        path.sort((p, q) => y[q] - y[p]);
        for (const j of path) {
          let dx = x[i] - x[j]; dx -= size * Math.round(dx / size);
          if (Math.abs(dx) < this.reach(Math.cbrt(v)) + this.reach(r[j])) { v += r[j] ** 3; r[j] = 0; }
        }
        this.shed += v; this.slid++; this.events.push({ kind: "slide", x: x[i], y: y[i], r: r0, end: Math.cbrt(v), t: this.time }); r[i] = 0;
      }
      if (slid) this.compact();
      const r0 = 1.01 * rc;
      for (let k = 0; k < this.sx.length && this.n < x.length; k++) {
        if (this.find(this.sx[k], this.sy[k], r0, -1) >= 0) continue;
        x[this.n] = this.sx[k]; y[this.n] = this.sy[k]; r[this.n] = r0; this.insert(this.n++); this.condensed += r0 ** 3;
      }
      this.time += dt;
    }
    held() { let v = 0; for (let i = 0; i < this.n; i++) v += this.r[i] ** 3; return v; }
    coverage() { let a = 0; for (let i = 0; i < this.n; i++) a += this.reach(this.r[i]) ** 2; return Math.PI * a / this.size ** 2; }
    flux(volume, seconds) { return this.s.cap * volume * this.s.rl / (seconds * this.size ** 2); }
  }
  root.SteamDrop = { surface, Wall };
  if (typeof module !== "undefined") module.exports = root.SteamDrop;
})(typeof window !== "undefined" ? window : globalThis);
