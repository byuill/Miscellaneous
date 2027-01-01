// The river solver of river.py, for one case at a time. Lengths in metres, flows in m3/s.
(function (root) {
  const G = 9.81;
  function unpack(d) {
    const raw = s => { const b = atob(s), a = new Uint8Array(b.length); for (let i = 0; i < b.length; i++) a[i] = b.charCodeAt(i); return a.buffer; };
    const f = k => new Float32Array(raw(d[k])), R = { n: d.n, dx: d.dx, low: d.low, L: d.levels, set: d.set, outlets: d.outlets, mile: f('mile'), landWest: f('landWest'), landEast: f('landEast'), tilt: f('tilt'), lon: f('lon'), lat: f('lat') };
    const grow = (k, m) => { const a = new Uint16Array(raw(d[k])), top = f(m), out = new Float64Array(a.length); for (let i = 0; i < a.length; i++) out[i] = a[i] / 65535 * top[Math.floor(i / d.levels)]; return out; };
    R.K = grow('K', 'Kmax'); R.A = grow('A', 'Amax'); const al = new Uint8Array(raw(d.alpha)); R.alpha = Float64Array.from(al, v => 1 + v / 100);
    for (const k of ['west', 'east']) R[k] = Float64Array.from(new Int16Array(raw(d[k])), v => v === -32768 ? NaN : v / 100);
    return R;
  }
  const near = (R, mile) => { let a = 0, b = R.n - 1; while (b - a > 1) { const m = (a + b) >> 1; if (R.mile[m] > mile) b = m; else a = m; } return mile - R.mile[a] <= R.mile[b] - mile ? a : b; };

  function arrange(R, list) {
    return list.map(c => { const i = Math.max(near(R, c.mile), 1), land = (c.side === 'west' ? R.landWest : R.landEast)[i]; let crowd = 0;
      for (const o of list) if (o.side === c.side) crowd += o.width * Math.exp(-Math.abs(near(R, o.mile) - i) * R.dx / R.set.apart);
      return { i, width: c.width, land, crowd }; });
  }
  function through(s, h, c) {
    if (!(c.width > 0)) return 0;
    return Math.min(s.weir * c.width * Math.max(h - c.land, 0) ** 1.5, s.spread * c.width * c.crowd ** (s.spread_power - 1) * Math.max(h - c.land - s.back, 0) ** (5 / 3));
  }
  function climb(R, mouth, top, W, share, out, H, Q, take) {
    const s = R.set, L = R.L; let q = mouth, h = s.gulf + s.gulf_rise * q / 1e4, k0 = 0, t = 0;
    const at = (i, x) => { let y = x - R.low; y = y < 0 ? 0 : y > L - 1.001 ? L - 1.001 : y; const j = Math.floor(y); t = y - j; k0 = i * L + j; }, look = a => a[k0] * (1 - t) + a[k0 + 1] * t;
    const ease = (q, i) => (q / 25000) ** s.ease * Math.min(q / (top * share[i]), 1) ** s.clog;
    at(0, h); let K = look(R.K) * ease(q, 0), A = look(R.A), v = look(R.alpha) * (q / A) ** 2 / 2 / G; H[0] = h; Q[0] = q; take.fill(0);
    for (let i = 1; i < R.n; i++) {
      const e = h + v, c = ease(q, i); let x = h + R.dx * (q / K) ** 2, K2 = 0, A2 = 0, v2 = 0;
      for (let n = 0; n < 5; n++) { at(i, x); K2 = look(R.K) * c; A2 = look(R.A); v2 = look(R.alpha) * (q / A2) ** 2 / 2 / G; const d = v2 - v; x += .9 * (e + (2 * q / (K + K2)) ** 2 * R.dx + (d < 0 ? -d * s.loss[0] : d * s.loss[1]) - v2 - x); }
      h = x; K = K2; A = A2; v = v2; H[i] = h; let extra = 0;
      if (out[i]) for (const f of out[i]) extra += q * f / (1 - f);
      for (let j = 0; j < W.length; j++) if (W[j].i === i) { take[j] = through(s, h, W[j]); extra += take[j]; }
      if (extra > 0) { const r = ((q + extra) / q) ** 2; h += v - v * r; v *= r; q += extra; at(i, h); K = look(R.K) * ease(q, i); A = look(R.A); }
      Q[i] = q;
    }
    return q;
  }
  function solve(R, flow, list) {
    const W = arrange(R, list), share = new Float64Array(R.n).fill(1), out = {}; let keep = 1;
    for (const [m, f] of R.outlets) { const k = near(R, m); (out[k] = out[k] || []).push(f); for (let i = 0; i < k; i++) share[i] *= 1 - f; keep *= 1 - f; }
    const H = new Float64Array(R.n), Q = new Float64Array(R.n), take = new Float64Array(W.length), f = x => climb(R, x, flow, W, share, out, H, Q, take) - flow;
    let a = 50, b = flow * keep * 1.02 + 50, fa = f(a), fb = f(b), x = b, fx = fb;
    for (let n = 0; n < 25 && Math.abs(fx) > .5; n++) { x = b - fb * (b - a) / (fb - fa); fx = f(x); if (Math.sign(fx) === Math.sign(fb)) fa /= 2; else { a = b; fa = fb; } b = x; fb = fx; }
    const w = new Float64Array(R.n), e = new Float64Array(R.n);
    for (let i = 0; i < R.n; i++) { let y = Math.min(Math.max(H[i] - R.low, 0), R.L - 1.001); const j = Math.floor(y), k = i * R.L + j, t = y - j, u = Q[i] / (R.A[k] * (1 - t) + R.A[k + 1] * t), d = u * u * R.tilt[i] / 2; w[i] = H[i] - d; e[i] = H[i] + d; }
    return { level: H, flow: Q, take, westBank: w, eastBank: e, miss: Math.abs(fx) };
  }
  root.RiverSolver = { unpack, solve, near };
})(typeof window === 'undefined' ? globalThis : window);
