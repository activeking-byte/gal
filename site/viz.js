/* ---------- figure interattive (.viz[data-viz]) ----------
   Piano cartesiano in SVG con vettori trascinabili; ogni figura ridisegna tutto a ogni movimento. */
const SVGNS = 'http://www.w3.org/2000/svg';
const VIZ = {};
function piano(el, R = 5) {
  const W = 300, u = W / (2 * R);
  const svg = document.createElementNS(SVGNS, 'svg');
  svg.setAttribute('viewBox', `0 0 ${W} ${W}`);
  svg.setAttribute('class', 'viz-svg');
  el.appendChild(svg);
  const out = document.createElement('p'); out.className = 'viz-out'; el.appendChild(out);
  const X = x => W / 2 + x * u, Y = y => W / 2 - y * u;
  const g = { svg, out, R, X, Y };
  const strato = document.createElementNS(SVGNS, 'g'); svg.appendChild(strato);
  const add = (tag, at, testo) => {
    const n = document.createElementNS(SVGNS, tag);
    for (const k in at) n.setAttribute(k, at[k]);
    if (testo != null) n.textContent = testo;
    strato.appendChild(n); return n;
  };
  g.pulisci = () => {
    strato.replaceChildren();
    for (let i = -R; i <= R; i++) {
      add('line', { x1: X(i), y1: 0, x2: X(i), y2: W, class: i ? 'gr' : 'ax' });
      add('line', { x1: 0, y1: Y(i), x2: W, y2: Y(i), class: i ? 'gr' : 'ax' });
    }
  };
  g.linea = (a, b, cls) => add('line', { x1: X(a[0]), y1: Y(a[1]), x2: X(b[0]), y2: Y(b[1]), class: cls });
  g.retta = (d, cls, p0 = [0, 0]) => {
    const k = 3 * R / Math.max(1e-9, Math.hypot(d[0], d[1]));
    g.linea([p0[0] - k * d[0], p0[1] - k * d[1]], [p0[0] + k * d[0], p0[1] + k * d[1]], cls);
  };
  g.freccia = (da, a, cls, etich) => {
    g.linea(da, a, 'v ' + cls);
    const dx = a[0] - da[0], dy = a[1] - da[1], l = Math.hypot(dx, dy);
    if (l > 1e-6) {
      const ux = dx / l, uy = dy / l, s = 0.35;
      const p = [[a[0], a[1]], [a[0] - s * ux - s * .5 * uy, a[1] - s * uy + s * .5 * ux], [a[0] - s * ux + s * .5 * uy, a[1] - s * uy - s * .5 * ux]];
      add('polygon', { points: p.map(q => X(q[0]) + ',' + Y(q[1])).join(' '), class: 'pt ' + cls });
    }
    if (etich) add('text', { x: X(a[0]) + 6, y: Y(a[1]) - 6, class: 'lb ' + cls }, etich);
  };
  g.poligono = (pts, cls) => add('polygon', { points: pts.map(q => X(q[0]) + ',' + Y(q[1])).join(' '), class: cls });
  g.punto = (p, cls, etich) => {
    add('circle', { cx: X(p[0]), cy: Y(p[1]), r: 4, class: cls });
    if (etich) add('text', { x: X(p[0]) + 6, y: Y(p[1]) - 6, class: 'lb ' + cls }, etich);
  };
  /* maniglia trascinabile: si muove a passi di 0.5 */
  g.maniglia = (v, cls, ridisegna) => {
    const c = document.createElementNS(SVGNS, 'circle');
    c.setAttribute('r', 11); c.setAttribute('class', 'mn ' + cls); svg.appendChild(c);
    const pos = () => { c.setAttribute('cx', X(v[0])); c.setAttribute('cy', Y(v[1])); };
    pos();
    c.addEventListener('pointerdown', e => {
      c.setPointerCapture(e.pointerId); e.preventDefault();
      const muovi = ev => {
        const r = svg.getBoundingClientRect(), s = W / r.width;
        const x = ((ev.clientX - r.left) * s - W / 2) / u, y = (W / 2 - (ev.clientY - r.top) * s) / u;
        const q = t => Math.max(-R, Math.min(R, Math.round(t * 2) / 2));
        v[0] = q(x); v[1] = q(y); pos(); ridisegna();
      };
      const fine = () => { c.removeEventListener('pointermove', muovi); c.removeEventListener('pointerup', fine); };
      c.addEventListener('pointermove', muovi); c.addEventListener('pointerup', fine);
    });
    return c;
  };
  return g;
}
const num = x => { const r = Math.round(x * 100) / 100; return (Object.is(r, -0) ? 0 : r).toString().replace('.', ','); };
const det2 = (a, b) => a[0] * b[1] - a[1] * b[0];

/* base e coordinate: il punto P si raggiunge con c1 passi lungo b1 e c2 lungo b2 */
VIZ.coordinate = el => {
  const b1 = [2, 1], b2 = [-1, 1.5], p = [0, 4], g = piano(el);
  const draw = () => {
    g.pulisci();
    const d = det2(b1, b2);
    if (Math.abs(d) < 1e-9) {
      if (b1[0] || b1[1] || b2[0] || b2[1]) g.retta(b1[0] || b1[1] ? b1 : b2, 'span');
      g.freccia([0, 0], b1, 'c1', 'b₁'); g.freccia([0, 0], b2, 'c2', 'b₂'); g.punto(p, 'cp', 'P');
      g.out.innerHTML = '<b class="no">Non è una base:</b> b₁ e b₂ stanno sulla stessa retta, da lì non si esce.';
      return;
    }
    for (let i = -12; i <= 12; i++) {
      g.linea([i * b1[0] - 30 * b2[0], i * b1[1] - 30 * b2[1]], [i * b1[0] + 30 * b2[0], i * b1[1] + 30 * b2[1]], 'gb');
      g.linea([i * b2[0] - 30 * b1[0], i * b2[1] - 30 * b1[1]], [i * b2[0] + 30 * b1[0], i * b2[1] + 30 * b1[1]], 'gb');
    }
    const c1 = det2(p, b2) / d, c2 = det2(b1, p) / d;
    const m = [c1 * b1[0], c1 * b1[1]];
    g.freccia([0, 0], m, 'c1 tr'); g.freccia(m, p, 'c2 tr');
    g.freccia([0, 0], b1, 'c1', 'b₁'); g.freccia([0, 0], b2, 'c2', 'b₂'); g.punto(p, 'cp', 'P');
    g.out.innerHTML = `P = <b class="c1">${num(c1)}</b>·b₁ + <b class="c2">${num(c2)}</b>·b₂ → coordinate <b>(${num(c1)}, ${num(c2)})</b>`;
  };
  g.maniglia(b1, 'c1', draw); g.maniglia(b2, 'c2', draw); g.maniglia(p, 'cp', draw); draw();
};

/* dipendenza: due vettori del piano */
VIZ.dipendenza = el => {
  const u = [2, 1], v = [1, 2], g = piano(el);
  const draw = () => {
    g.pulisci();
    const d = det2(u, v);
    if (Math.abs(d) < 1e-9) {
      const dir = u[0] || u[1] ? u : v;
      if (dir[0] || dir[1]) g.retta(dir, 'span');
      g.freccia([0, 0], u, 'c1', 'u'); g.freccia([0, 0], v, 'c2', 'v');
      g.out.innerHTML = '<b class="no">Dipendenti:</b> stessa retta. Insieme coprono solo la retta rossa.';
    } else {
      g.poligono([[0, 0], u, [u[0] + v[0], u[1] + v[1]], v], 'par');
      g.freccia([0, 0], u, 'c1', 'u'); g.freccia([0, 0], v, 'c2', 'v');
      g.out.innerHTML = '<b class="si">Indipendenti:</b> direzioni diverse, coprono tutto il piano. Prova a mettere v sulla retta di u.';
    }
  };
  g.maniglia(u, 'c1', draw); g.maniglia(v, 'c2', draw); draw();
};

/* tre vettori del piano: sempre uno di troppo */
VIZ.troppi = el => {
  const a = [2, 0.5], b = [0.5, 2], c = [-1.5, 1.5], g = piano(el);
  const draw = () => {
    g.pulisci();
    const d = det2(a, b);
    g.freccia([0, 0], a, 'c1', 'a'); g.freccia([0, 0], b, 'c2', 'b'); g.freccia([0, 0], c, 'cp', 'c');
    if (Math.abs(d) < 1e-9) { g.out.innerHTML = 'a e b sono già sulla stessa retta: di troppo ce n\'è più di uno.'; return; }
    const x = det2(c, b) / d, y = det2(a, c) / d;
    const m = [x * a[0], x * a[1]];
    g.freccia([0, 0], m, 'c1 tr'); g.freccia(m, c, 'c2 tr');
    g.out.innerHTML = `c = <b class="c1">${num(x)}</b>·a + <b class="c2">${num(y)}</b>·b: muovi c dove vuoi, si costruisce sempre con a e b.`;
  };
  g.maniglia(a, 'c1', draw); g.maniglia(b, 'c2', draw); g.maniglia(c, 'cp', draw); draw();
};

function viz(root) {
  $$('.viz[data-viz]', root).forEach(el => {
    if (el.dataset.pronta || !VIZ[el.dataset.viz]) return;
    el.dataset.pronta = '1'; VIZ[el.dataset.viz](el);
  });
}
