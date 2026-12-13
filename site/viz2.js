/* ---------- altre figure interattive (usano piano(), num(), det2() di viz.js) ---------- */

/* cursore numerico sotto la figura */
function cursore(el, nome, min, max, passo, val, cambia) {
  let box = el.querySelector('.viz-cur');
  if (!box) { box = document.createElement('div'); box.className = 'viz-cur'; el.appendChild(box); }
  const l = document.createElement('label');
  l.innerHTML = `<span>${nome}</span><input type="range" min="${min}" max="${max}" step="${passo}" value="${val}"><output>${num(val)}</output>`;
  box.appendChild(l);
  const inp = l.querySelector('input'), out = l.querySelector('output');
  inp.addEventListener('input', () => { out.textContent = num(+inp.value); cambia(+inp.value); });
  return inp;
}
const parall = (a, b) => Math.abs(det2(a, b)) < 1e-9;
const nullo = v => Math.abs(v[0]) < 1e-9 && Math.abs(v[1]) < 1e-9;
const prodS = (a, b) => a[0] * b[0] + a[1] * b[1];
const per = (k, v) => [k * v[0], k * v[1]];
const piu = (a, b) => [a[0] + b[0], a[1] + b[1]];
const vstr = v => `(${num(v[0])}, ${num(v[1])})`;
/* scrive una somma di termini come la si scrive a mano: [[1,'x'],[-1,'y'],[3,'']] -> "x − y + 3" */
function poli(termini) {
  let out = '';
  for (const [c, m] of termini) {
    if (Math.abs(c) < 1e-9) continue;
    const a = Math.abs(c), segno = c < 0 ? (out ? ' − ' : '−') : (out ? ' + ' : '');
    out += segno + (m && Math.abs(a - 1) < 1e-9 ? '' : num(a)) + m;
  }
  return out || '0';
}

/* span: combinazione a·u + b·v */
VIZ.span = el => {
  const u = [2, 1], v = [-1, 1.5], k = { a: 1, b: 1 }, g = piano(el);
  const draw = () => {
    g.pulisci();
    const w = piu(per(k.a, u), per(k.b, v));
    if (nullo(u) && nullo(v)) g.out.innerHTML = 'Lo span di vettori nulli è solo l\'origine.';
    else if (parall(u, v)) { g.retta(nullo(u) ? v : u, 'span'); g.out.innerHTML = '<b class="no">Span = una retta</b> (in rosso): i due vettori sono allineati.'; }
    else { g.poligono([[-9, -9], [9, -9], [9, 9], [-9, 9]], 'par'); g.out.innerHTML = '<b class="si">Span = tutto il piano</b>: muovendo a e b si raggiunge ogni punto.'; }
    g.freccia([0, 0], per(k.a, u), 'c1 tr'); g.freccia(per(k.a, u), w, 'c2 tr');
    g.freccia([0, 0], u, 'c1', 'u'); g.freccia([0, 0], v, 'c2', 'v'); g.punto(w, 'cp', 'a·u+b·v');
    g.out.innerHTML += `<br>${num(k.a)}·u + ${num(k.b)}·v = ${vstr(w)}`;
  };
  g.maniglia(u, 'c1', draw); g.maniglia(v, 'c2', draw);
  cursore(el, 'a', -3, 3, .25, 1, x => { k.a = x; draw(); });
  cursore(el, 'b', -3, 3, .25, 1, x => { k.b = x; draw(); });
  draw();
};

/* sistema 2x2: due rette */
VIZ.sistema2 = el => {
  const c = { a: 1, b: 1, e: 3, c: 1, d: -1, f: 1 }, g = piano(el);
  const rettaEq = (a, b, e, cls) => {
    if (Math.abs(a) < 1e-9 && Math.abs(b) < 1e-9) return;
    const p0 = per(e / (a * a + b * b), [a, b]);
    g.retta([-b, a], cls, p0);
  };
  const draw = () => {
    g.pulisci();
    rettaEq(c.a, c.b, c.e, 'v c1'); rettaEq(c.c, c.d, c.f, 'v c2');
    const D = c.a * c.d - c.b * c.c;
    const eq = `${poli([[c.a, 'x'], [c.b, 'y']])} = ${num(c.e)} &nbsp;e&nbsp; ${poli([[c.c, 'x'], [c.d, 'y']])} = ${num(c.f)}`;
    if (Math.abs(D) > 1e-9) {
      const x = (c.e * c.d - c.b * c.f) / D, y = (c.a * c.f - c.e * c.c) / D;
      g.punto([x, y], 'cp', vstr([x, y]));
      g.out.innerHTML = `${eq}<br><b class="si">Una sola soluzione</b>: le rette si incontrano in ${vstr([x, y])}.`;
    } else {
      const comp = Math.abs(c.a * c.f - c.e * c.c) < 1e-9 && Math.abs(c.b * c.f - c.e * c.d) < 1e-9;
      g.out.innerHTML = `${eq}<br>` + (comp ? '<b class="si">Infinite soluzioni</b>: le rette coincidono (rango 1 = rango della completa).' : '<b class="no">Nessuna soluzione</b>: rette parallele distinte (rango 1, completa rango 2).');
    }
  };
  for (const [k, n] of [['a', 'a₁'], ['b', 'b₁'], ['e', 'c₁'], ['c', 'a₂'], ['d', 'b₂'], ['f', 'c₂']]) cursore(el, n, -4, 4, .5, c[k], x => { c[k] = x; draw(); });
  draw();
};

/* applicazione lineare del piano: colonne = immagini di e1, e2 */
VIZ.mappa = el => {
  const c1 = [1.5, 0.5], c2 = [-0.5, 1], g = piano(el);
  const draw = () => {
    g.pulisci();
    for (let i = -6; i <= 6; i++) {
      g.linea(piu(per(i, c1), per(-8, c2)), piu(per(i, c1), per(8, c2)), 'gb');
      g.linea(piu(per(i, c2), per(-8, c1)), piu(per(i, c2), per(8, c1)), 'gb');
    }
    const d = det2(c1, c2);
    const casa = [[1, 0], [1, 1], [0.5, 1.6], [0, 1], [0, 0]].map(p => piu(per(p[0], c1), per(p[1], c2)));
    g.poligono(casa, 'par');
    g.freccia([0, 0], c1, 'c1', 'L(e₁)'); g.freccia([0, 0], c2, 'c2', 'L(e₂)');
    const M = `A = [${num(c1[0])} ${num(c2[0])}; ${num(c1[1])} ${num(c2[1])}], det A = ${num(d)}`;
    if (Math.abs(d) > 1e-9) g.out.innerHTML = `${M}<br><b class="si">Invertibile</b>: la griglia si deforma ma copre ancora tutto il piano; nucleo = {0}.`;
    else {
      if (nullo(c1) && nullo(c2)) { g.out.innerHTML = `${M}<br><b class="no">Mappa nulla</b>: tutto il piano va in 0, il nucleo è tutto il piano.`; return; }
      const im = nullo(c1) ? c2 : c1;
      const ker = nullo(c1) ? [1, 0] : nullo(c2) ? [0, 1] : [-prodS(c2, c1) / prodS(c1, c1), 1];
      g.retta(im, 'span'); g.retta(ker, 'ker');
      g.out.innerHTML = `${M}<br><b class="no">Non invertibile</b>: tutto il piano viene schiacciato sull'immagine (rosso); i vettori della retta tratteggiata (nucleo) finiscono in 0.`;
    }
  };
  g.maniglia(c1, 'c1', draw); g.maniglia(c2, 'c2', draw); draw();
};

/* cambio di base: lo stesso punto in due sistemi di coordinate */
VIZ.cambio = el => {
  const b1 = [1, 1], b2 = [-1, 1], p = [2, 3], g = piano(el);
  const draw = () => {
    g.pulisci();
    const d = det2(b1, b2);
    if (Math.abs(d) < 1e-9) { g.freccia([0, 0], b1, 'c1', 'b₁'); g.freccia([0, 0], b2, 'c2', 'b₂'); g.out.innerHTML = '<b class="no">b₁, b₂ allineati: non è una base.</b>'; return; }
    for (let i = -10; i <= 10; i++) {
      g.linea(piu(per(i, b1), per(-12, b2)), piu(per(i, b1), per(12, b2)), 'gb');
      g.linea(piu(per(i, b2), per(-12, b1)), piu(per(i, b2), per(12, b1)), 'gb');
    }
    const c1 = det2(p, b2) / d, c2 = det2(b1, p) / d;
    g.linea([p[0], 0], p, 'tr c0'); g.linea([0, p[1]], p, 'tr c0');
    g.freccia([0, 0], per(c1, b1), 'c1 tr'); g.freccia(per(c1, b1), p, 'c2 tr');
    g.freccia([0, 0], b1, 'c1', 'b₁'); g.freccia([0, 0], b2, 'c2', 'b₂'); g.punto(p, 'cp', 'P');
    g.out.innerHTML = `Coordinate canoniche di P: <b>${vstr(p)}</b> &nbsp;·&nbsp; rispetto a b₁, b₂: <b>${vstr([c1, c2])}</b><br>
      S = [b₁|b₂] = [${num(b1[0])} ${num(b2[0])}; ${num(b1[1])} ${num(b2[1])}]: canoniche = S · nuove.`;
  };
  g.maniglia(b1, 'c1', draw); g.maniglia(b2, 'c2', draw); g.maniglia(p, 'cp', draw); draw();
};

/* retta r0 + t a: si trascinano r0 e la punta di a (applicato in r0) */
VIZ.retta = el => {
  const r0 = [1, -1], tip = [2, 0.5], k = { t: 1 }, g = piano(el);
  const draw = () => {
    g.pulisci();
    const a = [tip[0] - r0[0], tip[1] - r0[1]];
    if (!nullo(a)) g.retta(a, 'span', r0);
    const P = piu(r0, per(k.t, a));
    g.freccia(r0, P, 'c2 tr'); g.freccia([0, 0], r0, 'c1', 'r₀'); g.freccia(r0, tip, 'c2', 'a'); g.punto(P, 'cp', 'P(t)');
    g.out.innerHTML = nullo(a) ? '<b class="no">a = 0: non è una retta, è un punto.</b>'
      : `a = ${vstr(a)}, P(${num(k.t)}) = r₀ + ${num(k.t)}·a = ${vstr(P)}. Al variare di t il punto percorre tutta la retta.`;
  };
  g.maniglia(r0, 'c1', draw); g.maniglia(tip, 'c2', draw);
  cursore(el, 't', -3, 3, .25, 1, x => { k.t = x; draw(); });
  draw();
};

/* determinante come area con segno */
VIZ.det = el => {
  const u = [2, 0.5], v = [0.5, 2], g = piano(el);
  const draw = () => {
    g.pulisci();
    const d = det2(u, v);
    g.poligono([[0, 0], u, piu(u, v), v], d >= 0 ? 'par' : 'par neg');
    g.freccia([0, 0], u, 'c1', 'u'); g.freccia([0, 0], v, 'c2', 'v');
    g.out.innerHTML = `det[u|v] = ${num(u[0])}·${num(v[1])} − ${num(u[1])}·${num(v[0])} = <b>${num(d)}</b>. ` +
      (Math.abs(d) < 1e-9 ? '<b class="no">Zero</b>: u e v allineati, il parallelogramma è schiacciato.'
        : d > 0 ? 'Area = |det|; segno + : da u a v si gira in senso antiorario.' : 'Area = |det|; segno − : da u a v si gira in senso orario (orientazione invertita).');
  };
  g.maniglia(u, 'c1', draw); g.maniglia(v, 'c2', draw); draw();
};

/* autovettori: v e Av */
VIZ.autovettori = el => {
  const A = { a: 2, b: 1, c: 1, d: 2 }, v = [1, 0], g = piano(el);
  const draw = () => {
    g.pulisci();
    const tr = A.a + A.d, de = A.a * A.d - A.b * A.c, D = tr * tr - 4 * de;
    if (D >= -1e-9) {
      for (const l of [(tr + Math.sqrt(Math.max(0, D))) / 2, (tr - Math.sqrt(Math.max(0, D))) / 2]) {
        const dir = Math.abs(A.b) > 1e-9 ? [A.b, l - A.a] : (Math.abs(A.c) > 1e-9 ? [l - A.d, A.c] : null);
        if (dir) g.retta(dir, 'auto');
        else { g.retta([1, 0], 'auto'); g.retta([0, 1], 'auto'); }
      }
    }
    const Av = [A.a * v[0] + A.b * v[1], A.c * v[0] + A.d * v[1]];
    g.freccia([0, 0], Av, 'c2', 'Av'); g.freccia([0, 0], v, 'c1', 'v');
    const ok = !nullo(v) && parall(v, Av);
    const lam = ok ? (Math.abs(v[0]) > 1e-9 ? Av[0] / v[0] : Av[1] / v[1]) : null;
    g.out.innerHTML = (ok ? `<b class="si">v è un autovettore</b>: Av = ${num(lam)}·v (autovalore ${num(lam)}).`
      : 'Av punta in un\'altra direzione: v non è un autovettore. Porta v su una retta verde.') +
      (D < -1e-9 ? '<br><b class="no">Nessun autovalore reale</b>: A ruota ogni direzione.' : '');
  };
  g.maniglia(v, 'c1', draw);
  for (const k of ['a', 'b', 'c', 'd']) cursore(el, k, -3, 3, .5, A[k], x => { A[k] = x; draw(); });
  draw();
};

/* proiezione ortogonale di v sulla retta di w */
VIZ.proiezione = el => {
  const v = [1, 3], w = [3, 1], g = piano(el);
  const draw = () => {
    g.pulisci();
    if (nullo(w)) { g.out.innerHTML = 'w = 0: non c\'è una retta su cui proiettare.'; return; }
    g.retta(w, 'span');
    const k = prodS(v, w) / prodS(w, w), p = per(k, w);
    g.freccia([0, 0], p, 'cp', 'p'); g.freccia(p, v, 'tr c0', 'v − p');
    g.freccia([0, 0], w, 'c2', 'w'); g.freccia([0, 0], v, 'c1', 'v');
    g.out.innerHTML = `p = (⟨v,w⟩ / ⟨w,w⟩)·w = (${num(prodS(v, w))} / ${num(prodS(w, w))})·w = ${vstr(p)}. ` +
      `⟨v − p, w⟩ = ${num(prodS([v[0] - p[0], v[1] - p[1]], w))}: il resto è ortogonale a w.`;
  };
  g.maniglia(v, 'c1', draw); g.maniglia(w, 'c2', draw); draw();
};

/* Gram-Schmidt su due vettori */
VIZ.gram = el => {
  const v1 = [2, 1], v2 = [1, 2.5], g = piano(el);
  const draw = () => {
    g.pulisci();
    if (nullo(v1) || parall(v1, v2)) { g.freccia([0, 0], v1, 'c1', 'v₁'); g.freccia([0, 0], v2, 'c2', 'v₂'); g.out.innerHTML = '<b class="no">v₁, v₂ dipendenti</b>: w₂ = 0, Gram-Schmidt si ferma.'; return; }
    const k = prodS(v2, v1) / prodS(v1, v1), p = per(k, v1), w2 = [v2[0] - p[0], v2[1] - p[1]];
    g.linea(p, v2, 'tr c0');
    g.freccia([0, 0], p, 'tr c1');
    const n1 = Math.hypot(...v1), n2 = Math.hypot(...w2);
    g.freccia([0, 0], per(1 / n1, v1), 'cp', 'u₁'); g.freccia([0, 0], per(1 / n2, w2), 'cp', 'u₂');
    g.freccia([0, 0], w2, 'c2', 'w₂');
    g.freccia([0, 0], v1, 'c1', 'v₁ = w₁'); g.freccia([0, 0], v2, 'c2 tr', 'v₂');
    g.out.innerHTML = `w₂ = v₂ − (⟨v₂,w₁⟩/⟨w₁,w₁⟩)·w₁ = ${vstr(w2)}: si toglie a v₂ la sua ombra su w₁. Dividendo per le lunghezze: base ortonormale u₁, u₂ (viola).`;
  };
  g.maniglia(v1, 'c1', draw); g.maniglia(v2, 'c2', draw); draw();
};

/* simmetrica: il cerchio unitario diventa un'ellisse con assi sugli autovettori */
const autoSim = (a, b, c) => {
  const m = (a + c) / 2, r = Math.hypot((a - c) / 2, b);
  const l1 = m + r, l2 = m - r;
  const th = 0.5 * Math.atan2(2 * b, a - c);
  return { l1, l2, e1: [Math.cos(th), Math.sin(th)], e2: [-Math.sin(th), Math.cos(th)] };
};
VIZ.spettrale = el => {
  const S = { a: 2, b: 1, c: 2 }, g = piano(el, 4);
  const draw = () => {
    g.pulisci();
    const n = 72, cer = [], ell = [];
    for (let i = 0; i <= n; i++) {
      const t = 2 * Math.PI * i / n, x = [Math.cos(t), Math.sin(t)];
      cer.push(x); ell.push([S.a * x[0] + S.b * x[1], S.b * x[0] + S.c * x[1]]);
    }
    g.poligono(cer, 'cerchio'); g.poligono(ell, 'par');
    const { l1, l2, e1, e2 } = autoSim(S.a, S.b, S.c);
    g.retta(e1, 'auto'); g.retta(e2, 'auto');
    g.freccia([0, 0], per(l1, e1), 'c1', 'λ₁q₁'); g.freccia([0, 0], per(l2, e2), 'c2', 'λ₂q₂');
    g.out.innerHTML = `A = [${num(S.a)} ${num(S.b)}; ${num(S.b)} ${num(S.c)}] simmetrica: autovalori ${num(l1)} e ${num(l2)}, autovettori <b>ortogonali</b> (rette verdi). ` +
      'A trasforma il cerchio in un\'ellisse con gli assi proprio lungo gli autovettori.';
  };
  for (const k of ['a', 'b', 'c']) cursore(el, k, -3, 3, .25, S[k], x => { S[k] = x; draw(); });
  draw();
};

/* curve di livello: punti dove f(x,y)=0 su una griglia (marching squares semplificato) */
function livello(g, f, cls, R = 5) {
  const N = 90, h = 2 * R / N;
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
    const x = -R + i * h, y = -R + j * h;
    const v = [f(x, y), f(x + h, y), f(x + h, y + h), f(x, y + h)];
    const P = [[x, y], [x + h, y], [x + h, y + h], [x, y + h]], pts = [];
    for (let k = 0; k < 4; k++) {
      const a = v[k], b = v[(k + 1) % 4];
      if ((a < 0) !== (b < 0)) { const t = a / (a - b); const p = P[k], q = P[(k + 1) % 4]; pts.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]); }
    }
    if (pts.length >= 2) g.linea(pts[0], pts[1], cls);
    if (pts.length === 4) g.linea(pts[2], pts[3], cls);
  }
}

/* forma quadratica: curve di livello q = 1, 4, -1, -4 */
VIZ.forma = el => {
  const S = { a: 1, b: 0.5, c: 2 }, g = piano(el, 4);
  const draw = () => {
    g.pulisci();
    const q = (x, y) => S.a * x * x + 2 * S.b * x * y + S.c * y * y;
    for (const k of [1, 4]) livello(g, (x, y) => q(x, y) - k, 'liv pos', 4);
    for (const k of [1, 4]) livello(g, (x, y) => q(x, y) + k, 'liv neg', 4);
    const { l1, l2 } = autoSim(S.a, S.b, S.c), e = 1e-9;
    const tipo = l2 > e ? 'definita positiva' : l1 < -e ? 'definita negativa' : (l1 > e && l2 < -e) ? 'indefinita' : l1 > e ? 'semidefinita positiva' : l2 < -e ? 'semidefinita negativa' : 'nulla';
    g.out.innerHTML = `q(x,y) = ${poli([[S.a, 'x²'], [2 * S.b, 'xy'], [S.c, 'y²']])}, autovalori ${num(l1)} e ${num(l2)}: <b>${tipo}</b>.<br>` +
      'Blu: curve q = 1 e q = 4 · rosso: q = −1 e q = −4.';
  };
  for (const k of ['a', 'b', 'c']) cursore(el, k, -3, 3, .25, S[k], x => { S[k] = x; draw(); });
  draw();
};

/* conica generale */
VIZ.conica = el => {
  const S = { a: 1, b: 0, c: 1, d: 0, e: 0, f: -4 }, g = piano(el);
  const draw = () => {
    g.pulisci();
    const F = (x, y) => S.a * x * x + 2 * S.b * x * y + S.c * y * y + 2 * S.d * x + 2 * S.e * y + S.f;
    livello(g, F, 'v c1');
    const det = S.a * S.c - S.b * S.b;
    const M3 = S.a * (S.c * S.f - S.e * S.e) - S.b * (S.b * S.f - S.e * S.d) + S.d * (S.b * S.e - S.c * S.d);
    let tipo;
    if (Math.abs(M3) < 1e-9) tipo = 'degenere (coppia di rette, una retta, un punto o vuoto)';
    else if (det > 1e-9) tipo = (S.a * M3 < 0) ? 'ellisse' : 'ellisse immaginaria (vuota)';
    else if (det < -1e-9) tipo = 'iperbole';
    else tipo = 'parabola';
    g.out.innerHTML = `${poli([[S.a, 'x²'], [2 * S.b, 'xy'], [S.c, 'y²'], [2 * S.d, 'x'], [2 * S.e, 'y'], [S.f, '']])} = 0: <b>${tipo}</b>. det A = ${num(det)}.`;
  };
  for (const [k, n] of [['a', 'a'], ['b', 'b'], ['c', 'c'], ['d', 'd'], ['e', 'e'], ['f', 'f']]) cursore(el, n, -5, 5, .5, S[k], x => { S[k] = x; draw(); });
  draw();
};

/* ---------- tappa 5: figure a due pannelli (dominio → codominio) ---------- */
function duePiani(el, t1, t2, R1 = 5, R2 = 5) {
  const box = document.createElement('div'); box.className = 'viz-due';
  el.insertBefore(box, el.querySelector('.cap'));
  const pannello = (t, R) => {
    const d = document.createElement('div'); d.innerHTML = `<p class="viz-tit">${t}</p>`; box.appendChild(d);
    const g = piano(d, R); g.out.remove(); return g;
  };
  const g1 = pannello(t1, R1), g2 = pannello(t2, R2);
  const out = document.createElement('p'); out.className = 'viz-out'; el.insertBefore(out, el.querySelector('.cap'));
  return [g1, g2, out];
}

/* schemi a frecce: non iniettiva, non suriettiva, biiettiva */
VIZ.frecce = el => {
  const caso = (x0, tit, frecce, nx, ny, buco) => {
    let s = `<text x="${x0 + 90}" y="18" class="ft">${tit}</text>`;
    s += `<ellipse cx="${x0 + 40}" cy="105" rx="30" ry="70" class="ins"/><ellipse cx="${x0 + 140}" cy="105" rx="30" ry="70" class="ins"/>`;
    s += `<text x="${x0 + 40}" y="194" class="fl">X</text><text x="${x0 + 140}" y="194" class="fl">Y</text>`;
    const yx = i => 105 + (i - (nx - 1) / 2) * 40, yy = i => 105 + (i - (ny - 1) / 2) * 40;
    for (let i = 0; i < nx; i++) s += `<circle cx="${x0 + 40}" cy="${yx(i)}" r="5" class="pd"/>`;
    for (let j = 0; j < ny; j++) s += `<circle cx="${x0 + 140}" cy="${yy(j)}" r="5" class="pd${j === buco ? ' buco' : ''}"/>`;
    for (const [i, j, k] of frecce) {
      const x1 = x0 + 47, y1 = yx(i), x2 = x0 + 131, y2 = yy(j), l = Math.hypot(x2 - x1, y2 - y1), ux = (x2 - x1) / l, uy = (y2 - y1) / l;
      const c = k ? ' ko' : '';
      s += `<line x1="${x1}" y1="${y1}" x2="${x2 - 6 * ux}" y2="${y2 - 6 * uy}" class="fr${c}"/>`;
      s += `<polygon points="${x2},${y2} ${x2 - 9 * ux - 4 * uy},${y2 - 9 * uy + 4 * ux} ${x2 - 9 * ux + 4 * uy},${y2 - 9 * uy - 4 * ux}" class="fp${c}"/>`;
    }
    return s;
  };
  el.insertAdjacentHTML('afterbegin', `<svg class="viz-svg viz-largo" viewBox="0 0 560 205">
    ${caso(0, 'non iniettiva', [[0, 0], [1, 1, 1], [2, 1, 1]], 3, 3, 2)}
    ${caso(190, 'non suriettiva', [[0, 0], [1, 1], [2, 2]], 3, 4, 3)}
    ${caso(380, 'biiettiva', [[0, 1], [1, 0], [2, 2]], 3, 3, -1)}</svg>`);
};

/* linearità: il parallelogramma di u e v va nel parallelogramma di L(u) e L(v) */
VIZ.linearita = el => {
  const u = [2, 0.5], v = [0.5, 2], st = { lin: true };
  const L = p => [p[0] - p[1], p[0] + p[1]];
  const F = p => [p[0] - p[1], p[0] + p[1] - 0.3 * p[0] * p[0]];
  const [g1, g2, out] = duePiani(el, 'dominio: u, v e u + v', 'arrivo: le loro immagini', 5, 6);
  const draw = () => {
    const f = st.lin ? L : F;
    g1.pulisci(); g2.pulisci();
    /* immagine della griglia: con L resta fatta di rette, con F si piega */
    for (let i = -5; i <= 5; i++) {
      for (let k = -5; k < 5; k += 0.5) {
        g2.linea(f([i, k]), f([i, k + 0.5]), 'gb'); g2.linea(f([k, i]), f([k + 0.5, i]), 'gb');
      }
    }
    const s = piu(u, v);
    g1.poligono([[0, 0], u, s, v], 'par');
    g1.linea(u, s, 'tr c0'); g1.linea(v, s, 'tr c0');
    g1.freccia([0, 0], u, 'c1', 'u'); g1.freccia([0, 0], v, 'c2', 'v'); g1.freccia([0, 0], s, 'cp', 'u+v');
    const fu = f(u), fv = f(v), fs = f(s), som = piu(fu, fv);
    g2.poligono([[0, 0], fu, som, fv], 'par');
    g2.linea(fu, som, 'tr c0'); g2.linea(fv, som, 'tr c0');
    g2.freccia([0, 0], fu, 'c1', st.lin ? 'L(u)' : 'f(u)'); g2.freccia([0, 0], fv, 'c2', st.lin ? 'L(v)' : 'f(v)');
    g2.freccia([0, 0], fs, 'cp', st.lin ? 'L(u+v)' : 'f(u+v)');
    const n = st.lin ? 'L' : 'f', ug = Math.hypot(fs[0] - som[0], fs[1] - som[1]) < 1e-9;
    out.innerHTML = (st.lin ? 'L(x, y) = (x − y, x + y)' : 'f(x, y) = (x − y, x + y − 0,3x²)') + `<br>${n}(u+v) = <b>${vstr(fs)}</b> &nbsp;·&nbsp; ${n}(u) + ${n}(v) = <b>${vstr(som)}</b><br>` +
      (ug ? `<b class="si">Coincidono</b>: la freccia viola cade sulla punta del parallelogramma, per qualunque u e v.`
          : `<b class="no">Diversi</b>: la griglia si piega e la freccia viola esce dal parallelogramma. f non è lineare.`);
  };
  g1.maniglia(u, 'c1', draw); g1.maniglia(v, 'c2', draw);
  const sc = document.createElement('div'); sc.className = 'viz-cur';
  sc.innerHTML = `<button class="btn sel" data-l="1">L lineare</button> <button class="btn" data-l="0">f non lineare</button>`;
  el.insertBefore(sc, out);
  sc.addEventListener('click', e => {
    const b = e.target.closest('button'); if (!b) return;
    st.lin = b.dataset.l === '1'; sc.querySelectorAll('button').forEach(x => x.classList.toggle('sel', x === b)); draw();
  });
  draw();
};

/* nucleo, immagine, controimmagine per L(x,y) = (x + y, 2x + 2y) */
VIZ.nucleo = el => {
  const p = [1.5, 0.5], st = { t: 1.5 }, ker = [1, -1];
  const L = q => [q[0] + q[1], 2 * (q[0] + q[1])];
  const [g1, g2, out] = duePiani(el, 'dominio ℝ²', 'arrivo ℝ²', 5, 6);
  const draw = () => {
    g1.pulisci(); g2.pulisci();
    g1.retta(ker, 'ker');
    g1.retta(ker, 'tr cp', p);
    const q = piu(p, per(st.t, ker)), w = L(p);
    g1.freccia([0, 0], p, 'c1', 'v'); g1.freccia([0, 0], q, 'cp', 'v′');
    g2.retta([1, 2], 'span');
    g2.punto([0, 0], 'ko', '0');
    g2.freccia([0, 0], w, 'cp', 'L(v)');
    out.innerHTML = `Nucleo (rosso tratteggiato): i vettori (t, −t), che vanno tutti in 0. Immagine (rosso pieno): la retta di (1, 2).<br>
      Muovi t: il vettore viola v′ = v + t(1, −1) scorre sulla retta parallela al nucleo, ma la sua immagine resta <b>${vstr(L(q))}</b>.
      Quella retta è tutta la controimmagine di L(v): una copia del nucleo spostata in v.<br>
      Bilancio: 2 direzioni nel dominio = <b>1 cancellata</b> (nullità) + <b>1 che sopravvive</b> (rango).`;
  };
  g1.maniglia(p, 'c1', draw);
  cursore(el, 't', -3, 3, .25, 1.5, x => { st.t = x; draw(); });
  el.insertBefore(el.querySelector('.viz-cur'), out);
  draw();
};

/* le regole del determinante viste sull'area: parallelogramma prima e dopo l'operazione sulle colonne */
VIZ.detregole = el => {
  const u = [2, 0.5], v = [0.5, 2], st = { op: 'scala', t: 2 }, g = piano(el, 6);
  const draw = () => {
    g.pulisci();
    let u2 = u, v2 = v, testo;
    if (st.op === 'scambio') { u2 = v; v2 = u; testo = 'Scambio delle colonne: (i) il determinante cambia segno.'; }
    else if (st.op === 'scala') { u2 = per(st.t, u); testo = `Colonna u moltiplicata per λ = ${num(st.t)}: (ii) il determinante si moltiplica per ${num(st.t)}.`; }
    else { u2 = piu(u, per(st.t, v)); testo = `Colonna u sostituita da u + ${num(st.t)}·v: (iii) il determinante non cambia.`; }
    g.poligono([[0, 0], u, piu(u, v), v], 'par');
    g.poligono([[0, 0], u2, piu(u2, v2), v2], 'par2');
    g.freccia([0, 0], u, 'c1', 'u'); g.freccia([0, 0], v, 'c2', 'v');
    if (st.op !== 'scambio') g.freccia([0, 0], u2, 'cp', "u′");
    const d0 = det2(u, v), d1 = det2(u2, v2);
    g.out.innerHTML = `${testo}<br>det prima = <b>${num(d0)}</b> &nbsp;·&nbsp; det dopo = <b>${num(d1)}</b>`;
  };
  g.maniglia(u, 'c1', draw); g.maniglia(v, 'c2', draw);
  const sc = document.createElement('div'); sc.className = 'viz-cur';
  sc.innerHTML = '<button class="btn" data-o="scambio">scambio (i)</button> <button class="btn sel" data-o="scala">moltiplica (ii)</button> <button class="btn" data-o="somma">inclina (iii)</button>';
  el.insertBefore(sc, g.out);
  sc.addEventListener('click', e => {
    const b = e.target.closest('button'); if (!b) return;
    st.op = b.dataset.o; sc.querySelectorAll('button').forEach(x => x.classList.toggle('sel', x === b));
    sl.value = st.t = st.op === 'scala' ? 2 : 1; sl.dispatchEvent(new Event('input')); draw();
  });
  const sl = cursore(el, 'λ', -2, 3, .25, 2, x => { st.t = x; draw(); });
  const bx = sl.closest('.viz-cur'); sc.appendChild(sl.closest('label')); if (bx !== sc) bx.remove();
  draw();
};
