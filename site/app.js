'use strict';
/* Analisi 1 a piramide: navigazione, progressi, schede, dimostrazioni, palestra, simulazioni.
   Tutto il contenuto e' gia' nella pagina (#sorgenti); qui lo si mostra e lo si clona. */

const $ = (s, r = document) => r.querySelector(s);
const $$ = (s, r = document) => Array.from(r.querySelectorAll(s));
const KEY = 'an1:v1';
const GIORNO = 86400000;
const INTERVALLI = [0, 1, 3, 7, 16, 35]; // giorni per scatola 0..5

/* ---------- progressi ---------- */
let S = carica();
function carica() {
  const vuoto = { fatte: {}, tappa: {}, ex: {}, mc: {}, schede: {}, dim: {}, sim: [] };
  try {
    const s = JSON.parse(localStorage.getItem(KEY));
    return Object.assign(vuoto, s || {});
  } catch (e) { return vuoto; }
}
function salva() {
  try { localStorage.setItem(KEY, JSON.stringify(S)); } catch (e) { /* storage pieno o bloccato */ }
}

/* ---------- indici del contenuto ---------- */
const TAPPE = META;
const art = id => $(`#sorgenti article[data-id="${id}"]`);
const tappaDi = el => el.closest('article.tappa').dataset.id;
const nTappa = id => TAPPE.findIndex(t => t.id === id);
const voci = () => $$('#sorgenti .def, #sorgenti .thm, #sorgenti .qq[data-id]'); // schede
const chiave = v => v.id || v.dataset.id;
const teoremiConDim = () => $$('#sorgenti .thm').filter(t => $('.dim', t));
const TABS = [['capire', 'Capire'], ['vedere', 'Vedere'], ['allenarsi', 'Allenarsi']];

/* ---------- formule: KaTeX nel browser, solo per cio' che entra in una vista ---------- */
const RE_F = /\\\[([\s\S]+?)\\\]|\\\(([\s\S]+?)\\\)/g;
function formule(root) {
  if (typeof katex === 'undefined') return;
  if (root.nodeType === 3) root = root.parentNode;
  if (!root || root.nodeType !== 1 || root.closest('#sorgenti, .katex')) return;
  const w = document.createTreeWalker(root, NodeFilter.SHOW_TEXT, {
    acceptNode: n => /\\[([]/.test(n.nodeValue) && !n.parentNode.closest('#sorgenti, .katex, textarea, script, style')
      ? NodeFilter.FILTER_ACCEPT : NodeFilter.FILTER_REJECT,
  });
  const nodi = [];
  while (w.nextNode()) nodi.push(w.currentNode);
  for (const t of nodi) {
    const s = t.nodeValue, frag = document.createDocumentFragment();
    let last = 0;
    for (const m of s.matchAll(RE_F)) {
      frag.append(s.slice(last, m.index));
      const span = document.createElement('span');
      const display = m[1] !== undefined;
      // le formule brevi nel testo non si spezzano a meta' (es. "f(x) =" a fine riga e "x^2" sotto)
      if (!display && m[2].length <= 45) span.className = 'fm';
      katex.render(display ? m[1] : m[2], span, { displayMode: display, macros: Object.assign({}, MACROS), throwOnError: false, strict: 'ignore' });
      frag.append(span);
      last = m.index + m[0].length;
    }
    frag.append(s.slice(last));
    t.replaceWith(frag);
  }
}
new MutationObserver(rs => rs.forEach(r => r.addedNodes.forEach(formule)))
  .observe(document.documentElement, { childList: true, subtree: true });

/* ---------- router ---------- */
window.addEventListener('hashchange', route);
document.addEventListener('DOMContentLoaded', () => { initStatico(); formule($('#v-esame')); route(); });

function mostra(id) {
  $$('.view').forEach(v => { v.hidden = v.id !== id; });
  window.scrollTo(0, 0);
}
function route() {
  fermaTimer();
  const h = decodeURIComponent(location.hash.slice(1)) || 'home';
  const [a, b, c] = h.split('/');
  if (a === 't' && art(b)) return vistaTappa(b, c);
  if (a === 'schede') return vistaSchede();
  if (a === 'dimostrazioni') return vistaDimLista();
  if (a === 'dim' && $(`#sorgenti #${CSS.escape(b)}`)) return vistaDim(b, +(c || 0));
  if (a === 'palestra') return vistaPalestra();
  if (a === 'misto') return vistaMisto();
  if (a === 'esame') return mostra('v-esame');
  if (a === 'sim' && (b === 'ab' || b === 'c' || b === 'itinere')) return vistaSim(b);
  return vistaHome();
}

function initStatico() {
  $('#azzera').onclick = () => {
    if (confirm('Cancellare tutti i progressi salvati in questo browser?')) { try { localStorage.removeItem(KEY); } catch (e) { /* niente */ } S = carica(); route(); }
  };
  const opz = TAPPE.map((t, i) => `<option value="${t.id}">${t.n}. ${t.t}</option>`).join('');
  $('#schede-fino').innerHTML = opz;
  $('#schede-fino').value = TAPPE[TAPPE.length - 1].id;
  $('#schede-fino').onchange = () => { S.schedeFino = $('#schede-fino').value; salva(); prossimaScheda(); };
  $('#f-tappa').innerHTML = '<option value="">tutte</option>' + opz;
  ['#f-tappa', '#f-tipo', '#f-g', '#f-stato'].forEach(s => { $(s).onchange = riempiPalestra; });
}

/* ---------- home ---------- */
function prossimaTappa() {
  const t = TAPPE.find(t => !S.fatte[t.id]);
  return t || TAPPE[TAPPE.length - 1];
}
function vistaHome() {
  const qui = prossimaTappa();
  const tab = S.tappa[qui.id] || 'capire';
  const nomi = { capire: 'Capire', vedere: 'Vedere', allenarsi: 'Allenarsi' };
  // solo le schede già viste almeno una volta: quelle nuove arrivano con le tappe
  const dovute = voci().filter(v => S.schede[chiave(v)] && scadenza(chiave(v)) <= Date.now()).length;
  if (dovute >= 10) {
    $('#oggi-titolo').textContent = `Ripassa ${dovute} schede`;
    $('#oggi-testo').textContent = `Prima il ripasso, poi la tappa ${qui.n}: le schede in scadenza si dimenticano in fretta.`;
    $('#continua').href = '#schede'; $('#continua').textContent = 'Ripassa le schede';
  } else {
    $('#oggi-titolo').textContent = `${qui.n}. ${qui.t}`;
    $('#oggi-testo').textContent = S.tappa[qui.id] ? `Riprendi da «${nomi[tab]}».` : 'Nuova tappa: si parte da «Capire».';
    $('#continua').href = `#t/${qui.id}/${tab}`; $('#continua').textContent = S.tappa[qui.id] ? 'Continua' : 'Inizia';
  }
  const nf = TAPPE.filter(t => S.fatte[t.id]).length, perc = Math.round(100 * nf / TAPPE.length);
  $('#perc').textContent = perc + '%';
  $('#anello').style.setProperty('--p', perc);
  $('#percorso').innerHTML = TAPPE.map(t => {
    const cls = S.fatte[t.id] ? 'fatta' : (t.id === qui.id ? 'qui' : '');
    const ex = $$('.ex', art(t.id));
    const ok = ex.filter(e => S.ex[e.dataset.id] === 'ok').length;
    return `<li class="${cls}"><a href="#t/${t.id}/${S.tappa[t.id] || 'capire'}"><span class="nodo">${S.fatte[t.id] ? '✓' : t.n}</span>
      <span class="tt">${t.t}</span><span class="barra"><i style="width:${ex.length ? 100 * ok / ex.length : 0}%"></i></span>
      <span class="sotto">esercizi ${ok}/${ex.length}</span></a></li>`;
  }).join('');
  $('#home-schede').textContent = dovute;
  const tot = teoremiConDim().length;
  const fatte = teoremiConDim().filter(t => (S.dim[t.id] || {})[3]).length;
  $('#home-dim').textContent = `${fatte}/${tot}`;
  const de = $('#data-esame');
  de.value = S.esame || '';
  const giorni = () => {
    $('#giorni').textContent = S.esame ? Math.max(0, Math.ceil((new Date(S.esame) - Date.now()) / GIORNO)) : '–';
  };
  de.onchange = () => { S.esame = de.value; salva(); giorni(); };
  giorni();
  mostra('v-home');
}

/* ---------- tappa ---------- */
function vistaTappa(id, tab) {
  if (!TABS.some(x => x[0] === tab)) tab = 'capire';
  S.tappa[id] = tab; salva();
  const t = TAPPE[nTappa(id)];
  $('#tappa-titolo').textContent = `${t.n}. ${t.t}`;
  $('#tappa-tabs').innerHTML = TABS.map(([k, n]) =>
    `<a href="#t/${id}/${k}" class="${k === tab ? 'on' : ''}">${n}</a>`).join('');
  const sez = $(`section[data-tappa="${tab}"]`, art(id));
  const corpo = $('#tappa-corpo');
  corpo.innerHTML = '';
  if (sez) corpo.appendChild(prepara(sez.cloneNode(true)));
  colonne(corpo);
  const i = TABS.findIndex(x => x[0] === tab);
  const av = $('#tappa-avanti');
  if (i < TABS.length - 1) {
    av.textContent = `Avanti: ${TABS[i + 1][1]}`;
    av.href = `#t/${id}/${TABS[i + 1][0]}`;
    av.onclick = null;
  } else {
    const succ = TAPPE[nTappa(id) + 1];
    av.textContent = succ ? `Tappa fatta: vai a ${succ.n}. ${succ.t}` : 'Tappa fatta: torna al percorso';
    av.href = succ ? `#t/${succ.id}/capire` : '#home';
    av.onclick = () => { S.fatte[id] = true; salva(); };
  }
  mostra('v-tappa');
}

/* Aggiunge pulsanti e stato a esercizi, crocette, teoremi di un frammento clonato. */
function prepara(root) {
  viz(root);
  $$('.ex, .esc', root).forEach(prepEx);
  $$('.qq', root).forEach(q => {
    if ($('.azioni', q)) return;
    $('.r', q).insertAdjacentHTML('beforebegin', '<textarea rows="2" placeholder="la tua risposta (facoltativa)"></textarea><div class="azioni"><button class="sec" data-q="mostra">Controlla</button></div>');
  });
  $$('.auto', root).forEach(a => {
    if ($('input', a)) return;
    a.innerHTML = `<label>${a.dataset.chiede || 'Risposta'} <input type="text" autocomplete="off" spellcheck="false"></label> <button class="sec" data-q="auto">Verifica</button> <span class="esito"></span>`;
  });
  $$('.mc', root).forEach(m => prepMc(m, false));
  $$('.thm', root).forEach(t => {
    if ($('.dim', t)) {
      const p = document.createElement('p');
      p.className = 'piccolo';
      p.innerHTML = `<a href="#dim/${t.id}/0">Allena questa dimostrazione</a>`;
      t.appendChild(p);
    }
  });
  $$('[id]', root).forEach(e => e.removeAttribute('id')); // i cloni non duplicano gli id
  return root;
}
function prepEx(e) {
  const id = e.dataset.id;
  if (S.ex[id]) e.classList.add('st-' + S.ex[id]);
  if ($('.azioni', e)) return;
  const nh = $$('.hint', e).length;
  const az = document.createElement('div');
  az.className = 'azioni';
  az.innerHTML = (nh ? `<button class="sec" data-a="hint">Indizio (0/${nh})</button>` : '') +
    `<button class="sec" data-a="sol">Soluzione</button>
     <button class="sec" data-a="ok">Risolto</button><button class="sec" data-a="ko">Non risolto</button>`;
  const sol = $('.sol', e);
  e.insertBefore(az, sol || null);
}
function prepMc(m, sim) {
  m.classList.remove('risposta');
  $$('li', m).forEach(li => li.classList.remove('giusta', 'errata', 'sel'));
  m.dataset.sim = sim ? '1' : '';
}

document.addEventListener('click', ev => {
  const q = ev.target.closest('button[data-q]');
  if (q && q.dataset.q === 'mostra') { const b = q.closest('.qq'); b.classList.add('aperta'); q.parentNode.remove(); return; }
  if (q && q.dataset.q === 'auto') { verificaAuto(q.closest('.auto')); return; }
  const b = ev.target.closest('button[data-a]');
  if (b && b.closest('.ex, .esc')) {
    const e = b.closest('.ex, .esc');
    const a = b.dataset.a;
    if (a === 'hint') {
      const h = $$('.hint', e).find(x => !x.classList.contains('vis'));
      if (h) h.classList.add('vis');
      const n = $$('.hint.vis', e).length, t = $$('.hint', e).length;
      b.textContent = `Indizio (${n}/${t})`;
      if (n === t) b.disabled = true;
    } else if (a === 'sol') {
      $('.sol', e).classList.toggle('vis');
    } else {
      S.ex[e.dataset.id] = a; salva();
      e.classList.remove('st-ok', 'st-ko'); e.classList.add('st-' + a);
    }
    return;
  }
  const li = ev.target.closest('.mc li');
  if (li) {
    const m = li.closest('.mc');
    if (m.classList.contains('risposta')) return;
    const scelta = String.fromCharCode(65 + $$('ol > li', m).indexOf(li));
    if (m.dataset.sim) { $$('li', m).forEach(x => x.classList.remove('sel')); li.classList.add('sel'); m.dataset.scelta = scelta; return; }
    correggiMc(m, scelta, true);
  }
});
/* Risposta breve controllata: data-val elenca le forme accettate separate da | */
const norma = x => x.toLowerCase().replace(/\s+/g, '').replace(/,/g, '.').replace(/[−–]/g, '-').replace(/^\{|\}$/g, '');
function verificaAuto(a) {
  const v = norma($('input', a).value);
  if (!v) return;
  const ok = a.dataset.val.split('|').map(norma).includes(v);
  const es = $('.esito', a);
  es.className = 'esito ' + (ok ? 'ok' : 'ko');
  es.textContent = ok ? 'Giusto.' : 'No: ricontrolla i conti, poi usa gli indizi.';
  const e = a.closest('.ex');
  if (e && ok && $$('.auto', e).every(x => $('.esito', x).classList.contains('ok'))) {
    S.ex[e.dataset.id] = 'ok'; salva();
    e.classList.remove('st-ko'); e.classList.add('st-ok');
  }
}
document.addEventListener('keydown', ev => {
  if (ev.key === 'Enter' && ev.target.closest('.auto input')) verificaAuto(ev.target.closest('.auto'));
});
function correggiMc(m, scelta, registra) {
  const giusta = m.dataset.ans;
  m.classList.add('risposta');
  $$('ol > li', m).forEach((x, i) => {
    const l = String.fromCharCode(65 + i);
    if (l === giusta) x.classList.add('giusta');
    else if (l === scelta) x.classList.add('errata');
  });
  if (registra) {
    const r = S.mc[m.dataset.id] || { ok: 0, ko: 0 };
    r[scelta === giusta ? 'ok' : 'ko']++;
    S.mc[m.dataset.id] = r; salva();
  }
  return scelta === giusta;
}

/* ---------- schede (ripetizione dilazionata, sistema a scatole) ---------- */
function scadenza(id) { return (S.schede[id] || { due: 0 }).due; }
function vistaSchede() {
  if (S.schedeFino && art(S.schedeFino)) $('#schede-fino').value = S.schedeFino;
  prossimaScheda();
  mostra('v-schede');
}
function schedeAttive() {
  const lim = nTappa($('#schede-fino').value);
  return voci().filter(v => nTappa(tappaDi(v)) <= lim);
}
function prossimaScheda() {
  const att = schedeAttive();
  const ora = Date.now();
  const dovute = att.filter(v => scadenza(chiave(v)) <= ora)
    .sort((a, b) => scadenza(chiave(a)) - scadenza(chiave(b)) || (S.schede[chiave(a)] ? 0 : 1) - (S.schede[chiave(b)] ? 0 : 1));
  const viste = att.filter(v => S.schede[chiave(v)]).length;
  $('#schede-stato').textContent = `${dovute.length} da ripassare · ${viste}/${att.length} viste`;
  const box = $('#scheda');
  if (!dovute.length) {
    const pross = att.map(v => scadenza(chiave(v))).filter(d => d > ora).sort((a, b) => a - b)[0];
    box.innerHTML = `<div class="card"><p>Nessuna scheda da ripassare ora.</p>
      ${pross ? `<p class="piccolo">La prossima torna il ${new Date(pross).toLocaleDateString('it-IT')}.</p>` : ''}</div>`;
    return;
  }
  const v = dovute[0], id = chiave(v);
  let dom, risp;
  if (v.classList.contains('qq')) {
    dom = $('.d', v).innerHTML;
    risp = $('.r', v).cloneNode(true);
  } else {
    const nome = $('.nome', v).innerHTML;
    dom = v.classList.contains('def') ? `Dai la definizione: ${nome}` : `Enuncia: ${nome}`;
    risp = v.cloneNode(true);
    $$('.dim, .dim-titolo, .senza, .falsi', risp).forEach(x => x.remove());
    $('.nome', risp).remove();
    risp.removeAttribute('id');
  }
  const t = TAPPE[nTappa(tappaDi(v))];
  box.innerHTML = `<div class="card"><div class="piccolo">Tappa ${t.n} · scatola ${(S.schede[id] || {}).box || 0}</div>
    <div class="dom">${dom}</div>
    <p class="piccolo">Rispondi a voce o su carta, poi controlla.</p>
    <div class="risp" hidden></div>
    <div class="azioni"><button id="sc-mostra">Mostra la risposta</button></div></div>`;
  $('.risp', box).appendChild(risp);
  $('#sc-mostra').onclick = () => {
    $('.risp', box).hidden = false;
    $('.azioni', box).innerHTML = '<button class="sec" id="sc-ko">Sbagliata o incompleta</button><button id="sc-ok">Giusta</button>';
    $('#sc-ok').onclick = () => valuta(id, true);
    $('#sc-ko').onclick = () => valuta(id, false);
  };
}
function valuta(id, giusta) {
  const s = S.schede[id] || { box: 0, due: 0 };
  s.box = giusta ? Math.min(s.box + 1, INTERVALLI.length - 1) : 0;
  // sbagliata: torna dopo un minuto, in coda alle altre di oggi
  s.due = giusta ? Date.now() + INTERVALLI[s.box] * GIORNO : Date.now() + 60000;
  S.schede[id] = s; salva();
  prossimaScheda();
}

/* ---------- dimostrazioni ---------- */
const GRADI = ['0 Leggere', '1 Riordinare', '2 Completare', '3 Scrivere'];
function vistaDimLista() {
  $('#dim-lista').innerHTML = TAPPE.map(t => {
    const ts = $$('.thm', art(t.id)).filter(x => $('.dim', x));
    if (!ts.length) return '';
    return `<h2>${t.n}. ${t.t}</h2>` + ts.map(x => {
      const d = S.dim[x.id] || {};
      return `<div><b>${$('.nome', x).innerHTML}${x.hasAttribute('data-star') ? ' ⊛' : ''}</b>
        <div class="dimgr">${GRADI.map((g, i) => `<a href="#dim/${x.id}/${i}" class="${d[i] ? 'fatto' : ''}">${g}</a>`).join('')}</div></div>`;
    }).join('');
  }).join('');
  mostra('v-dimostrazioni');
}
function passi(thm) { return $$('.dim > li', thm); }
function vistaDim(id, lv) {
  const thm = $(`#sorgenti #${CSS.escape(id)}`);
  lv = Math.max(0, Math.min(3, lv));
  $('#dim-titolo').innerHTML = $('.nome', thm).innerHTML;
  $('#dim-tabs').innerHTML = GRADI.map((g, i) =>
    `<a href="#dim/${id}/${i}" class="${i === lv ? 'on' : ''}">${g}</a>`).join('');
  const enunciato = $('.enunciato', thm).cloneNode(true);
  const corpo = $('#dim-corpo');
  corpo.innerHTML = '<div class="thm"><b>Enunciato</b></div>';
  $('.thm', corpo).appendChild(enunciato);
  const ps = passi(thm);
  const testo = li => { const c = li.cloneNode(true); $$('.why', c).forEach(w => w.remove()); return c.innerHTML; };
  const why = li => { const w = $('.why', li); return w ? w.innerHTML : ''; };
  const fatto = () => { const d = S.dim[id] || {}; d[lv] = true; S.dim[id] = d; salva(); };
  const div = document.createElement('div');
  corpo.appendChild(div);

  if (lv === 0) {
    div.innerHTML = `<p>Leggi ogni passo e, prima di aprire il perché, chiediti da cosa segue.</p>
      <ol class="passi">${ps.map((li, i) => `<li><span class="n">${i + 1}.</span>${testo(li)}
        ${why(li) ? `<div><button class="link" data-why="${i}">Perché?</button><span class="perche" hidden>${why(li)}</span></div>` : ''}</li>`).join('')}</ol>
      <button id="dim-fine">Ho capito ogni passo</button>`;
    div.onclick = e => { const b = e.target.closest('[data-why]'); if (b) { b.nextElementSibling.hidden = false; b.remove(); } };
  } else if (lv === 1) {
    const falsi = $$('.falsi > li', thm);
    const ordine = mescola(ps.map((_, i) => i).concat(falsi.map((_, j) => -1 - j)));
    const voce = i => i >= 0 ? testo(ps[i]) : falsi[-1 - i].innerHTML;
    let attesi = 0, errori = 0;
    div.innerHTML = `<p>Clicca i passi nell'ordine giusto.${falsi.length ? ` Attenzione: ${falsi.length === 1 ? 'un passo è sbagliato' : falsi.length + ' passi sono sbagliati'} e non va usato.` : ''}</p>
      <ol class="passi" id="fatti"></ol><p class="esito" id="dim-esito"></p>
      <ol class="passi" id="mescolati">${ordine.map(i => `<li class="mescola" data-i="${i}">${voce(i)}</li>`).join('')}</ol>`;
    $('#mescolati', div).onclick = e => {
      const li = e.target.closest('li.mescola');
      if (!li || li.classList.contains('preso')) return;
      const i = +li.dataset.i;
      if (i === attesi) {
        li.classList.add('preso');
        $('#fatti', div).insertAdjacentHTML('beforeend', `<li class="ok"><span class="n">${i + 1}.</span>${testo(ps[i])}${why(ps[i]) ? `<span class="perche">${why(ps[i])}</span>` : ''}</li>`);
        attesi++;
        if (attesi === ps.length) {
          $('#dim-esito', div).className = 'esito ok';
          $('#dim-esito', div).textContent = errori ? `Completata con ${errori} errori: riprova finché non ne fai zero.` : 'Ordine corretto al primo colpo.';
          if (!errori) fatto();
        }
      } else {
        errori++;
        li.classList.add('ko'); setTimeout(() => li.classList.remove('ko'), 600);
        $('#dim-esito', div).className = 'esito ko';
        if (i < 0) {
          const f = falsi[-1 - i];
          $('#dim-esito', div).innerHTML = `Questo passo è falso. ${f.dataset.perche || ''} Errori: ${errori}.`;
          li.classList.add('preso', 'scartato');
        } else $('#dim-esito', div).textContent = `Non è il passo ${attesi + 1}. Errori: ${errori}.`;
      }
    };
  } else if (lv === 2) {
    // buchi: i passi marcati data-buco, altrimenti uno su due a partire dal secondo
    let buchi = ps.map((li, i) => li.hasAttribute('data-buco') ? i : -1).filter(i => i >= 0);
    if (!buchi.length) buchi = ps.map((_, i) => i).filter(i => i % 2 === 1);
    div.innerHTML = `<p>Ricostruisci i passi mancanti (su carta o qui), poi scoprili uno alla volta e valuta.</p>
      <ol class="passi">${ps.map((li, i) => buchi.includes(i)
        ? `<li class="buco" data-i="${i}"><span class="n">${i + 1}.</span><textarea rows="2" placeholder="passo mancante"></textarea>
           <button class="sec" data-scopri="${i}">Scopri</button></li>`
        : `<li><span class="n">${i + 1}.</span>${testo(li)}</li>`).join('')}</ol>
      <p class="esito" id="dim-esito"></p>`;
    let ok = 0, tot = 0;
    div.onclick = e => {
      const b = e.target.closest('[data-scopri]');
      if (b) {
        const i = +b.dataset.scopri, li = b.closest('li');
        li.insertAdjacentHTML('beforeend', `<div class="risp">${testo(ps[i])}${why(ps[i]) ? `<span class="perche">${why(ps[i])}</span>` : ''}</div>
          <div class="azioni"><button class="sec" data-v="0">Sbagliato</button><button data-v="1">Giusto</button></div>`);
        b.remove();
        return;
      }
      const v = e.target.closest('[data-v]');
      if (v) {
        tot++; ok += +v.dataset.v;
        const li = v.closest('li');
        li.classList.remove('buco'); li.classList.add(+v.dataset.v ? 'ok' : 'ko');
        v.parentNode.remove();
        if (tot === buchi.length) {
          $('#dim-esito', div).className = 'esito ' + (ok === tot ? 'ok' : 'ko');
          $('#dim-esito', div).textContent = `${ok}/${tot} passi ricostruiti.` + (ok === tot ? '' : ' Ripeti il gradino.');
          if (ok === tot) fatto();
        }
      }
    };
  } else {
    div.innerHTML = `<p>Scrivi la dimostrazione completa, come all'esame. Poi confronta passo per passo.</p>
      <textarea id="dim-scritta" rows="12"></textarea>
      <div class="azioni"><button id="dim-confronta">Confronta</button></div><div id="dim-conf"></div>`;
    $('#dim-confronta', div).onclick = () => {
      $('#dim-conf', div).innerHTML = `<p>Spunta i passi presenti e giustificati nella tua versione.</p>
        <ol class="passi">${ps.map((li, i) => `<li><label><input type="checkbox" data-c> <span class="n">${i + 1}.</span>${testo(li)}</label></li>`).join('')}</ol>
        <button id="dim-valuta">Valuta</button><p class="esito" id="dim-esito"></p>`;
      $('#dim-valuta', div).onclick = () => {
        const c = $$('[data-c]', div), k = c.filter(x => x.checked).length;
        $('#dim-esito', div).className = 'esito ' + (k === c.length ? 'ok' : 'ko');
        $('#dim-esito', div).textContent = k === c.length ? 'Completa: gradino superato.' : `${k}/${c.length} passi. Rileggi quelli mancanti e riprova domani.`;
        if (k === c.length) fatto();
      };
    };
  }
  const f = $('#dim-fine', div);
  if (f) f.onclick = () => { fatto(); location.hash = `#dim/${id}/1`; };
  mostra('v-dim');
}
function mescola(a) {
  a = a.slice();
  for (let i = a.length - 1; i > 0; i--) { const j = Math.floor(Math.random() * (i + 1)); [a[i], a[j]] = [a[j], a[i]]; }
  if (a.length > 1 && a.every((x, i) => x === i)) [a[0], a[1]] = [a[1], a[0]];
  return a;
}

/* ---------- palestra ---------- */
function vistaPalestra() { riempiPalestra(); mostra('v-palestra'); }
function riempiPalestra() {
  const tp = $('#f-tappa').value, tipo = $('#f-tipo').value, g = $('#f-g').value, st = $('#f-stato').value;
  $('#f-g').disabled = tipo !== 'ex';
  let el = $$(`#sorgenti .${tipo}`);
  if (tp) el = el.filter(e => tappaDi(e) === tp);
  if (g && tipo === 'ex') el = el.filter(e => e.dataset.g === g);
  const stato = e => {
    if (tipo === 'mc') { const r = S.mc[e.dataset.id]; return !r ? 'nuovo' : (r.ko > r.ok ? 'ko' : 'ok'); }
    return S.ex[e.dataset.id] || 'nuovo';
  };
  if (st) el = el.filter(e => stato(e) === st);
  $('#palestra-n').textContent = `${el.length} elementi`;
  const box = $('#palestra-lista');
  box.innerHTML = '';
  el.forEach(e => {
    const c = prepara(e.cloneNode(true));
    const t = TAPPE[nTappa(tappaDi(e))];
    c.insertAdjacentHTML('afterbegin', `<div class="fonte">Tappa ${t.n} · ${t.t}</div>`);
    box.appendChild(c);
  });
}

/* ---------- ripasso misto: esercizi e crocette di tappe diverse, senza dire di quale tappa ---------- */
function vistaMisto() {
  const fino = Math.max(0, ...TAPPE.map((t, i) => (S.fatte[t.id] || S.tappa[t.id]) ? i : 0));
  const pool = $$('#sorgenti .ex, #sorgenti .mc').filter(e => nTappa(tappaDi(e)) <= fino && e.dataset.g !== '0');
  // prima quelli sbagliati o mai fatti, poi gli altri; dentro ogni gruppo a caso
  const peso = e => e.classList.contains('mc') ? ((S.mc[e.dataset.id] || {}).ko > (S.mc[e.dataset.id] || {}).ok ? 0 : S.mc[e.dataset.id] ? 2 : 1)
    : (S.ex[e.dataset.id] === 'ko' ? 0 : S.ex[e.dataset.id] ? 2 : 1);
  const scelti = mescola(pool).sort((a, b) => peso(a) - peso(b)).slice(0, 8);
  const box = $('#misto-lista');
  box.innerHTML = '';
  mescola(scelti).forEach(e => {
    const c = prepara(e.cloneNode(true));
    const t = TAPPE[nTappa(tappaDi(e))];
    c.insertAdjacentHTML('beforeend', `<p class="fonte svela">Era della tappa ${t.n} · ${t.t}</p>`);
    box.appendChild(c);
  });
  $('#misto-n').textContent = `${scelti.length} problemi dalle tappe 1-${TAPPE[fino].n}. Prima di risolvere, decidi quale metodo serve.`;
  mostra('v-misto');
}

/* ---------- simulazioni ---------- */
let timer = null;
function fermaTimer() { if (timer) clearInterval(timer); timer = null; $('#sim-timer').textContent = ''; }
function avviaTimer(min) {
  const fine = Date.now() + min * 60000;
  const tick = () => {
    const r = Math.max(0, fine - Date.now());
    const m = Math.floor(r / 60000), s = Math.floor(r / 1000) % 60;
    $('#sim-timer').textContent = r ? `Tempo rimasto ${m}:${String(s).padStart(2, '0')}` : 'Tempo scaduto: consegna.';
  };
  tick(); timer = setInterval(tick, 1000);
}
function pesca(sel, n) { return mescola($$(sel)).slice(0, n); }

function vistaSim(tipo) {
  const corpo = $('#sim-corpo');
  corpo.innerHTML = '';
  const FORMATI = {
    ab: { titolo: 'Simulazione Parte A/B (1 h 45 min)', min: 105, mc: 10, ex: 3, pt: 22 },
    itinere: { titolo: 'Simulazione prova in itinere (60 min)', min: 60, mc: 5, ex: 1, pt: 11 },
  };
  if (tipo === 'c') return simC(corpo);
  const f = FORMATI[tipo];
  $('#sim-titolo').textContent = f.titolo;
  const mcs = pesca('#sorgenti .mc[data-sim]', f.mc);
  const exs = pesca('#sorgenti .ex[data-esame]', f.ex);
  corpo.insertAdjacentHTML('beforeend', `<p>Parte A: ${mcs.length} crocette, 1 punto ciascuna, una sola risposta corretta.
    Parte B: ${exs.length} esercizi per ${f.pt} punti. Niente appunti né calcolatrice.
    ${mcs.length < f.mc || exs.length < f.ex ? '<br><b>Le tappe pubblicate finora non bastano per una prova completa: la simulazione usa quello che c\'è.</b>' : ''}</p>
    <h2>Parte A</h2>`);
  mcs.forEach(m => { const c = m.cloneNode(true); prepMc(c, true); corpo.appendChild(c); });
  corpo.insertAdjacentHTML('beforeend', '<h2>Parte B</h2>');
  const scala = f.pt / exs.reduce((s, e) => s + (+e.dataset.pt || 1), 0);
  exs.forEach(e => {
    const c = e.cloneNode(true);
    $$('.hint, .sol, .sympy', c).forEach(x => x.style.display = 'none');
    c.dataset.max = Math.round((+e.dataset.pt || 1) * scala);
    $('.titolo', c).insertAdjacentHTML('beforeend', ` · ${c.dataset.max} punti`);
    corpo.appendChild(c);
  });
  corpo.insertAdjacentHTML('beforeend', '<p><button id="consegna">Consegna</button></p><div id="sim-esito"></div>');
  avviaTimer(f.min);
  $('#consegna').onclick = () => {
    fermaTimer();
    let a = 0;
    $$('.mc', corpo).forEach(m => { if (correggiMc(m, m.dataset.scelta, true)) a++; });
    $$('.ex', corpo).forEach(e => {
      $$('.sol, .sympy', e).forEach(x => { x.style.display = ''; x.classList.add('vis'); });
      $('.sol', e).insertAdjacentHTML('afterend', `<p>Punti che ti assegni: <input class="punti" type="number" min="0" max="${e.dataset.max}" value="0"> / ${e.dataset.max}</p>`);
    });
    $('#consegna').remove();
    $('#sim-esito').innerHTML = `<p class="esito">Parte A: ${a}/${mcs.length}. Correggi la Parte B con le soluzioni e assegna i punti.</p><button id="registra">Calcola il voto</button>`;
    $('#registra').onclick = () => {
      const b = $$('.punti', corpo).reduce((s, x) => s + Math.min(+x.max, Math.max(0, +x.value || 0)), 0);
      const tot = a + b, max = mcs.length + f.pt;
      S.sim.push({ tipo, data: Date.now(), punti: tot, max }); salva();
      const soglia = tipo === 'ab' ? ' (serve almeno 16/32 per far correggere la Parte C)' : '';
      $('#sim-esito').innerHTML = `<p class="esito ${tot >= max / 2 ? 'ok' : 'ko'}">Totale ${tot}/${max}${soglia}.</p>`;
    };
  };
  mostra('v-sim');
}

function simC(corpo) {
  $('#sim-titolo').textContent = 'Simulazione Parte C (40 min)';
  const defs = pesca('#sorgenti .def', 2);
  const dim = pesca('#sorgenti .thm[data-star]', 1);
  const esc = pesca('#sorgenti .esc', 2);
  const dom = [];
  defs.forEach(d => dom.push({ q: `Si dia la definizione: ${$('.nome', d).innerHTML}.`, r: () => { const c = d.cloneNode(true); $('.nome', c).remove(); return c; } }));
  dim.forEach(t => dom.push({ q: `Si enunci e dimostri: ${$('.nome', t).innerHTML}.`, r: () => { const c = t.cloneNode(true); $('.nome', c).remove(); return c; } }));
  esc.forEach(e => dom.push({ q: $('.testo', e).innerHTML, r: () => $('.sol', e).cloneNode(true) }));
  corpo.innerHTML = `<p>Cinque domande come all'esame: due definizioni, un enunciato con dimostrazione, due esempi da costruire e giustificare.
    Gli esempi devono essere tuoi, non quelli degli appunti.</p>` +
    dom.map((d, i) => `<div class="esc"><div class="titolo">Domanda ${i + 1}</div><div>${d.q}</div><textarea></textarea><div class="ris" hidden></div></div>`).join('') +
    '<p><button id="consegna">Consegna</button></p><div id="sim-esito"></div>';
  $$('.esc .ris', corpo).forEach((r, i) => { r.appendChild(dom[i].r()); $$('.sol', r).forEach(s => s.classList.add('vis')); });
  avviaTimer(40);
  $('#consegna').onclick = () => {
    fermaTimer();
    $$('.esc', corpo).forEach(e => {
      $('.ris', e).hidden = false;
      e.insertAdjacentHTML('beforeend', '<label class="piccolo"><input type="checkbox" class="c-ok"> risposta corretta e completa</label>');
    });
    $('#consegna').remove();
    $('#sim-esito').innerHTML = '<button id="registra">Registra</button>';
    $('#registra').onclick = () => {
      const k = $$('.c-ok', corpo).filter(x => x.checked).length;
      S.sim.push({ tipo: 'c', data: Date.now(), punti: k, max: dom.length }); salva();
      $('#sim-esito').innerHTML = `<p class="esito ${k >= 3 ? 'ok' : 'ko'}">${k}/${dom.length} risposte complete.</p>`;
    };
  };
  mostra('v-sim');
}

/* Zona studio a due colonne: le figure (.viz) vanno nella colonna destra, all'altezza del testo che
   accompagnano, e restano ferme (sticky) finché non arriva la figura successiva. Su schermo stretto
   il CSS ignora la griglia e tutto resta in sequenza. */
function colonne(corpo) {
  const sez = corpo.firstElementChild;
  if (!sez || !$('.viz', sez)) { corpo.classList.remove('con-figure'); return; }
  corpo.classList.add('con-figure');
  const figli = Array.from(sez.children);
  let riga = 0;
  const viz = [];
  figli.forEach(f => {
    if (f.classList.contains('viz')) viz.push([f, Math.max(1, riga)]);
    else { riga++; f.style.gridRow = riga; }
  });
  // ogni figura sta in una colonna-contenitore lunga quanto il testo che accompagna:
  // lo sticky resta dentro il contenitore e due figure non si sovrappongono
  viz.forEach(([f, r], i) => {
    const fine = i + 1 < viz.length ? viz[i + 1][1] : riga + 1;
    const col = document.createElement('div');
    col.className = 'viz-col';
    col.style.gridRow = `${r} / ${Math.max(r + 1, fine)}`;
    f.replaceWith(col); col.appendChild(f);
  });
}
