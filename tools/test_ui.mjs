// Test dell'interfaccia con Playwright su dist/GAL.html.
// Uso: node tools/test_ui.mjs   (con playwright installato; NODE_PATH se globale)
import { createRequire } from 'module';
import path from 'path';
import { fileURLToPath } from 'url';

const require = createRequire(import.meta.url);
const { chromium } = require('playwright');
const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const URL = 'file://' + path.join(ROOT, 'dist', 'GAL.html');

let fallimenti = 0;
function ok(cond, msg) {
  if (cond) console.log('  ok  ' + msg);
  else { fallimenti++; console.log('  NO  ' + msg); }
}

const browser = await chromium.launch();
const errori = [];
async function pagina(viewport) {
  const p = await browser.newPage({ viewport });
  p.on('pageerror', e => errori.push(e.message));
  p.on('console', m => { if (m.type() === 'error') errori.push(m.text()); });
  return p;
}
const vai = async (p, h) => { await p.goto(URL + '#' + h); await p.waitForTimeout(80); };

// 1. Ogni tappa e ogni scheda della tappa, a 375 px: niente scorrimento orizzontale.
const mob = await pagina({ width: 375, height: 800 });
await vai(mob, 'home');
const ids = await mob.evaluate(() => META.map(t => t.id));
ok(ids.length > 0, `${ids.length} tappe nel file`);
const largo = async () => mob.evaluate(() => document.documentElement.scrollWidth - window.innerWidth);
const viste = ['home', 'schede', 'dimostrazioni', 'palestra', 'misto', 'esame'];
for (const id of ids) for (const t of ['capire', 'vedere', 'allenarsi']) viste.push(`t/${id}/${t}`);
const troppoLarghe = [];
for (const v of viste) { await vai(mob, v); if (await largo() > 1) troppoLarghe.push(v); }
const grezze = [];
for (const v of viste) {
  await vai(mob, v);
  const n = await mob.evaluate(() => (document.querySelector('.view:not([hidden])').innerText.match(/\\[(\[]/g) || []).length);
  if (n) grezze.push(`${v} (${n})`);
}
ok(!grezze.length, 'tutte le formule renderizzate' + (grezze.length ? ': ' + grezze.join(', ') : ''));
ok(!troppoLarghe.length, 'nessuno scorrimento orizzontale a 375 px' + (troppoLarghe.length ? ': ' + troppoLarghe.join(', ') : ''));

const p = await pagina({ width: 1000, height: 900 });
await vai(p, 'home');
await p.evaluate(() => localStorage.clear());

// 2. Crocetta: click sulla risposta giusta.
await vai(p, `t/${ids[0]}/allenarsi`);
const mc = p.locator('#tappa-corpo .mc').first();
const ans = await mc.getAttribute('data-ans');
await mc.locator('ol > li').nth(ans.charCodeAt(0) - 65).click();
ok(await mc.evaluate(m => m.classList.contains('risposta') && !!m.querySelector('li.giusta')), 'crocetta corretta all\'istante');

// 3. Risposta automatica: valore giusto e sbagliato.
const auto = p.locator('#tappa-corpo .auto').first();
const val = (await auto.getAttribute('data-val')).split('|')[0];
await auto.locator('input').fill('999');
await auto.locator('button').click();
ok(await auto.locator('.esito.ko').count() === 1, 'risposta sbagliata segnalata');
await auto.locator('input').fill(val);
await auto.locator('input').press('Enter');
ok(await auto.locator('.esito.ok').count() === 1, 'risposta giusta riconosciuta');

// 4. Indizio e soluzione.
const ex = p.locator('#tappa-corpo .ex').filter({ has: p.locator('.hint') }).first();
await ex.locator('button[data-a="hint"]').click();
ok(await ex.locator('.hint.vis').count() === 1, 'indizio mostrato');
await ex.locator('button[data-a="sol"]').click();
ok(await ex.locator('.sol.vis').count() === 1, 'soluzione mostrata');

// 5. Domanda dentro il testo.
await vai(p, `t/${ids[0]}/capire`);
const qq = p.locator('#tappa-corpo .qq').first();
ok(!(await qq.locator('.r').isVisible()), 'risposta della domanda nascosta');
await qq.locator('button[data-q="mostra"]').click();
ok(await qq.locator('.r').isVisible(), 'risposta della domanda mostrata');

// 6. Schede: mostra, giusta, la scheda cambia.
await vai(p, 'schede');
const dom1 = await p.locator('#scheda .dom').innerText();
await p.click('#sc-mostra');
await p.click('#sc-ok');
const dom2 = await p.locator('#scheda .dom').innerText();
ok(dom1 !== dom2, 'scheda giusta: passa alla successiva');
ok(await p.evaluate(() => Object.keys(JSON.parse(localStorage.getItem('an1:v1')).schede).length === 1), 'scheda salvata nei progressi');

// 7. Dimostrazione, gradino 1: riordino completo senza errori.
await vai(p, 'dimostrazioni');
const link = await p.locator('#dim-lista a').first().getAttribute('href');
const thm = link.split('/')[1];
await vai(p, `dim/${thm}/1`);
const n = await p.locator('#mescolati li[data-i]').evaluateAll(l => l.filter(x => +x.dataset.i >= 0).length);
for (let i = 0; i < n; i++) await p.click(`#mescolati li[data-i="${i}"]`);
ok(await p.locator('#dim-esito.ok').count() === 1, `riordino di ${thm} completato`);
ok(await p.evaluate(t => !!JSON.parse(localStorage.getItem('an1:v1')).dim[t][1], thm), 'gradino salvato');

// 8. Ripasso misto non vuoto; simulazioni si aprono.
await vai(p, 'misto');
ok(await p.locator('#misto-lista > *').count() > 0, 'ripasso misto con problemi');
for (const s of ['ab', 'itinere', 'c']) {
  await vai(p, 'sim/' + s);
  ok(await p.locator('#sim-corpo > *').count() > 0 && (await p.locator('#sim-timer').innerText()).length > 0, `simulazione ${s} avviata`);
}

ok(!errori.length, 'nessun errore JavaScript' + (errori.length ? ': ' + errori.join(' | ') : ''));
await browser.close();
if (fallimenti) { console.log(`${fallimenti} test falliti`); process.exit(1); }
console.log('tutti i test passati');
