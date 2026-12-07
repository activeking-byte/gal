// Trasforma le formule \( ... \) e \[ ... \] in HTML KaTeX e incorpora CSS e font.
// Uso: node tools/render_math.mjs build/raw.html dist/GAL.html
// Una formula non valida fa fallire la build (throwOnError), con il contesto in cui compare.
import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';

const require = createRequire(import.meta.url);
const katex = require('katex');
const [, , input, output] = process.argv;

// Notazione del corso: vettori sottolineati, campo K, ker/im/rango.
const macros = {
  '\\vv': '\\underline{#1}',
  '\\K': '\\mathbb{K}',
  '\\R': '\\mathbb{R}',
  '\\C': '\\mathbb{C}',
  '\\N': '\\mathbb{N}',
  '\\M': '\\mathcal{M}',
  '\\ker': '\\operatorname{ker}',
  '\\im': '\\operatorname{im}',
  '\\rk': '\\operatorname{r}',
  '\\span': '\\operatorname{span}',
  '\\tr': '\\operatorname{tr}',
  '\\diag': '\\operatorname{diag}',
};

let html = fs.readFileSync(input, 'utf8');
let count = 0;

// Le formule restano testo e si renderizzano nel browser quando una vista le mostra (il file resta piccolo).
// Qui si controlla che ognuna sia valida: una formula sbagliata fa fallire la build.
function check(tex, display, at) {
  const line = () => html.slice(0, at).split('\n').length;
  if (/<[a-zA-Z/]/.test(tex)) {
    console.error(`formula con un tag HTML dentro (raw.html riga ${line()}): ${tex}`);
    process.exit(1);
  }
  const src = tex.replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&amp;/g, '&');
  try {
    count++;
    katex.renderToString(src, { displayMode: display, throwOnError: true, macros: { ...macros }, strict: 'ignore' });
  } catch (e) {
    console.error(`formula non valida (raw.html riga ${line()}): ${tex}\n${e.message}`);
    process.exit(1);
  }
}

const chunks = html.split(/(<script[\s\S]*?<\/script>|<style[\s\S]*?<\/style>)/);
let offset = 0;
chunks.forEach((c, i) => {
  const start = offset;
  offset += c.length;
  if (i % 2 === 1) return;
  for (const m of c.matchAll(/\\\[([\s\S]+?)\\\]|\\\(([\s\S]+?)\\\)/g)) {
    check(m[1] !== undefined ? m[1] : m[2], m[1] !== undefined, start + m.index);
  }
});

// CSS di KaTeX con i font woff2 incorporati in base64 (gli altri formati non servono).
const dist = path.join(path.dirname(require.resolve('katex')), '');
let css = fs.readFileSync(path.join(dist, 'katex.min.css'), 'utf8');
css = css.replace(/@font-face\{[^}]*\}/g, (face) => {
  const m = face.match(/url\(fonts\/([^)]+?\.woff2)\)/);
  if (!m) return '';
  const b64 = fs.readFileSync(path.join(dist, 'fonts', m[1])).toString('base64');
  return face.replace(/src:[^;}]*/, `src:url(data:font/woff2;base64,${b64}) format("woff2")`);
});
html = html.replace('/*KATEX*/', () => css);
const js = fs.readFileSync(path.join(dist, 'katex.min.js'), 'utf8');
html = html.replace('/*KATEXJS*/', () => js + '\nconst MACROS = ' + JSON.stringify(macros) + ';');
fs.writeFileSync(output, html);
console.error(`formule: ${count}`);
