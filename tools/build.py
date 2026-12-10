#!/usr/bin/env python3
"""Genera dist/GAL.html dalle sorgenti.

1. legge content/tappe/NN_id.html (prima riga: <!--meta {...}-->);
2. esegue i moduli content/calc/<modulo>.py citati (SymPy): ogni script espone calc() -> dict nome -> LaTeX
   e contiene le asserzioni che verificano i risultati; i segnaposto {{modulo.nome}} nella tappa
   vengono sostituiti con quei valori, quindi ogni numero mostrato e' calcolato e verificato;
3. monta il template (site/template.html, site/style.css, site/app.js);
4. passa il risultato a tools/render_math.mjs, che trasforma \\( \\) e \\[ \\] in HTML KaTeX
   e incorpora CSS e font: il file finale funziona senza rete.
"""
import glob
import importlib.util
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def read(path):
    with open(path, encoding='utf-8') as f:
        return f.read()


_CALC = {}


def load_calc(nome):
    if nome not in _CALC:
        path = os.path.join(ROOT, 'content', 'calc', nome + '.py')
        if not os.path.exists(path):
            sys.exit('content/calc/%s.py non esiste' % nome)
        sys.path.insert(0, os.path.dirname(path))
        spec = importlib.util.spec_from_file_location('calc_' + nome, path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _CALC[nome] = mod.calc()
    return _CALC[nome]


def tappe():
    out = []
    for path in sorted(glob.glob(os.path.join(ROOT, 'content', 'tappe', '*.html'))):
        src = read(path)
        m = re.match(r'<!--meta (.*?)-->\n', src, re.S)
        if not m:
            sys.exit('%s: manca la riga <!--meta {...}-->' % path)
        meta = json.loads(m.group(1))
        out.append((path, meta, src[m.end():]))
    return out


def fill(path, body):
    def sub(m):
        values = load_calc(m.group(1))
        if m.group(2) not in values:
            sys.exit('%s: {{%s}} non calcolato in content/calc' % (path, m.group(0)[2:-2]))
        return values[m.group(2)]
    if re.search(r'\{\{(?![{]|\w+\.\w+\}\})', body):
        sys.exit('%s: segnaposto senza modulo, usa {{modulo.nome}}' % path)
    return re.sub(r'\{\{(\w+)\.(\w+)\}\}', sub, body)


def tipografia(html):
    """Virgolette e apostrofi tipografici nel testo (non nei tag, nelle formule, negli script).

    "parola" -> «parola», l'idea -> l’idea. Le virgolette si aprono e chiudono alternandosi lungo tutto il testo.
    """
    out, aperta = [], [False]
    parti = re.split(r'(<script.*?</script>|<textarea.*?</textarea>|<[^>]*>|\\\(.*?\\\)|\\\[.*?\\\])', html, flags=re.S)
    for i, p in enumerate(parti):
        if i % 2:
            out.append(p)
            continue
        p = re.sub(r"(?<=\w)'(?=\w)", '’', p)
        p = re.sub(r"(?<=\w)'", '’', p)

        def virg(m):
            aperta[0] = not aperta[0]
            return '«' if aperta[0] else '»'
        out.append(re.sub(r'"', virg, p))
    return ''.join(out)


def assemble():
    parts, metas = [], []
    for path, meta, body in tappe():
        body = fill(path, body)
        body = tipografia(body)
        metas.append(meta)
        parts.append('<article class="tappa" data-id="%s" hidden>\n%s\n</article>'
                     % (meta['id'], body))
    esame = read(os.path.join(ROOT, 'content', 'esame.html'))
    page = read(os.path.join(ROOT, 'site', 'template.html'))
    page = page.replace('/*STYLE*/', read(os.path.join(ROOT, 'site', 'style.css')))
    page = page.replace('/*APP*/', read(os.path.join(ROOT, 'site', 'app.js')) + '\n' + read(os.path.join(ROOT, 'site', 'viz.js')) + '\n' + read(os.path.join(ROOT, 'site', 'viz2.js')))
    page = page.replace('<!--TAPPE-->', '\n'.join(parts))
    page = page.replace('<!--ESAME-->', esame)
    page = page.replace('/*META*/', json.dumps(metas, ensure_ascii=False))
    return page, len(metas)


def main():
    page, n = assemble()
    os.makedirs(os.path.join(ROOT, 'build'), exist_ok=True)
    os.makedirs(os.path.join(ROOT, 'dist'), exist_ok=True)
    raw = os.path.join(ROOT, 'build', 'raw.html')
    with open(raw, 'w', encoding='utf-8') as f:
        f.write(page)
    out = os.path.join(ROOT, 'dist', 'GAL.html')
    subprocess.run(['node', os.path.join(ROOT, 'tools', 'render_math.mjs'), raw, out], check=True)
    print('ok %d byte, %d tappe' % (os.path.getsize(out), n))


if __name__ == '__main__':
    main()
