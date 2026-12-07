#!/usr/bin/env python3
"""Genera dist/GAL.html dalle sorgenti.

1. legge content/tappe/NN_id.html (prima riga: <!--meta {...}-->);
2. esegue content/calc/tNN.py (SymPy): ogni script espone calc() -> dict nome -> LaTeX
   e contiene le asserzioni che verificano i risultati; i segnaposto {{nome}} nella tappa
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


def load_calc(n):
    path = os.path.join(ROOT, 'content', 'calc', 't%02d.py' % n)
    if not os.path.exists(path):
        return {}
    sys.path.insert(0, os.path.dirname(path))
    spec = importlib.util.spec_from_file_location('calc_t%02d' % n, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.calc()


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


def fill(path, body, values):
    def sub(m):
        key = m.group(1)
        if key not in values:
            sys.exit('%s: {{%s}} non calcolato in content/calc' % (path, key))
        return values[key]
    return re.sub(r'\{\{(\w+)\}\}', sub, body)


def assemble():
    parts, metas = [], []
    for path, meta, body in tappe():
        body = fill(path, body, load_calc(meta['n']))
        metas.append(meta)
        parts.append('<article class="tappa" data-id="%s" hidden>\n%s\n</article>'
                     % (meta['id'], body))
    esame = read(os.path.join(ROOT, 'content', 'esame.html'))
    page = read(os.path.join(ROOT, 'site', 'template.html'))
    page = page.replace('/*STYLE*/', read(os.path.join(ROOT, 'site', 'style.css')))
    page = page.replace('/*APP*/', read(os.path.join(ROOT, 'site', 'app.js')))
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
