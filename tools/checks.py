#!/usr/bin/env python3
"""Controlli sulle sorgenti: la build fallisce se uno non passa.

- prerequisiti (data-req) che puntano a id inesistenti o definiti dopo (ordine a piramide);
- id duplicati;
- crocette senza 4 alternative o con risposta fuori da A-D;
- esercizi ed esempi senza soluzione; tappe senza problema finale d'esame;
- teoremi con dimostrazione senza perché; teoremi senza enunciato;
- risposte automatiche senza valore;
- segnaposto {{nome}} senza valore (lo fa gia' build.py) ;
- file privati tracciati da git (pdf, zip, materiali del corso).
"""
import glob
import json
import os
import re
import subprocess
import sys
from html.parser import HTMLParser

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
errori = []


def err(path, msg):
    errori.append('%s: %s' % (os.path.relpath(path, ROOT), msg))


class Nodo:
    def __init__(self, tag, attrs, padre):
        self.tag, self.attrs, self.padre, self.figli = tag, dict(attrs), padre, []
        self.cls = set((self.attrs.get('class') or '').split())

    def tutti(self):
        for f in self.figli:
            yield f
            yield from f.tutti()

    def trova(self, cls=None, tag=None):
        return [n for n in self.tutti() if (cls is None or cls in n.cls) and (tag is None or n.tag == tag)]


VUOTI = {'br', 'hr', 'img', 'input', 'meta', 'link', 'col', 'wbr'}


class Albero(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.radice = Nodo('root', [], None)
        self.cur = self.radice

    def handle_starttag(self, tag, attrs):
        n = Nodo(tag, attrs, self.cur)
        self.cur.figli.append(n)
        if tag not in VUOTI:
            self.cur = n

    def handle_endtag(self, tag):
        n = self.cur
        while n is not self.radice and n.tag != tag:
            n = n.padre
        if n is not self.radice:
            self.cur = n.padre


def controlla_tappe():
    visti = {}          # id -> (numero tappa, ordine)
    ordine = 0
    ids_ex = set()
    pending = []        # (path, id, req, ordine)
    tappe = sorted(glob.glob(os.path.join(ROOT, 'content', 'tappe', '*.html')))
    numeri = []
    for path in tappe:
        src = open(path, encoding='utf-8').read()
        m = re.match(r'<!--meta (.*?)-->\n', src)
        if not m:
            err(path, 'manca la riga meta')
            continue
        meta = json.loads(m.group(1))
        for k in ('id', 'n', 't', 'fonte'):
            if k not in meta:
                err(path, 'meta senza "%s"' % k)
        numeri.append(meta.get('n'))
        a = Albero()
        a.feed(src[m.end():])
        r = a.radice
        sezioni = [n.attrs.get('data-tappa') for n in r.trova(tag='section')]
        if sezioni != ['capire', 'vedere', 'allenarsi']:
            err(path, 'sezioni %s invece di capire, vedere, allenarsi' % sezioni)
        for n in r.tutti():
            i = n.attrs.get('id') or (n.attrs.get('data-id') if n.cls & {'ex', 'mc', 'esc', 'qq'} else None)
            if i:
                if i in visti or i in ids_ex:
                    err(path, 'id duplicato %s' % i)
                if n.attrs.get('id'):
                    ordine += 1
                    visti[i] = ordine
                else:
                    ids_ex.add(i)
            if n.attrs.get('data-req') is not None:
                for q in n.attrs['data-req'].split():
                    pending.append((path, i or n.tag, q, visti.get(i, ordine + 1)))
        for d in r.trova('def') + r.trova('thm'):
            if not d.trova('nome'):
                err(path, '%s senza nome' % d.attrs.get('id'))
            if not d.attrs.get('id'):
                err(path, 'definizione o teorema senza id')
        for t in r.trova('thm'):
            if not t.trova('enunciato'):
                err(path, '%s senza enunciato' % t.attrs.get('id'))
            dims = t.trova('dim')
            if not dims and not t.trova('senza'):
                err(path, '%s: né dimostrazione né nota "senza"' % t.attrs.get('id'))
            for d in dims:
                passi = [f for f in d.figli if f.tag == 'li']
                if len(passi) < 2:
                    err(path, '%s: dimostrazione con meno di 2 passi' % t.attrs.get('id'))
                for k, li in enumerate(passi, 1):
                    if not li.trova('why'):
                        err(path, '%s: passo %d senza perché' % (t.attrs.get('id'), k))
            if 'data-star' in t.attrs and not dims:
                err(path, '%s: teorema ⊛ senza dimostrazione' % t.attrs.get('id'))
        for mc in r.trova('mc'):
            ol = [f for f in mc.figli if f.tag == 'ol']
            n_alt = len([f for f in ol[0].figli if f.tag == 'li']) if ol else 0
            if n_alt != 4:
                err(path, 'crocetta %s con %d alternative' % (mc.attrs.get('data-id'), n_alt))
            if mc.attrs.get('data-ans') not in ('A', 'B', 'C', 'D'):
                err(path, 'crocetta %s: risposta %r' % (mc.attrs.get('data-id'), mc.attrs.get('data-ans')))
            if not mc.trova('spieg') or not mc.trova('q'):
                err(path, 'crocetta %s senza domanda o spiegazione' % mc.attrs.get('data-id'))
        for ex in r.trova('ex') + r.trova('esc'):
            if not ex.trova('sol') or not ex.trova('testo'):
                err(path, 'esercizio %s senza testo o soluzione' % ex.attrs.get('data-id'))
        for ex in r.trova('ex'):
            if ex.attrs.get('data-g') not in ('0', '1', '2', '3', 'F', 'R'):
                err(path, 'esercizio %s: gradino %r' % (ex.attrs.get('data-id'), ex.attrs.get('data-g')))
        for q in r.trova('qq'):
            if not q.trova('d') or not q.trova('r'):
                err(path, 'domanda senza .d o .r')
        for au in r.trova('auto'):
            if not au.attrs.get('data-val'):
                err(path, 'risposta automatica senza data-val')
        if not [e for e in r.trova('ex') if 'data-esame' in e.attrs]:
            err(path, 'nessun problema finale con data-esame')
        if not r.trova('esc'):
            err(path, 'nessun esempio di Parte C')
        if not [m for m in r.trova('mc') if 'data-sim' in m.attrs]:
            err(path, 'nessuna crocetta per la simulazione')
    if numeri != list(range(1, len(numeri) + 1)):
        err(os.path.join(ROOT, 'content', 'tappe'), 'numeri di tappa non consecutivi: %s' % numeri)
    for path, chi, q, pos in pending:
        if q not in visti:
            err(path, '%s richiede %s, che non esiste' % (chi, q))
        elif visti[q] >= pos:
            err(path, '%s richiede %s, che viene dopo' % (chi, q))


def controlla_privati():
    try:
        out = subprocess.run(['git', 'ls-files'], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return
    for f in out.split('\n'):
        if re.search(r'\.(pdf|zip|docx?|pptx?)$', f, re.I) or f.startswith('materiali/'):
            err(os.path.join(ROOT, f), 'file privato tracciato da git')


if __name__ == '__main__':
    controlla_tappe()
    controlla_privati()
    if errori:
        print('\n'.join(errori))
        sys.exit('%d problemi' % len(errori))
    print('controlli ok')
