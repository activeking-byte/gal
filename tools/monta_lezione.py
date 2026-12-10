"""Sostituisce la sezione capire di una tappa con una lezione scritta a mano.

Uso: python3 monta_lezione.py tappa.html lezione.html
Nella lezione, [[id]] indica un blocco (def, thm, qq) da riprendere identico dalla tappa attuale:
cosi' id, dimostrazioni e schede non cambiano.
"""
import re
import sys

tappa, lezione = sys.argv[1], sys.argv[2]
s = open(tappa).read()
a = s.index('<section data-tappa="capire">')
b = s.index('</section>', a) + len('</section>')
vecchia = s[a:b]


def blocco(txt, id_):
    m = re.search(r'<div class="[^"]*" (?:id|data-id)="%s"' % re.escape(id_), txt)
    if not m:
        sys.exit('blocco %s non trovato' % id_)
    depth = 0
    for t in re.finditer(r'<div\b|</div>', txt[m.start():]):
        depth += 1 if t.group(0) == '<div' else -1
        if depth == 0:
            return txt[m.start():m.start() + t.end()]


nuova = open(lezione).read().strip()
usati = re.findall(r'\[\[([\w-]+)\]\]', nuova)
nuova = re.sub(r'\[\[([\w-]+)\]\]', lambda m: blocco(vecchia, m.group(1)), nuova)
# ogni def/thm/qq con id della vecchia sezione deve restare
ids = re.findall(r'<div class="(?:def|thm|qq)[^"]*" (?:id|data-id)="([^"]+)"', vecchia)
persi = [i for i in ids if i not in usati]
if persi:
    sys.exit('blocchi non riportati: %s' % persi)
open(tappa, 'w').write(s[:a] + nuova + s[b:])
print('ok', len(usati), 'blocchi')
