#!/usr/bin/env python3
"""Controlla una sola tappa senza toccare la build comune.

Uso: python3 tools/check_tappa.py N
Esegue content/calc/tNN.py (asserzioni SymPy), sostituisce i segnaposto, valida tutte le formule
con KaTeX e riporta gli errori di tools/checks.py che riguardano quella tappa.
"""
import glob
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'tools'))
import build  # noqa: E402

n = int(sys.argv[1])
trovate = [t for t in build.tappe() if t[1]['n'] == n]
if not trovate:
    sys.exit('tappa %d non trovata in content/tappe' % n)
path, meta, body = trovate[0]
body = build.fill(path, body, build.load_calc(n))
os.makedirs(os.path.join(ROOT, 'build'), exist_ok=True)
raw = os.path.join(ROOT, 'build', 'tappa%02d.html' % n)
with open(raw, 'w', encoding='utf-8') as f:
    f.write(body)
r = subprocess.run(['node', os.path.join(ROOT, 'tools', 'render_math.mjs'), raw, raw + '.out'],
                   capture_output=True, text=True)
print(r.stderr.strip())
if r.returncode:
    sys.exit('formule non valide')
c = subprocess.run([sys.executable, os.path.join(ROOT, 'tools', 'checks.py')], capture_output=True, text=True)
nome = os.path.basename(path)
mie = [l for l in c.stdout.splitlines() if nome in l]
print('\n'.join(mie) if mie else 'controlli della tappa ok')
sys.exit(1 if mie else 0)
