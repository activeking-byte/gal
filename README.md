# Analisi 1 a piramide

Sito di studio per l'esame di **Analisi 1**, costruito sul motore di [gal](https://github.com/activeking-byte/gal). Lavori in corso: vedi `BRIEF.md`.

## Sviluppo

Requisiti: Python 3 con SymPy, Node 20, Playwright con Chromium (solo per i test).

```bash
npm ci
```

```bash
make all
```

Il risultato è `dist/GAL.html`. Gli altri comandi sono elencati da `make help`.

Ogni risultato numerico mostrato nel sito viene da `content/calc/<argomento>.py`, che lo calcola e lo verifica con SymPy. Nella tappa compare come segnaposto `{{argomento.nome}}`.

Quando si fa push su `main`, il workflow `.github/workflows/pages.yml` ricostruisce il sito, esegue i test e lo pubblica su GitHub Pages.
Per attivarlo: **Settings → Pages → Source: GitHub Actions**.

Le regole per scrivere i contenuti sono in [CLAUDE.md](CLAUDE.md).

## Licenze

Il codice è distribuito con licenza MIT ([LICENSE](LICENSE)), i contenuti con licenza CC BY-SA 4.0 ([LICENSE-contenuti](LICENSE-contenuti)).
I materiali del corso non fanno parte del repository.
