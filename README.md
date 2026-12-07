# GAL a piramide

Sito di studio per l'esame di **Geometria e Algebra Lineare** (Politecnico di Milano, sezione del prof. P. Gumenyuk).
È un solo file HTML, funziona anche offline e salva i progressi nel browser.

## Come si studia

- **Percorso a tappe.** Ogni tappa usa solo ciò che è stato spiegato nelle precedenti. È divisa in tre parti:
  - *Capire*: definizioni e teoremi, con domande brevi a cui rispondere prima di andare avanti;
  - *Vedere*: un esempio svolto, poi uno in cui fai tu i passi;
  - *Allenarsi*: esercizi dal gradino 0 al 3, il problema finale F in stile d'esame, il ripasso R, le crocette e gli esempi per la Parte C.
- **Schede.** Definizioni, enunciati e domande su ipotesi e controesempi. Tornano con la ripetizione dilazionata, e quelle sbagliate tornano subito.
- **Dimostrazioni.** Quattro gradini: leggere con il perché di ogni passo, riordinare i passi (alcuni sono sbagliati e vanno scartati), completare quelli mancanti, scriverla da soli. I teoremi ⊛ sono quelli d'esame.
- **Palestra e ripasso misto.**
  - La palestra filtra gli esercizi per tappa, gradino e stato.
  - Il ripasso misto pesca problemi da tappe diverse, mettendo prima quelli sbagliati.
  - Dove la risposta è un numero, viene controllata subito.
- **Esame.** Il formato dell'esame, le simulazioni a tempo (A/B, C, prova in itinere) e l'errata delle soluzioni ufficiali.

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
