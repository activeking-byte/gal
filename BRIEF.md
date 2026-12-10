# Brief di avvio: sito di studio per Analisi 1

Questo repository nasce dal motore di `activeking-byte/gal` (Geometria e Algebra Lineare), già finito e testato.
`content/` contiene ancora le 16 tappe di algebra **come esempio funzionante**: servono da modello per markup, stile e
controlli, e vanno sostituite tappa per tappa con quelle di Analisi 1. Quando l'ultima tappa di algebra sparisce,
cancella anche i moduli di `content/calc/` che non servono più.

## Regole dell'utente (da rispettare sempre)
- Commit con autore `activeking-byte <activeking-byte@users.noreply.github.com>`, **nessuna** riga Co-Authored-By né firme.
  Comando: `git -c user.name=activeking-byte -c user.email=activeking-byte@users.noreply.github.com commit …`
- Nessun file privato nel repository: i materiali del corso (PDF, appunti, temi d'esame) sono solo fonti, non si copiano,
  gli esercizi si riformulano.
- Risposte in italiano, concise, dirette, senza complimenti. Niente stime di tempo.
- Segui la notazione del docente. La teoria arriva fin dove arrivano gli appunti a mano.
- Ordine delle tappe: quello più sensato per imparare, non per forza quello del corso.
- Lavora in autonomia senza fermarti a ogni passo; per lavori lunghi si possono usare sotto-agenti (anche Sonnet).
- `make all` deve passare prima di ogni commit.

## Cosa ha imparato il progetto GAL (non ripetere gli errori)
1. **Spiegazioni prima delle formule.** Lo studente si è lamentato che il sito "butta addosso formule e simboli senza
   spiegazioni semplici". Ogni concetto: problema → intuizione a parole con esempio a numeri piccoli → definizione/teorema →
   come si legge e a cosa serve.
2. **Figure che accompagnano il testo, non lo sostituiscono.** "Non devi diminuire il testo, ma accompagnarlo con illustrazioni."
   Il testo deve citare la figura ("nella figura, trascina…") e dire che cosa osservare.
3. **Niente riquadri colorati a blocchi.** La sezione *Capire* è una lezione continua in prosa (`<p>`, `<h2>`, liste); restano
   come blocchi solo `.def`, `.thm`, `.qq` (alimentano schede e dimostrazioni). Chiude con `<h2>In sintesi</h2><ul class="sintesi">`.
4. **Layout scelto:** stile chiaro "da quaderno", due colonne su schermi larghi (figure a destra, sticky), home con mappa del
   percorso, cruscotto progressi, "cosa fare oggi". Su telefono deve funzionare senza scorrimento orizzontale a 375 px.
5. **Argomenti difficili** meritano figure a due pannelli (prima → dopo) e un paragrafo finale "procedimento d'esame in ordine".
6. **Ogni numero mostrato** viene da `content/calc/*.py` con `assert` SymPy, mai scritto a mano senza verifica.
7. Dopo aver scritto le tappe, una **revisione matematica** separata (anche con sotto-agenti, 4 tappe ciascuno) trova errori veri.

## Motore (già pronto)
- `tools/build.py`: assembla `content/tappe/NN_*.html`, sostituisce `{{modulo.nome}}`, tipografia (virgolette «», apostrofi),
  include `site/` (template, CSS, `app.js`, figure `viz.js` e `viz2.js`); `tools/render_math.mjs` valida KaTeX.
- `tools/checks.py`, `tools/check_tappa.py N`: controlli su markup, prerequisiti (`data-req`), esercizi, crocette.
- `tools/test_ui.mjs`: test Playwright (serve `NODE_PATH=$(npm root -g)`, già nel Makefile).
- `tools/monta_lezione.py tappa.html lezione.html`: sostituisce la sezione *Capire*; `[[id]]` riprende blocchi esistenti.
- Progressi in `localStorage` con chiave `an1:v1` (diversa da `gal:v1`: i siti condivideranno lo stesso dominio).
- Figure: `piano(el, R)` in `site/viz.js` (vettori trascinabili, rette, poligoni), `cursore(...)` e `duePiani(...)` in
  `site/viz2.js`. Per Analisi servirà un helper per **grafici di funzioni** `y=f(x)` (assi con scala, curva campionata,
  punto trascinabile sull'asse x): da aggiungere in un nuovo `site/viz3.js` e includerlo in `tools/build.py`.
  Figure utili: limite con ε-δ (fascia orizzontale e verticale), successioni, derivata come secante → tangente,
  Taylor con grado regolabile, Riemann con n rettangoli, studio di funzione (segno di f′ e f″), serie e somme parziali.
- Le macro KaTeX di algebra (`\vv`, `\K`, `\rk`, `\span`, …) stanno in `tools/render_math.mjs` / `site/app.js`:
  aggiungere quelle di Analisi secondo la notazione del docente.

## Da adattare all'inizio
- `site/template.html`: nome del docente, testi della home.
- `content/esame.html` e le simulazioni (`app.js`: tipi "ab", "c", "itinere"): adattarle al formato d'esame di Analisi 1.
- `CLAUDE.md`: sezione notazione, dopo aver letto i materiali.
- `README.md`, `.github/workflows/pages.yml` (pubblica `dist/GAL.html` come `index.html`; il nome del file si può lasciare).
- `tools/test_ui.mjs` cita tappe di algebra (es. `t/basi`): aggiornarli quando le tappe cambiano.

## Procedimento consigliato
1. Leggere i materiali (programma, appunti, slide, temi d'esame), fissare notazione e confine della teoria.
2. Proporre all'utente l'elenco delle tappe in ordine logico, con i prerequisiti.
3. Scrivere una tappa modello completa (capire + vedere + allenarsi + figure), farla approvare.
4. Scrivere le altre seguendo il modello; revisione matematica; `make all`; commit e push.

## Portale unico
Il sito finirà sotto `activeking-byte.github.io/analisi/`, accanto a `/gal/` e al sito di informatica, con una pagina
d'ingresso comune nel repository `activeking-byte.github.io`.
