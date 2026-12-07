# Regole del progetto

- Commit con autore `activeking-byte <activeking-byte@users.noreply.github.com>`, senza firme né righe Co-Authored-By.
- Nessun file privato nel repository: niente PDF, zip, appunti, dispense o testi d'esame. I materiali del corso servono
  solo come fonte; gli esercizi si riformulano, non si copiano.
- Risposte all'utente in italiano, concise.
- Notazione del docente:
  - vettori sottolineati `\vv{x}`, campo `\K`, rango `\rk(A)` (si legge r(A)), `\ker`, `\im`, `\span`, `\M_\K(m,n)`;
  - matrice completa `[A\,|\,\vv b]`, operazioni `R_2\to R_2-2R_1` e `R_1\leftrightarrow R_2`, definizioni con `:=`.
- La teoria arriva fin dove arrivano gli appunti a mano (lezione 15). Le dimostrazioni d'esame sono i teoremi ⊛.
- `make all` deve passare prima di ogni commit.

## Struttura

- `content/tappe/NN_id.html`: una tappa. Prima riga `<!--meta {"id","n","t","fonte","req"}-->`, poi tre
  `<section data-tappa="capire|vedere|allenarsi">`.
- `content/calc/<argomento>.py`: `calc()` restituisce un dizionario nome → LaTeX, con le `assert` che verificano ogni risultato.
  Nella tappa il valore si usa come `{{argomento.nome}}`, anche da tappe diverse; un nome mancante fa fallire la build.
- `content/esame.html`: formato d'esame ed errata.
- `site/`: template, CSS, app. `tools/`: build, controlli, test.

## Markup dei contenuti

| Elemento | Markup |
|---|---|
| Definizione | `<div class="def" id="d-…" data-req="id …"><span class="nome">…</span> testo</div>` |
| Teorema | `<div class="thm" id="t-…" data-tipo="teo\|prop\|lemma\|cor" [data-star] data-req="…">` con `.nome`, `.enunciato`, poi `p.dim-titolo` + `ol.dim > li` (ogni passo con `span.why`; `li[data-buco]` per scegliere i buchi del gradino 2), oppure `p.senza` |
| Passi sbagliati (gradino 1) | `<ul class="falsi"><li data-perche="perché è sbagliato">…</li></ul>` dentro il teorema |
| Domanda nel testo | `<div class="qq" [data-id="qNN-…"]><div class="d">domanda</div><div class="r">risposta</div></div>`. Con `data-id` diventa anche una scheda: usala per ipotesi, controesempi e "perché". |
| Passo "tocca a te" | `<div class="qq tuo">…</div>` in *Vedere*, dopo un esempio svolto |
| Esercizio | `<div class="ex" data-id="NN.G.K" data-g="0-3\|F\|R" [data-esame data-pt]>` con `.titolo` (`span.g`), `.testo`, `.hint`*, `.sol`, `p.sympy`, `p.fonte` |
| Risposta controllata | `<div class="auto" data-chiede="etichetta" data-val="forma1\|forma2"></div>` dentro `.ex`. Spazi e maiuscole non contano; la virgola vale come punto. |
| Crocetta | `<div class="mc" data-id data-ans="A-D" [data-sim]>` con `.q`, `ol > li` ×4, `.spieg` |
| Esempio Parte C | `<div class="esc" data-id>` con `.testo`, `.hint`, `.sol` |
| Riquadri | `.pq` (PERCHÉ…), `.note`, `.esempio` |

In ogni tappa ci devono essere:
- un problema F con `data-esame`;
- almeno una crocetta `data-sim`;
- almeno un esempio `.esc`.

Ogni passo di dimostrazione ha il suo perché. `data-req` può citare solo id già definiti prima (ordine a piramide).
`tools/checks.py` controlla tutto questo.

Le formule si scrivono `\( … \)` e `\[ … \]`, senza tag HTML dentro; `<` va scritto `&lt;`.
La build controlla che ogni formula sia valida e il browser le renderizza quando servono.
