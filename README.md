# Ex. 11 - Oscillations in gene networks (Goodwin model)

Corso: *Modeling and quantitative approaches to life science* (UniTo, AI for Biomedicine and Healthcare).

## Obiettivo
Simulare il modello di Goodwin rescalato (handout §5.3) e capire per quali valori di
`n` (ripidità della repressione) e `alpha` (forza della produzione) le oscillazioni
sono sostenute o smorzate. Estensione (**da concordare col docente**): confronto
con la soglia analitica di Hopf `alpha_c(n)`, derivata in `notes/theory.md`.

## Struttura
```
goodwin.py          script unico (< 100 righe): riproduce figure_goodwin.png
figure_goodwin.png  figura del report (3 pannelli)
report/report.tex   scheletro del report (max 2 pagine) con la struttura richiesta
notes/theory.md     derivazione della biforcazione di Hopf
notes/oral_prep.md  domande tipiche per l'orale
requirements.txt
```

## Uso
```bash
pip install -r requirements.txt
python goodwin.py          # ~30-60 s, produce figure_goodwin.png
cd report && pdflatex report.tex
```

## Cosa mostra la figura
1. Serie temporali sostenute (alpha > alpha_c).
2. Serie temporali smorzate (alpha < alpha_c).
3. Mappa (n, alpha): ampiezza numerica di z a tempi lunghi + curva analitica alpha_c(n).

## Da fare (checklist)
- [ ] Scrivere al docente per concordare l'estensione con l'analisi di Hopf
- [ ] Capire ogni riga di `goodwin.py` (all'orale devi modificarlo dal vivo)
- [ ] Compilare `report/report.tex` con parole tue (max 2 pagine)
- [ ] Consegnare report + script almeno 1 settimana prima dell'orale
- [ ] Portare il portatile con Python funzionante

## Nota sull'handout
Lo script dell'handout (§5.3) usa Euler esplicito e ha `n = 20` con
`alpha = (8/(n-8))**(1/n) * n/(n-8)`: è esattamente `alpha_c(20)`, cioè il punto di
Hopf. Inoltre disegna `t*dt` sull'asse x dopo aver già usato `t = np.arange(0, tmax, dt)`,
quindi l'asse del tempo è sbagliato (scalato di dt).
