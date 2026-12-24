#set page(
  paper: "a4",
  margin: 2cm,
)
#set text(size: 11pt, lang: "it")
#set par(justify: true)

#align(center)[
  #text(size: 16pt, weight: "bold")[Ex. 11 --- Oscillations in gene networks: the Goodwin model]

  TODO nome cognome
]

#v(0.5em)

= Question

Un anello di retroazione negativa a tre variabili può generare oscillazioni sostenute?
Nel modello di Goodwin analizziamo per quali valori della ripidità della repressione
$n$ e della forza di produzione $alpha$ il punto fisso è instabile e il sistema
entra in un ciclo limite.

= Model

Le concentrazioni adimensionali $x$, $y$ e $z$ descrivono rispettivamente i livelli
della molecola a monte, dell'intermedio e dell'effettore finale. Il tempo è
anch'esso adimensionale. Il modello rescalato è

$ dot(x) = alpha/(1 + z^n) - x, quad
  dot(y) = x - y, quad
  dot(z) = y - z. $

Il parametro $alpha>0$ rappresenta la velocità di produzione asintotica, mentre
$n>0$ controlla la pendenza della repressione negativa esercitata da $z$ sulla
produzione di $x$. Le simulazioni usano $n=12$ e confrontano $alpha$ al di sopra
e al di sotto della soglia analitica di Hopf.

= Result

#align(center)[
  #image("../figure_goodwin.png", width: 100%)
]

#text(size: 9.5pt)[
  *Figura.* Nei primi due pannelli sono riportate le concentrazioni adimensionali
  $x$, $y$ e $z$. Per $n=12$, $alpha=1.5 alpha_c$ produce oscillazioni sostenute,
  mentre $alpha=0.6 alpha_c$ produce oscillazioni smorzate verso il punto fisso.
  Il terzo pannello mostra l'ampiezza numerica a tempi lunghi in funzione di $n$
  e $alpha$; la curva tratteggiata bianca rappresenta la soglia analitica
  $alpha_c(n)=(8/(n-8))^(1/n) n/(n-8)$.
]

= Interpretation

Il ritardo nelle tre reazioni consecutiva e la retroazione negativa possono
produrre comportamenti oscillatori quando la repressione è sufficientemente
ripida. L'analisi lineare attorno al punto fisso $x=y=z=z^*$, con
$z^*(1+(z^*)^n)=alpha$, dà una soglia $g=n(z^*)^n/(1+(z^*)^n)=8$.
Pertanto $n>8$ è necessario e il punto fisso perde stabilità quando
$alpha>alpha_c(n)$. Nel regime instabile si osserva un ciclo limite; al di sotto
della soglia le perturbazioni vengono smorzate.

= Limitation

Il modello è deterministico e non include rumore molecolare, ritardi distribuiti
o effetti discreti dovuti a poche molecole. Questi effetti possono essere testati
aggiungendo rumore o ritardi alle equazioni e confrontando la soglia numerica e
l'ampiezza delle oscillazioni.
