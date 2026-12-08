# Analisi di Hopf del Goodwin rescalato

Sistema: x' = α/(1+zⁿ) − x,  y' = x − y,  z' = y − z.

## Punto fisso
x = y = z = z*, con  z*(1 + z*ⁿ) = α.
La funzione z ↦ z(1+zⁿ) è strettamente crescente da 0 a ∞, quindi z* esiste ed è unico per ogni α > 0.

## Linearizzazione
Con g := −∂/∂z [α/(1+zⁿ)] in z*:

    g = α n z*^{n−1} / (1+z*ⁿ)² = n z*ⁿ / (1+z*ⁿ)     (usando α = z*(1+z*ⁿ))

La Jacobiana è una "catena" e il polinomio caratteristico è

    (λ+1)³ + g = 0   ⟹   λ_k = −1 + g^{1/3} e^{iπ(2k+1)/3},  k = 0,1,2.

Per k = 0:  Re λ = −1 + g^{1/3}/2,  Im λ = g^{1/3}·√3/2.

## Soglia
Instabilità ⇔ Re λ > 0 ⇔ **g > 8**.
Poiché z*ⁿ/(1+z*ⁿ) < 1, vale g < n: servono **n > 8** per avere oscillazioni sostenute.
Per n > 8, g = 8 ⇔ z*ⁿ = 8/(n−8), da cui

    α_c(n) = (8/(n−8))^{1/n} · n/(n−8).

Poiché g cresce con α, il punto fisso è stabile per α < α_c e instabile per α > α_c.

## Frequenza alla soglia
g = 8 ⟹ ω = √3 ⟹ periodo T = 2π/√3 ≈ 3.63 (tempo rescalato).
**Esercizio:** verificalo misurando il periodo nella simulazione vicino alla soglia.

## Da verificare / domande aperte
- La biforcazione è supercritica (limit cycle stabile che nasce con ampiezza ~ √(α−α_c))?
  Controlla guardando come cresce l'ampiezza nella mappa.
- Vicino alla soglia lo smorzamento è lentissimo: il confine numerico può spostarsi
  all'aumentare di T. Prova T = 300, 1000 e commenta.
