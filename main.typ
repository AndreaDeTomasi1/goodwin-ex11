#set page(paper: "a4", margin: (x: 1.8cm, y: 1.5cm), numbering: "1")
#set text(size: 10.5pt, lang: "en")
#set par(justify: true)
#set heading(numbering: none)
#show heading: it => block(above: 0.9em, below: 0.6em, text(size: 12pt, fill: rgb("#1f4e79"), it.body))

#align(center)[
  #text(size: 16pt, weight: "bold")[When does a genetic feedback loop oscillate?] \
  The Goodwin model #h(1em) · #h(1em) _Andrea De Tomasi_
]

= Question
Many cell processes are rhythmic. A simple way to make a rhythm is *delayed negative feedback*: a gene makes a protein that, after some steps, switches off the gene itself. *Under which conditions does this loop give sustained oscillations, and when do the oscillations die out?*

= Model
The variables are the concentrations (nM) of mRNA $X$, intermediate protein $Y$ and repressor $Z$; $t$ is time (min):
$ (dif X)/(dif t) = v / (1 + (Z slash K)^n) - delta X, quad
  (dif Y)/(dif t) = delta X - delta Y, quad
  (dif Z)/(dif t) = delta Y - delta Z. $

#align(center, table(
  columns: 3, align: (center, left, left), stroke: none, inset: 3.5pt,
  table.hline(),
  [*Symbol*], [*Meaning*], [*Value*],
  table.hline(stroke: 0.5pt),
  [$v$], [maximum transcription rate], [1–10 nM/min (A: 2.81, B: 6.01)],
  [$delta$], [degradation rate, also used for translation and conversion], [0.1 min#super[−1]],
  [$K$], [repressor level giving half repression], [10 nM],
  [$n$], [Hill coefficient (steepness of repression)], [8.5–16 (A and B: 11), no unit],
  table.hline(),
))

The values are illustrative, not measured. Using equal rates is a simplification. With $x = X slash K$ (same for $y$, $z$), $tau = delta t$ and $alpha = v slash (delta K)$ we get the dimensionless form used in the code:
$ dot(x) = alpha / (1 + z^n) - x, quad dot(y) = x - y, quad dot(z) = y - z. $

*Analytical result.* The steady state is $x = y = z = s$, with $s(1 + s^n) = alpha$. Linearising around it, the eigenvalues satisfy $(lambda + 1)^3 = -H$, where $H = n s^n slash (1 + s^n)$. The steady state becomes unstable (Hopf bifurcation) when $H = 8$, that is on the curve
$ alpha_"Hopf" (n) = q^(1 slash n) (1 + q), quad q = 8 / (n - 8), quad n > 8. $

*Numerical method.* Explicit Euler and 4th-order Runge–Kutta (RK4), step $h = 0.05$, final $tau = 200$, start at $(1.15 s, 0.90 s, 1.10 s)$. An oscillation is called _sustained_ if its peak-to-peak amplitude in $tau in [150, 200]$ is larger than $0.002 max(1, s)$ and at least 98% of the amplitude in $[100, 150]$; otherwise it is _damped_.

= Result
#figure(
  image("figure.png", width: 92%),
  caption: [(a, b) Damped and sustained regions found with Euler and RK4, compared with the analytical Hopf curve (solid) and the threshold predicted for Euler (dashed). (c, d) RK4 trajectories for points A and B; circle: start, star: steady state, arrows: direction of time.],
)

RK4 agrees with the theory: the median distance between the numerical and the analytical boundary is 0.08 in $alpha$ (grid spacing 0.06). For Euler it is 0.74. Euler adds artificial energy to the oscillation: its threshold is given by $|1 + h lambda| = 1$, which lowers the critical value from $H = 8$ to $H approx 6.53$. So point A looks sustained with Euler, but it is really damped.

= Interpretation
The repressor acts on its gene only after a delay. When the gene is active, repressor slowly builds up; when it finally shuts the gene off, the existing molecules must first be degraded before the gene turns on again. This delay makes the system overshoot. If repression is weak or gradual (low $alpha$ or $n$), each overshoot is smaller than the previous one and the cell reaches a constant level (point A). If production is high and repression is switch-like, the system never settles and produces a regular rhythm (point B). Its period is about 3.7 time units, about 37 min with the chosen $delta$.

= Limitation
The model oscillates only if $n > 8$. This is very steep: real transcription factors usually have much lower Hill coefficients. The model probably misses mechanisms that help oscillations, such as extra delay steps (for example nuclear transport) or saturating (enzymatic) degradation. *Test:* in a synthetic circuit, measure the repression curve to estimate $n$, and follow single cells with a fluorescent reporter. Clear sustained oscillations with a measured $n < 8$ would show that this model is not sufficient.