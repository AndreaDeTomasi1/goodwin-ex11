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
In biological systems, gene expression is not regulated in a static manner, but rather through dynamic interaction networks. The fundamental mechanism underlying the generation of biological rhythms is the *negative feedback loop with time delay*: a gene makes a protein that, after some steps, switches off the gene itself. *Under which conditions does this loop give sustained oscillations, and when do the oscillations die out?*

= Model
The variables are the concentrations (nM) of mRNA $X$, intermediate protein $Y$ and repressor $Z$; $t$ is time (s):
$ (dif X)/(dif t) = kappa_x / (1 + (Z slash K)^n) - gamma_x X, quad
  (dif Y)/(dif t) = kappa_x X - gamma_y Y, quad
  (dif Z)/(dif t) = kappa_y Y - gamma_z Z. $

#align(center, table(
  columns: 3, align: (center, left, left), stroke: none, inset: 3.5pt,
  table.hline(),
  [*Symbol*], [*Meaning*], [*Value*],
  table.hline(stroke: 0.5pt),
  [$kappa_x$], [maximum transcription speed], [1–10 nM/s],
  [$kappa_y$], [protein production rate], [1–10 s#super[−1]],
  [$kappa_z$], [rate of active repressor formation], [1–10 s#super[−1]],
  [$gamma_x$], [degradation rate of mRNA], [0.1 s#super[−1]],
  [$gamma_y$], [degradation rate of protein Y], [0.1 s#super[−1]],
  [$gamma_z$], [degradation rate of repressor Z], [0.1 s#super[−1]],
  [$K$], [concentration of the repressor at which transcription is halved], [10 nM],
  [$n$], [Hill coefficient (steepness of repression)], [8.5–16, no unit],
  table.hline(),
))

The values are illustrative, not measured. Using equal rates $gamma_x = gamma_y = gamma_z = gamma$ is a simplification. With: 
$ tilde(x) = (kappa_y kappa_z) / (gamma^2 K) x, quad 
  tilde(y) = (kappa_z) / (gamma K) y, quad 
  tilde(z) = z / K, quad
  tilde(t) = gamma t, quad
  alpha = (kappa_x kappa_y kappa_z) / (gamma^3 K) $

we get the dimensionless form used in the code:
$ (dif tilde(x))/(dif tilde(t)) = alpha / (1 + tilde(z)^n) - tilde(x), quad (dif tilde(y))/(dif tilde(t)) = tilde(x) - tilde(y), quad (dif tilde(z))/(dif tilde(t)) = tilde(y) - tilde(z). $

*Analytical result.* The steady state is $tilde(x) = tilde(y) = tilde(z) = s$, with $s(1 + s^n) = alpha$. Linearising around it, the eigenvalues satisfy $(lambda + 1)^3 = -H$, where $H = n s^n slash (1 + s^n)$. The transition from stability to instability (Hopf bifurcation) occurs at $H = 8$, where a pair of complex-conjugate eigenvalues crosses the imaginary axis. In fact, for $H > 8$, the complex conjugate eigenvalues have a positive real part, so the perturbations oscillate with increasing amplitude rather than damping out. Under the appropriate conditions of non-degeneracy and transversality, this can lead to the formation of a stable limit cycle, characterized by sustained oscillations.

$ H = n frac(s^n, 1 + s^n) > 8, quad s^n / (1 + s^n) < 1 quad => quad n > 8 $

At the critical threshold $H = 8$, we have: $s = (8/(n-8))^(1/n)$

Substituting into the definition of $alpha$, $alpha = s(1 + s^n)$, we obtain the critical value:

$ alpha_"Hopf" (n) = q^(1 slash n) (1 + q), quad q = 8 / (n - 8), quad n > 8. $

*Summary of behavior as parameters vary*
- *$n <= 8$*: For any value of $alpha$, the oscillations are *damped* and the system converges to a steady state.
- *$n > 8$*: $alpha < alpha_"c"(n)$: the oscillations are *damped*, $alpha > alpha_"c"(n)$: the oscillations are *sustained* (sustained limit cycle oscillations)

*Numerical method.* Explicit Euler and 4th-order Runge–Kutta (RK4), step $h = 0.05$, final $tilde(t) = 200$, start at $(1.15 s, 0.90 s, 1.10 s)$. An oscillation is called _sustained_ if its peak-to-peak amplitude in $tilde(t) in [150, 200]$ is larger than $0.002 max(1, s)$ and at least 98% of the amplitude in $[100, 150]$; otherwise it is _damped_.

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