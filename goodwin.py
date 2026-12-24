import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, FancyArrowPatch
from mpl_toolkits.mplot3d import proj3d
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from scipy.optimize import brentq

# ==================================================
# Parametri numerici
# ==================================================
H = 0.05                 # passo temporale (uguale per Eulero e RK4)
T = 200.0                # tempo finale
TOL_AMP = 2e-3           # ampiezza relativa minima
TOL_RATIO = 0.98         # rapporto minimo tra ampiezze di due finestre
W1 = (0.50, 0.75)        # prima finestra (frazioni di T)
W2 = (0.75, 1.00)        # seconda finestra
N_GRID = 161             # punti della griglia per ciascun parametro
N_LIM, A_LIM = (8.5, 16.0), (1.0, 10.0)

plt.rcParams.update({
    "font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
    "figure.facecolor": "white", "savefig.facecolor": "white",
})

# ==================================================
# Modello e integratori (vettorizzati sui parametri)
# ==================================================
def goodwin(u, alpha, n):
    x, y, z = u
    zp = np.maximum(z, 0)
    return np.array([alpha / (1 + zp**n) - x, x - y, y - z])

def euler_step(u, h, alpha, n):
    return u + h * goodwin(u, alpha, n)

def rk4_step(u, h, alpha, n):
    k1 = goodwin(u, alpha, n)
    k2 = goodwin(u + h*k1/2, alpha, n)
    k3 = goodwin(u + h*k2/2, alpha, n)
    k4 = goodwin(u + h*k3, alpha, n)
    return u + h*(k1 + 2*k2 + 2*k3 + k4)/6

def equilibrium(alpha, n):
    return brentq(lambda s: s*(1 + s**n) - alpha, 0, alpha + 1)

equilibrium_v = np.vectorize(equilibrium)

def initial_state(s):
    return np.array([1.15*s, 0.90*s, 1.10*s])

def simulate(n, alpha, step=rk4_step, h=H, T=T):
    steps = int(round(T/h))
    t = np.linspace(0, T, steps + 1)
    u = np.zeros((steps + 1, 3))
    u[0] = initial_state(equilibrium(alpha, n))
    for i in range(steps):
        u[i+1] = step(u[i], h, alpha, n)
    return t, u

# ==================================================
# Classificazione
# ==================================================
def classify_grid(ns, alphas, step, h=H, T=T):
    """True = oscillazione sostenuta. Matrice di forma (alpha, n)."""
    N, A = np.meshgrid(ns, alphas)
    S = equilibrium_v(A, N)
    u = initial_state(S)
    steps = int(round(T/h))
    limits = [(int(a*steps), int(b*steps)) for a, b in (W1, W2)]
    lo = [np.full(u.shape, np.inf) for _ in limits]
    hi = [np.full(u.shape, -np.inf) for _ in limits]

    for i in range(1, steps + 1):
        u = step(u, h, A, N)
        for k, (a, b) in enumerate(limits):
            if a <= i <= b:
                lo[k] = np.minimum(lo[k], u)
                hi[k] = np.maximum(hi[k], u)

    A1, A2 = [(hi[k] - lo[k]).max(axis=0) for k in range(2)]
    ratio = A2 / np.maximum(A1, 1e-300)
    return (A2 > TOL_AMP*np.maximum(1, S)) & (ratio > TOL_RATIO)

# ==================================================
# Soglie di Hopf teoriche
# ==================================================
def threshold_curve(n, K):
    """Curva alpha(n) su cui n*s^n/(1+s^n) = K."""
    q = K / (n - K)
    return q**(1/n) * (1 + q)

# Modello continuo: K = 8. Eulero sposta la soglia: |1 + h*lambda| = 1
r_euler = (-(1 - H) + np.sqrt((1 - H)**2 + 4*H*(2 - H))) / (2*H)
K_EULER = r_euler**3

# ==================================================
# Casi rappresentativi (scelti rispetto alla soglia)
# ==================================================
n_case = 11.0
a_crit = threshold_curve(n_case, 8)
CASES = [
    ("A", "Oscillazione smorzata", n_case, 0.7*a_crit, "#1565c0", "o"),
    ("B", "Oscillazione sostenuta", n_case, 1.5*a_crit, "#c62828", "s"),
]

# ==================================================
# Figura 1: mappe dei regimi, Eulero vs RK4
# ==================================================
ns = np.linspace(*N_LIM, N_GRID)
alphas = np.linspace(*A_LIM, N_GRID)
maps = {"Eulero": classify_grid(ns, alphas, euler_step),
        "RK4": classify_grid(ns, alphas, rk4_step)}

C_DAMP, C_SUST = "#dbe9f6", "#f6b89e"
fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), sharey=True,
                         layout="constrained")

for ax, (name, reg) in zip(axes[:2], maps.items()):
    ax.pcolormesh(ns, alphas, reg, cmap=ListedColormap([C_DAMP, C_SUST]),
                  vmin=0, vmax=1, shading="nearest", rasterized=True)
    ax.set_title(f"{name}  (h = {H})")

# Terzo pannello: dove i due metodi non concordano
diff = maps["Eulero"].astype(int) - maps["RK4"].astype(int)
C_PLUS, C_MINUS = "#7b4fa3", "#2e7d32"
axes[2].pcolormesh(ns, alphas, diff,
                   cmap=ListedColormap([C_MINUS, "#f2f2f2", C_PLUS]),
                   vmin=-1, vmax=1, shading="nearest", rasterized=True)
axes[2].set_title(f"Disaccordo: {np.mean(diff != 0):.1%} della griglia")

n_fine = np.linspace(*N_LIM, 400)
for ax in axes:
    ax.plot(n_fine, threshold_curve(n_fine, 8), color="black", lw=2.2)
    ax.plot(n_fine, threshold_curve(n_fine, K_EULER), color="black",
            lw=1.8, ls="--")
    for tag, _, n, a, color, marker in CASES:
        ax.scatter(n, a, s=130, marker=marker, color=color,
                   edgecolor="white", linewidth=2, zorder=5)
        ax.annotate(tag, (n, a), xytext=(9, 5), textcoords="offset points",
                    fontsize=14, fontweight="bold", color=color)
    ax.set_xlim(*N_LIM)
    ax.set_ylim(*A_LIM)
    ax.set_xlabel("Coefficiente di Hill $n$")
axes[0].set_ylabel(r"Parametro di produzione $\alpha$")

handles = [
    Patch(color=C_DAMP, label="Smorzata"),
    Patch(color=C_SUST, label="Sostenuta"),
    Patch(color=C_PLUS, label="Sostenuta solo con Eulero"),
    Line2D([], [], color="black", lw=2.2, label="Hopf teorica"),
    Line2D([], [], color="black", ls="--", label="Soglia discreta di Eulero"),
]
if np.any(diff < 0):
    handles.insert(3, Patch(color=C_MINUS, label="Sostenuta solo con RK4"))
fig.legend(handles=handles, loc="outside lower center", ncol=6, frameon=False)
fig.suptitle("Modello di Goodwin: regimi dinamici", fontsize=16,
             fontweight="bold")
fig.savefig("parameter_map.png", dpi=300)

# ==================================================
# Figura 2: ritratti di fase (RK4)
# ==================================================
class Arrow3D(FancyArrowPatch):
    """Punta di freccia di dimensione fissa sullo schermo, anche in 3D."""
    def __init__(self, p0, p1, **kw):
        super().__init__((0, 0), (0, 0), **kw)
        self._p = np.array([p0, p1]).T

    def do_3d_projection(self, renderer=None):
        xs, ys, zs = proj3d.proj_transform(*self._p, self.axes.M)
        self.set_positions((xs[0], ys[0]), (xs[1], ys[1]))
        return np.min(zs)

def add_arrows(ax, u, span, fractions):
    """Frecce a frazioni fissate della lunghezza della traiettoria."""
    length = np.r_[0, np.cumsum(np.linalg.norm(np.diff(u, axis=0)/span, axis=1))]
    for f in fractions:
        i = min(np.searchsorted(length, f*length[-1]), len(u) - 4)
        ax.add_artist(Arrow3D(u[i], u[i+3], arrowstyle="-|>",
                              mutation_scale=24, color="black", lw=1.2,
                              shrinkA=0, shrinkB=0, zorder=8))

fig = plt.figure(figsize=(14, 6.5))
cmap, norm = plt.get_cmap("viridis"), Normalize(0, 60)

for k, (tag, title, n, a, color, marker) in enumerate(CASES):
    t, u = simulate(n, a, T=120)
    s = equilibrium(a, n)
    ax = fig.add_subplot(1, 2, k+1, projection="3d",
                         computed_zorder=False)

    seg = np.stack([u[:-1], u[1:]], axis=1)
    line = Line3DCollection(seg, cmap=cmap, norm=norm, lw=1.7)
    line.set_array(t[:-1])
    ax.add_collection3d(line)

    ax.scatter(*u[0], s=70, color="white", edgecolor="black", lw=1.8,
               depthshade=False, label="Condizione iniziale", zorder=9)
    ax.scatter(s, s, s, s=150, marker="*", color=color, depthshade=False,
               label="Equilibrio", zorder=9)

    lo, hi = u.min(axis=0), u.max(axis=0)
    span = hi - lo
    ax.set_xlim(lo[0]-0.08*span[0], hi[0]+0.08*span[0])
    ax.set_ylim(lo[1]-0.08*span[1], hi[1]+0.08*span[1])
    ax.set_zlim(lo[2]-0.08*span[2], hi[2]+0.08*span[2])
    if tag == "B":   # ultimi istanti: ciclo limite
        ax.plot(*u[t > t[-1] - 4].T, color=color, lw=3.5, zorder=6,
                label="Ciclo limite")
    add_arrows(ax, u, span, [0.03, 0.14, 0.32] if tag == "A"
               else [0.02, 0.10, 0.30, 0.95])

    ax.set_xlabel("mRNA $x$", labelpad=8)
    ax.set_ylabel("Proteina $y$", labelpad=8)
    ax.set_zlabel("Repressore $z$", labelpad=8)
    ax.set_title(f"{tag}: {title}\n$n$ = {n:.2f},  $\\alpha$ = {a:.2f}",
                 color=color)
    ax.view_init(elev=24, azim=-55)
    ax.set_box_aspect(None, zoom=0.9)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor("#f7f7f7")
    ax.legend(loc="upper left", frameon=False)

fig.subplots_adjust(left=0.01, right=0.89, bottom=0.04, top=0.88, wspace=0.08)
cax = fig.add_axes([0.93, 0.2, 0.012, 0.55])
fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
             label="Tempo", extend="max")
fig.savefig("phase_space.png", dpi=300)

# ==================================================
# Riepilogo tecnico
# ==================================================
print("=" * 62)
print("PARAMETRI NUMERICI")
print(f"  Metodi: Eulero esplicito (ordine 1), RK4 (ordine 4)")
print(f"  Passo h = {H},  T finale = {T},  passi = {int(round(T/H))}")
print(f"  Griglia: {N_GRID} x {N_GRID},  n in {N_LIM},  alpha in {A_LIM}")
print(f"  Condizione iniziale: (1.15 s, 0.90 s, 1.10 s)")
print("CRITERIO DI CLASSIFICAZIONE")
print(f"  A1 = ampiezza picco-picco per t in [{W1[0]*T:.0f}, {W1[1]*T:.0f}]")
print(f"  A2 = ampiezza picco-picco per t in [{W2[0]*T:.0f}, {W2[1]*T:.0f}]")
print(f"  (transitorio scartato: t < {W1[0]*T:.0f})")
print(f"  Sostenuta se A2 > {TOL_AMP}*max(1,s)  e  A2/A1 > {TOL_RATIO}")
print(f"  Altrimenti smorzata")
print("SOGLIE TEORICHE  (K = n s^n / (1+s^n))")
print(f"  Modello continuo: K = 8")
print(f"  Eulero con h = {H}: K = {K_EULER:.3f}")
print("CONFRONTO")
print(f"  Punti con classificazione diversa: {np.sum(diff != 0)} "
      f"({np.mean(diff != 0):.2%})")
for tag, title, n, a, *_ in CASES:
    res = {m: "sostenuta" if classify_grid([n], [a], st)[0, 0] else "smorzata"
           for m, st in [("Eulero", euler_step), ("RK4", rk4_step)]}
    print(f"  Punto {tag} (n={n:.2f}, alpha={a:.2f}): "
          f"Eulero -> {res['Eulero']}, RK4 -> {res['RK4']}")
print("=" * 62)

plt.show()