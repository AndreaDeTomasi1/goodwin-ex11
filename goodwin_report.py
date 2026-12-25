"""Goodwin oscillator: reproduces figure.png of the report."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, FancyArrowPatch
from mpl_toolkits.mplot3d import proj3d
from scipy.optimize import brentq

h, T, N = 0.05, 200.0, 161          # time step, final time, grid size
TOL_AMP, TOL_RATIO = 2e-3, 0.98     # classification thresholds

def f(u, a, n):                     # dimensionless Goodwin model
    x, y, z = u
    return np.array([a / (1 + np.maximum(z, 0)**n) - x, x - y, y - z])
def euler(u, a, n):
    return u + h * f(u, a, n)
def rk4(u, a, n):
    k1 = f(u, a, n)
    k2 = f(u + h*k1/2, a, n)
    k3 = f(u + h*k2/2, a, n)
    k4 = f(u + h*k3, a, n)
    return u + h * (k1 + 2*k2 + 2*k3 + k4) / 6
equil = np.vectorize(lambda a, n: brentq(lambda s: s*(1 + s**n) - a, 0, a + 1))

def simulate(a, n, step, t_end=T):
    u = [np.array([1.15, 0.90, 1.10]) * equil(a, n)]
    for _ in range(int(round(t_end / h))):
        u.append(step(u[-1], a, n))
    return np.array(u)
def sustained(a, n, step):          # works on whole grids, without storing them
    s = equil(a, n)
    u = np.array([1.15*s, 0.90*s, 1.10*s])
    steps, amp = int(round(T / h)), []
    for i in range(steps):
        u = step(u, a, n)
        if i in (steps//2, 3*steps//4):         # a new time window starts
            lo, hi = u, u
        if i >= steps//2:
            lo, hi = np.minimum(lo, u), np.maximum(hi, u)
        if i in (3*steps//4 - 1, steps - 1):    # a time window ends
            amp.append((hi - lo).max(axis=0))
    return (amp[1] > TOL_AMP*np.maximum(1, s)) & (amp[1] > TOL_RATIO*amp[0])
def alpha_hopf(n, H_hopf=8):             # curve where n s^n / (1 + s^n) = H_hopf
    q = H_hopf / (n - H_hopf)
    return q**(1/n) * (1 + q)

H_euler = ((h - 1 + np.sqrt((1 - h)**2 + 4*h*(2 - h))) / (2*h))**3
ns, alphas = np.linspace(8.5, 16, N), np.linspace(1, 10, N)
cases = {"A": (0.7*alpha_hopf(11), "tab:blue"), "B": (1.5*alpha_hopf(11), "tab:red")}  # n = 11
class Arrow3D(FancyArrowPatch):     # arrow head showing the direction of time
    def __init__(self, p0, p1):
        super().__init__((0, 0), (0, 0), arrowstyle="-|>", mutation_scale=15, color="k")
        self.points = np.array([p0, p1]).T
    def do_3d_projection(self, renderer=None):
        x, y, z = proj3d.proj_transform(*self.points, self.axes.M)
        self.set_positions(*zip(x, y))
        return min(z)
plt.rcParams.update({"font.size": 9})
fig = plt.figure(figsize=(7.2, 6.4))
for k, (name, step) in enumerate([("Euler", euler), ("RK4", rk4)]):
    ax = fig.add_subplot(2, 2, k + 1)
    reg = sustained(*np.meshgrid(alphas, ns, indexing="ij"), step)
    ax.pcolormesh(ns, alphas, reg, cmap=ListedColormap(["#dbe9f6", "#f6b89e"]),
                  vmin=0, vmax=1, shading="nearest", rasterized=True)
    ax.plot(ns, alpha_hopf(ns), "k", lw=2)
    ax.plot(ns, alpha_hopf(ns, H_euler), "k--", lw=1.2)
    for label, (a, color) in cases.items():
        ax.plot(11, a, "o", color=color, mec="white", ms=8)
        ax.text(11.25, a + 0.15, label, color=color, fontweight="bold")
    ax.set(ylim=(1, 10), xlabel="Hill coefficient $n$", title=f"({'ab'[k]}) {name}")
    ax.set_ylabel(r"Production $\alpha$")
    # numerical boundary = first sustained alpha in each column
    found = reg.any(axis=0) & (alpha_hopf(ns) < 10)
    err = np.abs(alphas[reg.argmax(axis=0)] - alpha_hopf(ns))[found]
    print(f"{name}: median |numerical - Hopf| boundary = {np.median(err):.3f}")

for k, (label, (a, color)) in enumerate(cases.items()):
    u = simulate(a, 11, rk4, t_end=120)
    ax = fig.add_subplot(2, 2, k + 3, projection="3d", computed_zorder=False)
    ax.plot(*u.T, color=color, lw=0.8)
    ax.scatter(*u[0], color="white", edgecolor="k", s=30, zorder=5)
    ax.scatter(*[equil(a, 11)]*3, color="k", marker="*", s=60, zorder=5)
    for i in ((10, 35, 60) if label == "A" else (325, 1230, 2375)):
        ax.add_artist(Arrow3D(u[i], u[i + 3]))
    ax.set(xlabel="mRNA $x$", ylabel="protein $y$", zlabel="repressor $z$")
    ax.set_title(f"({'cd'[k]}) Point {label}: " + rf"$\alpha$ = {a:.2f}, $n$ = 11")
    ax.locator_params(nbins=4)
    ax.set_box_aspect(None, zoom=1.0)
    print(f"Point {label}: Euler sustained = {bool(sustained(a, 11, euler))}, "
          f"RK4 sustained = {bool(sustained(a, 11, rk4))}")

fig.legend(handles=[Patch(color="#dbe9f6", label="damped"),
                    Patch(color="#f6b89e", label="sustained"),
                    Line2D([], [], color="k", lw=2, label="analytical Hopf curve"),
                    Line2D([], [], color="k", ls="--", label="Euler prediction")],
           loc="lower center", ncol=4, frameon=False)
fig.tight_layout(rect=(0, 0.04, 0.97, 1), h_pad=1.5, w_pad=2)
fig.savefig("figure.png", dpi=300)
print(f"h = {h}, T = {T}, H_euler = {H_euler:.3f}")
# period of the limit cycle at point B, from the upward crossings of the mean
z = simulate(cases["B"][0], 11, rk4)[2000:, 2]
up = np.where((z[:-1] < z.mean()) & (z[1:] >= z.mean()))[0]
print(f"Period B = {np.diff(up).mean()*h:.2f} (linear theory at Hopf: {2*np.pi/3**0.5:.2f})")