"""Ex. 11 - Rescaled Goodwin model: sustained vs damped oscillations.

    x' = alpha / (1 + z^n) - x
    y' = x - y
    z' = y - z

Run:  python goodwin.py        -> saves figure_goodwin.png
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp


def rhs(t, u, alpha, n):
    x, y, z = u
    return [alpha / (1 + z**n) - x, x - y, y - z]


def alpha_c(n):
    """Analytical Hopf threshold (n > 8): see notes/theory.md.
    Fixed point x=y=z=z*, z*(1+z*^n)=alpha; stability lost when
    g = n z*^n/(1+z*^n) = 8  ->  z*^n = 8/(n-8)."""
    return (8 / (n - 8)) ** (1 / n) * n / (n - 8)


def simulate(alpha, n, T, u0=(0.0, 0.0, 0.0), dense=False):
    return solve_ivp(rhs, (0, T), u0, args=(alpha, n), method="LSODA",
                     rtol=1e-7, atol=1e-9, dense_output=dense)


def late_amplitude(alpha, n, T=300, tail=0.25):
    """Peak-to-peak amplitude of z over the last `tail` fraction of [0, T]."""
    sol = simulate(alpha, n, T, dense=True)
    tt = np.linspace((1 - tail) * T, T, 2000)
    z = sol.sol(tt)[2]
    return z.max() - z.min()


def main():
    n_ex = 12                                   # example for the time series
    ac = alpha_c(n_ex)
    cases = [("sustained", 1.5 * ac, "tab:red"), ("damped", 0.6 * ac, "tab:blue")]

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for a, (name, alpha, col) in zip(ax[:2], cases):
        sol = simulate(alpha, n_ex, 120, dense=True)
        t = np.linspace(0, 120, 3000)
        x, y, z = sol.sol(t)
        a.plot(t, x, label="x"); a.plot(t, y, label="y"); a.plot(t, z, label="z")
        a.set(title=f"{name}: n={n_ex}, alpha={alpha:.2f}  (alpha_c={ac:.2f})",
              xlabel="rescaled time", ylabel="concentration"); a.legend()

    # phase diagram: numerical late-time amplitude vs analytical threshold
    ns = np.arange(4, 25, 1.0)
    als = np.linspace(0.2, 6, 30)
    amp = np.array([[late_amplitude(al, n) for n in ns] for al in als])
    im = ax[2].pcolormesh(ns, als, np.log10(amp + 1e-12), shading="nearest",
                          vmin=-6, vmax=0.5, cmap="viridis")
    nn = np.linspace(8.05, 24, 200)
    ax[2].plot(nn, alpha_c(nn), "w--", lw=2, label=r"analytical $\alpha_c(n)$")
    ax[2].axvline(8, color="r", ls=":", label="n = 8")
    ax[2].set(xlabel="n", ylabel="alpha", title="log10 late-time amplitude of z",
              ylim=(als[0], als[-1])); ax[2].legend(loc="upper right")
    fig.colorbar(im, ax=ax[2])

    plt.tight_layout(); plt.savefig("figure_goodwin.png", dpi=150)
    print("saved figure_goodwin.png")


if __name__ == "__main__":
    main()
