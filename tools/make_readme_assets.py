"""Regenerate the README figures in assets/ from data/.

    python tools/make_readme_assets.py

Inputs: data/verify_results.json (written by `python -m cutcell.verify --json`),
data/dissertation_results.json, and the simulation renderings in data/figures/.
"""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA = os.path.join(ROOT, "data")
ASSETS = os.path.join(ROOT, "assets")
STYLE = os.path.join(ROOT, "tools", "lab.mplstyle")

INK, TEAL, AMBER, SLATE, CORAL, GRAY = "#1B2A41", "#0F9D8A", "#F2A541", "#3D5A80", "#E07A5F", "#8D99AE"


def _style():
    if os.path.exists(STYLE):
        plt.style.use(STYLE)


def _load(name):
    with open(os.path.join(DATA, name)) as fh:
        return json.load(fh)


def _img(name):
    return mpimg.imread(os.path.join(DATA, "figures", name))


def hero():
    """1600 x 560 banner: title, subtitle and the Re = 100 cylinder wake."""
    fig = plt.figure(figsize=(8.0, 2.8), dpi=200)
    fig.patch.set_facecolor("white")
    img = _img("cylinder_streamlines_t200.png").copy()
    # remove the vertical probe line of the original rendering by copying the adjacent column
    for col in range(438, 447):
        img[:, col] = img[:, 437]
    wake = img[215:575, 60:1370]
    ax = fig.add_axes([0.0, 0.0, 1.0, 0.70])
    ax.imshow(wake, aspect="auto", interpolation="lanczos")
    ax.axis("off")
    fig.text(0.03, 0.89, "energy-conserving-cutcell", fontsize=21, fontweight="bold", color=INK, va="center")
    fig.text(0.03, 0.765,
             "Skew-symmetric, summation-by-parts cut-cell finite volumes for incompressible Navier-Stokes",
             fontsize=9.5, color=SLATE, va="center")
    fig.text(0.97, 0.06, "cylinder wake, Re = 100:  $\\overline{C}_D$ = 1.35,  St = 0.166",
             fontsize=9, color=INK, ha="right", va="bottom",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none", alpha=0.85))
    with plt.rc_context({"savefig.bbox": "standard"}):
        fig.savefig(os.path.join(ASSETS, "hero.png"), dpi=200, facecolor="white")
    plt.close(fig)


def card_energy():
    """Discrete energy history on a cut-cell grid, skew-symmetric vs divergence form."""
    r = _load("verify_results.json")
    h = r["energy_history"]
    t = np.array(h["t"])
    skew = np.array(h["skew"])
    div = np.array([np.nan if x is None else x for x in h["divergence_form"]])
    visc = np.array(h["viscous"])

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4.0), gridspec_kw={"width_ratios": [1.25, 1]})
    a1.semilogy(t, div, color=AMBER, lw=2.4, label="divergence form, no skew term")
    a1.semilogy(t, skew, color=TEAL, lw=2.4, label="skew-symmetric form (this method)")
    a1.semilogy(t, visc, color=SLATE, lw=2.0, ls="--", label="skew-symmetric + diffusion")
    a1.set_xlabel("time")
    a1.set_ylabel(r"energy $E(t)/E(0)$,  $E = \frac{1}{2} f^T V f$")
    a1.set_ylim(0.3, 3e6)
    a1.legend(loc="center right")
    a1.set_title("Convection on a cut-cell grid")

    dev = np.abs(skew - 1.0)
    keep = dev > 0
    keep[0] = False
    a2.semilogy(t[keep], dev[keep], ".", color=TEAL, ms=3)
    a2.axhline(np.finfo(float).eps, color=GRAY, lw=1, ls=":")
    a2.text(0.1, np.finfo(float).eps * 0.55, "machine epsilon", ha="left", va="top", color=GRAY, fontsize=10)
    a2.set_ylim(3e-17, 1e-13)
    a2.set_xlabel("time")
    a2.set_ylabel(r"$|E(t)/E(0) - 1|$")
    a2.set_title(f"Drift {r['energy_drift_skew']:.0e} after {r['steps']} steps")
    fig.suptitle(
        f"Energy conserved to round-off with {r['cells_cut']} cut cells "
        f"(volume fraction down to {r['min_volume_fraction']:.0e})",
        fontsize=14, fontweight="bold", color=INK, x=0.02, ha="left")
    fig.tight_layout()
    fig.subplots_adjust(top=0.82)
    fig.savefig(os.path.join(ASSETS, "card_energy.png"), dpi=200)
    plt.close(fig)


def card_drag_strouhal():
    """Cylinder Re = 100 drag and Strouhal number against the published range."""
    c = _load("dissertation_results.json")["cylinder_re100"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.6))
    panels = [
        (axes[0], "Mean drag coefficient $\\overline{C}_D$", c["drag_mean"], c["drag_plus_minus"],
         c["drag_experiment_range"], c["drag_reference_simulations"], (1.15, 1.47)),
        (axes[1], "Strouhal number St", c["strouhal"], 0.0,
         c["strouhal_experiment_range"], c["strouhal_reference_simulations"], (0.155, 0.175)),
    ]
    for ax, title, val, err, band, refs, lim in panels:
        ax.axvspan(*band, color=AMBER, alpha=0.25, lw=0, label="experiments (range)")
        ax.scatter(refs, np.full(len(refs), 0.0), s=60, color=GRAY, zorder=3, label="published simulations")
        ax.errorbar([val], [1.0], xerr=[err] if err else None, fmt="o", ms=11, color=TEAL,
                    capsize=6, lw=2.2, zorder=4, label="energy-conserving cut cell")
        ax.annotate(f"{val:.2f}" + (f" ± {err:.3f}" if err else "") if err else f"{val:.3f}",
                    (val, 1.0), xytext=(0, 13), textcoords="offset points", ha="center",
                    color=TEAL, fontweight="bold", fontsize=12)
        ax.set_xlim(*lim)
        ax.set_ylim(-0.7, 1.8)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.grid(axis="y", visible=False)
        ax.set_title(title, fontsize=13)
    axes[0].legend(loc="lower left", fontsize=9.5, ncol=1, bbox_to_anchor=(0.0, -0.02))
    fig.suptitle("Flow past a cylinder, Re = 100: drag and shedding frequency inside the benchmark range",
                 fontsize=14, fontweight="bold", color=INK, x=0.02, ha="left")
    axes[1].set_xticks([0.155, 0.160, 0.165, 0.170, 0.175])
    fig.tight_layout()
    fig.subplots_adjust(top=0.80)
    fig.savefig(os.path.join(ASSETS, "card_drag_strouhal.png"), dpi=200)
    plt.close(fig)


def card_convergence():
    """Measured convergence orders (L1, L2) across the scalar and Navier-Stokes tests."""
    rows = [r for r in _load("dissertation_results.json")["convergence_orders"] if "L2" in r]
    labels = [f"{r['test']}\n({r['cells']} cells)" for r in rows]
    y = np.arange(len(rows))[::-1]
    fig, ax = plt.subplots(figsize=(10.5, 5.0))
    ax.barh(y + 0.19, [r["L1"] for r in rows], height=0.36, color=TEAL, label="$L_1$")
    ax.barh(y - 0.19, [r["L2"] for r in rows], height=0.36, color=SLATE, label="$L_2$")
    for yy, r in zip(y, rows):
        ax.text(r["L1"] + 0.03, yy + 0.19, f"{r['L1']:.2f}", va="center", fontsize=10, color=INK)
        ax.text(r["L2"] + 0.03, yy - 0.19, f"{r['L2']:.2f}", va="center", fontsize=10, color=INK)
    ax.axvline(2.0, color=CORAL, ls="--", lw=1.6)
    ax.text(2.03, -0.55, "formal order 2", color=CORAL, ha="left", fontsize=10)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=10)
    ax.set_xlim(0, 2.75)
    ax.set_ylim(-0.7, len(rows) - 0.1)
    ax.set_xlabel("measured order of accuracy (slope of error vs $\\Delta x$)")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper right")
    ax.set_title("Second-order convergence on cut-cell grids, scalar transport to Navier-Stokes",
                 loc="left", fontsize=14, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(ASSETS, "card_convergence.png"), dpi=200)
    plt.close(fig)


def gallery():
    """Simulation renderings: cylinder grid and lid-driven cavity streamlines."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 3.9), gridspec_kw={"width_ratios": [1.75, 1]})
    a1.imshow(_img("cylinder_grid.jpg")[175:605, 92:1168])
    a1.set_title("Stretched Cartesian grid, cylinder as cut cells", fontsize=12)
    a2.imshow(_img("cavity_streamlines.png")[150:680, 180:930])
    a2.set_title("Lid-driven cavity, Re = 100", fontsize=12)
    for a in (a1, a2):
        a.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(ASSETS, "paper_grid_cavity.png"), dpi=130)
    plt.close(fig)


def main():
    """Build every README asset."""
    os.makedirs(ASSETS, exist_ok=True)
    _style()
    hero()
    card_energy()
    card_drag_strouhal()
    card_convergence()
    gallery()


if __name__ == "__main__":
    main()
