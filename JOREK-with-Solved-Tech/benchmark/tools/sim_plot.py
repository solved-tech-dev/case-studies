# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
"""Draw the simulation figures (article figures 1/3/5/7) from the PanguLU runs.
Usage: sim_plot.py E2E_PANGULU_DIR OUTPUT_DIR; needs h5py. The tearing-mode figure shows the equilibrium in cases/tear/input/start.h5."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib import font_manager
from matplotlib.patches import Circle, FancyArrowPatch, Wedge
from jload import Case
D, OUT = sys.argv[1].rstrip("/") + "/", sys.argv[2].rstrip("/") + "/"; os.makedirs(OUT, exist_ok=True)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
for _f in ("/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Supplemental/Arial Bold.ttf"):
    if os.path.exists(_f): font_manager.fontManager.addfont(_f)   # the article used Arial; fall back to DejaVu Sans elsewhere
FONT = "Arial" if any(f.name == "Arial" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 15, "axes.titlesize": 18, "axes.titleweight": "bold",
                     "axes.labelsize": 16, "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic"})
W, H = 11, 8.2


def panels(specs):
    """specs: [(aspect, has_colorbar)]. Equal-height panels, centred; returns fig, axs, caxs."""
    L, GAP, CB, CBL, PAD = 0.95, 0.12, 0.20, 1.05, 0.35   # inches: ticks+label, colorbar gap, colorbar width, colorbar label, panel gap
    T, B = 0.75, 0.85
    fixed = sum(L + (GAP + CB + CBL if cb else 0.15) for _, cb in specs) + PAD * (len(specs) - 1)
    h = min(H - T - B, (W - 0.3 - fixed) / sum(r for r, _ in specs))
    tot = fixed + h * sum(r for r, _ in specs); x = (W - tot) / 2; y = B + (H - T - B - h) / 2
    fig = plt.figure(figsize=(W, H)); axs, caxs = [], []
    for r, cb in specs:
        x += L; w = h * r
        axs.append(fig.add_axes([x / W, y / H, w / W, h / H])); x += w
        if cb:
            caxs.append(fig.add_axes([(x + GAP) / W, y / H, CB / W, h / H])); x += GAP + CB + CBL
        else:
            caxs.append(None); x += 0.15
        x += PAD
    return fig, axs, caxs
def ext(c, xlim=None, ylim=None):
    R, Z = c.R[0], c.Z[0]
    x0, x1 = xlim or (R.min(), R.max()); y0, y1 = ylim or (Z.min(), Z.max())
    return (x0, x1, y0, y1)
def fit(ax, e):
    ax.set_xlim(e[0], e[1]); ax.set_ylim(e[2], e[3]); ax.set_aspect("equal", adjustable="box")
def rat(e): return (e[1] - e[0]) / (e[3] - e[2])

def tri(c):
    R, Z, T = c.R[0].ravel(), c.Z[0].ravel(), c.tris
    a = np.abs((R[T[:,1]]-R[T[:,0]])*(Z[T[:,2]]-Z[T[:,0]]) - (R[T[:,2]]-R[T[:,0]])*(Z[T[:,1]]-Z[T[:,0]]))
    return mtri.Triangulation(R, Z, T[a > 1e-12])
def flux(ax, c, t, n=14, lw=0.5):
    p = c.field(0)[0].ravel(); ax.tricontour(t, p, levels=n, colors="k", linewidths=lw, alpha=0.55)
def boundary(ax, c, t):
    ax.triplot(t, lw=0)  # no-op keeps limits
def frame(ax, title, xlab=True):
    ax.set_title(title, pad=10)
    ax.set_xlabel("R (m)"); ax.set_ylabel("Z (m)")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
def cbar(fig, m, cax, label):
    cb = fig.colorbar(m, cax=cax); cb.set_label(label); return cb
def sym(F, clip=1.0):
    a = np.abs(F).max() * clip; return F / a

# ---------- 1 pellet ----------
c = Case(D + "pellet/jorek000001.h5"); t = tri(c); phi = 3.0
rho = c.field(4, (0, 1, 2), phi)[0].ravel(); drho = c.field(4, (1, 2), phi)[0].ravel()
e0 = ext(c); e1 = (1.98, 2.22, -0.12, 0.40)
fig, axs, caxs = panels([(rat(e0), 1), (rat(e1), 1)])
m = axs[0].tripcolor(t, rho, shading="gouraud", cmap="RdBu_r"); flux(axs[0], c, t)
axs[0].plot(2.176, 0.14, marker="o", ms=7, mfc="none", mec="k", mew=1.6)
axs[0].annotate("pellet", (2.176, 0.14), (1.86, 0.42), fontsize=14, arrowprops=dict(arrowstyle="-", lw=1))
frame(axs[0], "Density"); fit(axs[0], e0); cbar(fig, m, caxs[0], "Density (normalized)")
dn = sym(drho); m = axs[1].tripcolor(t, dn, shading="gouraud", cmap="RdBu_r", vmin=-1, vmax=1); flux(axs[1], c, t, lw=0.4)
frame(axs[1], "n = 1 density perturbation"); fit(axs[1], e1); cbar(fig, m, caxs[1], r"$\delta n$ (normalized to max)")
fig.savefig(OUT + "sim_pellet.png", dpi=300, bbox_inches="tight", pad_inches=0.12); plt.close(fig); print("pellet")

# ---------- 2 SPI ----------
c = Case(D + "aug_spi/jorek000001.h5"); t = tri(c)
Te = c.field(7)[0].ravel(); Te = Te / Te.max(); nn = c.field(6)[0].ravel()
e0 = ext(c, xlim=(c.R[0].min(), 2.55)); e1 = ext(c)
fig, axs, caxs = panels([(rat(e0), 1), (rat(e1), 1)])
ax = axs[0]; m = ax.tripcolor(t, Te, shading="gouraud", cmap="inferno"); flux(ax, c, t, lw=0.5)
R0, Z0, ang = 2.16, 0.093, 0.349
ax.add_patch(Wedge((R0 + 0.30, Z0), 0.62, 180 - np.degrees(ang), 180 + np.degrees(ang), fc="#8EC3DD", ec="#087EAE", alpha=0.45, lw=1.2))
ax.add_patch(FancyArrowPatch((R0 + 0.28, Z0), (R0 - 0.10, Z0), arrowstyle="-|>", mutation_scale=20, lw=2.2, color="#087EAE"))
ax.text(R0 + 0.20, Z0 - 0.42, "SPI\nshards", fontsize=14, color="#087EAE", ha="center")
frame(ax, "Electron temperature"); fit(ax, e0); cbar(fig, m, caxs[0], r"$T_e / T_{e,0}$")
ax = axs[1]; lg = np.log10(np.clip(nn / nn.max(), 1e-4, None))
m = ax.tripcolor(t, lg, shading="gouraud", cmap="GnBu", vmin=-4, vmax=0); flux(ax, c, t, lw=0.4)
frame(ax, "Neutral density"); fit(ax, e1); cb = cbar(fig, m, caxs[1], r"$\log_{10}(n_n / n_{n,\max})$")
fig.savefig(OUT + "sim_aug_spi.png", dpi=300, bbox_inches="tight", pad_inches=0.12); plt.close(fig); print("spi")

# ---------- 3 RMP ----------
c = Case(D + "rmp/jorek000001.h5"); t = tri(c)
dpsi = sym(c.field(0, (1, 2), 0.0)[0].ravel())
Bp = np.hypot(*c.grad(c.field(0))) / c.R[0]
e0 = ext(c)
fig, axs, caxs = panels([(rat(e0), 1), (rat(e0), 1)])
Bp = Bp.ravel(); m = axs[0].tripcolor(t, Bp, shading="gouraud", cmap="RdBu_r", vmin=0, vmax=np.percentile(Bp, 99.5)); flux(axs[0], c, t)
frame(axs[0], "Poloidal field"); fit(axs[0], e0); cbar(fig, m, caxs[0], r"$B_p$ (normalized)")
lim = 0.6; m = axs[1].tripcolor(t, np.clip(dpsi / lim, -1, 1), shading="gouraud", cmap="RdBu_r", vmin=-1, vmax=1)
flux(axs[1], c, t, lw=0.4)
frame(axs[1], r"n = 3 perturbed flux $\delta\psi$"); fit(axs[1], e0); cb = cbar(fig, m, caxs[1], r"$\delta\psi$ (normalized, saturated at 60%)")
fig.savefig(OUT + "sim_rmp.png", dpi=300, bbox_inches="tight", pad_inches=0.12); plt.close(fig); print("rmp")

# ---------- 4 tearing mode ----------
c = Case(os.path.join(ROOT, "cases", "tear", "input", "start.h5")); t = tri(c)
j = c.field(2)[0].ravel(); P = c.field(0); gR, gZ = c.grad(P)
F0 = 10.0; Rax = 10.0
# outboard midplane estimate q ≈ (r/R) * F0 / |∇ψ| (large aspect ratio)
Rm, Zm, Pm = c.R[0].ravel(), c.Z[0].ravel(), P[0].ravel()
sel = np.abs(Zm) < 1e-6; Ru, iu = np.unique(np.round(Rm[sel], 7), return_index=True); Pu = Pm[sel][iu]
Rax = Ru[np.argmin(Pu) if Pu[len(Pu)//2] < Pu[0] else np.argmax(Pu)]
o = Ru > Rax + 0.06; r = Ru[o] - Rax; dps = np.gradient(Pu[o], Ru[o])
q = r * F0 / (Rax * np.abs(dps))   # large aspect ratio: q ≈ r B_t / (R0 B_p), B_t = F0/R, B_p = |dψ/dR|/R
print("Rax", Rax)
e0 = ext(c)
fig, axs, caxs = panels([(rat(e0), 1), (1.0, 0)])
m = axs[0].tripcolor(t, -j if j.mean() < 0 else j, shading="gouraud", cmap="viridis"); flux(axs[0], c, t)
if q.min() < 2 < q.max():
    r2 = np.interp(2, q, r) if np.all(np.diff(q) > 0) else r[np.argmin(np.abs(q - 2))]
    axs[0].add_patch(Circle((Rax, 0), r2, fc="none", ec="w", lw=2, ls="--"))
    axs[0].text(Rax, r2 + 0.04, "q = 2", color="w", ha="center", fontsize=14)
frame(axs[0], "Toroidal current density"); fit(axs[0], e0); cbar(fig, m, caxs[0], r"$|j_\phi|$ (normalized)")
axs[1].plot(r, q, color="#087EAE", lw=2.5); axs[1].axhline(2, color="#0B9D79", ls="--", lw=1.5)
axs[1].set_xlabel("minor radius r (m)"); axs[1].set_ylabel("safety factor q (estimated)"); axs[1].set_title("q profile", pad=10)
for s in ("top", "right"): axs[1].spines[s].set_visible(False)
fig.savefig(OUT + "sim_tear.png", dpi=300, bbox_inches="tight", pad_inches=0.12); plt.close(fig); print("tear", q.min(), q.max())
