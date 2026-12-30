"""Plot displacement fields from the three unmodified cases."""

from pathlib import Path
import argparse

import numpy as np
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize, LinearSegmentedColormap
from matplotlib.patches import Rectangle
from matplotlib import cm

navy = "#18384b"
teal = "#007e81"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "axes.titleweight": "bold",
        "axes.labelcolor": navy,
        "text.color": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "axes.edgecolor": "#9aafbb",
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)
cmap = LinearSegmentedColormap.from_list(
    "disp",
    [
        "#1b306d",
        "#185ab3",
        "#168bba",
        "#22b69e",
        "#9ed76d",
        "#f0dc53",
        "#fe9c33",
        "#db4826",
        "#991e41",
    ],
    512,
)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "output", type=Path, help="output directory from scripts/run-all.sh"
)
root = parser.parse_args().output
for case in ("torsion", "cantilever", "elastic2d"):
    f = np.load(root / case / "field.npz")
    xyz = f["coordinates"]
    u = f["displacement"]
    assert np.isfinite(u).all()
    fig = plt.figure(figsize=(10.8, 4.58))
    left = fig.add_axes([0.018, 0.213, 0.54, 0.65])
    left.axis("off")
    left.set_aspect("equal")
    bar = fig.add_axes([0.066, 0.109, 0.441, 0.036])

    def head(x, s):
        fig.text(x, 0.923, s, fontsize=16, weight="bold", ha="center", va="center")

    def scale(v, step):
        norm = Normalize(0, v)
        cb = fig.colorbar(
            cm.ScalarMappable(norm=norm, cmap=cmap),
            cax=bar,
            orientation="horizontal",
            ticks=np.arange(0, v * 1.001, step),
        )
        cb.ax.tick_params(labelsize=11, pad=3, length=3)
        cb.outline.set_visible(False)
        return norm

    if case == "torsion":
        head(0.289, "Transverse displacement")
        head(0.783, "Free end  ·  x = 16")
        p = xyz.reshape(641, 23, 23, 3)
        d = u.reshape(p.shape)
        mag = np.linalg.norm(d[..., 1:], axis=-1)
        norm = scale(0.18, 0.03)
        # Axonometric projection of the displaced surface. View from +x, -y, +z.
        q = p + d
        a = 0.30 * q[..., 0] + 0.72 * q[..., 1]
        b = -0.102 * q[..., 0] + 0.39 * q[..., 1] + 0.94 * q[..., 2]
        for ix in [np.s_[:, :, 22], np.s_[:, 0, :], np.s_[640, :, :]]:
            A, B, M = a[ix], b[ix], mag[ix]
            left.pcolormesh(A, B, M, shading="gouraud", norm=norm, cmap=cmap)
            for k in (0, -1):
                left.plot(A[k], B[k], lw=0.8, color=navy)
                left.plot(A[:, k], B[:, k], lw=0.8, color=navy)
        left.set_xlim(-0.14, 5.75)
        left.set_ylim(-1.85, 1.5)
        left.text(0.8, -0.57, "Fixed", ha="right", fontsize=12)
        right = fig.add_axes([0.618, 0.141, 0.339, 0.70])
        y, z = p[-1, :, :, 1], p[-1, :, :, 2]
        right.pcolormesh(y, z, mag[-1], norm=norm, cmap=cmap, shading="gouraud")
        sl = np.s_[2::3, 2::3]
        right.quiver(
            y[sl],
            z[sl],
            d[-1, :, :, 1][sl],
            d[-1, :, :, 2][sl],
            color="white",
            angles="xy",
            scale_units="xy",
            scale=1.03,
            pivot="mid",
            width=0.0055,
        )
        right.set_aspect("equal")
        right.set_xlabel("y", labelpad=0)
        right.set_ylabel("z", labelpad=1)
        print(case, mag[-1].max(), mag[-1, 11, 11])
    else:
        square = case == "elastic2d"
        width = 1 if square else 4
        ticks = 720 if square else 360
        w, h = width * ticks + 1, ticks + 1
        i, j = np.rint(xyz * ticks).astype(int).T
        assert (
            len(np.unique(j * w + i)) == len(i) == w * h
            and np.max(abs(xyz * ticks - np.rint(xyz * ticks))) < 1e-6
        )
        x, y = np.meshgrid(np.linspace(0, width, w), np.linspace(0, 1, h))
        U = np.empty((h, w, 2))
        U[j, i] = u
        v = -U[:, :, 1]
        head(0.289, "Downward displacement")
        right = fig.add_axes([0.657, 0.191, 0.309, 0.613])
        right.grid(color="#d9e4e9")
        right.set_axisbelow(True)
        if square:
            head(0.8, "Vertical cut  ·  x = 0.5")
            norm = scale(0.04, 0.01)
            left.set_position([0.014, 0.2, 0.55, 0.64])
            left.imshow(v, cmap=cmap, norm=norm, origin="lower", extent=[0, 1, 0, 1])
            left.contour(
                x,
                y,
                v,
                levels=np.arange(0.004, 0.038, 0.004),
                colors="white",
                linewidths=0.7,
                alpha=0.6,
            )
            left.plot([0.5, 0.5], [0, 1], lw=1.4, color="white", ls=(0, (3, 3)))

            xx, yy = y[:, w // 2], v[:, w // 2]
            right.set_xlabel("Position along y")
            right.set_ylim(0, 0.042)
            right.set_xticks(np.linspace(0, 1, 5))
            right.set_yticks(np.arange(0, 0.041, 0.01))
            k = len(xx) // 2
        else:
            head(0.8, "Beam centerline  ·  y = 0.5")
            norm = scale(1.25, 0.25)
            left.add_patch(
                Rectangle((0, 0), 4, 1, fill=False, ec="#8a9fad", lw=1.2, ls="--")
            )
            X, Y = x + U[:, :, 0], y + U[:, :, 1]
            left.pcolormesh(
                X[::2, ::2],
                Y[::2, ::2],
                v[::2, ::2],
                shading="gouraud",
                norm=norm,
                cmap=cmap,
            )
            for row in [0, -1]:
                left.plot(X[row], Y[row], color=navy, lw=0.85)
                left.plot(X[:, row], Y[:, row], color=navy, lw=0.85)
            left.plot(X[h // 2], Y[h // 2], ls=(0, (3, 3)), color="white", lw=1.4)
            for y0 in np.linspace(-0.01, 1, 13):
                left.plot([-0.09, 0], [y0 - 0.09, y0], lw=1, color=navy)
            left.set_xlim(-0.15, 4.33)
            left.set_ylim(-1.33, 1.11)
            xx, yy = x[h // 2], v[h // 2]
            right.set_xlabel("Position along x")
            right.set_ylim(0, 1.40)
            right.set_xticks(range(5))
            right.set_yticks(np.arange(0, 1.3, 0.3))
            k = -1
        right.set_xlim(0, width)
        right.set_ylabel("Downward displacement", labelpad=6)
        right.fill_between(xx, 0, yy, color=teal, alpha=0.085)
        right.plot(xx, yy, lw=2.6, color=teal)
        right.scatter(
            xx[k], yy[k], s=49, color=teal, edgecolors="white", zorder=5, clip_on=False
        )
        right.annotate(
            f"{yy[k]:.4f}" if square else f"{yy[k]:.3f}",
            (xx[k], yy[k]),
            xytext=(10, 9) if square else (-10, 0),
            textcoords="offset points",
            ha="left" if square else "right",
            va="center",
            weight="bold",
            color=teal,
        )
        print(case, yy[k], v.max())
    fig.savefig(root / (case + "-field.png"), dpi=300)
    plt.close(fig)
