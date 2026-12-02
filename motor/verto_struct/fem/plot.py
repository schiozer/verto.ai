"""Mapas de cores (isofaixas) de campos nodais sobre malhas Q4."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np


def _tri(mesh):
    t = np.vstack([mesh.elems[:, [0, 1, 2]], mesh.elems[:, [0, 2, 3]]])
    return mtri.Triangulation(mesh.nodes[:, 0], mesh.nodes[:, 1], t)


def contour(mesh, values, title: str, unit: str = "", ax=None, levels: int = 21, cmap: str | None = None,
            show_mesh: bool = False, mark_extremes: bool = True):
    """Isofaixas de um campo nodal. Campos com sinal (momentos) usam escala divergente centrada em zero."""
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 6.5))
    v = np.asarray(values, float)
    tri = _tri(mesh)
    if cmap is None and v.min() < 0 < v.max():
        lim = np.abs(v).max()
        cs = ax.tricontourf(tri, v, levels=np.linspace(-lim, lim, levels), cmap="RdBu_r")
    else:
        cs = ax.tricontourf(tri, v, levels=levels, cmap=cmap or "viridis")
    ax.tricontour(tri, v, levels=cs.levels[::2], colors="k", linewidths=0.3, alpha=0.4)
    if show_mesh:
        ax.triplot(tri, lw=0.2, color="0.5")
    plt.colorbar(cs, ax=ax, label=unit, shrink=0.85)
    if mark_extremes:
        for i in (int(np.argmax(v)), int(np.argmin(v))):
            x, y = mesh.nodes[i]
            ax.plot(x, y, "k+", ms=8)
            ax.annotate(f"{v[i]:.3g}", (x, y), xytext=(4, 4), textcoords="offset points", fontsize=8)
    ax.set_aspect("equal")
    ax.set_title(title)
    return ax


def save_plate_maps(res, prefix: str) -> list[str]:
    """Flecha, mx, my, mxy e Wood-Armer (inferior/superior) de uma laje."""
    from .plate import wood_armer

    mesh = res.model.mesh
    nd = res.nodal()
    wa = wood_armer(nd["mx"], nd["my"], nd["mxy"])
    fields = [("flecha", res.deflection * 1e3, "Flecha (para baixo +)", "mm"),
              ("mx", nd["mx"], "mx (+ traciona embaixo)", "kN·m/m"),
              ("my", nd["my"], "my (+ traciona embaixo)", "kN·m/m"),
              ("mxy", nd["mxy"], "mxy (volvente)", "kN·m/m"),
              ("wa_mx_inf", wa["mx_inf"], "Wood-Armer mx — face inferior", "kN·m/m"),
              ("wa_my_inf", wa["my_inf"], "Wood-Armer my — face inferior", "kN·m/m"),
              ("wa_mx_sup", wa["mx_sup"], "Wood-Armer mx — face superior", "kN·m/m"),
              ("wa_my_sup", wa["my_sup"], "Wood-Armer my — face superior", "kN·m/m")]
    paths = []
    for key, v, title, unit in fields:
        cm = "Blues" if key.endswith("_inf") else ("Reds_r" if key.endswith("_sup") else
                                                    ("viridis_r" if key == "flecha" else None))
        ax = contour(mesh, v, f"{title} — {res.model.name}", unit, cmap=cm)
        p = f"{prefix}_{key}.png"
        ax.figure.savefig(p, dpi=130, bbox_inches="tight")
        plt.close(ax.figure)
        paths.append(p)
    return paths
