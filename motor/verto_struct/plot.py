"""Diagramas de esforços (N, V, M) e deformada."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .solver import Result

_LABEL = {"N": "Esforço normal N [kN]", "V": "Esforço cortante V [kN]", "M": "Momento fletor M [kN·m]"}


def _draw_structure(ax, res: Result):
    m = res.model
    for e in m.elements.values():
        a, b = m.nodes[e.ni], m.nodes[e.nj]
        ax.plot([a.x, b.x], [a.y, b.y], color="0.25", lw=2.0, ls="-" if e.kind == "frame" else "--")
    for n in m.nodes.values():
        if any(n.restraints):
            ax.plot(n.x, n.y, marker="^" if not n.restraints[2] else "s", ms=9, color="0.35")
        elif any(k > 0 for k in n.springs):
            ax.plot(n.x, n.y, marker="o", ms=8, mfc="none", color="0.35")
    ax.set_aspect("equal")
    ax.grid(alpha=0.2)


def plot_diagram(res: Result, kind: str = "M", scale: float | None = None, ax=None,
                 annotate: bool = True, n: int = 41, max_labels: int = 12):
    """Desenha N, V ou M sobre a estrutura. M é desenhado do lado tracionado."""
    m = res.model
    if ax is None:
        _, ax = plt.subplots(figsize=(9, 6))
    _draw_structure(ax, res)
    span = max(np.ptp([nd.x for nd in m.nodes.values()]), np.ptp([nd.y for nd in m.nodes.values()]), 1.0)
    vmax = max(max(np.abs(np.broadcast_to(getattr(er, kind)(er.stations(n)), er.stations(n).shape)).max()
                   for er in res.elements.values()), 1e-12)
    scale = scale or 0.15 * span / vmax
    color = {"N": "tab:green", "V": "tab:orange", "M": "tab:blue"}[kind]
    labels = []
    for e in m.elements.values():
        er = res.elements[e.id]
        a = m.nodes[e.ni]
        xs = er.stations(n)
        vals = np.broadcast_to(getattr(er, kind)(xs), xs.shape)
        nx, ny = -er.s, er.c                       # normal local (+y)
        sign = -1.0 if kind == "M" else 1.0        # M positivo traciona -y local
        px = a.x + er.c * xs + sign * nx * vals * scale
        py = a.y + er.s * xs + sign * ny * vals * scale
        bx, by = a.x + er.c * xs, a.y + er.s * xs
        ax.fill(np.r_[bx, px[::-1]], np.r_[by, py[::-1]], color=color, alpha=0.25, lw=0)
        ax.plot(px, py, color=color, lw=1.2)
        if annotate:
            ext = er.extremes()[kind]
            for key in ("max", "min"):
                val, x0 = ext[key], ext[f"x_{key}"]
                tx = a.x + er.c * x0 + sign * nx * val * scale
                ty = a.y + er.s * x0 + sign * ny * val * scale
                labels.append((abs(val), val, tx, ty))
    if annotate:   # rótulos só nos valores mais relevantes, sem sobreposição
        kept = []
        for mag, val, tx, ty in sorted(labels, key=lambda t: -t[0]):
            if mag < 0.02 * vmax or len(kept) >= max_labels:
                continue
            if all((tx - kx) ** 2 + (ty - ky) ** 2 > (0.06 * span) ** 2 for kx, ky in kept):
                kept.append((tx, ty))
                ax.annotate(f"{val:.2f}", (tx, ty), fontsize=8, ha="center",
                            xytext=(0, 4), textcoords="offset points")
    ax.set_title(f"{_LABEL[kind]} — {res.model.name} — {res.case}")
    return ax


def plot_deformed(res: Result, scale: float | None = None, ax=None, n: int = 41):
    m = res.model
    if ax is None:
        _, ax = plt.subplots(figsize=(9, 6))
    _draw_structure(ax, res)
    span = max(np.ptp([nd.x for nd in m.nodes.values()]), np.ptp([nd.y for nd in m.nodes.values()]), 1.0)
    dmax = 1e-30
    for er in res.elements.values():
        xs = er.stations(n)
        dmax = max(dmax, np.abs(er.v(xs)).max(), np.abs(er.u(xs)).max())
    scale = scale or 0.1 * span / dmax
    for e in m.elements.values():
        er = res.elements[e.id]
        a = m.nodes[e.ni]
        xs = np.linspace(0, er.L, n)
        u, v = er.u(xs), np.broadcast_to(er.v(xs), xs.shape)
        X = a.x + er.c * (xs + u * scale) - er.s * v * scale
        Y = a.y + er.s * (xs + u * scale) + er.c * v * scale
        ax.plot(X, Y, color="tab:red", lw=1.4)
    ax.set_title(f"Deformada (escala {scale:.0f}x) — {res.case}")
    return ax


def save_all(res: Result, prefix: str) -> list[str]:
    paths = []
    for kind in ("N", "V", "M"):
        ax = plot_diagram(res, kind)
        p = f"{prefix}_{kind}.png"
        ax.figure.savefig(p, dpi=140, bbox_inches="tight")
        plt.close(ax.figure)
        paths.append(p)
    ax = plot_deformed(res)
    p = f"{prefix}_deformada.png"
    ax.figure.savefig(p, dpi=140, bbox_inches="tight")
    plt.close(ax.figure)
    paths.append(p)
    return paths
