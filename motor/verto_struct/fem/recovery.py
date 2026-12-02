"""Recuperação de tensões/esforços nodais por SPR (Zienkiewicz & Zhu, 1992)."""
from __future__ import annotations

import numpy as np


def spr(mesh, pts: np.ndarray, vals: dict) -> dict:
    """pts: (ne, ng, 2) coordenadas dos pontos de Gauss; vals: {nome: (ne, ng)}.

    Ajuste quadrático por mínimos quadrados no patch de elementos de cada nó; nós de borda usam
    patch estendido (2º anel) para extrapolar o gradiente.
    """
    patch = [set() for _ in range(mesh.n_nodes)]
    for e, conn in enumerate(mesh.elems):
        for n in conn:
            patch[n].add(e)
    keys = list(vals)
    out = {k: np.zeros(mesh.n_nodes) for k in keys}
    scale = mesh.h()
    V_all = np.stack([vals[k] for k in keys], axis=-1)   # (ne, ng, nk)
    for n in range(mesh.n_nodes):
        els = set(patch[n])
        if len(els) < 4:
            for e in list(els):
                for m in mesh.elems[e]:
                    els |= patch[m]
        els = sorted(els)
        P = pts[els].reshape(-1, 2) - mesh.nodes[n]
        dx, dy = P[:, 0] / scale, P[:, 1] / scale
        A = np.column_stack([np.ones_like(dx), dx, dy, dx * dy, dx**2, dy**2])
        coef, *_ = np.linalg.lstsq(A, V_all[els].reshape(-1, len(keys)), rcond=None)
        for i, k in enumerate(keys):
            out[k][n] = coef[0, i]
    return out
