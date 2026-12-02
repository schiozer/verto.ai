"""Cascas e placas 3D via OpenSeesPy (ShellMITC4 / ShellDKGQ) — interface enxuta.

Use para cascas (coberturas, reservatórios, cúpulas), lajes inclinadas e qualquer superfície 3D.
GL por nó: ux, uy, uz, rx, ry, rz (vetores de rotação, mão direita). Unidades coerentes (kN, m).
Sempre validar o uso com o benchmark de Scordelis-Lo (tests/test_fem.py) antes de confiar no modelo.
"""
from __future__ import annotations

import numpy as np


def quad_area_normal(P: np.ndarray):
    """Área e normal unitária de um quadrilátero 3D (produto vetorial das diagonais)."""
    v = 0.5 * np.cross(P[2] - P[0], P[3] - P[1])
    a = float(np.linalg.norm(v))
    return a, v / a


def solve_shell(nodes: np.ndarray, quads: np.ndarray, E: float, nu: float, t: float,
                fixed: dict, nodal_loads: dict | None = None, surface_load=None,
                element: str = "ShellMITC4", rho: float = 0.0) -> dict:
    """Resolve uma casca elástica linear.

    nodes: (n, 3); quads: (ne, 4) anti-horário visto do lado da normal desejada.
    fixed: {nó: (ux, uy, uz, rx, ry, rz) booleanos}.
    nodal_loads: {nó: (Fx, Fy, Fz, Mx, My, Mz)}.
    surface_load: vetor global (qx, qy, qz) [kN/m²] por área de superfície (ex. peso: (0, 0, −γ·t)),
                  distribuído por área de influência (1/4 da área do elemento por nó).
    Retorna d (n, 6), reações (n, 6), tensões generalizadas por elemento (pontos de Gauss) e a carga total.
    """
    import openseespy.opensees as ops

    nodes = np.asarray(nodes, float)
    quads = np.asarray(quads, int)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for i, (x, y, z) in enumerate(nodes):
        ops.node(i + 1, float(x), float(y), float(z))
    for n, f in fixed.items():
        ops.fix(int(n) + 1, *[int(bool(v)) for v in f])
    ops.section("ElasticMembranePlateSection", 1, E, nu, t, rho)
    for e, q in enumerate(quads):
        ops.element(element, e + 1, *[int(v) + 1 for v in q], 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    F = np.zeros((len(nodes), 6))
    if nodal_loads:
        for n, f in nodal_loads.items():
            F[int(n)] += np.asarray(f, float)
    if surface_load is not None:
        q = np.asarray(surface_load, float)
        for quad in quads:
            a, _ = quad_area_normal(nodes[quad])
            F[quad, :3] += q * a / 4
    for i in range(len(nodes)):
        if np.any(F[i]):
            ops.load(i + 1, *map(float, F[i]))
    ops.constraints("Plain")
    ops.numberer("RCM")
    try:
        ops.system("UmfPack")
    except Exception:  # pragma: no cover
        ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-10, 10)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    if ops.analyze(1) != 0:
        raise RuntimeError("OpenSees: análise falhou (modelo hipostático?).")
    ops.reactions()
    d = np.array([ops.nodeDisp(i + 1) for i in range(len(nodes))])
    R = np.array([ops.nodeReaction(i + 1) for i in range(len(nodes))])
    stresses = []
    for e in range(len(quads)):
        try:
            stresses.append(np.array(ops.eleResponse(e + 1, "stresses")).reshape(-1, 8))
        except Exception:  # pragma: no cover
            stresses.append(None)
    ops.wipe()
    return {"d": d, "R": R, "F": F, "stresses": stresses,
            "load_total": F[:, :3].sum(axis=0), "reaction_total": R[:, :3].sum(axis=0)}


def cylinder_patch(R: float, L: float, phi_deg: float, nx: int, nt: int):
    """Malha de painel cilíndrico: eixo x (0..L), ângulo 0 (topo) .. phi a partir do zênite.

    Coordenadas: y = R sen θ, z = R cos θ. Retorna nodes (n, 3), quads, índices (i, j) -> nó.
    """
    xs = np.linspace(0, L, nx + 1)
    th = np.radians(np.linspace(0, phi_deg, nt + 1))
    nodes, idx = [], {}
    for j, t in enumerate(th):
        for i, x in enumerate(xs):
            idx[i, j] = len(nodes)
            nodes.append((x, R * np.sin(t), R * np.cos(t)))
    quads = []
    for j in range(nt):
        for i in range(nx):
            quads.append([idx[i, j], idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]])
    return np.array(nodes), np.array(quads), idx
