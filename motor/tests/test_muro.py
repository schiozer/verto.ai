"""Muro de arrimo de flexão: Rankine, estabilidade e esforços conferidos à mão."""
import math

import pytest

from verto_struct.design.materials import Concrete, Steel
from verto_struct.design.retaining import _pressoes, ka_rankine, muro_flexao

C25, CA50 = Concrete(25), Steel()
G = dict(H=4.0, hs=0.40, t_topo=0.20, t_base=0.35, ponta=0.70, talao=1.75, gamma_s=18.0, phi_s=30.0, q=10.0,
         sigma_adm=200.0)


def test_ka_30_graus():
    assert ka_rankine(30) == pytest.approx(1 / 3)


def test_estabilidade_manual():
    r = muro_flexao(**G, c=C25, s=CA50)
    H, hs, tt, tb, p, t = 4.0, 0.40, 0.20, 0.35, 0.70, 1.75
    h1, B = H - hs, p + tb + t
    W = [(25 * B * hs, B / 2), (25 * tt * h1, p + tb - tt / 2), (25 * (tb - tt) * h1 / 2, p + 2 / 3 * (tb - tt)),
         (18 * t * h1, p + tb + t / 2)]
    V = sum(w for w, _ in W); Me = sum(w * x for w, x in W)
    Ea, Eq = 0.5 / 3 * 18 * H**2, 10 / 3 * H
    assert r["FS_tomb"] == pytest.approx(Me / (Ea * H / 3 + Eq * H / 2))
    assert r["FS_desl"] == pytest.approx(math.tan(math.radians(20)) * V / (Ea + Eq))
    assert r["fuste"]["Mk"] == pytest.approx(18 / 3 * h1**3 / 6 + 10 / 3 * h1**2 / 2)


def test_pressoes_equilibrio():
    for M in (200.0, 120.0):                 # dentro e fora do núcleo
        e, smax, smin, Lc, f = _pressoes(150.0, M, 3.0)
        n = 30000
        xs = [(i + 0.5) * 3.0 / n for i in range(n)]
        F = sum(f(x) for x in xs) * 3.0 / n
        Mx = sum(f(x) * x for x in xs) * 3.0 / n
        assert F == pytest.approx(150.0, rel=1e-4)
        assert Mx == pytest.approx(M, rel=1e-4)


def test_balanco_talao_sem_empuxo():
    """Sem empuxo (φ ≈ 90°, Ka ≈ 0): pressão linear fechada e momento do talão por integração analítica."""
    p, tb, t, hs, H = 1.2, 0.30, 1.2, 0.40, 4.0
    r = muro_flexao(H, hs, tb, tb, p, t, 18.0, 89.999, 0.0, 500.0, C25, CA50)
    h1, B = H - hs, p + tb + t
    W = [(25 * B * hs, B / 2), (25 * tb * h1, p + tb / 2), (18 * t * h1, p + tb + t / 2)]
    V = sum(w for w, _ in W); M = sum(w * x for w, x in W)
    e = B / 2 - M / V
    s1, s2 = V / B * (1 + 6 * e / B), V / B * (1 - 6 * e / B)
    x0 = p + tb
    sig = lambda x: s1 + (s2 - s1) * x / B
    # momento do diagrama trapezoidal entre x0 e B em relação a x0
    sa, sb, L = sig(x0), sig(B), t
    Msolo = sa * L**2 / 2 + (sb - sa) * L**2 / 3
    Mt = (25 * hs + 18 * h1) * L**2 / 2 - Msolo
    assert r["talao"]["Mk"] == pytest.approx(Mt, rel=1e-3)


def test_passivo_aumenta_fs_deslizamento():
    a = muro_flexao(**G, c=C25, s=CA50)
    b = muro_flexao(**G, c=C25, s=CA50, h_frente=1.0)
    assert b["FS_desl"] > a["FS_desl"] and b["FS_tomb"] == pytest.approx(a["FS_tomb"])
