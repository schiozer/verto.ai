"""Faixas finitas e flambagem distorcional (NBR 14762:2010, 9.7.3 e 9.8.2.3)."""
import math

import numpy as np
import pytest

from verto_struct.design import fsm
from verto_struct.design.coldformed import E, G, PerfilFrio, chi_dist, compressao, distorcional, flexao_x

Epa, NU = 200e9, 0.3


def test_placa_local_tubo_quadrado():
    """Tubo quadrado: cada parede flamba como placa apoiada nas 4 bordas, k = 4 (Timoshenko)."""
    b, t, n = 0.2, 0.002, 6
    cantos = [(0, 0), (b, 0), (b, b), (0, b)]
    pts = []
    for c in range(4):
        a, z = np.array(cantos[c]), np.array(cantos[(c + 1) % 4])
        pts += [a + (z - a) * q / n for q in range(n)]
    nos = np.array(pts)
    fx = [(i, (i + 1) % len(nos)) for i in range(len(nos))]
    lam = min(fsm.flambagem(nos, fx, t, Epa, NU, np.ones(len(nos)), L)[0][0] for L in np.linspace(0.15, 0.25, 21))
    teorico = 4 * math.pi**2 * Epa / (12 * (1 - NU**2)) * (t / b) ** 2
    assert lam == pytest.approx(teorico, rel=0.01)


def test_global_euler_ue():
    """Meia-onda longa: flexão em torno do eixo paralelo à alma (desacoplada da torção), Ney = π²EIy/L²."""
    p = PerfilFrio(150, 60, 20, 2)
    nos, fx = fsm.malha_ue(p.bw, p.bf, p.D, p.t)
    L = 8.0
    lam = fsm.flambagem(nos, fx, p.t, Epa, NU, np.ones(len(nos)), L)[0][0]
    assert lam * p.A / 1e3 == pytest.approx(math.pi**2 * E * p.Iy / L**2, rel=0.01)


def _schafer_fcrd(bw, bf, D, t):
    """Expressão analítica da tensão distorcional em compressão (Schafer 2002; AISI S100-16, 2.3.1.3)."""
    ho, b, d = bw - t, bf - t, D - t / 2
    Gp = Epa / (2 * (1 + NU))
    Af, Jf = (b + d) * t, (b + d) * t**3 / 3
    Ixf = t * (t**2 * b**2 + 4 * b * d**3 + t**2 * b * d + d**4) / (12 * (b + d))
    Iyf = t * (b**4 + 4 * d * b**3) / (12 * (b + d))
    Ixyf = t * b**2 * d**2 / (4 * (b + d))
    xo, hx, yo = b**2 / (2 * (b + d)), -(b**2 + 2 * d * b) / (2 * (b + d)), -d**2 / (2 * (b + d))
    L = fsm._ld_analitico(bw, bf, D, t, NU)
    a = math.pi / L
    kfe = a**4 * (Epa * Ixf * (xo - hx) ** 2 - Epa * Ixyf**2 / Iyf * (xo - hx) ** 2) + a**2 * Gp * Jf
    kwe = Epa * t**3 / (6 * ho * (1 - NU**2))
    kfg = a**2 * (Af * ((xo - hx) ** 2 * (Ixyf / Iyf) ** 2 - 2 * yo * (xo - hx) * (Ixyf / Iyf) + hx**2 + yo**2) + Ixf + Iyf)
    kwg = a**2 * t * ho**3 / 60
    return (kfe + kwe) / (kfg + kwg), L


@pytest.mark.parametrize("dims", [(150, 60, 20, 2.0), (200, 75, 25, 2.25), (100, 50, 17, 1.5)])
def test_distorcional_compressao_vs_schafer(dims):
    bw, bf, D, t = (v / 1000 for v in dims)
    r = fsm.distorcional_ue(bw, bf, D, t, Epa, NU)
    p = PerfilFrio(*dims)
    f, L = _schafer_fcrd(bw, bf, D, t)
    assert r["critico"] / p.A == pytest.approx(f, rel=0.15)
    assert r["Ld"] == pytest.approx(L, rel=0.3)


def test_travamento_curto_nao_aumenta_ndist_e_chi():
    p = PerfilFrio(150, 60, 20, 2)
    livre = distorcional(p, "compressao")
    curto = distorcional(p, "compressao", 0.25)
    assert curto["travado"] and curto["critico"] == livre["critico"]
    assert chi_dist(0.5) == 1.0
    assert chi_dist(1.0) == pytest.approx(0.75)


def test_distorcional_governa_perfil_curto_esbelto():
    """Ue de aba larga e enrijecedor curto, coluna curta: a distorcional deve governar."""
    p = PerfilFrio(100, 80, 12, 1.2)
    r = compressao(p, 345, 0.3, 0.3, 0.3)
    nd = next(s for s in r["passos"] if s.descricao == "Nc,Rd,dist").valor
    assert r["Nrd"] == pytest.approx(nd)
    f = flexao_x(p, 345, 0.5)
    assert any(s.descricao == "MRd (distorcional)" for s in f["passos"])


def test_u_sem_enrijecedor_nao_verifica_distorcional():
    r = compressao(PerfilFrio(100, 50, 0, 2), 250, 1, 1, 1)
    assert not any("dist" in s.descricao for s in r["passos"])
