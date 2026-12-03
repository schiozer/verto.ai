"""Escadas (viga em projeção) e reservatórios (placas MEF com pressão hidrostática)."""
import math

import numpy as np
import pytest

from verto_struct.design.materials import Concrete, Steel
from verto_struct.design.stairs import escada
from verto_struct.design.tanks import GAMMA_W, _placa, reservatorio

C25, C30, CA50 = Concrete(25), Concrete(30), Steel()


def test_escada_sem_patamar_biapoiada():
    e, p, n, h, rev, q = 0.17, 0.28, 12, 0.14, 1.0, 2.5
    r = escada(e, p, n, h, C25, CA50, revestimento=rev, q=q)
    L = (n - 1) * p
    w = 25 * (h / math.cos(math.atan(e / p)) + e / 2) + rev + q
    assert r["Md"] == pytest.approx(1.4 * w * L**2 / 8, rel=1e-6)
    assert r["R_ini"] == pytest.approx(w * L / 2, rel=1e-6)


def test_escada_com_patamar_equilibrio():
    r = escada(0.175, 0.28, 16, 0.17, C25, CA50, patamar_fim=1.2, q=2.5)
    total = r["g_lance"] * r["Lh"] + r["g_patamar"] * 1.2 + 2.5 * r["L"]
    assert r["R_ini"] + r["R_fim"] == pytest.approx(total, rel=1e-9)
    assert r["R_ini"] > r["R_fim"]                     # lance (mais pesado) junto ao apoio inicial
    assert 60 <= r["blondel"] * 100 <= 66


def test_parede_em_balanco_hidrostatica():
    H = 2.0
    p, r = _placa(8.0, H, 0.15, C30.Ecs_MPa * 1e3, ("livre", "livre", "engastada", "livre"),
                  lambda x, y: GAMMA_W * (H - y), n=64)
    X, Y = p.mesh.nodes.T
    ed = r.edge_distribution(np.flatnonzero(np.isclose(Y, 0)), (0, -1))
    mid = np.argmin(abs(ed["s"] - 4.0))
    assert abs(ed["m"][mid]) == pytest.approx(GAMMA_W * H**3 / 6, rel=0.02)


def test_parede_engastada_apoiada_hidrostatica():
    H = 2.0
    p, r = _placa(8.0, H, 0.15, C30.Ecs_MPa * 1e3, ("livre", "livre", "engastada", "apoiada"),
                  lambda x, y: GAMMA_W * (H - y), n=64)
    X, Y = p.mesh.nodes.T
    ed = r.edge_distribution(np.flatnonzero(np.isclose(Y, 0)), (0, -1))
    mid = np.argmin(abs(ed["s"] - 4.0))
    assert abs(ed["m"][mid]) == pytest.approx(GAMMA_W * H**3 / 15, rel=0.02)


def test_reservatorio_coerente():
    r = reservatorio(3.0, 2.5, 1.8, 2.0, 0.15, 0.15, 0.10, C30, CA50, wk_lim=0.1)
    assert r["volume"] == pytest.approx(13.5)
    for P in r["paredes"].values():
        assert P["m_base"] < 0 and P["m_canto"] < 0 and P["Nk"] > 0
        assert all(f["wk"] <= 0.1 + 1e-9 for f in P["faces"].values())
    # parede mais longa (A, 3 m) tem engaste de base maior
    assert abs(r["paredes"]["A"]["m_base"]) > abs(r["paredes"]["B"]["m_base"])
    # limite de fissura mais rigoroso nunca reduz armadura
    r2 = reservatorio(3.0, 2.5, 1.8, 2.0, 0.15, 0.15, 0.10, C30, CA50, wk_lim=0.05)
    for k in r["paredes"]:
        for f in r["paredes"][k]["faces"]:
            assert r2["paredes"][k]["faces"][f]["As"] >= r["paredes"][k]["faces"][f]["As"] - 1e-9
