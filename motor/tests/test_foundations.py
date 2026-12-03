"""Fundações: pressões no solo (fechadas), sapata (CEB-70), blocos (Blévot × treliça do motor), estacas (SPT)."""
import math

import numpy as np
import pytest

from verto_struct import Material, Model, Section, assert_all, solve
from verto_struct.design.foundations import (AOKI_SOLO, bloco_estacas, capacidade_estaca, cargas_estacas,
                                             posicoes_estacas, sapata_isolada, tensoes_solo)
from verto_struct.design.materials import Concrete, Steel
from verto_struct.frame3d import Model3D, Section3D, solve3d

C25, CA50 = Concrete(25), Steel()


def test_tensoes_dentro_do_nucleo():
    N, A, B, e = 800.0, 2.0, 1.6, 0.20
    t = tensoes_solo(N, 0.0, N * e, A, B)
    assert t["sigma_max"] == pytest.approx(N / (A * B) * (1 + 6 * e / A), rel=1e-6)
    assert t["sigma_min"] == pytest.approx(N / (A * B) * (1 - 6 * e / A), rel=1e-6)
    assert t["frac_comprimida"] == 1.0


def test_tensoes_fora_do_nucleo_uniaxial():
    N, A, B, e = 800.0, 2.0, 1.6, 0.50
    t = tensoes_solo(N, 0.0, N * e, A, B, n=200)
    assert t["sigma_max"] == pytest.approx(2 * N / (3 * B * (A / 2 - e)), rel=2e-3)
    assert t["frac_comprimida"] == pytest.approx(3 * (A / 2 - e) / A, abs=0.01)
    s = tensoes_solo(N, 0.0, N * 1.1, A, B)
    assert not s["ok"]


def test_tensoes_biaxial_equilibrio():
    N, Mx, My, A, B = 900.0, 220.0, 260.0, 2.2, 1.8
    t = tensoes_solo(N, Mx, My, A, B, n=120)
    g, X, Y, dA = t["grade"], t["X"], t["Y"], t["dA"]
    assert g.sum() * dA == pytest.approx(N, rel=1e-6)
    assert (g * X).sum() * dA == pytest.approx(My, rel=1e-6)
    assert (g * Y).sum() * dA == pytest.approx(Mx, rel=1e-6)
    assert g.min() >= 0


def test_sapata_centrada_ceb70():
    Nk, ap, bp, sadm = 1000.0, 0.30, 0.30, 300.0
    r = sapata_isolada(Nk, ap, bp, sadm, C25, CA50)
    assert r["ok"]
    assert r["sigma_med"] <= sadm and r["A"] == pytest.approx(r["B"])
    assert r["h"] >= (r["A"] - ap) / 3 - 1e-9
    # momento CEB-70 em S1 com pressão uniforme: γf·σ·B·(c1 + 0,15ap)²/2
    sig = Nk / (r["A"] * r["B"])
    c1 = (r["A"] - ap) / 2
    M = 1.4 * sig * r["B"] * (c1 + 0.15 * ap) ** 2 / 2
    assert r["armadura"]["x"]["M1d"] == pytest.approx(M, rel=0.02)


def test_sapata_excentrica_criterios():
    r = sapata_isolada(800.0, 0.20, 0.50, 250.0, C25, CA50, Myk=150.0)
    assert r["ok"]
    assert r["sigma_max"] <= 1.3 * 250.0 + 1e-6 and r["frac_comprimida"] >= 2 / 3 - 1e-9


def _bloco_trelica_2(Nd, ap, e, d):
    m = Model("bloco 2 estacas")
    m.node("E1", -e / 2, 0); m.node("E2", e / 2, 0); m.node("P1", -ap / 4, d); m.node("P2", ap / 4, d)
    mat, sec = Material("C", 25e6), Section("barra", 0.1, 0.0)
    for eid, a, b in (("B1", "P1", "E1"), ("B2", "P2", "E2"), ("T", "E1", "E2"), ("S", "P1", "P2")):
        m.element(eid, a, b, mat, sec, kind="truss")
    m.pinned("E1"); m.roller("E2")
    for n_ in ("P1", "P2"):                    # mola desprezível: remove o mecanismo do trapézio (modo antissimétrico)
        m.support(n_, kx=1.0)
    m.load_node("P1", Fy=-Nd / 2); m.load_node("P2", Fy=-Nd / 2)
    r = solve(m)
    assert_all(r)
    return r.elements["T"].N(0.0)


def test_bloco_2_estacas_igual_trelica():
    Nd, ap, phi = 1400.0, 0.40, 0.40
    b = bloco_estacas(Nd, 2, ap, phi, C25, CA50)
    assert 45 <= b["theta"] <= 55
    assert b["T"] == pytest.approx(Nd * (2 * b["e"] - ap) / (8 * b["d"]), rel=1e-12)
    assert b["T"] == pytest.approx(_bloco_trelica_2(Nd, ap, b["e"], b["d"]), rel=1e-9)


@pytest.mark.parametrize("n", [3, 4])
def test_bloco_3_4_estacas_igual_trelica_espacial(n):
    Nd, ap, phi = 2400.0, 0.45, 0.40
    b = bloco_estacas(Nd, n, ap, phi, C25, CA50)
    pos = posicoes_estacas(n, b["e"])
    rc = 0.3 * ap if n == 3 else ap * math.sqrt(2) / 4
    m = Model3D("bloco")
    mat, sec = Material("C", 25e6), Section3D("barra", 0.1, 1e-6, 1e-6, 1e-6)
    for i, (x, y) in enumerate(pos):
        r = math.hypot(x, y)
        m.node(f"E{i}", x, y, 0.0)
        m.node(f"P{i}", x / r * rc, y / r * rc, b["d"])
        m.element(f"B{i}", f"P{i}", f"E{i}", mat, sec, kind="truss")
        m.load_node(f"P{i}", Fz=-Nd / n)
    for i in range(n):
        m.element(f"T{i}", f"E{i}", f"E{(i + 1) % n}", mat, sec, kind="truss")
        for j in range(i + 1, n):
            m.element(f"S{i}{j}", f"P{i}", f"P{j}", mat, sec, kind="truss")
    m.support("E0", True, True, True)
    m.support("E1", False, True, True)          # 3 restrições horizontais no total: isostático no plano
    for i in range(2, n):
        m.support(f"E{i}", False, False, True)
    for i in range(n):                         # molas desprezíveis: removem mecanismos (carga simétrica não os excita)
        nd = m.nodes[f"P{i}"]
        nd.springs = [1.0, 1.0, 1.0, 0.0, 0.0, 0.0]
    r = solve3d(m)
    for i in range(n):
        assert r.elements[f"T{i}"].N(0.0) == pytest.approx(b["T"], rel=1e-5)   # molas de 1 kN/m perturbam ~1e-6


def test_cargas_estacas_com_momento():
    pos = posicoes_estacas(4, 1.2)
    Ni = cargas_estacas(2000.0, 0.0, 300.0, pos)
    assert Ni.sum() == pytest.approx(2000.0)
    assert (Ni * pos[:, 0]).sum() == pytest.approx(300.0)


def test_capacidade_aoki_decourt_manual():
    spt = [5, 6, 8, 10, 12, 15, 18, 20, 25, 30, 35]
    solos = ["areia siltosa"] * len(spt)
    D, L = 0.40, 10
    r = capacidade_estaca(spt, solos, D, L, tipo="helice")
    K, a = AOKI_SOLO["areia siltosa"]
    Ap, U = math.pi * D**2 / 4, math.pi * D
    Rp = K * spt[9] / 2.0 * Ap
    Rl = sum(a / 100 * K * n / 4.0 * U for n in spt[:10])
    assert r["metodos"]["aoki"]["Qult"] == pytest.approx(Rp + Rl)
    Np = (spt[8] + spt[9] + spt[10]) / 3
    Nlm = sum(max(n, 3) for n in spt[:9]) / 9
    RpD = 0.30 * 400 * Np * Ap
    RlD = 1.0 * 10 * (Nlm / 3 + 1) * U * 9
    assert r["metodos"]["decourt"]["Qult"] == pytest.approx(RpD + RlD)
    assert r["Qadm"] <= min(v["Qult"] for v in r["metodos"].values()) / 2 + 1e-9
    with pytest.raises(ValueError):
        capacidade_estaca(spt, solos, D, 12)
