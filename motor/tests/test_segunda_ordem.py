"""P-Δ (2ª ordem) e flambagem elástica — comparação com soluções fechadas de viga-coluna."""
import math

import pytest

from verto_struct import Model, Material, Section, solve, assert_all, buckling, StabilityError
from verto_struct import analytical as an

ACO = Material("aço", 200e6, 0.3)
SEC = Section("HEA", 50e-4, 2000e-8, 0.2)
E, I = ACO.E, SEC.I


def pilar(L, n, base="fixed", topo=None):
    m = Model("pilar")
    for i in range(n + 1):
        m.node(f"N{i}", 0, L * i / n)
    for i in range(n):
        m.element(f"E{i}", f"N{i}", f"N{i+1}", ACO, SEC)
    getattr(m, base)("N0")
    if topo == "guiado":            # apoio que impede só o deslocamento horizontal
        m.roller(f"N{n}", "x")
    return m


def test_balanco_viga_coluna():
    L, n = 4.0, 12
    Pcr = math.pi**2 * E * I / (4 * L**2)
    P, H = 0.5 * Pcr, 10.0
    m = pilar(L, n)
    m.load_node(f"N{n}", Fx=H, Fy=-P)
    r = solve(m, second_order=True)
    assert_all(r)
    ref = an.cantilever_beam_column(P, H, L, E, I)
    assert r.displacement(f"N{n}")[0] == pytest.approx(ref["delta"], rel=2e-5)
    assert abs(r.reaction("N0")[2]) == pytest.approx(ref["M_base"], rel=2e-5)
    lin = solve(m)
    amp = r.displacement(f"N{n}")[0] / lin.displacement(f"N{n}")[0]
    assert 1.9 < amp < 2.1      # ≈ 1/(1 − P/Pcr) = 2


def test_tracao_enrijece():
    L, n = 4.0, 8
    m = pilar(L, n)
    m.load_node(f"N{n}", Fx=10.0, Fy=+300.0)
    r2, r1 = solve(m, second_order=True), solve(m)
    assert_all(r2)
    assert r2.displacement(f"N{n}")[0] < r1.displacement(f"N{n}")[0]


@pytest.mark.parametrize("caso,fator_K", [("balanço", 2.0), ("biarticulado", 1.0)])
def test_flambagem_euler(caso, fator_K):
    L, n = 5.0, 10
    m = pilar(L, n, base="fixed" if caso == "balanço" else "pinned",
              topo=None if caso == "balanço" else "guiado")
    m.load_node(f"N{n}", Fy=-1.0)
    lam, modes, lin = buckling(m, n_modes=2)
    Pcr = math.pi**2 * E * I / (fator_K * L) ** 2
    assert lam[0] == pytest.approx(Pcr, rel=1e-4)


def test_flambagem_portico_deslocavel():
    """Pórtico biengastado deslocável: λcr dentro dos limites físicos; acima de λcr a 2ª ordem acusa instabilidade."""
    h, L, n = 4.0, 6.0, 8
    m = Model("pórtico")
    for i in range(n + 1):
        m.node(f"a{i}", 0, h * i / n)
        m.node(f"d{i}", L, h * i / n)
    for i in range(n):
        m.element(f"Pa{i}", f"a{i}", f"a{i+1}", ACO, SEC)
        m.element(f"Pd{i}", f"d{i}", f"d{i+1}", ACO, SEC)
    m.element("V", f"a{n}", f"d{n}", ACO, SEC)
    m.fixed("a0"); m.fixed("d0")
    m.load_node(f"a{n}", Fy=-1.0); m.load_node(f"d{n}", Fy=-1.0)
    lam, _, _ = buckling(m)
    # limites físicos: entre pilar em balanço (K=2) e biengastado indeslocável (K=0.5)
    assert math.pi**2 * E * I / (2 * h) ** 2 < lam[0] < math.pi**2 * E * I / (0.5 * h) ** 2
    # deslocável com viga flexível: K entre 1 e 2
    K = math.pi * math.sqrt(E * I / lam[0]) / h
    assert 1.0 < K < 2.0
    with pytest.raises(StabilityError):
        m2 = m
        m2.nodal_loads.clear()
        m2.load_node(f"a{n}", Fy=-1.05 * lam[0]); m2.load_node(f"d{n}", Fy=-1.05 * lam[0])
        m2.load_node(f"a{n}", Fx=1.0)
        solve(m2, second_order=True)
