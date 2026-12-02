import math

import numpy as np
import pytest

from verto_struct import Model, Material, Section, solve, assert_all, solve_cases, combine
from verto_struct import analytical as an

CONC = Material("C25", 25e6)
SEC = Section.rectangle(0.20, 0.50)
E, I = CONC.E, SEC.I
REL = 1e-9


def beam(L, n, supports, w=0.0, name="viga"):
    m = Model(name)
    for i in range(n + 1):
        m.node(f"N{i}", L * i / n, 0.0)
    for i in range(n):
        m.element(f"E{i}", f"N{i}", f"N{i+1}", CONC, SEC)
        if w:
            m.load_element(f"E{i}", qy=-w)
    for node, kind in supports.items():
        getattr(m, kind)(node)
    return m


@pytest.mark.parametrize("n", [1, 2, 7, 20])
def test_biapoiada_carga_uniforme(n):
    w, L = 12.0, 6.0
    m = beam(L, n, {"N0": "pinned", f"N{n}": "roller"}, w)
    r = solve(m)
    assert_all(r)
    ref = an.ss_beam_udl(w, L, E, I)
    assert r.reaction("N0")[1] == pytest.approx(ref["R"], rel=REL)
    Mmax = max(er.extremes()["M"]["max"] for er in r.elements.values())
    vmin = min(er.extremes()["v"]["min"] for er in r.elements.values())
    assert Mmax == pytest.approx(ref["M_max"], rel=1e-9)
    assert -vmin == pytest.approx(ref["delta_max"], rel=1e-6)
    assert r.displacement("N0")[2] == pytest.approx(-ref["theta_apoio"], rel=1e-9)


def test_balanco_carga_pontual():
    P, L = 20.0, 3.0
    m = beam(L, 3, {"N0": "fixed"})
    m.load_node("N3", Fy=-P)
    r = solve(m)
    assert_all(r)
    ref = an.cantilever_point(P, L, E, I)
    assert -r.displacement("N3")[1] == pytest.approx(ref["delta"], rel=REL)
    assert -r.displacement("N3")[2] == pytest.approx(ref["theta"], rel=REL)
    assert r.reaction("N0")[2] == pytest.approx(ref["M_engaste"], rel=REL)
    assert r.elements["E0"].M(0) == pytest.approx(-ref["M_engaste"], rel=REL)  # hogging


def test_balanco_carga_uniforme():
    w, L = 8.0, 2.5
    m = beam(L, 1, {"N0": "fixed"}, w)
    r = solve(m)
    assert_all(r)
    ref = an.cantilever_udl(w, L, E, I)
    assert -r.displacement("N1")[1] == pytest.approx(ref["delta"], rel=REL)
    assert r.elements["E0"].M(0) == pytest.approx(-ref["M_engaste"], rel=REL)


def test_biengastada():
    w, L = 15.0, 5.0
    m = beam(L, 1, {"N0": "fixed", "N1": "fixed"}, w)
    r = solve(m)
    assert_all(r)
    ref = an.fixed_fixed_udl(w, L, E, I)
    er = r.elements["E0"]
    assert er.M(0) == pytest.approx(-ref["M_apoio"], rel=REL)
    assert er.M(L / 2) == pytest.approx(ref["M_vao"], rel=REL)
    assert -er.v(L / 2) == pytest.approx(ref["delta_max"], rel=REL)


def test_engastada_apoiada():
    w, L = 10.0, 8.0
    m = beam(L, 4, {"N0": "fixed", "N4": "roller"}, w)
    r = solve(m)
    assert_all(r)
    ref = an.propped_cantilever_udl(w, L, E, I)
    assert r.reaction("N4")[1] == pytest.approx(ref["R_apoio"], rel=REL)
    assert r.reaction("N0")[2] == pytest.approx(ref["M_engaste"], rel=REL)  # reação anti-horária (tração em cima)
    Mmax = max(er.extremes()["M"]["max"] for er in r.elements.values())
    assert Mmax == pytest.approx(ref["M_vao_max"], rel=1e-9)


def test_continua_dois_vaos():
    w, L = 20.0, 5.0
    m = beam(2 * L, 2, {"N0": "pinned", "N1": "roller", "N2": "roller"}, w)
    r = solve(m)
    assert_all(r)
    ref = an.two_span_udl(w, L)
    assert r.reaction("N1")[1] == pytest.approx(ref["R_central"], rel=REL)
    assert r.reaction("N0")[1] == pytest.approx(ref["R_extremo"], rel=REL)
    assert r.elements["E0"].M(L) == pytest.approx(-ref["M_central"], rel=REL)


def test_recalque_biengastada():
    L, delta = 6.0, 0.01
    m = beam(L, 1, {})
    m.fixed("N0")
    m.support("N1", True, True, True, dy=-delta)
    r = solve(m)
    assert_all(r)
    ref = an.fixed_fixed_settlement(delta, L, E, I)
    assert abs(r.elements["E0"].M(0)) == pytest.approx(ref["M_apoio"], rel=REL)
    assert abs(r.elements["E0"].V(0)) == pytest.approx(ref["V"], rel=REL)


def test_apoio_elastico_rigido_tende_a_apoio_fixo():
    w, L = 10.0, 6.0
    m = beam(2 * L, 2, {"N0": "pinned", "N2": "roller"}, w)
    m.support("N1", ky=1e12)
    r = solve(m)
    assert_all(r)
    assert r.reaction("N1")[1] == pytest.approx(an.two_span_udl(w, L)["R_central"], rel=1e-5)


def test_mola_equilibrio():
    m = beam(4.0, 1, {"N0": "fixed"})
    m.support("N1", ky=5000.0)
    m.load_node("N1", Fy=-10.0)
    r = solve(m)
    assert_all(r)
    k_beam = 3 * E * I / 4.0**3
    assert -r.displacement("N1")[1] == pytest.approx(10.0 / (k_beam + 5000.0), rel=REL)


@pytest.mark.parametrize("ang", [0, 17, 30, 90, 135, 210])
def test_invariancia_rotacao(ang):
    """Viga biapoiada girada: esforços locais e flecha independem da orientação."""
    w, L = 10.0, 5.0
    c, s = math.cos(math.radians(ang)), math.sin(math.radians(ang))
    m = Model("girada")
    m.node("A", 1.0, 2.0)
    m.node("B", 1.0 + L * c, 2.0 + L * s)
    m.element("E", "A", "B", CONC, SEC)
    m.pinned("A")
    m.pinned("B")  # 1ª ordem: carga transversal não gera normal, então 2 articulações = biapoiada
    m.load_element("E", qy=-w, system="local")
    r = solve(m)
    assert_all(r)
    er = r.elements["E"]
    assert er.M(L / 2) == pytest.approx(w * L**2 / 8, rel=1e-6)
    assert -er.v(L / 2) == pytest.approx(5 * w * L**4 / (384 * E * I), rel=1e-6)


def test_carga_global_em_barra_inclinada():
    """Peso próprio (global) em barra inclinada biapoiada: M_max = q_perp L²/8 com q_perp = g cosα."""
    g, L, ang = 5.0, 4.0, 30.0
    c, s = math.cos(math.radians(ang)), math.sin(math.radians(ang))
    m = Model("inclinada")
    m.node("A", 0, 0)
    m.node("B", L * c, L * s)
    m.element("E", "A", "B", CONC, SEC)
    m.pinned("A")
    m.pinned("B")
    m.load_element("E", qy=-g, system="global")
    r = solve(m)
    assert_all(r)
    assert r.elements["E"].M(L / 2) == pytest.approx(g * c * L**2 / 8, rel=1e-9)
    Ry = r.reaction("A")[1] + r.reaction("B")[1]
    assert Ry == pytest.approx(g * L, rel=1e-12)


def test_casos_e_combinacao():
    L = 6.0
    m = beam(L, 2, {"N0": "pinned", "N2": "roller"})
    for e in ("E0", "E1"):
        m.load_element(e, qy=-10.0, case="G")
        m.load_element(e, qy=-4.0, case="Q")
    res = solve_cases(m)
    comb = combine(res, {"G": 1.4, "Q": 1.4}, "ELU")
    direct = solve(m, factors={"G": 1.4, "Q": 1.4})
    assert_all(comb)
    np.testing.assert_allclose(comb.d, direct.d, rtol=1e-12, atol=1e-15)
    assert comb.elements["E0"].M(L / 2) == pytest.approx(1.4 * 14.0 * L**2 / 8, rel=1e-9)
