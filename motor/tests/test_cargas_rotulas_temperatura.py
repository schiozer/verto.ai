"""Etapa 2b — cargas concentradas/trapezoidais/parciais, momento aplicado, rótulas e temperatura."""
import math

import pytest

from verto_struct import Model, Material, Section, solve, assert_all, solve_cases, combine
from verto_struct import analytical as an

CONC = Material("C25", 25e6, alpha=1e-5)
SEC = Section.rectangle(0.20, 0.50)
E, I, A, h = CONC.E, SEC.I, SEC.A, SEC.h
REL = 1e-9


def viga(L, apoios):
    m = Model("viga")
    m.node("A", 0, 0)
    m.node("B", L, 0)
    m.element("V", "A", "B", CONC, SEC)
    for n, k in apoios.items():
        getattr(m, k)(n)
    return m


@pytest.mark.parametrize("a", [1.0, 2.5, 4.2])
def test_carga_concentrada_biapoiada(a):
    P, L = 40.0, 6.0
    m = viga(L, {"A": "pinned", "B": "roller"})
    m.load_point("V", a, Py=-P)
    r = solve(m)
    assert_all(r)
    ref = an.ss_beam_point(P, a, L, E, I)
    er = r.elements["V"]
    assert r.reaction("A")[1] == pytest.approx(ref["R_A"], rel=REL)
    assert er.extremes()["M"]["max"] == pytest.approx(ref["M_carga"], rel=REL)
    assert -er.v(a) == pytest.approx(ref["delta_carga"], rel=REL)
    assert er.V(a - 1e-9) - er.V(a + 1e-9) == pytest.approx(P, rel=1e-6)  # salto do cortante


@pytest.mark.parametrize("a", [1.5, 3.0])
def test_carga_concentrada_biengastada(a):
    P, L = 40.0, 6.0
    m = viga(L, {"A": "fixed", "B": "fixed"})
    m.load_point("V", a, Py=-P)
    r = solve(m)
    assert_all(r)
    ref = an.fixed_fixed_point(P, a, L)
    er = r.elements["V"]
    assert er.M(0) == pytest.approx(-ref["M_A"], rel=REL)
    assert er.M(L) == pytest.approx(-ref["M_B"], rel=REL)


def test_carga_triangular_biapoiada():
    w, L = 30.0, 6.0
    m = viga(L, {"A": "pinned", "B": "roller"})
    m.load_element("V", qy=0.0, qy2=-w)
    r = solve(m)
    assert_all(r)
    ref = an.ss_beam_triangular(w, L, E, I)
    ex = r.elements["V"].extremes()
    assert r.reaction("A")[1] == pytest.approx(ref["R_A"], rel=REL)
    assert r.reaction("B")[1] == pytest.approx(ref["R_B"], rel=REL)
    assert ex["M"]["max"] == pytest.approx(ref["M_max"], rel=REL)
    assert ex["M"]["x_max"] == pytest.approx(ref["x_Mmax"], rel=1e-9)
    assert -r.elements["V"].v(ref["x_delta"]) == pytest.approx(ref["delta_max"], rel=REL)
    assert -ex["v"]["min"] == pytest.approx(ref["delta_max"], rel=1e-5)  # amostragem


def test_carga_triangular_biengastada():
    w, L = 30.0, 5.0
    m = viga(L, {"A": "fixed", "B": "fixed"})
    m.load_element("V", qy=0.0, qy2=-w)
    r = solve(m)
    assert_all(r)
    ref = an.fixed_fixed_triangular(w, L)
    er = r.elements["V"]
    assert er.M(0) == pytest.approx(-ref["M_A"], rel=REL)
    assert er.M(L) == pytest.approx(-ref["M_B"], rel=REL)


def test_carga_parcial_equivale_a_nos_intermediarios():
    """Carga uniforme parcial numa barra = mesma carga em barra subdividida."""
    w, L, a, b = 12.0, 8.0, 2.0, 5.5
    m1 = viga(L, {"A": "fixed", "B": "roller"})
    m1.load_element("V", qy=-w, a=a, b=b)
    r1 = solve(m1)
    assert_all(r1)
    m2 = Model("subdividida")
    for nid, x in (("A", 0), ("C", a), ("D", b), ("B", L)):
        m2.node(nid, x, 0)
    for eid, ni, nj in (("1", "A", "C"), ("2", "C", "D"), ("3", "D", "B")):
        m2.element(eid, ni, nj, CONC, SEC)
    m2.fixed("A"); m2.roller("B")
    m2.load_element("2", qy=-w)
    r2 = solve(m2)
    assert r1.reaction("B")[1] == pytest.approx(r2.reaction("B")[1], rel=REL)
    assert r1.elements["V"].v(4.0) == pytest.approx(r2.elements["2"].v(2.0), rel=1e-9)
    assert r1.elements["V"].M(3.0) == pytest.approx(r2.elements["2"].M(1.0), rel=REL)


def test_momento_aplicado_no_vao():
    M0, L, a = 30.0, 6.0, 2.0
    m = viga(L, {"A": "pinned", "B": "roller"})
    m.load_point("V", a, Mz=M0)
    r = solve(m)
    assert_all(r)
    er = r.elements["V"]
    assert r.reaction("A")[1] == pytest.approx(M0 / L, rel=REL)      # binário de reações
    assert er.M(a - 1e-9) - er.M(a + 1e-9) == pytest.approx(M0, rel=1e-6)


def test_carga_global_em_ponto_de_barra_inclinada():
    P, L, ang = 20.0, 5.0, 40.0
    c = math.cos(math.radians(ang))
    m = Model("inclinada")
    m.node("A", 0, 0); m.node("B", L * c, L * math.sin(math.radians(ang)))
    m.element("E", "A", "B", CONC, SEC)
    m.pinned("A"); m.pinned("B")
    m.load_point("E", L / 2, Py=-P, system="global")
    r = solve(m)
    assert_all(r)
    assert r.elements["E"].M(L / 2) == pytest.approx(P * c * L / 4, rel=REL)


# ------------------------------------------------------------------ rótulas
@pytest.mark.parametrize("onde", ["fim_da_barra_esquerda", "inicio_da_barra_direita"])
def test_viga_gerber(onde):
    w = 10.0
    m = Model("Gerber")
    for nid, x in (("A", 0), ("B", 6), ("H", 8), ("C", 14)):
        m.node(nid, x, 0)
    m.element("1", "A", "B", CONC, SEC)
    m.element("2", "B", "H", CONC, SEC, release_j=(onde == "fim_da_barra_esquerda"))
    m.element("3", "H", "C", CONC, SEC, release_i=(onde == "inicio_da_barra_direita"))
    m.pinned("A"); m.roller("B"); m.roller("C")
    for e in "123":
        m.load_element(e, qy=-w)
    r = solve(m)
    assert_all(r)
    assert r.reaction("C")[1] == pytest.approx(3 * w, rel=REL)
    assert r.reaction("B")[1] == pytest.approx(56 * w / 6, rel=REL)
    assert r.reaction("A")[1] == pytest.approx(11 * w - 56 * w / 6, rel=REL)
    assert abs(r.elements["2"].M(2.0)) < 1e-9 and abs(r.elements["3"].M(0.0)) < 1e-9


def test_portico_tri_articulado():
    H, h, L = 20.0, 4.0, 10.0
    m = Model("tri-articulado")
    for nid, x, y in (("A", 0, 0), ("B", 0, h), ("E", L / 2, h), ("C", L, h), ("D", L, 0)):
        m.node(nid, x, y)
    s = Section.rectangle(0.3, 0.6)
    m.element("P1", "A", "B", CONC, s)
    m.element("V1", "B", "E", CONC, s, release_j=True)
    m.element("V2", "E", "C", CONC, s)
    m.element("P2", "D", "C", CONC, s)
    m.pinned("A"); m.pinned("D")
    m.load_node("B", Fx=H)
    r = solve(m)
    assert_all(r)
    assert r.reaction("D")[1] == pytest.approx(H * h / L, rel=REL)
    assert r.reaction("A")[0] == pytest.approx(-H / 2, rel=REL)
    assert r.reaction("D")[0] == pytest.approx(-H / 2, rel=REL)


def test_barra_biarticulada_em_portico_equivale_a_trelica():
    m = Model("tirante")
    m.node("A", 0, 0); m.node("B", 4, 3); m.node("C", 8, 0)
    s = Section.rectangle(0.2, 0.4)
    m.element("1", "A", "B", CONC, s, release_i=True, release_j=True)
    m.element("2", "B", "C", CONC, s, release_i=True, release_j=True)
    m.pinned("A"); m.pinned("C")
    m.load_node("B", Fy=-50)
    r = solve(m)
    assert_all(r)
    ref = an.apex_truss(50, 4, 3, E, s.A)
    assert r.elements["1"].N(1.0) == pytest.approx(ref["N_barra"], rel=REL)
    assert any("rotação restringida" in n for n in r.notes)


def test_momento_em_no_sem_rigidez_rotacional_e_erro():
    m = Model("erro")
    m.node("A", 0, 0); m.node("B", 4, 0)
    m.element("1", "A", "B", CONC, SEC, release_j=True)
    m.fixed("A")
    m.load_node("B", Mz=10)
    with pytest.raises(Exception):
        solve(m)


# ------------------------------------------------------------------ temperatura
def test_temperatura_uniforme_biengastada():
    dT, L = 25.0, 6.0
    m = viga(L, {"A": "fixed", "B": "fixed"})
    m.load_temperature("V", dT=dT)
    r = solve(m)
    assert_all(r)
    assert r.elements["V"].N(L / 2) == pytest.approx(-E * A * CONC.alpha * dT, rel=REL)
    assert abs(r.elements["V"].M(L / 2)) < 1e-6


def test_temperatura_uniforme_biapoiada_livre():
    dT, L = 25.0, 6.0
    m = viga(L, {"A": "pinned", "B": "roller"})
    m.load_temperature("V", dT=dT)
    r = solve(m)
    assert_all(r)
    assert abs(r.elements["V"].N(1.0)) < 1e-6
    assert r.displacement("B")[0] == pytest.approx(CONC.alpha * dT * L, rel=REL)


def test_gradiente_termico():
    dTg, L = 15.0, 6.0          # face superior 15 °C mais quente
    mf = viga(L, {"A": "fixed", "B": "fixed"})
    mf.load_temperature("V", dTg=dTg)
    rf = solve(mf)
    assert_all(rf)
    assert rf.elements["V"].M(2.0) == pytest.approx(E * I * CONC.alpha * dTg / h, rel=REL)
    ms = viga(L, {"A": "pinned", "B": "roller"})
    ms.load_temperature("V", dTg=dTg)
    rs = solve(ms)
    assert_all(rs)
    assert rs.elements["V"].v(L / 2) == pytest.approx(CONC.alpha * dTg * L**2 / (8 * h), rel=REL)
    assert abs(rs.elements["V"].M(L / 2)) < 1e-6


def test_combinacao_com_cargas_novas():
    L = 6.0
    m = viga(L, {"A": "fixed", "B": "roller"})
    m.load_point("V", 2.0, Py=-10, case="G")
    m.load_element("V", qy=-5, qy2=-15, case="Q")
    m.load_temperature("V", dT=10, dTg=5, case="T")
    casos = solve_cases(m)
    c = combine(casos, {"G": 1.4, "Q": 1.4, "T": 0.6 * 1.2})
    d = solve(m, factors={"G": 1.4, "Q": 1.4, "T": 0.6 * 1.2})
    assert_all(c)
    for x in (0.0, 1.9, 2.1, 4.0, L):
        assert c.elements["V"].M(x) == pytest.approx(d.elements["V"].M(x), rel=1e-9, abs=1e-9)
        assert c.elements["V"].v(x) == pytest.approx(d.elements["V"].v(x), rel=1e-9, abs=1e-15)


def test_portico_com_rotula_e_cargas_variadas_vs_pynite():
    """Validação independente (PyNite): rótula, carga concentrada, trapezoidal parcial e momento no vão."""
    pytest.importorskip("Pynite")
    from Pynite import FEModel3D

    h, L = 4.0, 8.0
    sc, sb = Section.rectangle(0.25, 0.45), Section.rectangle(0.20, 0.60)
    m = Model("pórtico misto 2b")
    for nid, x, y in (("A", 0, 0), ("B", 0, h), ("C", L, h), ("D", L, 0)):
        m.node(nid, x, y)
    m.element("P1", "A", "B", CONC, sc)
    m.element("V1", "B", "C", CONC, sb, release_j=True)
    m.element("P2", "D", "C", CONC, sc)
    m.fixed("A"); m.fixed("D")
    m.load_point("V1", 3.0, Py=-40.0, system="global")
    m.load_element("V1", qy=-5.0, qy2=-20.0, a=1.0, b=6.5, system="global")
    m.load_point("P1", 1.5, Px=12.0, system="global")
    m.load_point("V1", 5.0, Mz=15.0)
    r = solve(m)
    assert_all(r)

    f = FEModel3D()
    for nid, x, y in (("A", 0, 0), ("B", 0, h), ("C", L, h), ("D", L, 0)):
        f.add_node(nid, x, y, 0)
    f.add_material("C", CONC.E, CONC.G, 0.2, 25.0)
    f.add_section("sc", sc.A, sc.I, sc.I, 2 * sc.I)
    f.add_section("sb", sb.A, sb.I, sb.I, 2 * sb.I)
    f.add_member("P1", "A", "B", "C", "sc")
    f.add_member("V1", "B", "C", "C", "sb")
    f.add_member("P2", "D", "C", "C", "sc")
    f.def_releases("V1", Rzj=True)
    f.def_support("A", True, True, True, True, True, True)
    f.def_support("D", True, True, True, True, True, True)
    for n in ("B", "C"):
        f.def_support(n, False, False, True, True, True, False)
    f.add_member_pt_load("V1", "FY", -40.0, 3.0)
    f.add_member_dist_load("V1", "FY", -5.0, -20.0, 1.0, 6.5)
    f.add_member_pt_load("P1", "FX", 12.0, 1.5)
    f.add_member_pt_load("V1", "MZ", 15.0, 5.0)
    f.analyze_linear(check_statics=False, log=False)
    for n in ("A", "D"):
        rn = f.nodes[n]
        assert r.reaction(n)[0] == pytest.approx(rn.RxnFX["Combo 1"], rel=1e-6, abs=1e-6)
        assert r.reaction(n)[1] == pytest.approx(rn.RxnFY["Combo 1"], rel=1e-6, abs=1e-6)
        assert r.reaction(n)[2] == pytest.approx(rn.RxnMZ["Combo 1"], rel=1e-6, abs=1e-6)
    assert r.displacement("B")[0] == pytest.approx(f.nodes["B"].DX["Combo 1"], rel=1e-6)
