"""Pórtico/treliça espacial: soluções fechadas, consistência 2D×3D e validação cruzada com PyNite."""
import math

import numpy as np
import pytest

from verto_struct import Model, Material, Section, solve
from verto_struct.frame3d import Model3D, Section3D, solve3d, assert_all3d

CONC = Material("C30", 27e6, 0.2)
SEC = Section3D.rectangle(0.20, 0.50)      # b=0,20 (z local) · h=0,50 (y local)
E, G = CONC.E, CONC.G
REL = 1e-9


def balanco(direcao, L=3.0):
    m = Model3D("balanço")
    m.node("A", 0, 0, 0)
    m.node("B", *(L * np.array(direcao)))
    m.element("E", "A", "B", CONC, SEC)
    m.fixed("A")
    return m


def test_balanco_horizontal_duas_flexoes_e_torcao():
    P, T, L = 10.0, 4.0, 3.0
    m = balanco((1, 0, 0), L)
    m.load_node("B", Fz=-P, Fy=P, Mx=T)
    r = solve3d(m)
    assert_all3d(r)
    ux, uy, uz, rx, ry, rz = r.displacement("B")
    assert -uz == pytest.approx(P * L**3 / (3 * E * SEC.Iz), rel=REL)   # vertical: eixo forte
    assert uy == pytest.approx(P * L**3 / (3 * E * SEC.Iy), rel=REL)    # horizontal: eixo fraco
    assert rx == pytest.approx(T * L / (G * SEC.J), rel=REL)
    er = r.elements["E"]
    assert er.Mz(0) == pytest.approx(-P * L, rel=REL)                    # tração em cima no engaste
    assert abs(er.T(1.0)) == pytest.approx(T, rel=REL)


def test_pilar_vertical_eixos_locais():
    P, L = 10.0, 3.0
    m = balanco((0, 0, 1), L)
    m.load_node("B", Fx=P, Fy=P)
    r = solve3d(m)
    assert_all3d(r)
    ux, uy = r.displacement("B")[:2]
    assert ux == pytest.approx(P * L**3 / (3 * E * SEC.Iz), rel=REL)   # y local = X global
    assert uy == pytest.approx(P * L**3 / (3 * E * SEC.Iy), rel=REL)


def test_roll_90_troca_eixos():
    P, L = 10.0, 3.0
    m = Model3D("roll")
    m.node("A", 0, 0, 0); m.node("B", L, 0, 0)
    m.element("E", "A", "B", CONC, SEC, roll=90)
    m.fixed("A")
    m.load_node("B", Fz=-P)
    r = solve3d(m)
    assert_all3d(r)
    assert -r.displacement("B")[2] == pytest.approx(P * L**3 / (3 * E * SEC.Iy), rel=REL)


def test_carga_distribuida_global():
    w, L = 12.0, 5.0
    m = Model3D("biengastada")
    m.node("A", 0, 0, 0); m.node("B", 0, L, 0)
    m.element("E", "A", "B", CONC, SEC)
    m.fixed("A"); m.fixed("B")
    m.load_element("E", qz=-w, system="global")
    r = solve3d(m)
    assert_all3d(r)
    er = r.elements["E"]
    assert er.Mz(0) == pytest.approx(-w * L**2 / 12, rel=REL)
    assert er.Mz(L / 2) == pytest.approx(w * L**2 / 24, rel=REL)
    assert -er.v(L / 2) == pytest.approx(w * L**4 / (384 * E * SEC.Iz), rel=REL)


def test_grelha_em_L():
    """Grelha em L engastada: δ = Pb³/3EI + Pa³/3EI + Pb²a/GJ (torção do primeiro trecho)."""
    P, a, b = 15.0, 3.0, 2.0
    s = Section3D.circle(0.30)
    m = Model3D("grelha L")
    m.node("A", 0, 0, 0); m.node("B", a, 0, 0); m.node("C", a, b, 0)
    m.element("1", "A", "B", CONC, s)
    m.element("2", "B", "C", CONC, s)
    m.fixed("A")
    m.load_node("C", Fz=-P)
    r = solve3d(m)
    assert_all3d(r)
    EI, GJ = E * s.Iz, G * s.J
    ref = P * b**3 / (3 * EI) + P * a**3 / (3 * EI) + P * b**2 * a / GJ
    assert -r.displacement("C")[2] == pytest.approx(ref, rel=REL)
    assert abs(r.reaction("A")[3]) == pytest.approx(P * b, rel=REL)     # torção no engaste


def test_trelica_espacial_tripe():
    P, R, h = 90.0, 2.0, 3.0
    s = Section3D("barra", 10e-4, 1e-8, 1e-8, 2e-8)
    m = Model3D("tripé")
    m.node("T", 0, 0, h)
    for i in range(3):
        t = 2 * math.pi * i / 3
        m.node(f"B{i}", R * math.cos(t), R * math.sin(t), 0)
        m.element(f"E{i}", f"B{i}", "T", CONC, s, kind="truss")
        m.pinned(f"B{i}")
    m.load_node("T", Fz=-P)
    r = solve3d(m)
    assert_all3d(r)
    sin = h / math.hypot(R, h)
    for i in range(3):
        assert r.elements[f"E{i}"].N(0) == pytest.approx(-P / (3 * sin), rel=REL)


def test_portico_plano_igual_2d():
    """Pórtico no plano X-Z resolvido em 3D = mesmo pórtico no motor 2D."""
    h, L, H, q = 3.5, 7.0, 25.0, 18.0
    b, hh = 0.25, 0.50
    m2 = Model("2D")
    m2.node("A", 0, 0); m2.node("B", 0, h); m2.node("C", L, h); m2.node("D", L, 0)
    s2 = Section.rectangle(b, hh)
    for eid, ni, nj in (("P1", "A", "B"), ("V1", "B", "C"), ("P2", "D", "C")):
        m2.element(eid, ni, nj, CONC, s2)
    m2.fixed("A"); m2.pinned("D")
    m2.load_node("B", Fx=H)
    m2.load_element("V1", qy=-q, system="global")
    r2 = solve(m2)

    m3 = Model3D("3D")
    for nid, x, z in (("A", 0, 0), ("B", 0, h), ("C", L, h), ("D", L, 0)):
        m3.node(nid, x, 0, z)
    # pilares: y local = X -> flexão no plano X-Z usa Iz (h em y). Viga: y local = Z -> idem.
    s3 = Section3D.rectangle(b, hh)
    for eid, ni, nj in (("P1", "A", "B"), ("V1", "B", "C"), ("P2", "D", "C")):
        m3.element(eid, ni, nj, CONC, s3)
    m3.fixed("A")
    m3.support("D", True, True, True, True, False, True)
    for nid in ("B", "C"):
        m3.support(nid, uy=True, rx=True, rz=True)
    m3.load_node("B", Fx=H)
    m3.load_element("V1", qz=-q, system="global")
    r3 = solve3d(m3)
    assert_all3d(r3)
    for nid in ("A", "D"):
        R2, R3 = r2.reaction(nid), r3.reaction(nid)
        assert R3[0] == pytest.approx(R2[0], rel=1e-9, abs=1e-9)
        assert R3[2] == pytest.approx(R2[1], rel=1e-9, abs=1e-9)
        assert R3[4] == pytest.approx(-R2[2], rel=1e-9, abs=1e-9)   # Mz(2D, X-Y) = −My(3D, X-Z)
    assert r3.displacement("B")[0] == pytest.approx(r2.displacement("B")[0], rel=1e-9)


def test_portico_espacial_vs_pynite():
    pytest.importorskip("Pynite")
    from Pynite import FEModel3D

    s = Section3D.rectangle(0.30, 0.30)       # seção quadrada: resultado independe da orientação local
    pts = {"A": (0, 0, 0), "B": (6, 0, 0), "C": (6, 5, 0), "D": (0, 5, 0)}
    m = Model3D("pórtico espacial")
    for n, (x, y, _) in pts.items():
        m.node(n, x, y, 0)
        m.node(n + "t", x, y, 3.2)
        m.element("P" + n, n, n + "t", CONC, s)
        m.fixed(n)
    vigas = (("AtBt", "At", "Bt"), ("BtCt", "Bt", "Ct"), ("CtDt", "Ct", "Dt"), ("DtAt", "Dt", "At"),
             ("AtCt", "At", "Ct"))
    for eid, ni, nj in vigas:
        m.element(eid, ni, nj, CONC, s)
        m.load_element(eid, qz=-15.0, system="global")
    m.load_node("Bt", Fx=20.0, Fy=-8.0)
    m.load_node("Dt", Fy=12.0, Mz=5.0)
    r = solve3d(m)
    assert_all3d(r)

    f = FEModel3D()
    for n, (x, y, _) in pts.items():
        f.add_node(n, x, y, 0)
        f.add_node(n + "t", x, y, 3.2)
    f.add_material("C", CONC.E, CONC.G, 0.2, 25.0)
    f.add_section("s", s.A, s.Iy, s.Iz, s.J)
    for n in pts:
        f.add_member("P" + n, n, n + "t", "C", "s")
        f.def_support(n, True, True, True, True, True, True)
    for eid, ni, nj in vigas:
        f.add_member(eid, ni, nj, "C", "s")
        f.add_member_dist_load(eid, "FZ", -15.0, -15.0)
    f.add_node_load("Bt", "FX", 20.0); f.add_node_load("Bt", "FY", -8.0)
    f.add_node_load("Dt", "FY", 12.0); f.add_node_load("Dt", "MZ", 5.0)
    f.analyze_linear(check_statics=False, log=False)
    comp = (("RxnFX", 0), ("RxnFY", 1), ("RxnFZ", 2), ("RxnMX", 3), ("RxnMY", 4), ("RxnMZ", 5))
    for n in pts:
        for attr, i in comp:
            assert r.reaction(n)[i] == pytest.approx(getattr(f.nodes[n], attr)["Combo 1"], rel=1e-6, abs=1e-6)
    for n in ("At", "Ct"):
        for attr, i in (("DX", 0), ("DY", 1), ("DZ", 2), ("RX", 3), ("RY", 4), ("RZ", 5)):
            assert r.displacement(n)[i] == pytest.approx(getattr(f.nodes[n], attr)["Combo 1"], rel=1e-6, abs=1e-12)
