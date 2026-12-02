import math

import numpy as np
import pytest

from verto_struct import Model, Material, Section, solve, assert_all, MechanismError
from verto_struct import analytical as an

STEEL = Material("ASTM A36", 200e6, 0.3)
CONC = Material("C30", 27e6)


# ------------------------------------------------------------------ treliças
def test_trelica_dois_banzos():
    P, a, h, A = 50.0, 3.0, 2.0, 12e-4
    m = Model("treliça 2 barras")
    m.node("A", 0, 0)
    m.node("B", a, h)
    m.node("C", 2 * a, 0)
    sec = Section("barra", A, 0.0)
    m.element("AB", "A", "B", STEEL, sec, kind="truss")
    m.element("BC", "B", "C", STEEL, sec, kind="truss")
    m.pinned("A")
    m.pinned("C")
    m.load_node("B", Fy=-P)
    r = solve(m)
    assert_all(r)
    ref = an.apex_truss(P, a, h, STEEL.E, A)
    for e in ("AB", "BC"):
        assert r.elements[e].N(0) == pytest.approx(ref["N_barra"], rel=1e-10)
    assert -r.displacement("B")[1] == pytest.approx(ref["delta_topo"], rel=1e-10)
    assert any("rotação restringida" in n for n in r.notes)


def test_trelica_pratt_metodo_dos_nos():
    """Treliça Pratt 4 painéis (vão 4p, altura h), cargas P nos nós inferiores internos.

    Referência (método das seções): banzo inferior central N = 2Pp/h... calculado abaixo.
    """
    p, h, P, A = 3.0, 3.0, 10.0, 20e-4
    sec = Section("barra", A, 0.0)
    m = Model("Pratt")
    for i in range(5):
        m.node(f"L{i}", i * p, 0)
    for i in range(1, 4):
        m.node(f"U{i}", i * p, h)
    bars = [(f"L{i}", f"L{i+1}") for i in range(4)] + [("U1", "U2"), ("U2", "U3")]
    bars += [("L0", "U1"), ("U3", "L4")] + [(f"L{i}", f"U{i}") for i in range(1, 4)]
    bars += [("U1", "L2"), ("U3", "L2")]
    for ni, nj in bars:
        m.element(f"{ni}-{nj}", ni, nj, STEEL, sec, kind="truss")
    m.pinned("L0")
    m.roller("L4")
    for i in (1, 2, 3):
        m.load_node(f"L{i}", Fy=-P)
    r = solve(m)
    assert_all(r)
    Rv = 1.5 * P
    # seção cortando no painel 2 (entre x=p e 2p), momento em U1? -> banzo inferior L1-L2: M em U1 = Rv*p
    assert r.elements["L1-L2"].N(0) == pytest.approx(Rv * p / h, rel=1e-9)
    # banzo superior U1-U2: momento em L2 = Rv*2p - P*p
    assert r.elements["U1-U2"].N(0) == pytest.approx(-(Rv * 2 * p - P * p) / h, rel=1e-9)
    # montante central L2-U2: nó U2 sem carga e banzos colineares -> barra nula
    assert abs(r.elements["L2-U2"].N(0)) < 1e-9
    assert r.reaction("L0")[1] == pytest.approx(Rv, rel=1e-12)


def test_mecanismo_detectado():
    m = Model("mecanismo")
    m.node("A", 0, 0)
    m.node("B", 4, 0)
    m.element("E", "A", "B", CONC, Section.rectangle(0.2, 0.4))
    m.roller("A")
    m.roller("B")  # sem restrição horizontal
    m.load_node("B", Fy=-1)
    with pytest.raises(MechanismError):
        solve(m)


# ------------------------------------------------------------------ pórticos
@pytest.mark.parametrize("Ib_over_Ic", [0.5, 1.0, 3.0])
def test_portico_biengastado_horizontal(Ib_over_Ic):
    H, h, L = 30.0, 3.0, 6.0
    Ic = 0.20 * 0.40**3 / 12
    Ib = Ic * Ib_over_Ic
    big_A = 1e3  # deformação axial desprezível (hipótese de Kleinlogel)
    m = Model("pórtico")
    m.node("A", 0, 0); m.node("B", 0, h); m.node("C", L, h); m.node("D", L, 0)
    m.element("P1", "A", "B", CONC, Section("pilar", big_A, Ic))
    m.element("V1", "B", "C", CONC, Section("viga", big_A, Ib))
    m.element("P2", "D", "C", CONC, Section("pilar", big_A, Ic))
    m.fixed("A"); m.fixed("D")
    m.load_node("B", Fx=H)
    r = solve(m)
    assert_all(r)
    ref = an.portal_fixed_lateral(H, h, L, Ic, Ib)
    for col in ("P1", "P2"):
        er = r.elements[col]
        assert abs(er.M(0)) == pytest.approx(ref["M_base"], rel=1e-5)
        assert abs(er.M(h)) == pytest.approx(ref["M_topo"], rel=1e-5)
        assert abs(er.V(0)) == pytest.approx(ref["V_pilar"], rel=1e-6)


def test_portico_cruzado_com_pynite():
    """Validação independente: mesmo pórtico (cargas vertical + horizontal) no PyNite."""
    pynite = pytest.importorskip("Pynite")
    from Pynite import FEModel3D

    h, L, H, q = 3.5, 7.0, 25.0, 18.0
    sc, sb = Section.rectangle(0.25, 0.50), Section.rectangle(0.20, 0.60)
    m = Model("pórtico misto")
    m.node("A", 0, 0); m.node("B", 0, h); m.node("C", L, h); m.node("D", L, 0)
    m.element("P1", "A", "B", CONC, sc)
    m.element("V1", "B", "C", CONC, sb)
    m.element("P2", "D", "C", CONC, sc)
    m.fixed("A"); m.pinned("D")
    m.load_node("B", Fx=H)
    m.load_element("V1", qy=-q, system="global")
    r = solve(m)
    assert_all(r)

    f = FEModel3D()
    for n, (x, y) in {"A": (0, 0), "B": (0, h), "C": (L, h), "D": (L, 0)}.items():
        f.add_node(n, x, y, 0)
    f.add_material("C", CONC.E, CONC.G, 0.2, 25.0)
    for name, sec in (("sc", sc), ("sb", sb)):
        f.add_section(name, sec.A, sec.I, sec.I, 2 * sec.I)
    f.add_member("P1", "A", "B", "C", "sc")
    f.add_member("V1", "B", "C", "C", "sb")
    f.add_member("P2", "D", "C", "C", "sc")
    f.def_support("A", True, True, True, True, True, True)
    f.def_support("D", True, True, True, True, True, False)
    for n in ("B", "C"):
        f.def_support(n, False, False, True, True, True, False)
    f.add_node_load("B", "FX", H)
    f.add_member_dist_load("V1", "FY", -q, -q)
    f.analyze_linear(check_statics=False, log=False)
    for n in ("A", "D"):
        rn = f.nodes[n]
        assert r.reaction(n)[0] == pytest.approx(rn.RxnFX["Combo 1"], rel=1e-6, abs=1e-6)
        assert r.reaction(n)[1] == pytest.approx(rn.RxnFY["Combo 1"], rel=1e-6, abs=1e-6)
        assert r.reaction(n)[2] == pytest.approx(rn.RxnMZ["Combo 1"], rel=1e-6, abs=1e-6)
    assert r.displacement("B")[0] == pytest.approx(f.nodes["B"].DX["Combo 1"], rel=1e-6)
