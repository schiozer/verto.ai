"""Consolo, dente Gerber e viga-parede: bielas e tirantes conferidos com treliça e chapa (MEF) do motor."""
import math

import pytest

from verto_struct import Material, Model, Section, assert_all, solve
from verto_struct.design.materials import Concrete, Steel
from verto_struct.design.special import consolo, dente_gerber, limites_bielas, viga_parede

C30, CA50 = Concrete(30), Steel()


def test_limites_22_3():
    L = limites_bielas(C30)
    av2 = 1 - 30 / 250
    assert L["fcd1"] == pytest.approx(0.85 * av2 * C30.fcd)
    assert L["fcd3"] / L["fcd2"] == pytest.approx(0.72 / 0.60)


def test_consolo_equilibrio_e_trelica():
    Fd, a, b, h, d = 500.0, 0.30, 0.40, 0.60, 0.55
    r = consolo(Fd, a, b, h, d, C30, CA50, Hd=0.0)
    assert r["tipo"] == "curto"
    z = r["z"]
    L = limites_bielas(C30)
    y = 2 * (d - z)
    assert r["T"] * 1e0 == pytest.approx(b * y * L["fcd1"], rel=1e-6)        # banzo comprimido equilibra T
    m = Model("consolo")
    m.node("A", a, z); m.node("D", 0.0, z); m.node("B", 0.0, 0.0)
    mat, sec = Material("C", 3e7), Section("barra", 0.1, 0.0)
    m.element("tir", "A", "D", mat, sec, kind="truss"); m.element("bie", "A", "B", mat, sec, kind="truss")
    m.pinned("D"); m.pinned("B")
    m.load_node("A", Fy=-Fd)
    res = solve(m)
    assert_all(res)
    assert res.elements["tir"].N(0.0) == pytest.approx(r["T"], rel=1e-9)
    assert r["As"] == pytest.approx(r["T"] / CA50.fyd * 1e4)
    assert r["As_cost"] == pytest.approx(0.4 * r["As"])


def test_consolo_hd_aumenta_tirante():
    a = consolo(400.0, 0.25, 0.40, 0.55, 0.50, C30, CA50, Hd=0.0)
    b = consolo(400.0, 0.25, 0.40, 0.55, 0.50, C30, CA50, Hd=80.0)
    assert b["T"] > a["T"] + 80.0 * 0.99


def test_dente_suspensao():
    r = dente_gerber(250.0, 0.15, 0.30, 0.35, 0.30, C30, CA50)
    assert r["As_susp"] == pytest.approx(250.0 / CA50.fyd * 1e4)


@pytest.mark.parametrize("l,h", [(6.0, 4.0), (4.0, 4.0), (3.0, 4.0)])
def test_viga_parede_z_leonhardt_vs_mef(l, h):
    r = viga_parede(200.0, l, h, 0.20, C30, CA50, mef=True)
    assert r["z_mef"] == pytest.approx(r["z"], rel=0.08)
    assert r["T"] == pytest.approx(200.0 * l**2 / 8 / r["z"])
