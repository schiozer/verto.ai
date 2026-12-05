"""Galpão em aço: equilíbrio do pórtico (gravidade, vento, nocionais), sinais do vento e área efetiva."""
import math

import pytest

from verto_struct import solve
from verto_struct.design import steel as st
from verto_struct.design.shed import galpao

COL = st.ISection(500, 200, 12.5, 6.3, "soldado")
VIG = st.ISection(450, 200, 9.5, 6.3, "soldado")
A572 = st.SteelGrade()


@pytest.fixture(scope="module")
def r():
    return galpao(20, 6, 10, 6, COL, VIG)


def test_equilibrio_gravidade_e_nocionais(r):
    res = r["res"]["1,25G + 1,5Q"]
    V = sum(res.reaction(n)[1] for n in ("A", "E"))
    H = sum(res.reaction(n)[0] for n in ("A", "E"))
    grav = 1.25 * r["G_tot"] + 1.5 * r["Q_tot"]
    assert V == pytest.approx(grav, rel=1e-9)
    assert H == pytest.approx(-0.003 * grav, rel=1e-6)


def test_vento_resultante_horizontal(r):
    """Vento 90° com cpi = +0,2: ΣRx = −[(cpe1 − cpi) − (cpe2 − cpi)]·q·s·H − componentes horizontais das águas."""
    m = r["modelo"]
    res = solve(m, case="W90_0")
    q, s, H, th = r["qw"], 6.0, 6.0, math.radians(r["theta"])
    Lr = 10.0 / math.cos(th)
    c = [0.7 - 0.2, -0.5 - 0.2, -0.9 - 0.2, -0.5 - 0.2]
    Fx = (c[0] - c[1]) * q * s * H + (c[2] - c[3]) * q * s * Lr * math.sin(th)
    Fy = -(c[2] + c[3]) * q * s * Lr * math.cos(th)                  # sucção nas águas → força para cima
    assert sum(res.reaction(n)[0] for n in ("A", "E")) == pytest.approx(-Fx, rel=1e-9)
    assert sum(res.reaction(n)[1] for n in ("A", "E")) == pytest.approx(-Fy, rel=1e-9)
    assert Fy > 0                                                    # arrancamento


def test_utilizacao_e_limites(r):
    assert 0 < r["ver"]["coluna"]["util"] < 1 and 0 < r["ver"]["viga"]["util"] < 1
    assert r["reac"]["V_min"] < 0                                    # sucção governa arrancamento


def test_area_efetiva():
    compacta = st.ISection(250, 250, 14, 9)
    a = st.compressao(compacta, A572, 3, 3)
    b = st.compressao(compacta, A572, 3, 3, area_efetiva=True)
    assert a["Nc_Rd"] == pytest.approx(b["Nc_Rd"])
    esb = st.ISection(400, 180, 9.5, 6.3, "soldado")
    c = st.compressao(esb, A572, 6, 3, area_efetiva=True)
    assert c["esbelta"] and 0.5 < c["Aef"] / esb.A < 1.0
    with pytest.raises(st.SlenderSectionError):
        st.compressao(esb, A572, 6, 3)
