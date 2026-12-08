"""Detalhamento de vigas: valores de tabela de ancoragem e cobertura do diagrama decalado."""
import itertools

import numpy as np
import pytest

from verto_struct.design.detailing import (ancoragem, decalagem, detalhar_viga, momento_resistente, traspasse)
from verto_struct.design.materials import Concrete, Steel, bar_area

c25, s = Concrete(25), Steel()


def test_lb_c25_valores_classicos():
    # CA-50, C25: lb ≈ 38φ em boa aderência e ≈ 54φ em má aderência (tabelas usuais)
    assert ancoragem(16, c25, s, True)["lb"] / 0.016 == pytest.approx(37.7, abs=0.2)
    assert ancoragem(16, c25, s, False)["lb"] / 0.016 == pytest.approx(53.8, abs=0.3)
    assert ancoragem(16, Concrete(90), s)["lb"] >= 25 * 0.016
    assert traspasse(16, c25, s, True, 1, 1) == pytest.approx(2 * ancoragem(16, c25, s)["lb"])


def test_decalagem_limites():
    assert decalagem(50, 60, 0.45) == 0.45
    assert decalagem(1000, 60, 0.45) == pytest.approx(0.5 * 1000 / 940 * 0.45)
    assert decalagem(80, 60, 0.45) == 0.45


def _viga_uniforme(vaos, p):
    """Envoltória exata de viga biapoiada isolada (1 vão) ou de 2 vãos iguais (equação dos três momentos)."""
    L = vaos[0]
    if len(vaos) == 1:
        x = np.linspace(0, L, 201)
        M = p * x * (L - x) / 2
        return x, M, M, [(p * L / 2, p * L / 2)]
    x = np.linspace(0, L, 201)
    Mb = -p * L**2 / 8
    M1 = 3 * p * L / 8 * x - p * x**2 / 2
    M = np.concatenate([M1, M1[::-1]])
    X = np.concatenate([x, 2 * L - x[::-1]])
    assert M1[-1] == pytest.approx(Mb)
    return X, M, M, [(3 * p * L / 8, 5 * p * L / 8), (5 * p * L / 8, 3 * p * L / 8)]


def _cobertura(r, bw, c):
    """Em toda seção, as barras que passam por ela (com folga de 10φ) resistem ao momento decalado."""
    ap = np.concatenate([[0], np.cumsum(r["geometria"]["vaos"])])
    D = r["diagrama"]
    for face, M, itens, nome in (("inf", D["Mp"], r["vaos"], "V"), ("sup", D["Mn"], r["apoios"], "A")):
        for it in itens:
            k = int(it[{"V": "vao", "A": "apoio"}[nome]][1:])
            ini, fim = (ap[k - 1], ap[k]) if nome == "V" else (ap[max(k - 1, 0)], ap[min(k + 1, len(ap) - 1)])
            m = (D["x"] >= ini) & (D["x"] <= fim)
            x, Mt = D["x"][m], M[m]
            for xi in x[::5]:
                dem = Mt[(x >= xi - r["al"]) & (x <= xi + r["al"])].max()
                if dem < 1:
                    continue
                As = sum(p["n"] * bar_area(p["phi"]) for p in r["posicoes"]
                         if p["face"] == face and p["tipo"] in ("positiva", "negativa")
                         and p["local"] == f"{nome}{k}" and p["x0"] - 1e-6 <= xi <= p["x1"] + 1e-6)
                assert momento_resistente(As, bw, it["d"], c, s) >= dem * 0.995, (it, xi, dem)


@pytest.mark.parametrize("L,p,n", list(itertools.product([3.0, 5.0, 7.0], [20.0, 45.0], [1, 2])))
def test_diagrama_coberto(L, p, n):
    x, Mx, Mn, V = _viga_uniforme([L] * n, p)
    c = Concrete(30)
    r = detalhar_viga(x, Mx, Mn, [L] * n, V, 0.20, 0.60, 0.03, c, s, apoios_larg=[0.30] * (n + 1))
    assert r["ok"]
    _cobertura(r, 0.20, c)
    assert r["peso_total"] == pytest.approx(sum(q["quant"] * q["comp"] * bar_area(q["phi"]) * 7850 for q in r["quadro"]))


def test_apoio_estreito_reprova():
    x, Mx, Mn, V = _viga_uniforme([6.0], 40.0)
    r = detalhar_viga(x, Mx, Mn, [6.0], V, 0.20, 0.50, 0.03, c25, s, apoios_larg=[0.08, 0.08])
    assert not r["ok"] and any("insuficiente" in a for a in r["avisos"])


def test_barra_longa_avisa_e_pele():
    x, Mx, Mn, V = _viga_uniforme([7.0, 7.0], 30.0)
    r = detalhar_viga(x, Mx, Mn, [7.0, 7.0], V, 0.20, 0.70, 0.03, c25, s)
    assert any("traspasse" in a for a in r["avisos"])
    assert any(p["tipo"] == "pele" for p in r["posicoes"])


def test_dxf_valido(tmp_path):
    ezdxf = pytest.importorskip("ezdxf")
    from verto_struct.io.dxf import viga_dxf
    x, Mx, Mn, V = _viga_uniforme([5.0, 5.0], 30.0)
    r = detalhar_viga(x, Mx, Mn, [5.0, 5.0], V, 0.20, 0.50, 0.03, c25, s)
    f = tmp_path / "v.dxf"
    f.write_text(viga_dxf(r, "V1"), encoding="ascii")
    doc = ezdxf.readfile(f)
    assert not doc.audit().errors
    camadas = {e.dxf.layer for e in doc.modelspace()}
    assert {"CONCRETO", "ARMADURA", "ESTRIBO", "COTA", "TEXTO"} <= camadas
    textos = " ".join(e.dxf.text for e in doc.modelspace() if e.dxftype() == "TEXT")
    assert all(q["pos"] in textos for q in r["quadro"])
