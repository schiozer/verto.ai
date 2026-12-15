"""Backlog de dezembro/2026: detalhamento de pilares/sapatas/edifício e DXF, laje lisa protendida, ligações,
consolo muito curto, viga-parede contínua, adensamento e radier."""
import math

import numpy as np
import pytest

from verto_struct.design.connections import chapa_simples, parafuso, placa_base, solda_filete
from verto_struct.design.detailing import ancoragem, detalhar_pilar, detalhar_sapata
from verto_struct.design.foundations3 import acrescimo_centro, grau_adensamento, radier, recalque_adensamento
from verto_struct.design.materials import Concrete, Steel, bar_area
from verto_struct.design.special import consolo, viga_parede_continua
from verto_struct.io.dxf import conjunto_dxf, pilar_dxf, sapata_dxf

C30, S = Concrete(30), Steel()


# ---------------------------------------------------------------- pilares e sapatas
def test_pilar_estribos_e_traspasse():
    p = detalhar_pilar(0.25, 0.60, 2, 4, 16, 3.0, C30, S, 0.03, 2, 0.55)
    assert p["phi_t"] == 5.0                                        # ≥ 5 mm e ≥ 16/4
    assert p["s_t"] == pytest.approx(0.19)                          # 12φ = 19,2 cm < 20 e < 25
    assert p["l0"] >= max(ancoragem(16, C30, S)["lb"], 15 * 0.016, 0.20) - 1e-9
    assert p["posicoes"][0]["n"] == 8
    assert any(q["tipo"] == "grampo" for q in p["posicoes"])        # barras do meio da face de 60 cm a > 20φt
    assert p["peso_total"] == pytest.approx(sum(q["peso"] for q in p["quadro"]))


def test_pilar_sem_grampo_quando_cantos_protegem():
    p = detalhar_pilar(0.20, 0.25, 2, 3, 12.5, 2.8, C30, S)          # barra do meio a 8,4 cm < 20φt = 10 cm
    assert p["phi_t"] == 5.0 and not any(q["tipo"] == "grampo" for q in p["posicoes"])
    p = detalhar_pilar(0.20, 0.30, 2, 3, 12.5, 2.8, C30, S)          # a 10,9 cm > 10 cm: precisa de grampo
    assert any(q["tipo"] == "grampo" for q in p["posicoes"])


def test_sapata_malha_atende_area_e_espacamento():
    r = detalhar_sapata(2.2, 2.6, 0.6, 0.3, 8e-4, 9e-4, 0.25, 0.6, C30, S, 0.05, {"n": 8, "phi": 16, "l0": 0.6})
    for p in r["posicoes"]:
        if "dir" in p:
            As = 8e-4 if p["dir"] == "x" else 9e-4
            assert p["n"] * bar_area(p["phi"]) >= As - 1e-12
            assert 0.10 - 1e-9 <= p["esp"] <= 0.20 + 1e-9
    esp = next(p for p in r["posicoes"] if p["tipo"] == "espera")
    assert esp["comp"] == pytest.approx(math.ceil((esp["dentro"] + 0.6 + esp["pe"]) * 100) / 100)


def _dxf_ok(txt):
    linhas = txt.strip().split("\n")
    assert linhas[-1] == "EOF" and txt.count("\nENDSEC") == 3 and len(linhas) % 2 == 0
    for cod in linhas[0::2]:
        int(cod)                                                    # pares código/valor
    try:
        import ezdxf
        from ezdxf import recover
        import os
        import tempfile
        with tempfile.NamedTemporaryFile("w", suffix=".dxf", delete=False) as f:
            f.write(txt)
        doc, aud = recover.readfile(f.name)
        os.unlink(f.name)
        assert not aud.has_errors and len(doc.modelspace()) > 20
    except ImportError:
        pass


def test_dxf_pilar_sapata_conjunto():
    p = detalhar_pilar(0.25, 0.60, 2, 4, 16, 3.0, C30, S, 0.03, 2, 0.55)
    sp = detalhar_sapata(2.2, 2.6, 0.6, 0.3, 8e-4, 9e-4, 0.25, 0.6, C30, S, 0.05, {"n": 8, "phi": 16, "l0": p["l0"]})
    for t in (pilar_dxf(p), sapata_dxf(sp), conjunto_dxf([("pilar", p, "P1"), ("sapata", sp, "S1")])):
        _dxf_ok(t)


def test_edificio_detalha_todas_as_vigas():
    from verto_struct.design.building import edificio
    r = edificio([5, 5], [4.5], 2, 3, (0.25, 0.4), (0.2, 0.5), 0.12, C30, 1.5, 2, 4, 40, 1.2, 1.2, 4, 2,
                 dimensionar=True, grupo_pav=2)
    det = r["dim"]["detalhe_vigas"]
    nomes = {v["id"] for v in det}
    assert nomes == {"VX1", "VX2", "VY1", "VY2", "VY3"}
    assert all(sorted(sum((v["pavs"] for v in det if v["id"] == n), [])) == [1, 2] for n in nomes)
    vx = next(v for v in det if v["id"] == "VX1")["det"]
    assert vx["ok"] and len(vx["vaos"]) == 2 and vx["apoios"]          # momento negativo no apoio central
    assert all(v["Md"] > 0 for v in vx["vaos"])
    assert r["dim"]["pilares"][0]["nx"] >= 2 and r["dim"]["pilares"][0]["phi"]


# ---------------------------------------------------------------- laje lisa protendida
def test_laje_lisa_protendida_equilibrio_e_simetria():
    from verto_struct.design.flatslab import laje_lisa_protendida
    r = laje_lisa_protendida([7.0, 7.0], [6.5, 6.5], 0.22, (0.3, 0.3), Concrete(35), S, 1.5, 2.0)
    assert abs(r["soma_B"]) < 1e-3                                     # protensão autoequilibrada
    R = {p["pilar"]: p for p in r["puncao"]}
    assert R["P1.1"]["RG"] == pytest.approx(R["P3.3"]["RG"], rel=1e-6)
    tot = sum(p["RG"] for p in r["puncao"])
    assert tot == pytest.approx(r["g"] * 14 * 13, rel=1e-6)              # reações = carga permanente
    # pórtico X interno: soma das faixas (meio do vão) + média dos apoios ≈ momento isostático (tolerância de face)
    sec = [s for s in r["secoes"] if s["dir"] == "X" and s["linha"] == 2 and s["vao"] == 1]
    meio = sum(s["MG"] for s in sec if s["secao"] == "meio")
    face = sum(s["MG"] for s in sec if s["secao"] == "face dir.")
    M0 = r["g"] * 6.5 * (7.0 - 0.15) ** 2 / 8
    assert meio - face / 2 == pytest.approx(M0, rel=0.12)
    assert all(p["util"] > 0 for p in r["puncao"] if p["interno"])


# ---------------------------------------------------------------- ligações
def test_parafuso_e_solda_valores_de_mao():
    p = parafuso(19, "A325")
    Ab = math.pi * 19**2 / 4
    assert p["Fv"] == pytest.approx(0.4 * Ab * 825 / 1.35 / 1000)
    assert p["Ft"] == pytest.approx(0.75 * Ab * 825 / 1.35 / 1000)
    w = solda_filete(6, 100, "E70", 250, 8)
    assert w["Fw"] == pytest.approx(0.6 * 0.707 * 6 * 100 * 485 / 1.35 / 1000)


def test_chapa_simples_e_placa_base():
    r = chapa_simples(150, 3, 19, "A325", 8, 230, 6.3)
    assert r["ok"] and r["util"]["parafusos"] == pytest.approx(50 / r["Fb"])
    assert not chapa_simples(400, 3, 19, "A325", 8, 230, 6.3)["ok"]
    b = placa_base(800, 60, 40, 300, 200, 450, 350, 25)
    assert b["Y"] == pytest.approx(450 - 2 * 75) and b["T"] == 0
    b2 = placa_base(300, 90, 40, 300, 200, 500, 350, 25)
    q = b2["fc"] * 350 / 1000
    assert b2["T"] == pytest.approx(q * b2["Y"] - 300)
    # equilíbrio de momentos em torno dos chumbadores tracionados (f = 200 mm)
    assert q * b2["Y"] * (200 + 250 - b2["Y"] / 2) == pytest.approx(300 * (300 + 200), rel=1e-6)


# ---------------------------------------------------------------- elementos especiais
def test_consolo_muito_curto_atrito():
    r = consolo(500, 0.12, 0.4, 0.6, 0.55, C30, S)
    assert r["tipo"] == "muito curto"
    assert r["As"] == pytest.approx((0.8 * 500 / (S.fyd * 1.4) + 100 / S.fyd) * 1e4)
    assert r["As_cost"] == pytest.approx(0.5 * r["As"])


def test_viga_parede_continua_dois_vaos():
    r = viga_parede_continua(200, [5, 5], 3, 0.2, C30, S, 0.4, mef=True)
    assert r["vaos"][0]["M"] == pytest.approx(9 / 128 * 200 * 25, rel=0.01)
    assert r["apoios"][1]["M"] == pytest.approx(-200 * 25 / 8, rel=1e-6)
    assert r["apoios"][1]["R"] == pytest.approx(1.25 * 200 * 5)
    assert r["vaos"][0]["z"] == pytest.approx(0.2 * (5 + 1.5 * 3))
    assert 0.7 < r["vaos"][0]["z_mef"] / r["vaos"][0]["z"] < 1.3


# ---------------------------------------------------------------- adensamento e radier
def test_boussinesq_e_terzaghi():
    assert acrescimo_centro(100, 2, 2, 1e-6) == pytest.approx(100, rel=1e-4)
    assert acrescimo_centro(100, 2, 2, 30) == pytest.approx(3 * 400 / (2 * math.pi * 900), rel=0.01)
    assert grau_adensamento(0.197) == pytest.approx(0.5, abs=0.005)
    assert grau_adensamento(0.848) == pytest.approx(0.9, abs=0.005)


def test_adensamento_camada_fina_mao():
    """Argila NA fina e profunda sob sapata grande: uma subcamada, conta de mão."""
    cam = [{"h": 3, "gamma": 18, "tipo": "areia"},
           {"h": 0.5, "gamma": 17, "tipo": "argila", "e0": 1.0, "Cc": 0.5, "Cr": 0.05, "OCR": 1.0, "cv": 1.0}]
    r = recalque_adensamento(20, 20, 100, 0.0, cam, NA=100)
    z = 3.25
    s0 = 3 * 18 + 0.25 * 17
    ds = acrescimo_centro(100, 20, 20, z)
    esperado = 0.5 / 2.0 * 0.5 * math.log10((s0 + ds) / s0)
    assert r["total"] == pytest.approx(esperado * 1e3, rel=1e-9)


def test_radier_carga_uniforme_e_equilibrio():
    pil = [{"x": x, "y": y, "c1": 0.3, "c2": 0.3, "G": 400, "Q": 100} for x in (1, 5, 9) for y in (1, 5, 9)]
    r = radier(10, 10, 0.5, pil, 30000, 200, C30, S)
    area = 100.0
    # soma das pressões ≈ cargas + peso (integração simples na grade)
    X, Y = np.array(r["mapa"]["x"]), np.array(r["mapa"]["y"])
    P = np.array(r["mapa"]["pressao"])
    tot = np.trapezoid(np.trapezoid(P, X, axis=1), Y)
    assert tot == pytest.approx(9 * 500 + 25 * 0.5 * area, rel=0.01)
    assert r["pmin"] > 0 and any(p["interno"] for p in r["puncao"])
