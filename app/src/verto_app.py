"""Camada da calculadora web do Verto: entradas/saídas em dicionários JSON sobre o motor verto_struct.

Roda igual em CPython (testes) e no navegador (Pyodide). Cada função devolve:
  {"ok": bool, "resumo": [...linhas...], "tabelas": [...], "graficos": {...}, "memorial": [seções], "avisos": [...]}
onde cada seção do memorial é {"titulo", "passos": [[descrição, fórmula, valor, unidade, ref], ...], "status"}.
"""
from __future__ import annotations

import json
import math

import numpy as np

from verto_struct import Material, Model, Section, assert_all, solve
from verto_struct.design.beam import cortante_modelo1, estribos, fissuracao, flecha, flexao_retangular
from verto_struct.design.column import pilar_retangular
from verto_struct.design.detailing import ancoragem, detalhar_pilar, detalhar_sapata, detalhar_viga
from verto_struct.io.dxf import conjunto_dxf, pilar_dxf, sapata_dxf, viga_dxf
from verto_struct.design.connections import ACOS as ACOS_LIG, CHUMBADORES, PARAFUSOS, chapa_simples, placa_base
from verto_struct.design.flatslab import laje_lisa_protendida
from verto_struct.design.foundations3 import radier as _radier, recalque_adensamento
from verto_struct.design.coldformed import ACOS as ACOS_FRIO, PerfilFrio, terca as _terca, tesoura as _tesoura
from verto_struct.design.materials import BITOLAS, Concrete, Steel, bar_area, choose_bars
from verto_struct.design.section import RCSection
from verto_struct.design.slab import armadura_laje, puncao_pilar_interno
from verto_struct.design.stability import estabilidade_global
from verto_struct.design.stairs import escada as _escada
from verto_struct.design.retaining import muro_flexao
from verto_struct.design.building import edificio as _edificio
from verto_struct.design.slabs_special import faixa_protendida, laje_nervurada
from verto_struct.design.shed import galpao as _galpao
from verto_struct.design import steel as _st
from verto_struct.design.special import consolo as _consolo, dente_gerber, viga_parede, viga_parede_continua
from verto_struct.design.wind import CATEGORIAS, forcas_vento
from verto_struct.design.foundations2 import (bloco_ceb70, recalque_schmertmann, sapata_associada,
                                              sapata_divisa)
from verto_struct.design.foundations import (AOKI_ESTACA, AOKI_SOLO, bloco_estacas, capacidade_estaca, sapata_isolada,
                                             tensoes_solo)

PSI = {"residencial": (0.5, 0.4, 0.3), "comercial": (0.7, 0.6, 0.4), "biblioteca": (0.8, 0.7, 0.6)}


def _num(v):
    if isinstance(v, (np.floating, np.integer, np.bool_)):
        v = v.item()
    if isinstance(v, float) and not math.isfinite(v):
        return None
    return v


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return [_clean(v) for v in o.tolist()]
    return _num(o)


def _passos(res):
    return [[p.descricao, p.formula, _num(p.valor) if isinstance(p.valor, (int, float, np.floating)) else p.valor,
             p.unidade, p.ref] for p in res.get("passos", [])]


def _sec(titulo, res, ok=None):
    return {"titulo": titulo, "passos": _passos(res), "status": bool(res.get("ok", True) if ok is None else ok)}


def _barras_txt(As, phis=(10.0, 12.5, 16.0, 20.0, 25.0), bw=None, cob=0.03):
    """Escolhe n × φ com menor sobra, preferindo caber em 1 camada (espaçamento livre ≥ máx(2 cm, φ, 1,2·19 mm))."""
    op = choose_bars(As, phis=phis)
    if not op:
        return "rever seção", 0.0, None
    if bw:
        def camadas(n, phi):
            f = phi / 1000
            ah = max(0.02, f, 0.023)
            por = max(int((bw - 2 * cob - 2 * 0.0063 + ah) // (f + ah)), 2)
            return math.ceil(n / por)
        op.sort(key=lambda t: (camadas(t[0], t[1]), t[2]))
        n, phi, Aef = op[0]
        k = camadas(n, phi)
        return f"{n} φ{phi:g}" + (f" ({k} camadas)" if k > 1 else ""), Aef, phi
    n, phi, Aef = op[0]
    return f"{n} φ{phi:g}", Aef, phi


# ------------------------------------------------------------------ VIGA CONTÍNUA
def viga(d: dict) -> dict:
    vaos = [float(x) for x in d["vaos"]]
    bw, h, cob = float(d["bw"]), float(d["h"]), float(d["cobrimento"])
    g, q = float(d["g"]), float(d["q"])
    c, s = Concrete(float(d["fck"])), Steel()
    uso = d.get("uso", "residencial")
    psi0, psi1, psi2 = PSI[uso]
    caa = int(d.get("caa", 2))
    ext = d.get("extremos", "apoiado")              # apoiado | engastado_esq | engastado_dir | engastados
    avisos = []
    dd = h - cob - 0.0063 - 0.008                    # d = h − c − φt − φl/2 (φt 6,3 mm; φl 16 mm admitido)
    Ecs = c.Ecs
    sec = Section.rectangle(bw, h)
    xs = np.concatenate([[0.0], np.cumsum(vaos)])

    def modelo(cargas):
        m = Model("viga contínua")
        for i, x in enumerate(xs):
            m.node(f"A{i}", x, 0.0)
        for i in range(len(vaos)):
            m.element(f"V{i+1}", f"A{i}", f"A{i+1}", Material("C", Ecs), sec)
            if cargas[i]:
                m.load_element(f"V{i+1}", qy=-cargas[i])
        for i in range(len(xs)):
            m.support(f"A{i}", ux=(i == 0), uy=True)
        if ext in ("engastado_esq", "engastados"):
            m.fixed("A0")
        if ext in ("engastado_dir", "engastados"):
            m.support(f"A{len(xs)-1}", True, True, True)
        return m

    n = len(vaos)
    padroes = [[1] * n]
    if n > 1:
        padroes += [[(i % 2 == 0) * 1 for i in range(n)], [(i % 2 == 1) * 1 for i in range(n)]]
        for k in range(n - 1):
            padroes.append([1 if i in (k, k + 1) else 0 for i in range(n)])
    elu = []
    for p in padroes:
        r = solve(modelo([1.4 * g + 1.4 * q * pi for pi in p]))
        assert_all(r)
        elu.append(r)
    freq = solve(modelo([g + psi1 * q] * n))
    qp = solve(modelo([g + psi2 * q] * n))
    for r in (freq, qp):
        assert_all(r)

    # envoltórias para gráfico
    gx, Mmax, Mmin, Vmax, Vmin = [], [], [], [], []
    for i, L in enumerate(vaos):
        xl = np.linspace(0, L, 41)
        Ms = np.array([r.elements[f"V{i+1}"].M(xl) for r in elu])
        Vs = np.array([r.elements[f"V{i+1}"].V(xl) for r in elu])
        gx += list(xs[i] + xl)
        Mmax += list(Ms.max(axis=0)); Mmin += list(Ms.min(axis=0))
        Vmax += list(Vs.max(axis=0)); Vmin += list(Vs.min(axis=0))

    memorial = [{"titulo": "Materiais", "passos": _passos({"passos": c.steps()}), "status": True},
                {"titulo": "Combinações", "passos": [
                    ["ELU", "1,4·g + 1,4·q (q alternada por vão)", None, "", "11.7 / tab. 11.1 — CONFERIR"],
                    ["ELS frequente", f"g + {psi1}·q", None, "", "11.8 / tab. 11.2"],
                    ["ELS quase permanente", f"g + {psi2}·q", None, "", "11.8 / tab. 11.2"],
                    ["d adotado", "h − c − φt − φl/2", dd, "m", "φt 6,3 mm; φl 16 mm"]], "status": True}]
    vaos_out, ok_geral = [], True
    for i, L in enumerate(vaos):
        eid = f"V{i+1}"
        Mpos = max(max(r.elements[eid].extremes()["M"]["max"], 0.0) for r in elu)
        fpos = flexao_retangular(Mpos, bw, h, dd, c, s) if Mpos > 1e-6 else None
        txt_pos, Aef, phi = _barras_txt(fpos["As"] if fpos else 0.0015 * bw * h, bw=bw, cob=cob)
        Vsd = max(max(abs(r.elements[eid].V(0.0)), abs(r.elements[eid].V(L))) for r in elu)
        ct = cortante_modelo1(Vsd, bw, dd, c, s)
        est = estribos(ct["Asw_s"], ct["s_max"])
        Mfreq = max(freq.elements[eid].extremes()["M"]["max"], 1e-6)
        fis = fissuracao(Mfreq, bw, h, dd, Aef, phi or 10.0, c, s, caa=caa)
        a_el = max(-qp.elements[eid].extremes()["v"]["min"], 0.0)
        Mqp = max(qp.elements[eid].extremes()["M"]["max"], 1e-6)
        fl = flecha(a_el, Mqp, bw, h, dd, Aef, c, s, vao=L)
        oks = [fpos["ok"] if fpos else True, ct["ok"], fis["ok"], fl["ok"]]
        ok_geral &= all(oks)
        vaos_out.append({"vao": eid, "L": L, "Md_pos": Mpos, "As_pos_cm2": (fpos["As_cm2"] if fpos else 0.15e-2 * bw * h * 1e4),
                         "barras_pos": txt_pos, "Vsd": Vsd, "estribos": est["texto"],
                         "wk_mm": fis["wk_mm"], "wk_lim": fis["lim_mm"], "flecha_mm": fl["a_total_mm"],
                         "flecha_lim": fl["lim_mm"], "ok": all(oks), "x_d": fpos["x_d"] if fpos else 0.0})
        if fpos:
            memorial.append(_sec(f"{eid} — flexão positiva (Md = {Mpos:.1f} kN·m)", fpos))
        memorial.append(_sec(f"{eid} — cortante (Vsd = {Vsd:.1f} kN; {est['texto']})", ct))
        memorial.append(_sec(f"{eid} — abertura de fissuras ({txt_pos})", fis))
        memorial.append(_sec(f"{eid} — flecha (L/250)", fl))
    apoios_out = []
    for j in range(len(xs)):
        Mneg = 0.0
        for r in elu:
            if j > 0:
                Mneg = min(Mneg, r.elements[f"V{j}"].M(vaos[j - 1]))
            if j < n:
                Mneg = min(Mneg, r.elements[f"V{j+1}"].M(0.0))
        R = max(r.reaction(f"A{j}")[1] for r in elu)
        item = {"apoio": f"A{j}", "x": float(xs[j]), "Md_neg": Mneg, "R_max": R}
        if Mneg < -1e-6:
            fn = flexao_retangular(-Mneg, bw, h, dd, c, s)
            item["As_neg_cm2"] = fn["As_cm2"]
            item["barras_neg"] = _barras_txt(fn["As"], bw=bw, cob=cob)[0]
            item["ok"] = fn["ok"]
            ok_geral &= fn["ok"]
            memorial.append(_sec(f"Apoio A{j} — flexão negativa (Md = {Mneg:.1f} kN·m)", fn))
        apoios_out.append(item)
    if any(v["x_d"] > c.xd_lim - 1e-9 for v in vaos_out):
        avisos.append("x/d no limite: armadura dupla — considere aumentar h.")
    avisos.append("Momentos negativos no eixo do apoio (sem arredondamento na face). Envoltória com sobrecarga alternada.")
    det_out, dxf = None, None
    try:
        faces = [(max(abs(r.elements[f"V{i+1}"].V(0.0)) for r in elu), max(abs(r.elements[f"V{i+1}"].V(L)) for r in elu))
                 for i, L in enumerate(vaos)]
        det = detalhar_viga(gx, Mmax, Mmin, vaos, faces, bw, h, cob, c, s,
                            apoios_larg=[float(d.get("larg_apoio", 0.2))] * (n + 1),
                            engaste=(ext in ("engastado_esq", "engastados"), ext in ("engastado_dir", "engastados")))
        dxf = viga_dxf(det, "VIGA")
        det_out = {k: det[k] for k in ("ok", "quadro", "peso_total", "posicoes", "estribos")}
        ok_geral &= det["ok"]
        avisos += det["avisos"]
        memorial.append(_sec("Detalhamento — decalagem, ancoragem e quadro de ferros", det))
    except ValueError as err:
        ok_geral = False
        avisos.append(f"Detalhamento não gerado: {err}")
    return _clean({"ok": ok_geral, "det": det_out, "dxf": dxf, "d": dd, "vaos": vaos_out, "apoios": apoios_out,
                   "graficos": {"x": gx, "Mmax": Mmax, "Mmin": Mmin, "Vmax": Vmax, "Vmin": Vmin, "apoios": list(xs)},
                   "memorial": memorial, "avisos": avisos})


# ------------------------------------------------------------------ PILAR
def pilar(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    b, h = float(d["b"]), float(d["h"])
    cob = float(d["cobrimento"])
    nx, ny = int(d["nx"]), int(d["ny"])
    cc = cob + 0.005 + 0.010                        # até o centro da barra (φt 5 mm, φl 20 mm admitido)
    r = pilar_retangular(float(d["Nd"]), b, h, float(d["lex"]), float(d["ley"]), c, s,
                         Mx_topo=float(d.get("Mx_topo", 0)), Mx_base=float(d.get("Mx_base", 0)),
                         My_topo=float(d.get("My_topo", 0)), My_base=float(d.get("My_base", 0)),
                         cover_to_bar_center=cc, n_x=nx, n_y=ny, metodo=d.get("metodo", "curvatura"))
    if not r.get("ok") and "motivo" in r:
        return _clean({"ok": False, "erro": r["motivo"], "memorial": [], "avisos": []})
    graf = {}
    if r.get("phi_mm"):
        sec = RCSection.rectangular(b, h, c, s, cc, n_x=nx, n_y=ny, phi_mm=r["phi_mm"], n_fib=30)
        for nome, ang in (("x", math.pi / 2), ("y", 0.0)):
            pts = sec.interaction(ang, n=45)
            graf[nome] = {"N": pts[:, 0], "M": pts[:, 1]}
        graf["casos"] = [{"nome": k, "N": v[0], "Mx": v[1], "My": v[2]} for k, v in r["casos"].items()]
        graf["barras"] = [[x - sec.xc0, y - sec.yc0] for x, y, _ in sec.bars]
    out = {"ok": r["ok"], "arranjo": r["arranjo"], "As_cm2": r["As_cm2"], "As_nec_cm2": r["As_nec_cm2"],
           "governa": r["governa"], "lambda_x": r["dir_x"]["lambda"], "lambda_y": r["dir_y"]["lambda"],
           "lambda1_x": r["dir_x"]["lambda1"], "lambda1_y": r["dir_y"]["lambda1"],
           "Md_x": r["dir_x"]["Md_tot"], "Md_y": r["dir_y"]["Md_tot"], "taxa": r["As_cm2"] / (b * h * 1e4) * 100,
           "casos": r["casos"], "graficos": graf, "b": b, "h": h,
           "memorial": [{"titulo": "Materiais", "passos": _passos({"passos": c.steps()}), "status": True},
                        _sec(f"Pilar {b*100:.0f}×{h*100:.0f} — 2ª ordem e armadura", r)],
           "avisos": ["Momentos: Mx comprime a face +y (direção h); My comprime a face +x (direção b). "
                      "Curvatura dupla: sinais opostos no topo e na base."]}
    if r.get("phi_mm"):
        pe = float(d.get("pe") or d["lex"])
        det = detalhar_pilar(b, h, nx, ny, r["phi_mm"], pe, c, s, cob, int(d.get("n_pav", 1) or 1), float(d.get("h_viga", 0) or 0))
        out["det"] = {"posicoes": det["posicoes"], "quadro": det["quadro"], "peso": det["peso_total"], "l0": det["l0"],
                      "phi_t": det["phi_t"], "s_t": det["s_t"]}
        out["dxf"] = pilar_dxf(det, f"PILAR {b * 100:.0f}x{h * 100:.0f}")
        out["memorial"].append({"titulo": "Detalhamento (estribos, traspasse, quadro de ferros)", "status": True,
                                "passos": _passos(det)})
        out["avisos"] += det["avisos"]
    return _clean(out)


# ------------------------------------------------------------------ LAJE (MEF)
def laje(d: dict) -> dict:
    from verto_struct.fem.mesh import rectangle
    from verto_struct.fem.plate import PlateModel, assert_plate, wood_armer

    a, b, h = float(d["a"]), float(d["b"]), float(d["h"])
    c, s = Concrete(float(d["fck"])), Steel()
    g, q = float(d["g"]), float(d["q"])
    bordas = d["bordas"]                       # [x=0, x=a, y=0, y=b]
    cob = float(d["cobrimento"])
    n = int(d.get("malha", 16))
    ny = max(4, round(n * b / a))

# ------------------------------------------------------------------ TERÇA E TESOURA (perfis a frio)
def terca(d: dict) -> dict:
    p = PerfilFrio(float(d["bw_mm"]), float(d["bf_mm"]), float(d["D_mm"]), float(d["t_mm"]))
    r = _terca(p, ACOS_FRIO[d["aco"]], float(d["vao"]), float(d["espac"]), float(d["incl"]), float(d["g"]), float(d["q"]),
               float(d["w"]), int(d["tirantes"]))
    return _clean({"ok": r["ok"], "perfil": p.nome, "util": r["util"], "combos": r["combos"], "flecha": r["flecha"],
                   "lim_flecha": r["lim_flecha"], "flecha_w": r["flecha_w"], "lim_w": r["lim_w"], "kg_m2": r["kg_m2"],
                   "massa": p.massa, "memorial": [_sec(f"Terça {p.nome}", r)], "avisos": r["avisos"]})


def tesoura(d: dict) -> dict:
    banzo = PerfilFrio(float(d["bz_bw"]), float(d["bz_bf"]), float(d["bz_D"]), float(d["bz_t"]))
    diag = PerfilFrio(float(d["dg_bw"]), float(d["dg_bf"]), float(d["dg_D"]), float(d["dg_t"]))
    r = _tesoura(float(d["vao"]), float(d["h_apoio"]), float(d["incl"]), int(d["paineis"]), float(d["espac"]), float(d["g"]),
                 float(d["q"]), float(d["w"]), banzo, diag, ACOS_FRIO[d["aco"]], float(d["Lt_inf"]) or None)
    return _clean({"ok": r["ok"], "grupos": r["grupos"], "flecha": r["flecha"], "lim_flecha": r["lim_flecha"],
                   "reacoes": r["reacoes"], "peso": r["peso"], "barras": r["barras"],
                   "memorial": [_sec("Tesoura — barras mais solicitadas", r)], "avisos": r["avisos"]})


    def run(nn, carga):
        p = PlateModel(rectangle(a, b, nn, max(4, round(nn * b / a))), c.Ecs, 0.2, h, "laje")
        p.rectangular_edges(*bordas)
        p.pressure(carga)
        r = p.solve()
        assert_plate(r)
        return p, r

    cel = 1.4 * (g + q)
    conv = []
    for nn in (n // 2, n):
        conv.append(run(nn, cel)[1].nodal()["mx"].max())
    p, r = run(n, cel)
    nd = r.nodal()
    wa = wood_armer(nd["mx"], nd["my"], nd["mxy"])
    _, rqp = run(n, g + PSI[d.get("uso", "residencial")][2] * q)
    X, Y = p.mesh.nodes.T
    dx = h - cob - 0.004                       # 1ª camada (φ 8 mm admitido)
    dy = dx - 0.008
    bord = [("x = 0", np.isclose(X, 0), (-1, 0)), ("x = a", np.isclose(X, a), (1, 0)),
            ("y = 0", np.isclose(Y, 0), (0, -1)), ("y = b", np.isclose(Y, b), (0, 1))]
    reac, memorial = [], [{"titulo": "Materiais", "passos": _passos({"passos": c.steps()}), "status": True}]
    for (nome, sel, nrm), tipo in zip(bord, bordas):
        if tipo == "livre":
            continue
        ed = r.edge_distribution(np.flatnonzero(sel), nrm)
        item = {"borda": nome, "tipo": tipo, "r_med": float(np.mean(ed["r"][1:-1])) / 1.4,
                "r_max": float(np.max(ed["r"][1:-1])) / 1.4}
        if tipo == "engastada":
            m = float(np.min(ed["m"][1:-1]))
            arm = armadura_laje(m, h, dx, c, s, "negativa")
            item.update({"m_eng": m, "As_neg": arm["As_cm2_m"], "sug_neg": arm["sugestao"]})
            memorial.append(_sec(f"Borda {nome} — armadura negativa (md = {m:.2f} kN·m/m, pelas reações)", arm))
        reac.append(item)
    ax = armadura_laje(float(wa["mx_inf"].max()), h, dx, c, s, "positiva_bidirecional")
    ay = armadura_laje(float(wa["my_inf"].max()), h, dy, c, s, "positiva_bidirecional")
    memorial += [_sec(f"Armadura positiva x (Wood-Armer, md = {wa['mx_inf'].max():.2f} kN·m/m)", ax),
                 _sec(f"Armadura positiva y (Wood-Armer, md = {wa['my_inf'].max():.2f} kN·m/m)", ay)]
    var = abs(conv[1] - conv[0]) / max(abs(conv[1]), 1e-9)
    nxn, nyn = n + 1, ny + 1
    grade = lambda v: np.asarray(v).reshape(nyn, nxn)
    avisos = [f"Malha {n}×{ny}; variação do mx máximo entre malhas {n//2} e {n}: {var*100:.1f} %"
              + (" (refine a malha)" if var > 0.05 else ""),
              "Flecha elástica imediata (quase permanente), sem fluência/fissuração (NBR 6118, 17.3.2).",
              "Reações nas vigas em kN/m com cargas de serviço (g + q); dimensionamento com 1,4·(g + q)."]
    return _clean({"ok": ax["ok"] and ay["ok"], "nx": nxn, "ny": nyn, "a": a, "b": b,
                   "flecha_mm": float(rqp.deflection.max() * 1e3), "flecha_lim": min(a, b) / 250 * 1e3,
                   "mx_max": float(nd["mx"].max()), "my_max": float(nd["my"].max()),
                   "As_x": ax["As_cm2_m"], "sug_x": ax["sugestao"], "As_y": ay["As_cm2_m"], "sug_y": ay["sugestao"],
                   "reacoes": reac, "variacao_malha": var,
                   "mapas": {"mx": grade(nd["mx"] / 1.4), "my": grade(nd["my"] / 1.4),
                             "flecha": grade(rqp.deflection * 1e3)},
                   "memorial": memorial, "avisos": avisos})


# ------------------------------------------------------------------ PUNÇÃO
def puncao(d: dict) -> dict:
    c = Concrete(float(d["fck"]))
    r = puncao_pilar_interno(float(d["Fsd"]), float(d["c1"]), float(d["c2"]), float(d["d"]),
                             float(d["rho_x"]) / 100, float(d["rho_y"]) / 100, c,
                             float(d.get("M1", 0)), float(d.get("M2", 0)))
    return _clean({"ok": r["ok"], "util": r["utilizacao"], "tC": r["tau_Sd_C_MPa"], "tRd2": r["tau_Rd2_MPa"],
                   "tC1": r["tau_Sd_C1_MPa"], "tRd1": r["tau_Rd1_MPa"], "obs": r["observacao"],
                   "memorial": [_sec("Punção — pilar interno", r)],
                   "avisos": ["Pilares de borda e de canto não implementados (NBR 6118:2023, 19.5.2.3 — pendente)."]})


# ------------------------------------------------------------------ FUNDAÇÕES
AVISO_FUND = ("Fatores de segurança, acréscimo de tensão na borda (1,3·σadm), área comprimida ≥ 2/3 e limites das bielas "
              "seguem a prática consolidada — CONFERIR no texto da NBR 6122:2022 e NBR 6118:2023 (22.6/22.7).")


def sapata(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    Nk, Mx, My = float(d["Nk"]), float(d.get("Mxk", 0)), float(d.get("Myk", 0))
    r = sapata_isolada(Nk, float(d["ap"]), float(d["bp"]), float(d["sigma_adm"]), c, s, Mxk=Mx, Myk=My,
                       cobrimento=float(d.get("cobrimento", 0.05)))
    if "A" not in r:
        return {"ok": False, "erro": r.get("motivo", "sem solução")}
    t = tensoes_solo(Nk * 1.05, Mx, My, r["A"], r["B"], n=24)
    avisos = [AVISO_FUND, "σadm deve vir do estudo geotécnico (sondagem/ensaios), NBR 6122:2022."]
    if r["tau_util"] > 1:
        avisos.append("Compressão diagonal excedida: aumente a altura ou a seção do pilar.")
    pil = None
    esp = str(d.get("esperas", "")).strip()
    if esp:
        import re
        m = re.fullmatch(r"\s*(\d+)\s*(?:φ|phi|ø|Ø|f)?\s*(\d+(?:[.,]\d+)?)\s*", esp)
        if not m:
            raise ValueError("Esperas: use, por exemplo, 8 φ16.")
        phi = float(m[2].replace(",", "."))
        pil = {"n": int(m[1]), "phi": phi, "l0": math.ceil(ancoragem(phi, c, s)["lb"] * 100) / 100,
               "phi_t": max(5.0, phi / 4)}
    det = detalhar_sapata(r["A"], r["B"], r["h"], r["h0"], r["armadura"]["x"]["As_cm2"] * 1e-4, r["armadura"]["y"]["As_cm2"] * 1e-4,
                          float(d["ap"]), float(d["bp"]), c, s, float(d.get("cobrimento", 0.05)), pil)
    avisos += det["avisos"]
    return _clean({"ok": r["ok"], "A": r["A"], "B": r["B"], "h": r["h"], "h0": r["h0"], "d": r["d"],
                   "sigma_max": r["sigma_max"], "sigma_min": r["sigma_min"], "sigma_med": r["sigma_med"],
                   "frac": r["frac_comprimida"] * 100, "arm_x": r["armadura"]["x"], "arm_y": r["armadura"]["y"],
                   "tau_util": r["tau_util"], "ap": float(d["ap"]), "bp": float(d["bp"]), "sigma_adm": float(d["sigma_adm"]),
                   "mapa": t["grade"][::-1].tolist(), "det": {"posicoes": det["posicoes"], "quadro": det["quadro"],
                                                              "peso": det["peso_total"], "volume": det["volume"]},
                   "dxf": sapata_dxf(det, f"SAPATA {r['A'] * 100:.0f}x{r['B'] * 100:.0f}"),
                   "memorial": [_sec("Sapata isolada rígida", r),
                                {"titulo": "Detalhamento (malha, esperas, quadro de ferros)", "status": True, "passos": _passos(det)}],
                   "avisos": avisos})


def bloco(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    e = float(d.get("e", 0)) or None
    Q = float(d.get("Qadm", 0)) or None
    if int(d["n"]) > 4:
        ap = float(d["ap"])
        r = bloco_ceb70(float(d["Nd"]), int(d["n"]), ap, ap, float(d["phi_e"]), c, s, e=e,
                        Mxd=float(d.get("Mxd", 0)), Myd=float(d.get("Myd", 0)), Q_adm=Q)
        avisos = [AVISO_FUND, "Bloco rígido pelo método do CEB-70 (flexão na seção S1 e compressão diagonal no pilar). "
                  "Distribuir a armadura em faixas sobre as estacas; a verificação da cortante na seção S2 do CEB-70 "
                  "não está implementada — CONFERIR."]
        if r["tracao_em_estaca"]:
            avisos.append("Há estaca tracionada: verificar a estaca e a ligação à tração.")
        ax, ay = r["armadura"]["x"], r["armadura"]["y"]
        return _clean({"ok": r["ok"], "metodo": "ceb70", "n": r["n"], "e": r["e"], "d": r["d"], "h": r["h"], "A": r["A"], "B": r["B"],
                       "barras_x": ax["barras"], "As_x": ax["As_cm2"], "barras_y": ay["barras"], "As_y": ay["As_cm2"],
                       "tau_util": r["tau_util"], "Ni": r["N_estacas"], "pos": r["posicoes"], "ap": ap,
                       "phi_e": float(d["phi_e"]), "Qadm": Q, "barras": ax["barras"],
                       "memorial": [_sec(f"Bloco sobre {r['n']} estacas (CEB-70)", r)], "avisos": avisos})
    r = bloco_estacas(float(d["Nd"]), int(d["n"]), float(d["ap"]), float(d["phi_e"]), c, s, e=e,
                      Mxd=float(d.get("Mxd", 0)), Myd=float(d.get("Myd", 0)), Q_adm=Q)
    barras, _, _ = _barras_txt(r["As_cm2"] / 1e4)
    avisos = [AVISO_FUND, "Bloco rígido (método das bielas). Armadura do tirante sobre as estacas, ancorada além do "
              "eixo; prever armadura de suspensão, malha inferior e estribos laterais (NBR 6118:2023, 22.7.4)."]
    if r["tracao_em_estaca"]:
        avisos.append("Há estaca tracionada: verificar a estaca e a ligação à tração.")
    return _clean({"ok": r["ok"], "n": r["n"], "e": r["e"], "d": r["d"], "h": r["h"], "theta": r["theta"],
                   "T": r["T"], "As": r["As_cm2"], "barras": barras, "s_pil": r["sigma_pilar"], "s_est": r["sigma_estaca"],
                   "lim_pil": r["lim_pilar"], "lim_est": r["lim_estaca"], "Ni": r["N_estacas"], "pos": r["posicoes"],
                   "ap": float(d["ap"]), "phi_e": float(d["phi_e"]), "Qadm": Q,
                   "memorial": [_sec(f"Bloco sobre {r['n']} estacas (Blévot)", r)], "avisos": avisos})


def divisa(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    r = sapata_divisa(float(d["N1"]), float(d["N2"]), float(d["l"]), (float(d["p1x"]), float(d["p1y"])),
                      (float(d["p2x"]), float(d["p2y"])), float(d["sigma_adm"]), c, s, folga=float(d.get("folga", 0.025)),
                      razao=float(d.get("razao", 2)), viga=(float(d["vb"]), float(d["vh"])))
    s2 = r["sapata_p2"]
    avisos = [AVISO_FUND, "Viga alavanca rígida ligando a sapata de divisa ao pilar interno; cargas de serviço; "
              "o pilar P1 fica excêntrico em relação à sapata e a viga equilibra o momento.",
              "Alívio no pilar interno considerado em 50 % (NBR 6122) — CONFERIR. Se o pilar interno tiver carga "
              "acidental grande, verificar também o caso sem a sobrecarga (alívio maior que a carga mínima)."]
    if r["N2_red"] <= 0:
        avisos.append("O alívio supera a carga do pilar interno: a viga precisa de outro apoio (tração na fundação).")
    memorial = [_sec("Sapata de divisa e viga alavanca", r), _sec("Sapata do pilar interno (carga reduzida)", s2)]
    return _clean({"ok": r["ok"], "a": r["a"], "b": r["b"], "e": r["e"], "R1": r["R1"], "dN": r["dN"], "N2r": r["N2_red"],
                   "sigma": r["sigma"], "viga": r["viga"], "h_sap": r["h_sapata"], "arm_sap": r["arm_sapata"],
                   "A2": s2.get("A"), "B2": s2.get("B"), "h2": s2.get("h"), "l": float(d["l"]), "xp1": r["xp1"],
                   "p1": [float(d["p1x"]), float(d["p1y"])], "p2": [float(d["p2x"]), float(d["p2y"])],
                   "memorial": memorial, "avisos": avisos})


def associada(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    r = sapata_associada(float(d["N1"]), float(d["N2"]), float(d["l"]), (float(d["p1x"]), float(d["p1y"])),
                         (float(d["p2x"]), float(d["p2y"])), float(d["sigma_adm"]), c, s, viga=(float(d["vb"]), float(d["vh"])))
    avisos = [AVISO_FUND, "Sapata retangular centrada na resultante (tensão uniforme no solo), com viga de rigidez "
              "entre os pilares. Com cargas muito diferentes, a sapata fica longa: avalie sapata trapezoidal ou viga alavanca."]
    return _clean({"ok": r["ok"], "A": r["A"], "B": r["B"], "x0": r["x0"], "xr": r["xr"], "sigma": r["sigma"],
                   "M_neg": r["M_neg"], "M_pos": r["M_pos"], "Vk": r["Vk"], "viga": r["viga"], "h_sap": r["h_sapata"],
                   "arm_sap": r["arm_sapata"], "l": float(d["l"]),
                   "p1": [float(d["p1x"]), float(d["p1y"])], "p2": [float(d["p2x"]), float(d["p2y"])],
                   "memorial": [_sec("Sapata associada", r)], "avisos": avisos})


def recalque(d: dict) -> dict:
    spt, solos = _perfil(d["perfil"])
    B, L = float(d["B"]), float(d["L"])
    q = float(d["q"])
    r = recalque_schmertmann(B, L, q, float(d["Df"]), spt, solos, float(d.get("gamma", 18)), float(d.get("t", 10)))
    lim = float(d.get("lim", 25))
    avisos = ["Schmertmann (1978) com módulo pelo SPT (Teixeira & Godoy, 1996): estimativa para solos granulares e "
              "siltes; em argilas saturadas o recalque por adensamento exige ensaios — este método não o cobre.",
              "Sem nível d'água no cálculo das tensões efetivas. O limite de recalque é escolha do engenheiro "
              "(usual 25 mm para sapatas isoladas; recalque diferencial e distorção angular também — CONFERIR)."]
    if r.get("solo_aproximado"):
        avisos.append("Alguma camada usou o solo mais próximo da tabela de Teixeira & Godoy.")
    cam = r["camadas"][:: max(1, len(r["camadas"]) // 20)]
    return _clean({"ok": r["rho_mm"] <= lim, "rho": r["rho_mm"], "lim": lim, "C1": r.get("C1"), "C2": r.get("C2"),
                   "zp": r.get("zp"), "z0": r.get("z0"), "Df": float(d["Df"]), "camadas": cam,
                   "memorial": [_sec("Recalque imediato — Schmertmann", r, r["rho_mm"] <= lim)], "avisos": avisos})


def _perfil(txt: str):
    spt, solos = [], []
    for i, ln in enumerate(l for l in txt.splitlines() if l.strip()):
        partes = ln.replace(";", " ").replace("\t", " ").split(None, 1)
        if len(partes) < 2:
            raise ValueError(f"Linha {i + 1}: use 'N_SPT tipo de solo' (ex.: 12 areia siltosa).")
        solo = " ".join(partes[1].lower().split())
        if solo not in AOKI_SOLO:
            raise ValueError(f"Linha {i + 1}: solo '{solo}' não reconhecido. Opções: " + ", ".join(AOKI_SOLO))
        spt.append(int(float(partes[0].replace(",", "."))))
        solos.append(solo)
    return spt, solos


def estaca(d: dict) -> dict:
    spt, solos = _perfil(d["perfil"])
    D, L, tipo, FS = float(d["D"]), float(d["L"]), d["tipo"], float(d.get("FS", 2))
    r = capacidade_estaca(spt, solos, D, L, tipo, FS)
    curva = []
    for Li in range(2, len(spt)):
        q = capacidade_estaca(spt, solos, D, Li, tipo, FS)
        curva.append([Li, q["metodos"]["aoki"]["Qadm"], q["metodos"]["decourt"]["Qadm"]])
    m = r["metodos"]
    tab = [[k, v["Rp"], v["Rl"], v["Qult"], v["Qadm"]] for k, v in (("Aoki-Velloso", m["aoki"]), ("Décourt-Quaresma", m["decourt"]))]
    avisos = ["Capacidade geotécnica apenas. Verificar também a resistência estrutural da estaca (NBR 6122:2022, "
              "tabela de tensões/fck máximos por tipo) e recalques.",
              "FS = 2 para métodos semiempíricos; com prova de carga a NBR 6122 permite fatores menores — CONFERIR."]
    return _clean({"ok": True, "Qadm": r["Qadm"], "tabela": tab, "curva": curva, "L": L, "spt": spt, "solos": solos,
                   "memorial": [_sec(f"Estaca {tipo} φ{D * 100:.0f} cm, L = {L:g} m", r)], "avisos": avisos})


# ------------------------------------------------------------------ VENTO + ESTABILIDADE GLOBAL
def vento(d: dict) -> dict:
    n, hp = int(d["n_pav"]), float(d["pe_direito"])
    if not 1 <= n <= 40:
        raise ValueError("Use de 1 a 40 pavimentos.")
    zs = [hp * (j + 1) for j in range(n)]
    w = forcas_vento(float(d["V0"]), zs, float(d["largura"]), float(d["Ca"]), int(d["categoria"]),
                     float(d.get("S1", 1)), int(d.get("grupo", 2)), float(d["profundidade"]))
    npor = int(d["n_porticos"])
    Hk = [p["F"] / npor for p in w["pavimentos"]]
    vaos = [float(v) for v in d["vaos"]]
    if not vaos:
        raise ValueError("Informe os vãos do pórtico.")
    c = Concrete(float(d["fck"]))
    psi0 = PSI[d.get("uso", "residencial")][0]
    r = estabilidade_global(n, hp, vaos, (float(d["pb"]), float(d["ph"])), (float(d["vb"]), float(d["vh"])), c,
                            float(d["gk"]), float(d["qk"]), Hk, psi0=psi0)
    Htot = n * hp
    d_freq = 0.3 * r["desloc_topo_k"]                         # ψ1 do vento = 0,3 (combinação frequente)
    lim = Htot / 1700
    avisos = ["V0 (isopletas), S1 e Ca vêm da NBR 6123:2023: confira no mapa/ábacos para o local e a forma do prédio.",
              "Pórtico plano regular representando 1/n do contraventamento (pórticos iguais). Lajes como diafragma rígido; "
              "torção do edifício e excentricidade do vento não considerados.",
              "Tabela de S2, S3, α1 e o fator 0,95·γz: CONFERIR nas edições vigentes (REVISAO_NORMATIVA.md, seção 6)."]
    ok_desl = d_freq <= lim
    if not ok_desl:
        avisos.append("Deslocamento lateral em serviço acima de H/1700: aumentar rigidez.")
    memorial = [_sec("Vento — NBR 6123:2023", w),
                _sec("Estabilidade global — NBR 6118:2023, 15.5", r),
                {"titulo": "Deslocamento horizontal em serviço", "status": ok_desl,
                 "passos": [["δ topo (frequente)", "ψ1·δk, ψ1 = 0,3", d_freq * 1e3, "mm", "NBR 6118 13.3"],
                            ["Limite", "H/1700", lim * 1e3, "mm", "NBR 6118 tabela 13.3 — CONFERIR"]]}]
    return _clean({"ok": bool(r["ok"] and ok_desl), "classe": w["classe"], "categoria": CATEGORIAS[int(d["categoria"])],
                   "pav": [[p["z"], p["S2"], p["Vk"], p["q"], p["F"], h] for p, h in zip(w["pavimentos"], Hk)],
                   "F_total": w["F_total"], "M_base": w["M_base"], "gz": r["gamma_z"], "alpha": r["alpha"],
                   "alpha1": r["alpha1"], "concl": r["conclusao"], "d_topo": d_freq * 1e3, "d_lim": lim * 1e3,
                   "desloc": r["deslocamentos_d"], "vaos": vaos, "hp": hp, "n": n,
                   "memorial": memorial, "avisos": avisos})


# ------------------------------------------------------------------ ESCADA E RESERVATÓRIO
def escada(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    pi, pf = float(d.get("patamar_ini", 0)), float(d.get("patamar_fim", 0))
    r = _escada(float(d["espelho"]), float(d["piso"]), int(d["n_espelhos"]), float(d["h"]), c, s, pi, pf,
                float(d.get("revestimento", 1)), float(d.get("q", 2.5)), d.get("uso", "residencial"),
                float(d.get("cobrimento", 0.025)))
    fl = r["flecha"]
    avisos = ["Escada armada longitudinalmente, biapoiada nas vigas de extremidade (projeção horizontal).",
              "Na mudança de inclinação (lance–patamar) a barra inferior NÃO deve seguir o ângulo reentrante "
              "(empuxo ao vazio): interromper e cruzar as barras, ancorando cada uma no outro trecho.",
              "Sobrecarga de escada e guarda-corpo: confira na NBR 6120:2019 para o uso; o peso do guarda-corpo "
              "e da carga horizontal nele não está incluído."]
    if not 0.63 <= r["blondel"] <= 0.64:
        avisos.append(f"2e + p = {r['blondel'] * 100:.1f} cm, fora de 63–64 cm (fórmula de Blondel): confira o conforto e o código de obras.")
    if not fl["ok"]:
        avisos.append("Flecha acima do limite: aumente a espessura da laje.")
    if r["Vd"] > r["VRd1"]:
        avisos.append("Cortante acima de VRd1: aumente a espessura (laje sem estribos).")
    sec = lambda t, p, ok: {"titulo": t, "status": bool(ok), "passos": _passos({"passos": p})}
    memorial = [sec("Geometria, cargas e flexão", r["passos"], r["As"] > 0),
                sec("Abertura de fissuras (combinação frequente)", r["passos_fis"], r["wk"] <= r["wk_lim"]),
                sec("Flecha (quase permanente, com fluência)", r["passos_flecha"], fl["ok"])]
    return _clean({"ok": r["ok"], "alpha": r["alpha"], "L": r["L"], "Lh": r["Lh"], "Md": r["Md"], "Vd": r["Vd"],
                   "VRd1": r["VRd1"], "As": r["As"], "sug": r["sugestao"], "As_dist": r["As_dist"], "sug_dist": r["sug_dist"],
                   "wk": r["wk"], "wk_lim": r["wk_lim"], "flecha": fl["a_total_mm"], "flecha_lim": fl["lim_mm"],
                   "R_ini": r["R_ini"], "R_fim": r["R_fim"], "blondel": r["blondel"] * 100,
                   "geo": {"e": float(d["espelho"]), "p": float(d["piso"]), "n": int(d["n_espelhos"]), "h": float(d["h"]),
                           "pi": pi, "pf": pf}, "memorial": memorial, "avisos": avisos})


def reservatorio(d: dict) -> dict:
    from verto_struct.design.tanks import reservatorio as _reservatorio      # MEF: carrega scipy só quando usado
    c, s = Concrete(float(d["fck"])), Steel()
    tampa = str(d.get("tampa", "sim")) == "sim"
    r = _reservatorio(float(d["a"]), float(d["b"]), float(d["H_agua"]), float(d["H"]), float(d["hp"]), float(d["hf"]),
                      float(d.get("ht", 0.10)), c, s, com_tampa=tampa, q_tampa=float(d.get("q_tampa", 1.0)),
                      wk_lim=float(d.get("wk_lim", 0.2)), cobrimento=float(d.get("cobrimento", 0.03)))
    linhas = []
    for nome, P in r["paredes"].items():
        for f, v in P["faces"].items():
            linhas.append([f"Parede {nome} ({P['L']:.2f} m)".replace(".", ","), f, v["As"], v["sug"], v["wk"], v["governa"]])
    for f, v in r["fundo"]["faces"].items():
        linhas.append(["Fundo", f, v["As"], v["sug"], v["wk"], v["governa"]])
    if r["tampa"]:
        linhas += [["Tampa", "inferior x", r["tampa"]["As_x"], r["tampa"]["sug_x"], None, "resistência"],
                   ["Tampa", "inferior y", r["tampa"]["As_y"], r["tampa"]["sug_y"], None, "resistência"]]
    avisos = ["Vãos a e b medidos entre eixos das paredes. Paredes engastadas entre si e no fundo; tampa apoiada.",
              "Tração direta das paredes somada por face (flexo-tração simplificada). Nos cantos, use mísulas e "
              "barras em laço; prever juntas de concretagem com mata-junta.",
              f"Limite de abertura de fissuras adotado: {float(d.get('wk_lim', 0.2)):g} mm (estanqueidade). A NBR 6118 "
              "não fixa esse valor para reservatórios — CONFERIR com o engenheiro.",
              "Reservatório elevado: as paredes funcionam também como vigas-parede apoiadas nos pilares — não verificado aqui. "
              "Cargas nos apoios: ver memorial."]
    memorial = [_sec("Resumo e cargas", {"passos": r["passos"]})] + [
        {"titulo": m["titulo"], "status": bool(m["status"]), "passos": _passos({"passos": m["passos"]})} for m in r["memorial"]]
    return _clean({"ok": r["ok"], "volume": r["volume"], "carga": r["carga_total"], "linhas": linhas,
                   "m_base": {k: P["m_base"] for k, P in r["paredes"].items()},
                   "geo": {"a": float(d["a"]), "b": float(d["b"]), "H": float(d["H"]), "Ha": float(d["H_agua"]),
                           "hp": float(d["hp"]), "hf": float(d["hf"]), "tampa": tampa},
                   "memorial": memorial, "avisos": avisos})


# ------------------------------------------------------------------ MURO DE ARRIMO
def muro(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    delta = float(d.get("delta", 0)) or None
    r = muro_flexao(float(d["H"]), float(d["hs"]), float(d["t_topo"]), float(d["t_base"]), float(d["ponta"]),
                    float(d["talao"]), float(d["gamma_s"]), float(d["phi_s"]), float(d.get("q", 0)), float(d["sigma_adm"]),
                    c, s, delta_base=delta, h_frente=float(d.get("h_frente", 0)), cobrimento=float(d.get("cobrimento", 0.04)))
    avisos = ["Empuxo ativo de Rankine com terrapleno horizontal, solo sem coesão e SEM água: drenagem (barbacãs, "
              "dreno de areia/geotêxtil) é obrigatória. Com água ou talude inclinado, o empuxo cresce muito.",
              "Fatores de segurança mínimos usuais (tombamento 2,0; deslizamento 1,5) — CONFERIR na NBR 11682:2009 "
              "(em revisão). Estabilidade global (círculo de ruptura) não verificada aqui.",
              "Passivo na frente da ponta reduzido a 50 %; use 0 se o solo da frente puder ser escavado."]
    if r["FS_desl"] < 1.5:
        avisos.append("Deslizamento não atende: aumente o talão, crie um dente (chave de cisalhamento) sob a base "
                      "ou confirme um atrito base–solo maior com o geotécnico.")
    if abs(r["e"]) > r["B"] / 6:
        avisos.append("Resultante fora do núcleo central: parte da base descola do solo.")
    sec = lambda t, p, ok: {"titulo": t, "status": bool(ok), "passos": _passos({"passos": p})}
    return _clean({"ok": r["ok"], "ok_geo": r["ok_geo"], "ok_est": r["ok_est"], "B": r["B"], "FS_t": r["FS_tomb"],
                   "FS_d": r["FS_desl"], "e": r["e"], "smax": r["sigma_max"], "smin": r["sigma_min"], "Lc": r["L_comprimido"],
                   "Ka": r["Ka"], "fuste": r["fuste"], "talao": r["talao"], "ponta": r["ponta"], "geo": r["geo"],
                   "h_frente": float(d.get("h_frente", 0)), "gs": float(d["gamma_s"]), "qs": float(d.get("q", 0)),
                   "memorial": [sec("Estabilidade externa", r["passos_geo"], r["ok_geo"]),
                                sec("Dimensionamento estrutural (por metro)", r["passos_est"], r["ok_est"])],
                   "avisos": avisos})


# ------------------------------------------------------------------ ELEMENTOS ESPECIAIS (BIELAS E TIRANTES)
AVISO_BT = ("Limites das bielas e nós (fcd1/fcd2/fcd3) e ângulo 0,57 ≤ tan θ ≤ 2 conforme NBR 6118:2023, 22.3 — "
            "CONFERIR a numeração e os valores na edição vigente. Ancoragem dos tirantes não verificada aqui.")


def consolo(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    Fd, a, b, h, dd = float(d["Fd"]), float(d["a"]), float(d["b"]), float(d["h"]), float(d["d"])
    Hd = float(d["Hd"]) if str(d.get("Hd", "")).strip() not in ("", "auto") else None
    tipo = d.get("tipo", "consolo")
    if tipo == "dente":
        r = dente_gerber(Fd, a, b, h, dd, c, s, Hd, float(d.get("c_apoio", 0.15)))
    else:
        r = _consolo(Fd, a, b, h, dd, c, s, Hd, float(d.get("c_apoio", 0.15)), float(d.get("larg_pilar", 0.4)))
    avisos = [AVISO_BT, "Hd padrão = 0,2·Fd quando não informado; a NBR 9062:2017 dá o valor conforme o tipo de apoio "
              "(elastômero, chapa, junta seca…) — CONFERIR.",
              "Tirante ancorado na extremidade com barra transversal soldada ou laço; costura como estribos horizontais "
              "em 2/3 de d (s ≤ 10 cm e ≤ a)."]
    if r["tipo"] == "muito curto":
        avisos[0] = ("a/d < 0,5: consolo muito curto pelo modelo de atrito-cisalhamento (NBR 9062:2017): As,tir, costura "
                     "≥ 50 %, μ = 1,4 (concreto monolítico) e τwu — CONFERIR coeficientes na norma.")
    elif r["tipo"] != "curto":
        avisos.append(f"a/d = {r['a_d']:.2f}: consolo {r['tipo']} (a/d > 1): dimensionar como viga em balanço.")
    out = {"ok": r["ok"], "tipo_el": tipo, "classe": r["tipo"], "a_d": r["a_d"], "z": r["z"], "theta": r["theta"], "T": r["T"],
           "As": r["As"], "barras": r["barras"], "As_cost": r["As_cost"], "costura": r["costura"], "s_apoio": r["s_apoio"],
           "s_biela": r["s_biela"], "fcd3": r["fcd3"], "Hd": r["Hd"], "geo": {"a": a, "h": h, "d": dd, "c": float(d.get("c_apoio", 0.15))},
           "memorial": [_sec("Dente Gerber" if tipo == "dente" else "Consolo curto", r)], "avisos": avisos}
    if tipo == "dente":
        out.update({"As_susp": r["As_susp"], "suspensao": r["suspensao"]})
    if r["tipo"] == "muito curto":
        out.update({"tau_wd": r["tau_wd"], "tau_wu": r["tau_wu"], "mu": r["mu"]})
    return _clean(out)


def vigaparede(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    n_v = int(d.get("n_vaos", 1) or 1)
    if n_v > 1:
        r = viga_parede_continua(float(d["p"]), [float(d["l"])] * n_v, float(d["h"]), float(d["b"]), c, s,
                                 float(d.get("c_apoio", 0.3)), float(d.get("p_inf", 0)), mef=True)
        avisos = [AVISO_BT, f"Viga-parede contínua com {n_v} vãos iguais: momentos de viga contínua elástica e braço z de "
                  "Leonhardt & Mönnig (CEB-FIP 1978) para vigas-parede contínuas — CONFERIR; z por elementos finitos de "
                  "chapa no memorial como conferência.",
                  "Armadura sobre os apoios internos distribuída entre 0,2h e 0,8h da altura; tirantes do vão inteiros "
                  "até os apoios; malha nas duas faces; apoios e cargas concentradas exigem verificação local."]
        if r["tipo"].startswith("viga comum"):
            avisos.append("l/h ≥ 3: não é viga-parede contínua — use a aba Viga.")
        return _clean({"ok": r["ok"], "continua": True, "tipo": r["tipo"], "vaos": r["vaos"], "apoios": r["apoios"],
                       "malha": r["malha"], "x": r["x"], "M": r["M"], "xs": r["xs"], "fcd1": r["fcd1"], "fcd3": r["fcd3"],
                       "geo": {"l": float(d["l"]), "h": float(d["h"]), "c": float(d.get("c_apoio", 0.3)), "n": n_v},
                       "memorial": [_sec("Viga-parede contínua", r)], "avisos": avisos})
    r = viga_parede(float(d["p"]), float(d["l"]), float(d["h"]), float(d["b"]), c, s, float(d.get("c_apoio", 0.3)),
                    float(d.get("p_inf", 0)), mef=True)
    avisos = [AVISO_BT, "Viga-parede biapoiada com carga uniforme. Braço z e faixa do tirante por Leonhardt & Mönnig; "
              "o z por elementos finitos (chapa elástica) aparece no memorial como conferência.",
              "Tirante inteiro até os apoios, ancorado além da face (laço ou gancho horizontal); malha nas duas faces; "
              "apoios e cargas concentradas exigem verificação local."]
    if r["l_h"] >= 2:
        avisos.append("l/h ≥ 2: não é viga-parede — use a aba Viga.")
    return _clean({"ok": r["ok"], "tipo": r["tipo"], "l_h": r["l_h"], "z": r["z"], "z_mef": r["z_mef"], "faixa": r["faixa"],
                   "M": r["M"], "T": r["T"], "As": r["As"], "barras": r["barras"], "R": r["R"], "s_apoio": r["s_apoio"],
                   "s_biela": r["s_biela"], "fcd3": r["fcd3"], "malha": r["malha"], "theta": r["theta"],
                   "geo": {"l": float(d["l"]), "h": float(d["h"]), "c": float(d.get("c_apoio", 0.3))},
                   "memorial": [_sec("Viga-parede", r)], "avisos": avisos})


# ------------------------------------------------------------------ EDIFÍCIO 3D
def _irregular(d: dict):
    """Textos da planta irregular. Pilar "i.j" como no desenho (1 = primeiro eixo)."""
    import re
    secoes, sem_viga, sem_laje = {}, [], []
    for linha in re.split(r"[;\n]+", str(d.get("pilares_tab", ""))):
        if not linha.strip():
            continue
        m = re.fullmatch(r"\s*P?(\d+)\.(\d+)\s+(?:(sem)|(\d+(?:[.,]\d+)?)\s*[xX×]\s*(\d+(?:[.,]\d+)?))\s*", linha)
        if not m:
            raise ValueError(f"Pilar não entendido: “{linha.strip()}”. Use 1.1 20x80 ou 2.2 sem.")
        chave = (int(m[1]) - 1, int(m[2]) - 1)
        secoes[chave] = None if m[3] else tuple(float(v.replace(",", ".")) / 100 for v in (m[4], m[5]))
        if secoes[chave] and min(secoes[chave]) < 0.14:
            raise ValueError(f"Pilar {m[1]}.{m[2]}: menor dimensão abaixo de 14 cm (NBR 6118, 13.2.3).")
    for item in re.split(r"[;\n]+", str(d.get("sem_viga", ""))):
        if not item.strip():
            continue
        m = re.fullmatch(r"\s*([XxYy])\s*(\d+)\.(\d+)\s*", item)
        if not m:
            raise ValueError(f"Viga não entendida: “{item.strip()}”. Use X 1.2 ou Y 3.1.")
        sem_viga.append((m[1].upper(), int(m[2]) - 1, int(m[3]) - 1))
    for item in re.split(r"[;\n]+", str(d.get("sem_laje", ""))):
        if not item.strip():
            continue
        m = re.fullmatch(r"\s*(\d+)\.(\d+)\s*", item)
        if not m:
            raise ValueError(f"Painel não entendido: “{item.strip()}”. Use 3.2.")
        sem_laje.append((int(m[1]) - 1, int(m[2]) - 1))
    return {"secoes_pilar": secoes, "sem_viga": sem_viga, "sem_laje": sem_laje}


def edificio(d: dict) -> dict:
    c = Concrete(float(d["fck"]))
    vx, vy = [float(v) for v in d["vx"]], [float(v) for v in d["vy"]]
    if not vx or not vy or min(vx + vy) <= 0:
        raise ValueError("Informe os vãos em X e em Y (positivos).")
    r = _edificio(vx, vy, int(d["n_pav"]), float(d["pe_direito"]), (float(d["pbx"]), float(d["pby"])),
                  (float(d["vb"]), float(d["vh"])), float(d["tl"]), c, float(d.get("g_rev", 1)), float(d.get("q", 2)),
                  float(d.get("parede", 0)), float(d["V0"]), float(d["Ca_x"]), float(d["Ca_y"]), int(d["categoria"]),
                  int(d.get("grupo", 2)), d.get("uso", "residencial"), dimensionar=str(d.get("dim", "sim")) == "sim",
                  cobrimento_viga=float(d.get("cob_v", 0.03)), cobrimento_pilar=float(d.get("cob_p", 0.03)), **_irregular(d))
    avisos = ["Malha ortogonal, pilares engastados na fundação (pilar-parede como barra; núcleo em U/L não é peça única); "
              "lajes como diafragma rígido. Cargas das lajes pelas áreas a 45° (carga uniforme equivalente nas vigas).",
              "Vento com excentricidade ±7,5 % da dimensão (torção), desaprumo global e regra dos 30 % — CONFERIR "
              "na NBR 6123:2023 e na NBR 6118:2023 (11.3.3.4.1). V0 e Ca são entradas.",
              "Use os esforços na base para as abas Sapata/Bloco (serviço: G + Q ± W) e os de cálculo nas abas Pilar e Viga. "
              "Análise linear (com γz); pilares e vigas ainda precisam ser dimensionados um a um."]
    if r["irregular"]:
        avisos.append("Planta irregular: vento calculado sobre o retângulo envolvente; carga de lado sem viga redistribuída "
                      "aos lados com viga (verifique a laje); torção nas vigas não é dimensionada.")
    for d_ in ("X", "Y"):
        if r["gz"][d_] > 1.3:
            avisos.append(f"γz em {d_} acima de 1,3: enrijeça a estrutura (pilares maiores, pilares-parede) antes de prosseguir.")
    memorial = [_sec("Análise global do edifício", r),
                {"titulo": "Esforços na base dos pilares", "status": True,
                 "passos": [[p["id"], f"G {p['Nk_G']:.0f} · Q {p['Nk_Q']:.0f} · ±W {p['Nk_W']:.0f} kN (serviço)",
                             p["Nd_max"], "kN (Nd máx.)", f"Mxd {p['Mxd_base']:.0f} · Myd {p['Myd_base']:.0f} kN·m"]
                            for p in r["pilares"]]}]
    vig = sorted(r["vigas_1"], key=lambda v: -max(v["Md_pos"], -v["Md_neg"]))[:6]
    csv = "pilar;x (m);y (m);N_G (kN);N_Q (kN);N_W ± (kN);M_W (kN.m);Nd max (kN);Nd min (kN);Mxd base (kN.m);Myd base (kN.m)\n" + \
        "\n".join(f"{p['id']};{p['x']:.2f};{p['y']:.2f};{p['Nk_G']:.1f};{p['Nk_Q']:.1f};{p['Nk_W']:.1f};{p['Mk_W']:.1f};"
                  f"{p['Nd_max']:.1f};{p['Nd_min']:.1f};{p['Mxd_base']:.1f};{p['Myd_base']:.1f}" for p in r["pilares"])
    dim = r.get("dim")
    if dim:
        avisos.append("Dimensionamento automático: pilares por lance de 2 pavimentos (o de baixo governa), triagem de 2 "
                      "combinações por lance (maior N e maior momento), arranjo com barras a ≤ 40 cm; vigas retangulares "
                      "bw × h (sem mesa colaborante), envoltória de todas as combinações. Ancoragem, decalagem, "
                      "fissuração e flecha das vigas: conferir na aba Viga.")
        memorial.append({"titulo": "Dimensionamento dos pilares", "status": all(p["ok"] for p in dim["pilares"]),
                         "passos": [[f"{p['id']} (pav. {p['lance']})", f"Nd {p['Nd']:.0f} kN · {p['combo']}",
                                     p["As"] if p["As"] is not None else "—", f"cm² → {p['arranjo']}", p["governa"]]
                                    for p in dim["pilares"]]})
        memorial.append({"titulo": "Dimensionamento das vigas", "status": all(v["ok"] for v in dim["vigas"]),
                         "passos": [[v["id"], f"Md+ {v['Md_pos']:.0f} · Md− {v['Md_neg']:.0f} kN·m · Vd {v['Vd']:.0f} kN",
                                     v["As_pos"], f"cm² (inf.) · {v['As_neg']:.2f} cm² (sup.) · {v['estribos']}",
                                     "atende" if v["ok"] else "REVER SEÇÃO"] for v in dim["vigas"]]})
        csv += "\n\nPILARES\npilar;lance;Nd (kN);As (cm2);arranjo;taxa (%);governa\n" + "\n".join(
            f"{p['id']};{p['lance']};{p['Nd']:.1f};{(p['As'] or 0):.2f};{p['arranjo']};{(p['taxa'] or 0):.2f};{p['governa']}"
            for p in dim["pilares"])
        csv += "\n\nVIGAS\nviga;pav;vão (m);Md+ (kN.m);Md- (kN.m);Vd (kN);As inf (cm2);As sup (cm2);estribos\n" + "\n".join(
            f"{v['id']};{v['pav']};{v['L']:.2f};{v['Md_pos']:.1f};{v['Md_neg']:.1f};{v['Vd']:.1f};{v['As_pos']:.2f};{v['As_neg']:.2f};{v['estribos']}"
            for v in dim["vigas"])
    dxf, det_v, det_p = None, [], []
    if dim:
        itens = []
        for v in dim.pop("detalhe_vigas", []):
            dv = v["det"]
            if "erro" in dv:
                det_v.append({"id": v["titulo"], "ok": False, "erro": dv["erro"]})
                continue
            itens.append(("viga", dv, f"{v['titulo']} - {float(d['vb']) * 100:.0f}x{float(d['vh']) * 100:.0f}"))
            det_v.append({"id": v["titulo"], "ok": dv["ok"], "peso": dv["peso_total"], "vaos": len(dv["vaos"]),
                          "pos": " · ".join(f"{p['pos']}: {p['n']} φ{p['phi']:g}" for p in dv["posicoes"] if p["tipo"] in ("positiva", "negativa")),
                          "avisos": dv["avisos"]})
        grupos = {}
        for p in dim["pilares"]:
            if not p.get("phi"):
                continue
            k = (p["bx"], p["by"], p["nx"], p["ny"], p["phi"], p["n_pav"], p["tracao"])
            grupos.setdefault(k, []).append(f"{p['id']} ({p['lance']})")
        for (bx, by, nx_, ny_, phi, npv, tr), ids in grupos.items():
            dp = detalhar_pilar(bx, by, nx_, ny_, phi, float(d["pe_direito"]), c, Steel(), float(d.get("cob_p", 0.03)),
                                npv, float(d["vh"]), tracionado=tr)
            titulo = ", ".join(ids[:6]) + (f" e mais {len(ids) - 6}" if len(ids) > 6 else "")
            itens.append(("pilar", dp, titulo))
            det_p.append({"id": titulo, "secao": f"{bx * 100:.0f}×{by * 100:.0f}", "arranjo": f"{dp['posicoes'][0]['n']} φ{phi:g}",
                          "estribos": dp["posicoes"][1]["texto"], "peso": dp["peso_total"], "n": len(ids)})
        if itens:
            dxf = conjunto_dxf(itens)
        if any(not v["ok"] for v in det_v):
            avisos.append("Detalhamento: há vigas que não atendem ou não couberam na seção — veja a tabela de vigas detalhadas.")
    return _clean({"ok": r["ok"], "dxf": dxf, "det_vigas": det_v, "det_pilares": det_p, "dim": dim, "gz": r["gz"], "amp": r["amp"], "regra": r["regra"], "topo": {k: v * 1e3 for k, v in r["topo"].items()},
                   "entre": {k: v * 1e3 for k, v in r["entre"].items()}, "lim_topo": r["lim_topo"] * 1e3,
                   "lim_entre": r["lim_entre"] * 1e3, "pilares": r["pilares"], "vigas": vig,
                   "perfil": {k: [x * 1e3 for x in v] for k, v in r["perfil"].items()}, "xs": r["xs"], "ys": r["ys"], "vigas_planta": r["vigas_planta"],
                   "n_pav": r["n_pav"], "hp": r["pe_direito"], "Fx": sum(r["Fx"]), "Fy": sum(r["Fy"]), "P_G": r["P_G"],
                   "csv": csv.replace(".", ","), "memorial": memorial, "avisos": avisos})


# ------------------------------------------------------------------ LAJES NERVURADA E PROTENDIDA
def nervurada(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    tipo = d.get("tipo", "bi")
    bordas = (d["b0"], d["b1"], d["b2"], d["b3"]) if tipo == "bi" else (d["b0"], d["b1"], "livre", "livre")
    r = laje_nervurada(float(d["lx"]), float(d["ly"]), tipo, float(d["s_eixo"]), float(d["bw"]), float(d["h"]),
                       float(d["hf"]), c, s, bordas, float(d.get("g_rev", 1)), float(d.get("q", 2)),
                       float(d.get("enchimento", 0)), d.get("uso", "residencial"), float(d.get("cobrimento", 0.025)))
    avisos = ["Limites de mesa e nervura (13.2.4.2) e critérios por espaçamento (14.7.7) — CONFERIR na NBR 6118:2023.",
              "Bidirecional: placa equivalente de mesma inércia por metro (rigidez à torção da grelha desprezada no "
              "equivalente isótropo). Unidirecional: nervura isolada com os apoios das pontas."]
    if r["macicar"]:
        avisos.append("Momento negativo alto para a nervura sozinha: maciçar a faixa junto ao apoio.")
    if not r["ok_geo"]:
        avisos.append("Mesa ou nervura abaixo do mínimo geométrico.")
    return _clean({"ok": r["ok"], "classe": r["classe"], "pp": r["pp"], "h_eq": r["h_eq"], "Md_pos": r["Md_pos"],
                   "Md_neg": r["Md_neg"], "Vd": r["Vd"], "As_pos": r["As_pos"], "barras_pos": r["barras_pos"],
                   "As_neg": r["As_neg"], "macicar": r["macicar"], "ok_v": r["ok_v"], "cort": r["cort"]["criterio"],
                   "flecha": r["flecha"]["a_total_mm"], "flecha_lim": r["flecha"]["lim_mm"], "consumo": r["consumo"],
                   "geo": {"s": float(d["s_eixo"]), "bw": float(d["bw"]), "h": float(d["h"]), "hf": float(d["hf"])},
                   "memorial": [_sec("Laje nervurada " + ("bidirecional" if tipo == "bi" else "unidirecional"), r)],
                   "avisos": avisos})


def protendida(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    vaos = [float(v) for v in d["vaos"]]
    if not vaos or min(vaos) <= 0 or len(vaos) > 6:
        raise ValueError("Informe de 1 a 6 vãos positivos.")
    r = faixa_protendida(vaos, float(d["h"]), c, s, float(d.get("g_rev", 1)), float(d.get("q", 2)), d.get("cordoalha", "12,7"),
                         float(d.get("perdas", 15)) / 100, float(d.get("k_bal", 80)) / 100, uso=d.get("uso", "residencial"))
    avisos = ["Faixa de 1 m sobre apoios lineares (vigas ou faixa de pilares), cabo parabólico, pós-tração com cordoalha "
              "engraxada (não aderente). Perdas totais estimadas — em projeto executivo calcular atrito, cravação, "
              "retração, fluência e relaxação.",
              "σpi, critérios de tensão em serviço, Δσp de cabos não aderentes, γp dos hiperestáticos e armadura mínima "
              "passiva — CONFERIR na NBR 6118:2023. Laje lisa: verificar punção nos pilares (aba Punção) com a protensão.",
              "Ancoragens nas extremidades: prever armadura de fretagem; zonas de ancoragem não verificadas aqui."]
    return _clean({"ok": r["ok"], "n_por_m": r["n_por_m"], "esp": r["esp"], "P": r["P"], "Pm": r["Pm"], "g": r["g"],
                   "wb": max(r["wb"]), "tr_max": r["tr_max"], "comp_max": r["comp_max"], "fct": r["fct"],
                   "Md_pos": r["Md_pos"], "Md_neg": r["Md_neg"], "As_pos": r["As_pos"], "As_neg": r["As_neg"],
                   "flecha": r["flecha"], "flecha_lim": r["flecha_lim"], "x": r["x"], "e": r["e"], "MG": r["MG"],
                   "MB": r["MB"], "apoios": r["xs_apoios"], "h": float(d["h"]),
                   "memorial": [_sec("Faixa de laje protendida", r)], "avisos": avisos})


# ------------------------------------------------------------------ GALPÃO EM AÇO
ACOS = {"A572": (345.0, 450.0, "ASTM A572 Gr.50"), "A36": (250.0, 400.0, "ASTM A36"), "AR350": (350.0, 450.0, "AR 350")}


def galpao(d: dict) -> dict:
    fy, fu, nome = ACOS[d.get("aco", "A572")]
    aco = _st.SteelGrade(fy, fu, nome)
    col = _st.ISection(float(d["cd"]), float(d["cbf"]), float(d["ctf"]), float(d["ctw"]), d.get("tipo", "soldado"))
    vig = _st.ISection(float(d["vd"]), float(d["vbf"]), float(d["vtf"]), float(d["vtw"]), d.get("tipo", "soldado"))
    r = _galpao(float(d["L"]), float(d["H"]), float(d["incl"]), float(d["espac"]), col, vig, aco, d.get("base", "rotulada"),
                float(d.get("g_cob", 0.2)), float(d.get("q_cob", 0.25)), float(d.get("g_fech", 0.1)), float(d["V0"]),
                float(d.get("S1", 1)), int(d["categoria"]), int(d.get("grupo", 3)), float(d.get("comprimento", 40)),
                (float(d["c1"]), float(d["c2"]), float(d["c3"]), float(d["c4"])), (float(d["c5"]), float(d["c6"])),
                (0.2, -0.3), float(d.get("Ly_col", 0)) or None, float(d.get("Lb_viga", 2.5)))
    avisos = ["Coeficientes de pressão externa (cpe) são ENTRADAS: confira nas tabelas 4 (paredes) e 5 (telhados) da "
              "NBR 6123:2023 para a geometria do galpão. cpi = +0,2 e −0,3 (duas faces opostas permeáveis) — CONFERIR.",
              "Análise de 2ª ordem com forças nocionais (0,3 %) e rigidez 0,8·EI (NBR 8800 4.9.7) — CONFERIR. "
              "Almas esbeltas na compressão pela área efetiva conforme AISC 360-16 E7 (princípio da NBR 8800:2024) — CONFERIR.",
              "Não verificados aqui: terças e longarinas (perfis formados a frio, NBR 14762), ligações, placas de base, "
              "chumbadores, contraventamentos e estabilidade local de mesas em ligações."]
    for k, v in r["ver"].items():
        if "erro" in v:
            avisos.append(f"{k.capitalize()}: {v['erro']}")
    if r["desl_h"] > r["lim_h"]:
        avisos.append("Deslocamento horizontal acima do limite: aumente as colunas ou engaste as bases.")
    ver = {k: ({kk: vv for kk, vv in v.items() if kk != "passos"}) for k, v in r["ver"].items()}
    # deformada da combinação que governa a coluna
    cn = r["ver"].get("coluna", {}).get("combo") or r["combos"][0]
    rr = r["res"][cn]
    geo = []
    for bid, ids in r["pts"].items():
        n = r["modelo"].nodes
        geo.append({"id": bid, "pts": [[n[i].x, n[i].y, float(rr.displacement(i)[0]), float(rr.displacement(i)[1])] for i in ids]})
    memorial = [_sec("Pórtico de galpão — análise e deslocamentos", r)] + [
        {"titulo": f"{k.capitalize()}: {v['perfil']}", "status": v["util"] <= 1, "passos": _passos(v)} for k, v in r["ver"].items() if "util" in v]
    return _clean({"ok": r["ok"], "ver": ver, "flecha_v": r["flecha_v"], "lim_v": r["lim_v"], "desl_h": r["desl_h"],
                   "lim_h": r["lim_h"], "reac": r["reac"], "peso": r["peso_kg_m2"], "qw": r["qw"], "geo": geo, "combo_def": cn,
                   "memorial": memorial, "avisos": avisos})


# ------------------------------------------------------------------ LAJE LISA PROTENDIDA
def lajelisa(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    vx, vy = [float(v) for v in d["vx"]], [float(v) for v in d["vy"]]
    if not vx or not vy or len(vx) > 5 or len(vy) > 5 or min(vx + vy) <= 0:
        raise ValueError("Informe de 1 a 5 vãos positivos em cada direção.")
    r = laje_lisa_protendida(vx, vy, float(d["h"]), (float(d["c1"]), float(d["c2"])), c, s, float(d.get("g_rev", 1)),
                             float(d.get("q", 2)), d.get("cordoalha", "12,7"), float(d.get("perdas", 15)) / 100,
                             float(d.get("k_bal", 80)) / 100, uso=d.get("uso", "residencial"))
    resumo = []
    for dirc in ("X", "Y"):
        for faixa in ("pilar", "central"):
            for sinal, nome in ((1, "positiva (meio do vão)"), (-1, "negativa (face dos pilares)")):
                sel = [x for x in r["secoes"] if x["dir"] == dirc and x["faixa"] == faixa and ((x["secao"] == "meio") == (sinal > 0))]
                if sel:
                    w = max(sel, key=lambda x: x["As_cm2_m"])
                    resumo.append({"dir": dirc, "faixa": faixa, "tipo": nome, "As_m": w["As_cm2_m"], "Md": w["Md"], "onde":
                                   f"linha {w['linha']}, vão {w['vao']}, {w['secao']}", "sig_t": max(x["sig_t"] for x in sel)})
    pun = [p for p in r["puncao"] if p.get("interno")]
    memorial = [_sec("Laje lisa protendida — protensão, serviço e flecha", r)]
    for p in pun:
        memorial.append({"titulo": f"Punção {p['pilar']} (interno)", "status": bool(p["ok"]), "passos": _passos(p)})
    memorial.append({"titulo": "Faixas: momentos (kN·m na largura da faixa) e armadura passiva", "status": all(x["ok"] for x in r["secoes"]),
                     "passos": [[f"{x['dir']} L{x['linha']} V{x['vao']} {x['secao']} — faixa {x['faixa']} ({x['largura']:.2f} m)",
                                 f"G {x['MG']:.0f} · Q {x['MQ']:.0f} · B {x['MB']:.0f} · hip {x['Mhip']:.0f} · Md {x['Md']:.0f}",
                                 x["As_cm2_m"], f"cm²/m · {x['cabos']:.0f} cord. · σt {x['sig_t']:.2f} MPa", "14.7.8 / 17.2 — CONFERIR"]
                                for x in r["secoes"]]})
    avisos = ["Cabos concentrados em faixas sobre as linhas de pilares (X) e distribuídos (Y), cordoalha engraxada, perdas "
              "estimadas. Faixas de pilar = 0,25·ℓ para cada lado (NBR 6118, 14.7.8 — CONFERIR).",
              "Pilares como apoios pontuais sem rigidez à flexão: o momento desbalanceado na ligação laje–pilar não entra na "
              "punção; pilares de borda e canto: punção não verificada (Emenda 1:2026).",
              "σpi, tensões em serviço, Δσp de cabo não aderente, γp do hiperestático, mínimos de armadura passiva e τPd da "
              "punção — CONFERIR na NBR 6118:2023. Zonas de ancoragem e fretagem não verificadas."]
    if any(p["util"] > 1 for p in pun):
        avisos.append("Punção acima do limite: aumente a espessura, use capitel/ábaco, pilar maior ou armadura de punção (studs).")
    return _clean({"ok": r["ok"], "esp_y": r["esp_y"], "nx_cabos": r["nx_cabos"], "Pm_x": r["Pm_x"], "Pm_y": r["Pm_y"],
                   "flecha": r["flecha"], "flecha_lim": r["flecha_lim"], "g": r["g"], "wb": r["wb"], "resumo": resumo,
                   "puncao": [{k: v for k, v in p.items() if k != "passos"} for p in r["puncao"]],
                   "a": r["xs"][-1], "b": r["ys"][-1], "xs": r["xs"], "ys": r["ys"], "mapas": {"flecha": r["mapa"]["flecha"]},
                   "grade": {"x": r["mapa"]["x"], "y": r["mapa"]["y"]},
                   "memorial": memorial, "avisos": avisos})


# ------------------------------------------------------------------ LIGAÇÕES METÁLICAS
def ligacao(d: dict) -> dict:
    r = chapa_simples(float(d["Vd"]), int(d["nb"]), float(d["db"]), d["classe"], float(d["tch"]), float(d["hch"]),
                      float(d["tw"]), d["aco_ch"], d["aco_viga"], float(d["s_b"]), float(d["ev"]), float(d["eh"]),
                      float(d["perna"]), d.get("eletrodo", "E70"), str(d.get("rosca", "sim")) == "sim")
    avisos = r["avisos"] + ["Ligação flexível (rótula): a viga deve ser calculada biapoiada. Verificações da NBR 8800:2008 "
                            "(itens 6.2, 6.3, 6.5) — CONFERIR se a revisão 2024 alterou coeficientes."]
    return _clean({"ok": r["ok"], "util": r["util"], "Fb": r["Fb"], "V_chapa": r["V_chapa"], "geo": {k: float(d[k]) for k in ("nb", "db", "tch", "hch", "s_b", "ev", "eh")},
                   "memorial": [_sec("Ligação com chapa simples", r)], "avisos": avisos})


def placabase(d: dict) -> dict:
    r = placa_base(float(d["Nd"]), float(d["Md"]), float(d["Vd"]), float(d["dp"]), float(d["bfp"]), float(d["Np"]),
                   float(d["Bp"]), float(d["fck"]), d.get("aco_placa", "A36"), int(d["nch"]), float(d["dch"]),
                   d["chumbador"], float(d["fch"]) if str(d.get("fch", "")).strip() not in ("", "0", "0.0") else None,
                   float(d.get("A2A1", 1) or 1))
    return _clean({"ok": r["ok"], "caso": r["caso"], "t_req": r["t_req"], "t_com": r["t_com"], "T": r["T"], "Y": r["Y"],
                   "sig": r["sig"], "fc": r["fc"], "inter": r["inter"], "Ft_rd": r["Ft_rd"], "Fv_rd": r["Fv_rd"],
                   "geo": {k: float(d[k]) for k in ("dp", "bfp", "Np", "Bp")},
                   "memorial": [_sec("Placa de base", r)], "avisos": r["avisos"]})


# ------------------------------------------------------------------ ADENSAMENTO E RADIER
def _camadas(txt: str) -> list:
    out = []
    for linha in str(txt).strip().splitlines():
        p = linha.replace(",", ".").split()
        if not p:
            continue
        try:
            if len(p) >= 3 and p[2].lower().startswith("are"):
                out.append({"h": float(p[0]), "gamma": float(p[1]), "tipo": "areia"})
            elif len(p) >= 8 and p[2].lower().startswith("arg"):
                out.append({"h": float(p[0]), "gamma": float(p[1]), "tipo": "argila", "e0": float(p[3]), "Cc": float(p[4]),
                            "Cr": float(p[5]), "OCR": float(p[6]), "cv": float(p[7])})
            else:
                raise ValueError
        except ValueError:
            raise ValueError(f"Camada não entendida: “{linha.strip()}”. Use “2 18 areia” ou "
                             "“6 16 argila e0 Cc Cr OCR cv”.") from None
    if not out:
        raise ValueError("Informe as camadas do perfil.")
    return out


def adensamento(d: dict) -> dict:
    cam = _camadas(d["camadas"])
    for c_ in cam:
        c_["drenagem"] = d.get("drenagem", "dupla")
    r = recalque_adensamento(float(d["B"]), float(d["L"]), float(d["q"]), float(d["Df"]), cam, float(d.get("NA", 0)),
                             tempos=(0.25, 0.5, 1, 2, 3, 5, 10, 20, 50))
    lim = float(d.get("lim", 0) or 0)
    ok = (r["total"] <= lim) if lim else True
    avisos = ["Adensamento primário unidimensional (Terzaghi), acréscimo de tensão sob o centro (Boussinesq, carga flexível). "
              "Parâmetros (e0, Cc, Cr, σ'p/OCR, cv) devem vir de ensaios de adensamento (oedométrico).",
              "Não inclui recalque imediato nem compressão secundária (fluência). Para areias use a aba Recalque (Schmertmann)."]
    return _clean({"ok": ok, "total": r["total"], "lim": lim, "camadas": r["camadas"], "tempos": r["tempos"], "q_liq": r["q_liq"],
                   "memorial": [_sec("Recalque por adensamento", r, ok)], "avisos": avisos})


def _pilares_radier(txt: str) -> list:
    out = []
    for k, linha in enumerate(str(txt).strip().splitlines()):
        p = linha.replace(",", ".").split()
        if not p:
            continue
        if len(p) != 6:
            raise ValueError(f"Pilar não entendido: “{linha.strip()}”. Use: x y c1 c2 G Q (m, m, cm, cm, kN, kN).")
        x, y, c1, c2, G, Q = (float(v) for v in p)
        out.append({"id": f"P{k + 1}", "x": x, "y": y, "c1": c1 / 100, "c2": c2 / 100, "G": G, "Q": Q})
    if not out:
        raise ValueError("Informe os pilares.")
    return out


def radier(d: dict) -> dict:
    c, s = Concrete(float(d["fck"])), Steel()
    pil = _pilares_radier(d["pilares_txt"])
    r = _radier(float(d["Lx"]), float(d["Ly"]), float(d["h"]), pil, float(d["k"]), float(d["sigma_adm"]), c, s,
                float(d.get("cobrimento", 0.04)))
    memorial = [_sec("Radier sobre base elástica", r)]
    for titulo, rr in r["memo"]:
        memorial.append(_sec(titulo, rr))
    for p in r["puncao"]:
        if p.get("interno"):
            memorial.append({"titulo": f"Punção {p['pilar']}", "status": bool(p["ok"]), "passos": _passos(p)})
    return _clean({"ok": r["ok"], "pmax": r["pmax"], "pmin": r["pmin"], "wmax": r["wmax"], "wmin": r["wmin"],
                   "distorcao": r["distorcao"], "arm": r["arm"], "sigma_adm": float(d["sigma_adm"]),
                   "puncao": [{k: v for k, v in p.items() if k != "passos"} for p in r["puncao"]],
                   "a": float(d["Lx"]), "b": float(d["Ly"]), "pilares": pil,
                   "mapas": {"pressao": r["mapa"]["pressao"], "mx": r["mapa"]["mx"]},
                   "memorial": memorial, "avisos": r["avisos"]})


def _virgula(o):
    """Bitolas no padrão brasileiro: φ6,3 / φ12,5."""
    import re
    if isinstance(o, dict):
        return {k: _virgula(v) for k, v in o.items()}
    if isinstance(o, list):
        return [_virgula(v) for v in o]
    if isinstance(o, str):
        return re.sub(r"φ(\d+)\.(\d)", r"φ\1,\2", o)
    return o


def run(nome: str, payload: str) -> str:
    try:
        fn = {"viga": viga, "pilar": pilar, "laje": laje, "puncao": puncao,
              "sapata": sapata, "bloco": bloco, "estaca": estaca, "vento": vento,
              "escada": escada, "reservatorio": reservatorio,
              "divisa": divisa, "associada": associada, "recalque": recalque, "muro": muro,
              "consolo": consolo, "vigaparede": vigaparede, "edificio": edificio,
              "nervurada": nervurada, "protendida": protendida, "galpao": galpao, "terca": terca, "tesoura": tesoura,
              "lajelisa": lajelisa, "ligacao": ligacao, "placabase": placabase, "adensamento": adensamento,
              "radier": radier}[nome]
        return json.dumps(_virgula(fn(json.loads(payload))), ensure_ascii=False)
    except Exception as exc:     # mensagem legível na página
        return json.dumps({"ok": False, "erro": f"{type(exc).__name__}: {exc}"}, ensure_ascii=False)
