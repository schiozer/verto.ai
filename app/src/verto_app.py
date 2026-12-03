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
from verto_struct.design.materials import BITOLAS, Concrete, Steel, bar_area, choose_bars
from verto_struct.design.section import RCSection
from verto_struct.design.slab import armadura_laje, puncao_pilar_interno

PSI = {"residencial": (0.5, 0.4, 0.3), "comercial": (0.7, 0.6, 0.4), "biblioteca": (0.8, 0.7, 0.6)}


def _num(v):
    if isinstance(v, (np.floating, np.integer)):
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
    return _clean({"ok": ok_geral, "d": dd, "vaos": vaos_out, "apoios": apoios_out,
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
        fn = {"viga": viga, "pilar": pilar, "laje": laje, "puncao": puncao}[nome]
        return json.dumps(_virgula(fn(json.loads(payload))), ensure_ascii=False)
    except Exception as exc:     # mensagem legível na página
        return json.dumps({"ok": False, "erro": f"{type(exc).__name__}: {exc}"}, ensure_ascii=False)
