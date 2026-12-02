"""Exemplo integrado (Etapa 4): laje (MEF) → carga real na viga → pórtico (rigidez direta) → combinações →
dimensionamento da viga (flexão, cortante, fissuração, flecha) e do pilar (2ª ordem local, flexão oblíqua).

Valores ilustrativos de um pavimento residencial; o engenheiro responsável define ações, coeficientes e CAA.
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

import numpy as np

from verto_struct import Material, Model, Section, assert_all, solve
from verto_struct.design import report as rep
from verto_struct.design.beam import cortante_modelo1, estribos, fissuracao, flecha, flexao_retangular
from verto_struct.design.column import pilar_retangular
from verto_struct.design.combos import Action, elu_normais, els
from verto_struct.design.materials import Concrete, Steel, choose_bars
from verto_struct.design.slab import armadura_laje
from verto_struct.fem.mesh import rectangle
from verto_struct.fem.plate import PlateModel, assert_plate, wood_armer

out = pathlib.Path(__file__).parent / "saida"
out.mkdir(exist_ok=True)
conc, aco = Concrete(30), Steel()
a, b, h_laje = 6.0, 4.5, 0.12

# ---------------------------------------------------------------- 1) laje L1 por caso de carga
def laje(q):
    p = PlateModel(rectangle(a, b, 24, 18), conc.Ecs, 0.2, h_laje, "L1")
    p.rectangular_edges("engastada", "apoiada", "apoiada", "apoiada")
    p.pressure(q)
    r = p.solve()
    assert_plate(r)
    return p, r

cargas_laje = {"G": 25 * h_laje + 1.0 + 0.5, "Q": 1.5}     # PP + revestimento + forro ; sobrecarga residencial (NBR 6120)
lajes = {k: laje(q) for k, q in cargas_laje.items()}

# ---------------------------------------------------------------- 2) pórtico da viga V1 (borda y = 0, 6 m) com P1 e P2
m = Model("Pórtico V1 / P1 / P2")
Ec = Material("C30 (Ecs)", conc.Ecs)
viga_sec, pilar_sec = Section.rectangle(0.20, 0.50), Section.rectangle(0.20, 0.40)   # pilar: h = 0,40 no plano do pórtico
m.node("P1b", 0, 0); m.node("P1t", 0, 2.9); m.node("P2t", a, 2.9); m.node("P2b", a, 0)
m.element("P1", "P1b", "P1t", Ec, pilar_sec)
m.element("V1", "P1t", "P2t", Ec, viga_sec)
m.element("P2", "P2b", "P2t", Ec, pilar_sec)
m.fixed("P1b"); m.fixed("P2b")
m.load_element("V1", qy=-25 * 0.20 * 0.50, system="global", case="G")              # peso próprio da viga
m.load_element("V1", qy=-1.9 * 2.7 * 2.0 / 2.0 * 1.0, system="global", case="G")   # alvenaria sobre a viga (ilustrativo)
for caso, (p, r) in lajes.items():                                                  # reação exata da laje -> trapézios
    X, Y = p.mesh.nodes.T
    ed = r.edge_distribution(np.flatnonzero(np.isclose(Y, 0.0)), (0, -1))
    xs = p.mesh.nodes[ed["nodes"], 0]
    order = np.argsort(xs)
    xs, rr = xs[order], ed["r"][order]
    for x0, x1, r0, r1 in zip(xs[:-1], xs[1:], rr[:-1], rr[1:]):
        m.load_element("V1", qy=-r0, qy2=-r1, a=x0, b=x1, system="global", case=caso)
for n in ("P1t", "P2t"):                                                            # pavimentos superiores (ilustrativo)
    m.load_node(n, Fy=-180.0, case="G")
    m.load_node(n, Fy=-40.0, case="Q")
m.load_node("P1t", Fx=8.0, case="W")                                                # vento (ilustrativo)

acoes = [Action("G", "G"), Action("Q", "Q", "residencial"), Action("W", "Q", "vento")]
elu, sls = elu_normais(acoes), els(acoes)
res_elu = {k: solve(m, factors=f) for k, f in elu.items()}
for r in res_elu.values():
    assert_all(r)
qp = solve(m, factors=sls["ELS quase permanente"]); assert_all(qp)
freq = solve(m, factors=sls["ELS frequente — principal Q"]); assert_all(freq)

# ---------------------------------------------------------------- 3) viga V1
V = lambda r: r.elements["V1"]
Mpos = max(V(r).extremes()["M"]["max"] for r in res_elu.values())
Mneg = min(V(r).extremes()["M"]["min"] for r in res_elu.values())
Vmax = max(max(abs(V(r).V(0.0)), abs(V(r).V(a))) for r in res_elu.values())
bw, hv, d = 0.20, 0.50, 0.45
fpos = flexao_retangular(Mpos, bw, hv, d, conc, aco)
fneg = flexao_retangular(-Mneg, bw, hv, d, conc, aco)
ct = cortante_modelo1(Vmax, bw, d, conc, aco)
est = estribos(ct["Asw_s"], ct["s_max"])
n, phi, As_ef = choose_bars(fpos["As"], phis=(12.5, 16.0, 20.0))[0]
fis = fissuracao(V(freq).extremes()["M"]["max"], bw, hv, d, As_ef, phi, conc, aco, caa=2)
a_el = -V(qp).extremes()["v"]["min"]
fl = flecha(a_el, V(qp).extremes()["M"]["max"], bw, hv, d, As_ef, conc, aco, vao=a)

# ---------------------------------------------------------------- 4) pilar P1 (envoltória das combinações)
def pilar_esforcos(r):
    e = r.elements["P1"]
    return e.N(0.0) * -1, e.M(0.0), e.M(e.L)          # N > 0 compressão; momentos base e topo
crit = max(res_elu.values(), key=lambda r: pilar_esforcos(r)[0])
Nd, Mb, Mt = pilar_esforcos(crit)
pil = pilar_retangular(Nd, 0.20, 0.40, 2.9, 2.9, conc, aco, Mx_topo=Mt, Mx_base=-Mb, n_x=2, n_y=3)

# ---------------------------------------------------------------- 5) laje: armaduras (Wood-Armer, ELU = 1,4·(G+Q))
pG, rG = lajes["G"]; _, rQ = lajes["Q"]
ndG, ndQ = rG.nodal(), rQ.nodal()
wa = wood_armer(*(1.4 * (ndG[k] + ndQ[k]) for k in ("mx", "my", "mxy")))
X, Y = pG.mesh.nodes.T
edG = rG.edge_distribution(np.flatnonzero(np.isclose(X, 0)), (-1, 0))
edQ = rQ.edge_distribution(np.flatnonzero(np.isclose(X, 0)), (-1, 0))
m_eng = 1.4 * (edG["m"] + edQ["m"])[1:-1].min()
lx_pos = armadura_laje(wa["mx_inf"].max(), h_laje, 0.09, conc, aco, "positiva_bidirecional")
ly_pos = armadura_laje(wa["my_inf"].max(), h_laje, 0.08, conc, aco, "positiva_bidirecional")
neg = armadura_laje(m_eng, h_laje, 0.09, conc, aco, "negativa")

# ---------------------------------------------------------------- 6) memorial
sec = [rep.secao("Materiais", {"passos": conc.steps(), "ok": True}, {"Concreto": conc.name, "Aço": aco.name}),
       "## Combinações\n" + "\n".join(f"- {k}: {v}" for k, v in {**elu, **sls}.items()) + "\n",
       rep.secao("Viga V1 — flexão positiva", fpos, {"Md": f"{Mpos:.1f} kN·m", "Armadura": f"{n} φ{phi:g} ({As_ef*1e4:.2f} cm²)"}),
       rep.secao("Viga V1 — flexão negativa (apoios)", fneg, {"Md": f"{Mneg:.1f} kN·m"}),
       rep.secao("Viga V1 — cortante (modelo I)", ct, {"Vsd": f"{Vmax:.1f} kN", "Estribos": est["texto"]}),
       rep.secao("Viga V1 — abertura de fissuras (frequente)", fis),
       rep.secao("Viga V1 — flecha (quase permanente)", fl, {"Flecha elástica (Ic, Ecs)": f"{a_el*1e3:.2f} mm"}),
       rep.secao("Pilar P1 (20×40)", pil, {"Nd": f"{Nd:.0f} kN", "Arranjo": pil["arranjo"],
                                         "Situação que governa": pil["governa"]}),
       rep.secao("Laje L1 — armadura positiva x (Wood-Armer)", lx_pos, {"Sugestão": lx_pos["sugestao"]}),
       rep.secao("Laje L1 — armadura positiva y (Wood-Armer)", ly_pos, {"Sugestão": ly_pos["sugestao"]}),
       rep.secao("Laje L1 — armadura negativa no engaste (pelas reações)", neg,
                 {"md": f"{m_eng:.1f} kN·m/m", "Sugestão": neg["sugestao"]})]
txt = rep.memorial("Dimensionamento — pavimento tipo (exemplo integrado)", sec)
(out / "memorial_dimensionamento.md").write_text(txt, encoding="utf-8")
print(f"Viga: M+ {Mpos:.1f}, M- {Mneg:.1f} kN·m, V {Vmax:.1f} kN → As+ {fpos['As_cm2']:.2f} cm² ({n}φ{phi:g}), "
      f"As- {fneg['As_cm2']:.2f} cm², {est['texto']}, wk {fis['wk_mm']:.3f} mm, flecha {fl['a_total_mm']:.1f}/"
      f"{fl['lim_mm']:.1f} mm")
print(f"Pilar P1: Nd {Nd:.0f} kN → {pil['arranjo']} ({pil['As_cm2']:.2f} cm²), governa: {pil['governa']}")
print(f"Laje: x+ {lx_pos['sugestao']}, y+ {ly_pos['sugestao']}, engaste {neg['sugestao']} (md {m_eng:.1f})")
