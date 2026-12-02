"""Memorial de cálculo em Markdown com rastreabilidade (entradas → hipóteses → resultados → verificações)."""
from __future__ import annotations

import datetime as _dt
import hashlib
import platform

import numpy as np

from . import __version__
from .solver import Result
from .verification import check_all


def _fmt(v, nd=4):
    return f"{v:.{nd}g}" if abs(v) >= 1e-12 else "0"


def model_hash(res: Result) -> str:
    m = res.model
    parts = [repr(sorted((k, n.x, n.y, tuple(n.restraints), tuple(n.springs), tuple(n.prescribed))
                         for k, n in m.nodes.items()))]
    parts += [repr(sorted((k, e.ni, e.nj, e.kind, e.material.E, e.section.A, e.section.I)
                          for k, e in m.elements.items()))]
    parts += [repr([(l.node, l.Fx, l.Fy, l.Mz, l.case) for l in m.nodal_loads])]
    parts += [repr([(l.element, l.qx, l.qy, l.qx2, l.qy2, l.a, l.b, l.system, l.case) for l in m.dist_loads])]
    parts += [repr([(l.element, l.a, l.Px, l.Py, l.Mz, l.system, l.case) for l in m.point_loads])]
    parts += [repr([(l.element, l.dT, l.dTg, l.case) for l in m.thermal_loads])]
    parts += [repr(sorted((k, e.release_i, e.release_j, e.material.alpha, e.section.h)
                          for k, e in m.elements.items()))]
    return hashlib.sha256("|".join(parts).encode()).hexdigest()[:12]


def memorial(res: Result, benchmarks: list[dict] | None = None, status: str = "ESTUDO PRELIMINAR") -> str:
    m = res.model
    L = []
    L.append(f"# Memorial de cálculo — {m.name}")
    L.append("")
    L.append(f"**Situação:** {status} — não substitui projeto assinado por engenheiro habilitado (ART).  ")
    L.append(f"**Caso/combinação:** {res.case}  ")
    L.append(f"**Análise:** {'2ª ordem P-Δ (' + str(res.iterations) + ' iterações)' if res.second_order else '1ª ordem, linear'}  ")
    L.append(f"**Data:** {_dt.datetime.now():%Y-%m-%d %H:%M} · **verto_struct** {__version__} · "
             f"Python {platform.python_version()} · NumPy {np.__version__}  ")
    L.append(f"**Hash do modelo:** `{model_hash(res)}` (qualquer alteração de dados muda o hash)")
    L.append("")
    L.append("## 1. Unidades e convenções")
    L.append("kN, m, kN·m, kN/m² (E). Eixos globais X→, Y↑, Rz anti-horário. "
             "N>0 tração; M>0 traciona a face −y local (em viga i→j da esquerda p/ direita, tração embaixo).")
    L.append("")
    L.append("## 2. Hipóteses")
    for h in m.hypotheses:
        L.append(f"- {h}")
    for n in res.notes:
        L.append(f"- {n}")
    L.append("")
    L.append("## 3. Dados de entrada")
    L.append("### Nós")
    L.append("| Nó | X [m] | Y [m] | Restrições (ux,uy,rz) | Molas | Recalques |")
    L.append("|---|---|---|---|---|---|")
    for k, n in m.nodes.items():
        r = "".join("■" if x else "□" for x in n.restraints)
        L.append(f"| {k} | {_fmt(n.x)} | {_fmt(n.y)} | {r} | {', '.join(_fmt(s) for s in n.springs)} | "
                 f"{', '.join(_fmt(s) for s in n.prescribed)} |")
    L.append("")
    L.append("### Elementos")
    L.append("| Elem. | i | j | Tipo | Rótulas | L [m] | Material (E kN/m²) | Seção (A m², I m⁴) |")
    L.append("|---|---|---|---|---|---|---|---|")
    for k, e in m.elements.items():
        rot = "/".join(x for x, f in (("i", e.release_i), ("j", e.release_j)) if f) or "—"
        L.append(f"| {k} | {e.ni} | {e.nj} | {e.kind} | {rot} | {_fmt(m.length(e))} | {e.material.name} "
                 f"({_fmt(e.material.E)}) | {e.section.name} ({_fmt(e.section.A)}, {_fmt(e.section.I)}) |")
    L.append("")
    L.append("### Cargas")
    L.append("| Tipo | Onde | Valores | Sistema | Caso |")
    L.append("|---|---|---|---|---|")
    for l in m.nodal_loads:
        L.append(f"| Nodal | {l.node} | Fx={_fmt(l.Fx)} Fy={_fmt(l.Fy)} Mz={_fmt(l.Mz)} | global | {l.case} |")
    for l in m.dist_loads:
        tr = "" if l.qx2 is None and l.qy2 is None else f" → qx2={_fmt(l.qx2 if l.qx2 is not None else l.qx)} qy2={_fmt(l.qy2 if l.qy2 is not None else l.qy)}"
        seg = "" if l.a == 0 and l.b is None else f" (x de {_fmt(l.a)} a {_fmt(l.b) if l.b is not None else 'L'} m)"
        L.append(f"| Distribuída | {l.element} | qx={_fmt(l.qx)} qy={_fmt(l.qy)}{tr} kN/m{seg} | {l.system} | {l.case} |")
    for l in m.point_loads:
        L.append(f"| Concentrada na barra | {l.element} (a={_fmt(l.a)} m) | Px={_fmt(l.Px)} Py={_fmt(l.Py)} "
                 f"Mz={_fmt(l.Mz)} | {l.system} | {l.case} |")
    for l in m.thermal_loads:
        L.append(f"| Temperatura | {l.element} | ΔT={_fmt(l.dT)} °C, ΔTg={_fmt(l.dTg)} °C | — | {l.case} |")
    L.append("")
    L.append("## 4. Resultados")
    L.append("### Deslocamentos nodais")
    L.append("| Nó | ux [mm] | uy [mm] | rz [mrad] |")
    L.append("|---|---|---|---|")
    for k in m.nodes:
        ux, uy, rz = res.displacement(k)
        L.append(f"| {k} | {_fmt(ux*1e3)} | {_fmt(uy*1e3)} | {_fmt(rz*1e3)} |")
    L.append("")
    L.append("### Reações de apoio (incl. molas)")
    L.append("| Nó | Rx [kN] | Ry [kN] | Mz [kN·m] |")
    L.append("|---|---|---|---|")
    for k, n in m.nodes.items():
        if any(n.restraints) or any(s > 0 for s in n.springs):
            rx, ry, rz = res.reaction(k)
            L.append(f"| {k} | {_fmt(rx)} | {_fmt(ry)} | {_fmt(rz)} |")
    L.append("")
    L.append("### Esforços extremos por barra")
    L.append("| Elem. | N mín/máx [kN] | V mín/máx [kN] | M mín/máx [kN·m] (x [m]) | flecha local máx [mm] |")
    L.append("|---|---|---|---|---|")
    for k, er in res.elements.items():
        ex = er.extremes()
        vabs = ex["v"]["max"] if abs(ex["v"]["max"]) > abs(ex["v"]["min"]) else ex["v"]["min"]
        L.append(f"| {k} | {_fmt(ex['N']['min'])} / {_fmt(ex['N']['max'])} | "
                 f"{_fmt(ex['V']['min'])} / {_fmt(ex['V']['max'])} | "
                 f"{_fmt(ex['M']['min'])} ({_fmt(ex['M']['x_min'],3)}) / {_fmt(ex['M']['max'])} "
                 f"({_fmt(ex['M']['x_max'],3)}) | {_fmt(vabs*1e3)} |")
    L.append("")
    L.append("## 5. Verificações computacionais")
    L.append(f"Número de condição de K (GL livres): {res.cond:.2e}")
    L.append("")
    L.append("| Verificação | Valor | Tolerância | Status |")
    L.append("|---|---|---|---|")
    for c in check_all(res):
        L.append(f"| {c.name} | {c.value:.2e} | {c.tol:.0e} | {'OK' if c.ok else '**FALHA**'} |")
    if benchmarks:
        L.append("")
        L.append("### Comparação com solução de referência")
        L.append("| Grandeza | Numérico | Referência | Erro rel. | Status |")
        L.append("|---|---|---|---|---|")
        for b in benchmarks:
            L.append(f"| {b['grandeza']} | {_fmt(b['numérico'],6)} | {_fmt(b['referência'],6)} | "
                     f"{b['erro_rel']:.1e} | {'OK' if b['ok'] else '**FALHA**'} |")
    L.append("")
    L.append("## 6. Limitações")
    if res.second_order:
        L.append("- 2ª ordem geométrica por P-Δ com rigidez geométrica consistente (normal no meio da barra); "
                 "não considera não linearidade física (fissuração, plastificação), imperfeições nem fluência — "
                 "esses efeitos devem ser tratados conforme a norma do material (ex.: ABNT NBR 6118, 15.7).")
    else:
        L.append("- Análise elástica linear de 1ª ordem: não considera não linearidade física (fissuração), "
                 "geométrica (efeitos de 2ª ordem) nem fluência. Para pilares e pórticos esbeltos avaliar γz / "
                 "P-Δ conforme ABNT NBR 6118.")
    L.append("- Os esforços aqui são para o caso/combinação indicado; coeficientes de ponderação e "
             "combinações devem seguir a ABNT NBR 8681 e a norma do material.")
    return "\n".join(L)


def memorial3d(res, status: str = "ESTUDO PRELIMINAR") -> str:
    """Memorial resumido para modelos 3D (frame3d)."""
    from .frame3d import check_all3d

    m = res.model
    L = [f"# Memorial de cálculo 3D — {m.name}", "",
         f"**Situação:** {status} — não substitui projeto assinado por engenheiro habilitado (ART).  ",
         f"**Caso/combinação:** {res.case} · **verto_struct** {__version__} · "
         f"{_dt.datetime.now():%Y-%m-%d %H:%M}", "",
         "## Convenções",
         "kN, m. Z vertical. Eixos locais: x de i→j; y no plano vertical da barra (para cima); "
         "barra vertical: y = +X; z = x × y.", "", "## Hipóteses"]
    L += [f"- {h}" for h in m.hypotheses] + [f"- {n}" for n in res.notes]
    L += ["", "## Deslocamentos nodais", "| Nó | ux | uy | uz [mm] | rx | ry | rz [mrad] |", "|---|---|---|---|---|---|---|"]
    for k in m.nodes:
        d = res.displacement(k)
        L.append(f"| {k} | " + " | ".join(_fmt(v * 1e3) for v in d) + " |")
    L += ["", "## Reações", "| Nó | Rx | Ry | Rz [kN] | Mx | My | Mz [kN·m] |", "|---|---|---|---|---|---|---|"]
    for k, n in m.nodes.items():
        if any(n.restraints) or any(n.springs):
            L.append(f"| {k} | " + " | ".join(_fmt(v) for v in res.reaction(k)) + " |")
    L += ["", "## Esforços extremos por barra",
          "| Elem. | N [kN] | Vy | Vz [kN] | T | My | Mz [kN·m] |", "|---|---|---|---|---|---|---|"]
    for k, er in res.elements.items():
        ex = er.extremes()
        cell = lambda n: f"{_fmt(ex[n]['min'])} / {_fmt(ex[n]['max'])}"
        L.append(f"| {k} | {cell('N')} | {cell('Vy')} | {cell('Vz')} | {cell('T')} | {cell('My')} | {cell('Mz')} |")
    L += ["", "## Verificações computacionais", f"Número de condição: {res.cond:.2e}", "",
          "| Verificação | Valor | Tolerância | Status |", "|---|---|---|---|"]
    for c in check_all3d(res):
        L.append(f"| {c.name} | {c.value:.2e} | {c.tol:.0e} | {'OK' if c.ok else '**FALHA**'} |")
    return "\n".join(L)
