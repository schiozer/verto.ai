"""Memorial de cálculo de lajes (placa MITC4) com rastreabilidade e estudo de convergência."""
from __future__ import annotations

import datetime as _dt
import hashlib

import numpy as np

from .. import __version__
from .convergence import format_study
from .plate import check_plate, wood_armer


def _f(v, nd=4):
    return f"{v:.{nd}g}" if abs(v) >= 1e-12 else "0"


def memorial_placa(res, study: dict | None = None, study_name: str = "", status: str = "ESTUDO PRELIMINAR",
                   points: dict | None = None) -> str:
    m = res.model
    mesh = m.mesh
    h = hashlib.sha256(b"|".join([mesh.nodes.tobytes(), mesh.elems.tobytes(), m.fixed.tobytes(),
                                  m.pressure_el.tobytes(), m.F.tobytes(), m.winkler.tobytes(), m.springs.tobytes(),
                                  np.array([m.E, m.nu, m.h]).tobytes()])).hexdigest()[:12]
    nd = res.nodal()
    wa = wood_armer(nd["mx"], nd["my"], nd["mxy"])
    L = [f"# Memorial de cálculo — laje {m.name}", "",
         f"**Situação:** {status} — não substitui projeto assinado por engenheiro habilitado (ART).  ",
         f"**Data:** {_dt.datetime.now():%Y-%m-%d %H:%M} · **verto_struct** {__version__} · "
         f"**Hash do modelo:** `{h}`", "",
         "## 1. Dados", f"- E = {_f(m.E)} kN/m², ν = {m.nu}, espessura h = {m.h} m, D = {_f(m.D)} kN·m",
         f"- Malha: {mesh.n_nodes} nós, {len(mesh.elems)} elementos Q4 (h ≈ {mesh.h():.3f} m)",
         f"- Carga total aplicada: {_f(m.load_total)} kN",
         f"- Base elástica: {'sim, k = ' + _f(m.winkler.max()) + ' kN/m³' if m.winkler.any() else 'não'}", "",
         "## 2. Hipóteses"] + [f"- {x}" for x in m.hypotheses] + [
         "- Convenção: flecha + para baixo; mx, my + tracionam a face inferior; momentos por metro.", "",
         "## 3. Resultados globais",
         f"- Flecha máxima (elástica, sem fluência/fissuração): {res.deflection.max()*1e3:.3f} mm "
         f"(nó em x={mesh.nodes[res.deflection.argmax()][0]:.2f}, y={mesh.nodes[res.deflection.argmax()][1]:.2f})",
         f"- mx: {_f(nd['mx'].min())} a {_f(nd['mx'].max())} kN·m/m; my: {_f(nd['my'].min())} a "
         f"{_f(nd['my'].max())} kN·m/m; |mxy| máx {_f(abs(nd['mxy']).max())} kN·m/m",
         f"- Wood-Armer face inferior: mx {_f(wa['mx_inf'].max())}, my {_f(wa['my_inf'].max())} kN·m/m; "
         f"face superior: mx {_f(wa['mx_sup'].min())}, my {_f(wa['my_sup'].min())} kN·m/m"]
    if points:
        L += ["", "| Ponto | x | y | flecha [mm] | mx | my | mxy |", "|---|---|---|---|---|---|---|"]
        for name, (x, y) in points.items():
            r = res.at(x, y)
            L.append(f"| {name} | {x} | {y} | {r['deflection']*1e3:.3f} | {_f(r['mx'])} | {_f(r['my'])} | "
                     f"{_f(r['mxy'])} |")
    L += ["", "## 4. Verificações computacionais", "| Verificação | Valor | Tolerância | Status |",
          "|---|---|---|---|"]
    for c in check_plate(res):
        L.append(f"| {c.name} | {c.value:.2e} | {c.tol:.0e} | {'OK' if c.ok else '**FALHA**'} |")
    if study:
        L += ["", format_study(study, study_name)]
    L += ["", "## 5. Limitações",
          "- Análise elástica linear: flechas imediatas. Flecha diferida (fluência) e fissuração conforme "
          "ABNT NBR 6118 (17.3.2) devem ser avaliadas à parte.",
          "- Momentos de Wood-Armer são critério de projeto para armadura ortogonal; o dimensionamento "
          "(As, ELU/ELS) é etapa posterior.",
          "- Momentos sobre pilares pontuais são singulares no modelo de placa: usar valores na face do pilar "
          "ou médias em faixas, não o pico nodal."]
    return "\n".join(L)
