"""Integração com SAP2000 / ETABS (CSI) via OAPI — gerador de script e auditoria de resultados.

Fluxo (a ferramenta CSI roda só em Windows, com licença):
  1. `gerar_script_oapi(model, "modelo.py", programa="SAP2000")` gera um script Python autocontido
     (comtypes) que, no computador com SAP2000/ETABS, cria o modelo, roda a análise e exporta
     `reacoes.csv` e `deslocamentos.csv` com as colunas da tabela "Joint Reactions"/"Joint Displacements".
  2. De volta aqui: `auditar(model, "reacoes.csv", "deslocamentos.csv")` compara caso a caso com o
     verto_struct e produz um relatório de divergências (Skill 06 — auditoria de software comercial).
O mesmo `auditar` lê tabelas exportadas manualmente pelo SAP2000/ETABS (Display ▸ Show Tables ▸ Export CSV),
desde que tenham as colunas Joint, OutputCase, F1..M3 (reações) / U1..R3 (deslocamentos).

Convenções: modelos 2D do verto_struct vão para o plano X-Z (Z vertical) com DOF ativos UX, UZ, RY;
Mz(2D) = −M2(SAP). Unidades: kN, m (InitializeNewModel(6) = kN_m_C).
ATENÇÃO: o script gerado NÃO pôde ser executado neste ambiente (sem Windows/SAP2000). Validar no primeiro uso
com um modelo pequeno e o relatório de auditoria.
"""
from __future__ import annotations

import csv
import io
import json

import numpy as np

from ..frame3d import Model3D

_PROGS = {
    "SAP2000": ("SAP2000v1", "CSI.SAP2000.API.SapObject"),
    "ETABS": ("ETABSv1", "CSI.ETABS.API.ETABSObject"),
}

_TEMPLATE = r'''# -*- coding: utf-8 -*-
"""Gerado por verto_struct {versao} — cria o modelo "{nome}" no {programa} via OAPI, analisa e exporta CSV.
Requisitos: Windows, {programa} instalado, `pip install comtypes`. Rodar: python {arquivo}
"""
import csv, json, os, sys
import comtypes.client

DADOS = json.loads(r"""{dados}""")
SAIDA = os.path.dirname(os.path.abspath(__file__))

helper = comtypes.client.CreateObject("{modulo}.Helper")
helper = helper.QueryInterface(comtypes.gen.{modulo}.cHelper)
obj = helper.CreateObjectProgID("{progid}")
obj.ApplicationStart()
M = obj.SapModel
M.InitializeNewModel(6)          # kN, m, C
M.File.NewBlank()

def ok(ret, oque):
    code = ret[-1] if isinstance(ret, (list, tuple)) else ret
    if code != 0:
        raise RuntimeError(f"OAPI falhou em {{oque}} (código {{code}})")
    return ret

for nome, m in DADOS["materiais"].items():
    ok(M.PropMaterial.SetMaterial(nome, 2 if m["E"] < 1e8 else 1), "SetMaterial " + nome)   # 2 concreto, 1 aço
    ok(M.PropMaterial.SetMPIsotropic(nome, m["E"], m["nu"], m.get("alpha", 1e-5)), "SetMPIsotropic " + nome)
for nome, s in DADOS["secoes"].items():
    # Seção geral: T3, T2, Área, As2, As3, Torção, I22, I33, S22, S33, Z22, Z33, R22, R33
    A, I33, I22, J, h = s["A"], s["I33"], s["I22"], s["J"], s["h"]
    b = A / h
    ok(M.PropFrame.SetGeneral(nome, s["material"], h, b, A, 5 / 6 * A, 5 / 6 * A, J, I22, I33,
                              I22 / (b / 2), I33 / (h / 2), b * b * h / 4, b * h * h / 4,
                              (I22 / A) ** 0.5, (I33 / A) ** 0.5), "SetGeneral " + nome)
for n in DADOS["nos"]:
    ret = ok(M.PointObj.AddCartesian(n["x"], n["y"], n["z"], "", n["id"]), "AddCartesian " + n["id"])
    if any(n["restr"]):
        ok(M.PointObj.SetRestraint(n["id"], n["restr"]), "SetRestraint " + n["id"])
    if any(n["molas"]):
        ok(M.PointObj.SetSpring(n["id"], n["molas"]), "SetSpring " + n["id"])
for e in DADOS["barras"]:
    ok(M.FrameObj.AddByPoint(e["ni"], e["nj"], "", e["secao"], e["id"]), "AddByPoint " + e["id"])
    if e["rot_i"] or e["rot_j"] or e["trelica"]:
        ii = [False, False, False, e["trelica"], e["rot_i"] or e["trelica"], e["rot_i"] or e["trelica"]]
        jj = [False, False, False, False, e["rot_j"] or e["trelica"], e["rot_j"] or e["trelica"]]
        ok(M.FrameObj.SetReleases(e["id"], ii, jj, [0.0] * 6, [0.0] * 6), "SetReleases " + e["id"])
if DADOS["plano"]:
    ok(M.Analyze.SetActiveDOF([True, False, True, False, True, False]), "SetActiveDOF")
for caso in DADOS["casos"]:
    ok(M.LoadPatterns.Add(caso, 1 if caso.upper().startswith("G") else 3, 0.0, True), "LoadPatterns.Add " + caso)
for c in DADOS["cargas_nodais"]:
    ok(M.PointObj.SetLoadForce(c["no"], c["caso"], c["F"], False), "SetLoadForce " + c["no"])
for c in DADOS["cargas_dist"]:
    # Dir: 4 = X global, 5 = Y global, 6 = Z global; RelDist=True (0..1)
    for direc, (v1, v2) in c["comp"].items():
        if v1 or v2:
            ok(M.FrameObj.SetLoadDistributed(c["barra"], c["caso"], 1, int(direc), c["d1"], c["d2"], v1, v2,
                                             "Global", True, False), "SetLoadDistributed " + c["barra"])
for c in DADOS["cargas_pontuais"]:
    for direc, v in c["comp"].items():
        if v:
            ok(M.FrameObj.SetLoadPoint(c["barra"], c["caso"], 1, int(direc), c["d"], v, "Global", True, False),
               "SetLoadPoint " + c["barra"])
ok(M.File.Save(os.path.join(SAIDA, DADOS["nome_arquivo"])), "Save")
ok(M.Analyze.RunAnalysis(), "RunAnalysis")

with open(os.path.join(SAIDA, "reacoes.csv"), "w", newline="") as fr, \
        open(os.path.join(SAIDA, "deslocamentos.csv"), "w", newline="") as fd:
    wr, wd = csv.writer(fr), csv.writer(fd)
    wr.writerow(["Joint", "OutputCase", "F1", "F2", "F3", "M1", "M2", "M3"])
    wd.writerow(["Joint", "OutputCase", "U1", "U2", "U3", "R1", "R2", "R3"])
    for caso in DADOS["casos"]:
        M.Results.Setup.DeselectAllCasesAndCombosForOutput()
        M.Results.Setup.SetCaseSelectedForOutput(caso)
        for n in DADOS["nos"]:
            # padrão dos exemplos CSI em Python: argumentos de saída passados explicitamente
            r = M.Results.JointReact(n["id"], 0, 0, [], [], [], [], [], [], [], [], [], [], [])
            if r[0] and (any(n["restr"]) or any(n["molas"])):
                wr.writerow([n["id"], caso] + [r[6 + k][0] for k in range(6)])
            d = M.Results.JointDispl(n["id"], 0, 0, [], [], [], [], [], [], [], [], [], [], [])
            if d[0]:
                wd.writerow([n["id"], caso] + [d[6 + k][0] for k in range(6)])
print("OK — reacoes.csv e deslocamentos.csv gravados em", SAIDA)
obj.ApplicationExit(False)
'''


def _dados(model) -> dict:
    is3d = isinstance(model, Model3D)
    mats, secs = {}, {}
    nos, barras, cn, cd, cp = [], [], [], [], []
    for e in model.elements.values():
        m, s = e.material, e.section
        mats[m.name] = {"E": m.E, "nu": m.nu, "alpha": getattr(m, "alpha", 1e-5)}
        if is3d:
            h = (12 * s.Iz / s.A) ** 0.5
            secs[s.name] = {"material": m.name, "A": s.A, "I33": s.Iz, "I22": s.Iy, "J": s.J, "h": h}
        else:
            h = s.h if s.h > 0 else ((12 * s.I / s.A) ** 0.5 if s.I > 0 else 0.1)
            b = s.A / h
            secs[s.name] = {"material": m.name, "A": s.A, "I33": s.I if s.I > 0 else b * h**3 / 12,
                            "I22": h * b**3 / 12, "J": max(b, h) * min(b, h) ** 3 / 3, "h": h}
        barras.append({"id": e.id, "ni": e.ni, "nj": e.nj, "secao": s.name, "trelica": e.kind == "truss",
                       "rot_i": getattr(e, "release_i", False), "rot_j": getattr(e, "release_j", False)})
    for nid, n in model.nodes.items():
        if is3d:
            nos.append({"id": nid, "x": n.x, "y": n.y, "z": n.z, "restr": [bool(v) for v in n.restraints],
                        "molas": [float(v) for v in n.springs]})
        else:
            r, k = n.restraints, n.springs
            nos.append({"id": nid, "x": n.x, "y": 0.0, "z": n.y, "restr": [bool(r[0]), False, bool(r[1]), False, bool(r[2]), False],
                        "molas": [float(k[0]), 0.0, float(k[1]), 0.0, float(k[2]), 0.0]})
    avisos = []
    if is3d:
        for nid, v, c in model.nodal_loads:
            cn.append({"no": nid, "caso": c, "F": [float(x) for x in v]})
        for eid, q, sistema, c in model.dist_loads:
            if sistema == "local":
                L, r = model.axes(model.elements[eid])
                q = r.T @ q
            cd.append({"barra": eid, "caso": c, "d1": 0.0, "d2": 1.0,
                       "comp": {"4": [float(q[0])] * 2, "5": [float(q[1])] * 2, "6": [float(q[2])] * 2}})
    else:
        for l in model.nodal_loads:
            cn.append({"no": l.node, "caso": l.case, "F": [l.Fx, 0.0, l.Fy, 0.0, -l.Mz, 0.0]})
        for l in model.dist_loads:
            e = model.elements[l.element]
            L, c, s = model.geometry(e)
            qx2 = l.qx if l.qx2 is None else l.qx2
            qy2 = l.qy if l.qy2 is None else l.qy2
            if l.system == "local":
                g1 = (c * l.qx - s * l.qy, s * l.qx + c * l.qy)
                g2 = (c * qx2 - s * qy2, s * qx2 + c * qy2)
            else:
                g1, g2 = (l.qx, l.qy), (qx2, qy2)
            b = L if l.b is None else l.b
            cd.append({"barra": l.element, "caso": l.case, "d1": l.a / L, "d2": b / L,
                       "comp": {"4": [g1[0], g2[0]], "6": [g1[1], g2[1]]}})
        for l in model.point_loads:
            e = model.elements[l.element]
            L, c, s = model.geometry(e)
            gx, gy = (l.Px, l.Py) if l.system == "global" else (c * l.Px - s * l.Py, s * l.Px + c * l.Py)
            cp.append({"barra": l.element, "caso": l.case, "d": l.a / L, "comp": {"4": gx, "6": gy}})
            if l.Mz:
                avisos.append(f"Momento concentrado no vão de {l.element} não exportado para OAPI.")
        for l in model.thermal_loads:
            avisos.append(f"Temperatura em {l.element} não exportada para OAPI.")
    return {"materiais": mats, "secoes": secs, "nos": nos, "barras": barras, "casos": model.cases,
            "cargas_nodais": cn, "cargas_dist": cd, "cargas_pontuais": cp, "plano": not is3d}, avisos


def gerar_script_oapi(model, path: str, programa: str = "SAP2000") -> dict:
    from .. import __version__
    modulo, progid = _PROGS[programa]
    dados, avisos = _dados(model)
    import os
    dados["nome_arquivo"] = os.path.splitext(os.path.basename(path))[0] + (".sdb" if programa == "SAP2000" else ".EDB")
    txt = _TEMPLATE.format(versao=__version__, nome=model.name, programa=programa, arquivo=os.path.basename(path),
                           dados=json.dumps(dados, ensure_ascii=False), modulo=modulo, progid=progid)
    compile(txt, path, "exec")          # garante sintaxe válida
    with open(path, "w", encoding="utf-8") as f:
        f.write(txt)
    return {"arquivo": path, "avisos": avisos}


# ---------------------------------------------------------------- auditoria
def _ler_tabela(path_or_text: str) -> list[dict]:
    txt = open(path_or_text, encoding="utf-8-sig").read() if "\n" not in path_or_text else path_or_text
    rows = list(csv.DictReader(io.StringIO(txt)))
    out = []
    for r in rows:
        r = {k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in r.items() if k}
        if not r.get("Joint") or r.get("Joint", "").lower() in ("text", "joint"):
            continue                       # linha de unidades das tabelas CSI
        out.append(r)
    return out


def _ver_reac(res, nid, is3d):
    v = res.reaction(nid)
    if is3d:
        return np.asarray(v, float)
    return np.array([v[0], 0.0, v[1], 0.0, -v[2], 0.0])


def _ver_disp(res, nid, is3d):
    v = res.displacement(nid)
    if is3d:
        return np.asarray(v, float)
    return np.array([v[0], 0.0, v[1], 0.0, -v[2], 0.0])


def auditar(model, reacoes_csv: str, deslocamentos_csv: str | None = None, rtol: float = 0.02,
            atol_forca: float = 0.05, atol_desl: float = 1e-5) -> dict:
    """Compara resultados do SAP2000/ETABS com o verto_struct, caso a caso. Divergência relevante:
    |Δ| > max(rtol·|ref|, atol). Retorna dict com 'ok', 'tabela' (linhas) e 'relatorio' (markdown)."""
    from ..frame3d import solve3d
    from ..solver import solve
    is3d = isinstance(model, Model3D)
    res = {c: (solve3d(model, case=c) if is3d else solve(model, case=c)) for c in model.cases}
    linhas, falhas = [], 0
    comps_r = ["F1", "F2", "F3", "M1", "M2", "M3"]
    for r in _ler_tabela(reacoes_csv):
        caso, nid = r["OutputCase"], r["Joint"]
        if caso not in res or nid not in model.nodes:
            continue
        ref = _ver_reac(res[caso], nid, is3d)
        for k, cname in enumerate(comps_r):
            if cname not in r or r[cname] in ("", None):
                continue
            ext = float(r[cname])
            dif = ext - ref[k]
            lim = max(rtol * max(abs(ref[k]), abs(ext)), atol_forca)
            ok = abs(dif) <= lim
            falhas += (not ok)
            linhas.append(("reação", caso, nid, cname, ref[k], ext, dif, ok))
    if deslocamentos_csv:
        for r in _ler_tabela(deslocamentos_csv):
            caso, nid = r["OutputCase"], r["Joint"]
            if caso not in res or nid not in model.nodes:
                continue
            ref = _ver_disp(res[caso], nid, is3d)
            for k, cname in enumerate(["U1", "U2", "U3", "R1", "R2", "R3"]):
                if cname not in r or r[cname] in ("", None):
                    continue
                ext = float(r[cname])
                dif = ext - ref[k]
                ok = abs(dif) <= max(rtol * max(abs(ref[k]), abs(ext)), atol_desl)
                falhas += (not ok)
                linhas.append(("desloc.", caso, nid, cname, ref[k], ext, dif, ok))
    L = ["## Auditoria SAP2000/ETABS × verto_struct", "",
         f"Critério: |Δ| ≤ máx({rtol*100:.0f} %·|valor|, {atol_forca} kN ou kN·m; {atol_desl} m ou rad).", "",
         f"Comparações: {len(linhas)} · divergências: **{falhas}**", "",
         "| Tipo | Caso | Nó | Comp. | verto_struct | externo | Δ | Status |", "|---|---|---|---|---|---|---|---|"]
    for t, c, n, k, a, b, d, ok in linhas:
        if not ok or len(linhas) <= 200:
            L.append(f"| {t} | {c} | {n} | {k} | {a:.5g} | {b:.5g} | {d:.3g} | {'OK' if ok else '**DIVERGE**'} |")
    if falhas:
        L += ["", "Divergências > critério: investigar vínculos, cargas (direção/sinal/unidade), rigidezes "
                  "(seção, E, deformação por cortante, offsets rígidos) e liberações antes de aceitar."]
    return {"ok": falhas == 0 and len(linhas) > 0, "n": len(linhas), "falhas": falhas, "tabela": linhas,
            "relatorio": "\n".join(L)}


def exportar_resultados_csv(model, pasta: str) -> tuple[str, str]:
    """Grava reacoes.csv / deslocamentos.csv do verto_struct no MESMO formato do script OAPI (útil para testes
    e para comparar dois modelos verto_struct)."""
    import os
    from ..frame3d import solve3d
    from ..solver import solve
    is3d = isinstance(model, Model3D)
    pr, pd = os.path.join(pasta, "reacoes.csv"), os.path.join(pasta, "deslocamentos.csv")
    with open(pr, "w", newline="") as fr, open(pd, "w", newline="") as fd:
        wr, wd = csv.writer(fr), csv.writer(fd)
        wr.writerow(["Joint", "OutputCase", "F1", "F2", "F3", "M1", "M2", "M3"])
        wd.writerow(["Joint", "OutputCase", "U1", "U2", "U3", "R1", "R2", "R3"])
        wr.writerow(["Text", "Text", "KN", "KN", "KN", "KN-m", "KN-m", "KN-m"])     # linha de unidades (estilo CSI)
        for c in model.cases:
            res = solve3d(model, case=c) if is3d else solve(model, case=c)
            for nid, n in model.nodes.items():
                if any(n.restraints) or any(n.springs):
                    wr.writerow([nid, c] + list(_ver_reac(res, nid, is3d)))
                wd.writerow([nid, c] + list(_ver_disp(res, nid, is3d)))
    return pr, pd
