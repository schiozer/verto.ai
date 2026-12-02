"""Formato de troca JSON do verto_struct (modelos 2D e 3D) — salvar, abrir, versionar em git.

Arquivo legível, com unidades declaradas. Esquema:
{"formato": "verto_struct", "versao_formato": 1, "tipo": "2D"|"3D", "nome", "unidades",
 "materiais": {nome: {...}}, "secoes": {nome: {...}}, "nos": [...], "elementos": [...], "cargas": {...}}
"""
from __future__ import annotations

import json
from dataclasses import asdict

from ..model import (DistributedLoad, Material, Model, ModelError, NodalLoad, PointLoad, Section,
                     ThermalLoad)

FORMAT_VERSION = 1


def to_dict(m) -> dict:
    from ..frame3d import Model3D
    if isinstance(m, Model3D):
        return _to_dict_3d(m)
    mats, secs = {}, {}
    for e in m.elements.values():
        mats[e.material.name] = asdict(e.material)
        secs[e.section.name] = asdict(e.section)
    return {
        "formato": "verto_struct", "versao_formato": FORMAT_VERSION, "tipo": "2D", "nome": m.name,
        "unidades": {"forca": "kN", "comprimento": "m", "temperatura": "°C"},
        "hipoteses": m.hypotheses,
        "materiais": mats, "secoes": secs,
        "nos": [{"id": n.id, "x": n.x, "y": n.y, "restricoes": n.restraints, "molas": n.springs,
                 "recalques": n.prescribed} for n in m.nodes.values()],
        "elementos": [{"id": e.id, "ni": e.ni, "nj": e.nj, "material": e.material.name, "secao": e.section.name,
                       "tipo": e.kind, "rotula_i": e.release_i, "rotula_j": e.release_j}
                      for e in m.elements.values()],
        "cargas": {"nodais": [asdict(x) for x in m.nodal_loads], "distribuidas": [asdict(x) for x in m.dist_loads],
                   "concentradas": [asdict(x) for x in m.point_loads],
                   "temperatura": [asdict(x) for x in m.thermal_loads]},
    }


def from_dict(d: dict):
    if d.get("formato") != "verto_struct":
        raise ModelError("Arquivo não é do formato verto_struct.")
    if d.get("versao_formato", 1) > FORMAT_VERSION:
        raise ModelError("Versão de formato mais nova que esta biblioteca.")
    if d.get("tipo") == "3D":
        return _from_dict_3d(d)
    m = Model(d["nome"])
    m.hypotheses = d.get("hipoteses", m.hypotheses)
    mats = {k: Material(**v) for k, v in d["materiais"].items()}
    secs = {k: Section(**v) for k, v in d["secoes"].items()}
    for n in d["nos"]:
        nd = m.node(n["id"], n["x"], n["y"])
        nd.restraints, nd.springs, nd.prescribed = list(n["restricoes"]), list(n["molas"]), list(n["recalques"])
    for e in d["elementos"]:
        m.element(e["id"], e["ni"], e["nj"], mats[e["material"]], secs[e["secao"]], e["tipo"],
                  e.get("rotula_i", False), e.get("rotula_j", False))
    c = d["cargas"]
    m.nodal_loads = [NodalLoad(**x) for x in c.get("nodais", [])]
    m.dist_loads = [DistributedLoad(**x) for x in c.get("distribuidas", [])]
    m.point_loads = [PointLoad(**x) for x in c.get("concentradas", [])]
    m.thermal_loads = [ThermalLoad(**x) for x in c.get("temperatura", [])]
    return m


def _to_dict_3d(m) -> dict:
    mats, secs = {}, {}
    for e in m.elements.values():
        mats[e.material.name] = asdict(e.material)
        secs[e.section.name] = asdict(e.section)
    return {"formato": "verto_struct", "versao_formato": FORMAT_VERSION, "tipo": "3D", "nome": m.name,
            "unidades": {"forca": "kN", "comprimento": "m"}, "materiais": mats, "secoes": secs,
            "nos": [{"id": n.id, "x": n.x, "y": n.y, "z": n.z, "restricoes": n.restraints, "molas": n.springs,
                     "recalques": n.prescribed} for n in m.nodes.values()],
            "elementos": [{"id": e.id, "ni": e.ni, "nj": e.nj, "material": e.material.name,
                           "secao": e.section.name, "tipo": e.kind, "roll": e.roll} for e in m.elements.values()],
            "cargas": {"nodais": [{"no": n, "valores": list(map(float, v)), "caso": c} for n, v, c in m.nodal_loads],
                       "distribuidas": [{"elemento": e, "q": list(map(float, q)), "sistema": s, "caso": c}
                                        for e, q, s, c in m.dist_loads]}}


def _from_dict_3d(d: dict):
    import numpy as np
    from ..frame3d import Model3D, Section3D
    m = Model3D(d["nome"])
    mats = {k: Material(**v) for k, v in d["materiais"].items()}
    secs = {k: Section3D(**v) for k, v in d["secoes"].items()}
    for n in d["nos"]:
        nd = m.node(n["id"], n["x"], n["y"], n["z"])
        nd.restraints, nd.springs, nd.prescribed = list(n["restricoes"]), list(n["molas"]), list(n["recalques"])
    for e in d["elementos"]:
        m.element(e["id"], e["ni"], e["nj"], mats[e["material"]], secs[e["secao"]], e["tipo"], e.get("roll", 0.0))
    m.nodal_loads = [(x["no"], np.array(x["valores"]), x["caso"]) for x in d["cargas"]["nodais"]]
    m.dist_loads = [(x["elemento"], np.array(x["q"]), x["sistema"], x["caso"]) for x in d["cargas"]["distribuidas"]]
    return m


def save(m, path: str) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(to_dict(m), f, ensure_ascii=False, indent=1)


def load(path: str):
    with open(path, encoding="utf-8") as f:
        return from_dict(json.load(f))
