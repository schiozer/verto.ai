"""Integração IFC4 (BIM) via IfcOpenShell.

Exporta:
  - modelo FÍSICO: IfcBeam / IfcColumn / IfcMember com perfil retangular extrudado e eixo (Axis);
  - modelo ANALÍTICO: IfcStructuralAnalysisModel com IfcStructuralPointConnection (apoios, molas),
    IfcStructuralCurveMember (barras, rótulas via IfcRelConnectsStructuralMember), grupos de carga por caso
    e ações nodais/distribuídas uniformes.
Importa: modelo analítico (preferencial) ou, na falta dele, físico (eixos de vigas, pilares e membros),
fundindo nós próximos. Unidades no arquivo: metro e newton (SI); no verto_struct: m e kN.

Uso típico: trazer a geometria de Revit/TQS/Eberick/Tekla (exportação IFC) para análise no motor, ou levar
o modelo do motor para conferência em outro software BIM/estrutural.
Limitações: cargas parciais/trapezoidais/concentradas no vão e temperatura não são exportadas (ficam listadas em
`avisos`); seções não retangulares exportadas como retângulo equivalente (b = A/h) — conferir.
"""
from __future__ import annotations

import math

import numpy as np

KN = 1000.0


def _require():
    try:
        import ifcopenshell  # noqa: F401
        import ifcopenshell.api  # noqa: F401
    except ImportError as exc:  # pragma: no cover
        raise ImportError("pip install --break-system-packages ifcopenshell") from exc


def _members_3d(model):
    """Lista uniforme (id, P1, P2, ex, ey_local(h), b, h, kind, rel_i, rel_j, mat, sec) para 2D (plano X-Z) e 3D."""
    from ..frame3d import Model3D
    out = []
    if isinstance(model, Model3D):
        for e in model.elements.values():
            L, r = model.axes(e)
            a, b_ = model.nodes[e.ni], model.nodes[e.nj]
            s = e.section
            h = math.sqrt(12 * s.Iz / s.A) if s.A > 0 else 0.1
            out.append((e.id, np.array([a.x, a.y, a.z]), np.array([b_.x, b_.y, b_.z]), r[0], r[1], s.A / h, h,
                        e.kind, False, False, e.material, s))
    else:
        for e in model.elements.values():
            a, b_ = model.nodes[e.ni], model.nodes[e.nj]
            P1, P2 = np.array([a.x, 0.0, a.y]), np.array([b_.x, 0.0, b_.y])
            ex = (P2 - P1) / np.linalg.norm(P2 - P1)
            ey = np.cross(np.array([0.0, 1.0, 0.0]), ex)            # y local do 2D (x girado 90°) no plano X-Z
            s = e.section
            h = s.h if s.h > 0 else (math.sqrt(12 * s.I / s.A) if s.I > 0 else 0.1)
            out.append((e.id, P1, P2, ex, ey, s.A / h, h, e.kind, e.release_i, e.release_j, e.material, s))
    return out


def export_ifc(model, path: str, project: str = "Verto.AI", physical: bool = True, analytical: bool = True) -> dict:
    """Grava IFC4. Modelos 2D são colocados no plano X-Z (Y = 0), Z vertical. Retorna {'avisos': [...]}."""
    _require()
    import ifcopenshell
    import ifcopenshell.api as api
    import ifcopenshell.guid as guid
    from ..frame3d import Model3D

    is3d = isinstance(model, Model3D)
    f = api.run("project.create_file", version="IFC4")
    proj = api.run("root.create_entity", f, ifc_class="IfcProject", name=project)
    units = [api.run("unit.add_si_unit", f, unit_type=t) for t in
             ("LENGTHUNIT", "AREAUNIT", "VOLUMEUNIT", "FORCEUNIT", "PRESSUREUNIT", "PLANEANGLEUNIT",
              "THERMODYNAMICTEMPERATUREUNIT")]
    api.run("unit.assign_unit", f, units=units)                     # SI puro: metro, newton, pascal, radiano
    ctx = api.run("context.add_context", f, context_type="Model")
    body = api.run("context.add_context", f, context_type="Model", context_identifier="Body",
                   target_view="MODEL_VIEW", parent=ctx)
    axis_ctx = api.run("context.add_context", f, context_type="Model", context_identifier="Axis",
                       target_view="GRAPH_VIEW", parent=ctx)
    site = api.run("root.create_entity", f, ifc_class="IfcSite", name="Terreno")
    bldg = api.run("root.create_entity", f, ifc_class="IfcBuilding", name="Edificação")
    storey = api.run("root.create_entity", f, ifc_class="IfcBuildingStorey", name="Modelo estrutural")
    api.run("aggregate.assign_object", f, relating_object=proj, products=[site])
    api.run("aggregate.assign_object", f, relating_object=site, products=[bldg])
    api.run("aggregate.assign_object", f, relating_object=bldg, products=[storey])
    oh = None
    avisos = []

    P = lambda v: f.createIfcCartesianPoint(tuple(float(x) for x in v))
    D = lambda v: f.createIfcDirection(tuple(float(x) for x in v))

    def placement(origin, zdir, xdir):
        return f.createIfcLocalPlacement(None, f.createIfcAxis2Placement3D(P(origin), D(zdir), D(xdir)))

    def pset(product, name, props):
        ps = api.run("pset.add_pset", f, product=product, name=name)
        api.run("pset.edit_pset", f, pset=ps, properties=props)

    mats = {}
    members = _members_3d(model)
    phys = {}
    if physical:
        for (eid, P1, P2, ex, ey, b, h, kind, ri, rj, mat, sec) in members:
            L = float(np.linalg.norm(P2 - P1))
            vertical = abs(ex[2]) > 0.999
            cls = "IfcMember" if kind == "truss" else ("IfcColumn" if vertical else "IfcBeam")
            el = api.run("root.create_entity", f, ifc_class=cls, name=str(eid))
            xref = -np.cross(ex, ey)                                    # IFC: Y = Z × X → Y = y_local (altura h)
            el.ObjectPlacement = placement(P1, ex, xref)
            prof = f.createIfcRectangleProfileDef("AREA", sec.name, f.createIfcAxis2Placement2D(P((0.0, 0.0)), None),
                                                  float(b), float(h))
            solid = f.createIfcExtrudedAreaSolid(prof, f.createIfcAxis2Placement3D(P((0.0, 0.0, 0.0)), None, None),
                                                 D((0.0, 0.0, 1.0)), L)
            rep_b = f.createIfcShapeRepresentation(body, "Body", "SweptSolid", [solid])
            line = f.createIfcPolyline([P((0.0, 0.0, 0.0)), P((0.0, 0.0, L))])
            rep_a = f.createIfcShapeRepresentation(axis_ctx, "Axis", "Curve3D", [line])
            el.Representation = f.createIfcProductDefinitionShape(None, None, [rep_a, rep_b])
            api.run("spatial.assign_container", f, relating_structure=storey, products=[el])
            if mat.name not in mats:
                mats[mat.name] = api.run("material.add_material", f, name=mat.name)
                pset(mats[mat.name], "Pset_MaterialMechanical",
                     {"YoungModulus": float(mat.E * KN), "PoissonRatio": float(mat.nu)})
            api.run("material.assign_material", f, products=[el], material=mats[mat.name])
            pset(el, "Pset_VertoSection", {"A": float(sec.A), "I": float(getattr(sec, "I", getattr(sec, "Iz", 0.0))),
                                           "h": float(h), "Secao": sec.name, "Material": mat.name,
                                           "E_kN_m2": float(mat.E), "Tipo": kind})
            phys[eid] = el
    if analytical:
        plane = f.createIfcAxis2Placement3D(P((0.0, 0.0, 0.0)), D((0.0, -1.0, 0.0)), D((1.0, 0.0, 0.0)))
        asm = f.createIfcStructuralAnalysisModel(guid.new(), oh, "Modelo analítico verto_struct", None, None,
                                                 "LOADING_3D" if is3d else "IN_PLANE_LOADING_2D",
                                                 None if is3d else plane, None, None, None)
        vert = {}
        nodes_out = []
        for nid, n in model.nodes.items():
            xyz = (n.x, n.y, n.z) if is3d else (n.x, 0.0, n.y)
            vp = f.createIfcVertexPoint(P(xyz))
            vert[nid] = vp
            if is3d:
                r, k = n.restraints, n.springs
                tx, ty, tz, rx, ry, rz = [f.createIfcBoolean(True) if r[i] else
                                          (f.create_entity("IfcLinearStiffnessMeasure" if i < 3 else
                                                           "IfcRotationalStiffnessMeasure", float(k[i] * KN))
                                           if k[i] else None) for i in range(6)]
            else:
                r, k = n.restraints, n.springs
                tx = f.createIfcBoolean(True) if r[0] else (f.createIfcLinearStiffnessMeasure(k[0] * KN) if k[0] else None)
                tz = f.createIfcBoolean(True) if r[1] else (f.createIfcLinearStiffnessMeasure(k[1] * KN) if k[1] else None)
                ry = f.createIfcBoolean(True) if r[2] else (f.createIfcRotationalStiffnessMeasure(k[2] * KN) if k[2] else None)
                ty = rx = rz = None
            cond = None
            if any(v is not None for v in (tx, ty, tz, rx, ry, rz)):
                cond = f.createIfcBoundaryNodeCondition(f"Apoio {nid}", tx, ty, tz, rx, ry, rz)
            rep = f.createIfcProductDefinitionShape(None, None, [f.createIfcTopologyRepresentation(
                ctx, "Reference", "Vertex", [vp])])
            pc = f.createIfcStructuralPointConnection(guid.new(), oh, str(nid), None, None, None, rep, cond, None)
            nodes_out.append((nid, pc))
        node_ent = dict(nodes_out)
        curve_ent = {}
        for (eid, P1, P2, ex, ey, b, h, kind, ri, rj, mat, sec) in members:
            e = model.elements[eid]
            edge = f.createIfcEdge(vert[e.ni], vert[e.nj])
            rep = f.createIfcProductDefinitionShape(None, None, [f.createIfcTopologyRepresentation(
                ctx, "Reference", "Edge", [edge])])
            zloc = np.cross(ex, ey)
            cm = f.createIfcStructuralCurveMember(guid.new(), oh, str(eid), None, None, None, rep,
                                                  "PIN_JOINED_MEMBER" if kind == "truss" else "RIGID_JOINED_MEMBER",
                                                  D(zloc))
            pset(cm, "Pset_VertoSection", {"A": float(sec.A), "I": float(getattr(sec, "I", getattr(sec, "Iz", 0.0))),
                                           "h": float(h), "Secao": sec.name, "Material": mat.name,
                                           "E_kN_m2": float(mat.E), "nu": float(mat.nu), "Tipo": kind})
            if is3d:
                pset(cm, "Pset_VertoSection3D", {"Iy": float(sec.Iy), "Iz": float(sec.Iz), "J": float(sec.J),
                                                 "roll": float(e.roll)})
            curve_ent[eid] = cm
            for end, nid, rel in (("i", e.ni, ri), ("j", e.nj, rj)):
                ac = f.createIfcBoundaryNodeCondition(f"Rótula {eid}.{end}", None, None, None, None,
                                                      f.createIfcBoolean(False), None) if rel else None
                f.createIfcRelConnectsStructuralMember(guid.new(), oh, f"{eid}.{end}", None, cm, node_ent[nid],
                                                       ac, None, None, None)
            if eid in phys:
                f.createIfcRelAssignsToProduct(guid.new(), oh, None, None, [cm], None, phys[eid])
        groups = {}
        for case in model.cases:
            g = f.createIfcStructuralLoadGroup(guid.new(), oh, case, None, None, "LOAD_GROUP",
                                               "PERMANENT_G" if case.upper().startswith("G") else "VARIABLE_Q",
                                               "DEAD_LOAD_G" if case.upper().startswith("G") else "LIVE_LOAD_Q",
                                               1.0, None)
            groups[case] = (g, [])
        if is3d:
            nodal = [(n, v, c) for n, v, c in model.nodal_loads]
            dist = [(e, q, s, c) for e, q, s, c in model.dist_loads]
        else:
            nodal = [(l.node, np.array([l.Fx, 0.0, l.Fy, 0.0, -l.Mz, 0.0]), l.case) for l in model.nodal_loads]
            dist = []
            for l in model.dist_loads:
                if l.qx2 is not None or l.qy2 is not None or l.a != 0.0 or l.b is not None:
                    avisos.append(f"Carga trapezoidal/parcial em {l.element} ({l.case}) não exportada.")
                    continue
                if l.system == "global":
                    dist.append((l.element, np.array([l.qx, 0.0, l.qy]), "global", l.case))
                else:
                    L, c, s = model.geometry(model.elements[l.element])
                    gx, gy = c * l.qx - s * l.qy, s * l.qx + c * l.qy
                    dist.append((l.element, np.array([gx, 0.0, gy]), "global", l.case))
            for l in model.point_loads:
                avisos.append(f"Carga concentrada no vão de {l.element} ({l.case}) não exportada.")
            for l in model.thermal_loads:
                avisos.append(f"Temperatura em {l.element} ({l.case}) não exportada.")
        for k, (nid, v, case) in enumerate(nodal):
            load = f.createIfcStructuralLoadSingleForce(f"F{k}", *[float(x * KN) for x in v])
            act = f.createIfcStructuralPointAction(guid.new(), oh, f"F{k}", None, None, None, None, load,
                                                   "GLOBAL_COORDS", False)
            f.createIfcRelConnectsStructuralActivity(guid.new(), oh, None, None, node_ent[nid], act)
            groups[case][1].append(act)
        for k, (eid, q, system, case) in enumerate(dist):
            if is3d and system == "local":
                L, r = model.axes(model.elements[eid])
                q = r.T @ q
            load = f.createIfcStructuralLoadLinearForce(f"q{k}", *[float(x * KN) for x in q], None, None, None)
            act = f.createIfcStructuralCurveAction(guid.new(), oh, f"q{k}", None, None, None, None, load,
                                                   "GLOBAL_COORDS", False, "TRUE_LENGTH", "CONST")
            f.createIfcRelConnectsStructuralActivity(guid.new(), oh, None, None, curve_ent[eid], act)
            groups[case][1].append(act)
        for case, (g, acts) in groups.items():
            if acts:
                f.createIfcRelAssignsToGroup(guid.new(), oh, None, None, acts, None, g)
        f.createIfcRelAssignsToGroup(guid.new(), oh, None, None,
                                     [x for _, x in nodes_out] + list(curve_ent.values()), None, asm)
        asm.LoadedBy = [g for g, _ in groups.values()]
        f.createIfcRelServicesBuildings(guid.new(), oh, None, None, asm, [bldg])
    f.write(path)
    return {"avisos": avisos, "arquivo": path}


def _psets(el):
    import ifcopenshell.util.element as ue
    return ue.get_psets(el)


def import_ifc(path: str, default_E_kN_m2: float | None = None, tol: float = 1e-3, prefer: str = "analitico",
               force_3d: bool = False):
    """Lê um IFC e devolve um Model (2D, se tudo estiver no plano Y = 0) ou Model3D.

    prefer="analitico": usa IfcStructuralAnalysisModel se existir; senão, eixos de IfcBeam/IfcColumn/IfcMember.
    default_E_kN_m2: E para elementos sem propriedades mecânicas no arquivo.
    """
    _require()
    import ifcopenshell
    import ifcopenshell.util.placement as up
    import ifcopenshell.util.unit as uu

    f = ifcopenshell.open(path)
    ls = uu.calculate_unit_scale(f)                       # → metros
    members, supports, loads, avisos = [], {}, [], []
    curve = f.by_type("IfcStructuralCurveMember") if prefer == "analitico" else []
    if curve:
        node_xyz = {}
        for pc in f.by_type("IfcStructuralPointConnection"):
            vp = pc.Representation.Representations[0].Items[0]
            node_xyz[pc.id()] = (np.array(vp.VertexGeometry.Coordinates, float) * ls, pc)
        vid = {}
        for pc in f.by_type("IfcStructuralPointConnection"):
            vid[pc.Representation.Representations[0].Items[0].id()] = pc
        for cm in curve:
            edge = cm.Representation.Representations[0].Items[0]
            a, b = vid[edge.EdgeStart.id()], vid[edge.EdgeEnd.id()]
            ps = _psets(cm)
            sec = ps.get("Pset_VertoSection", {})
            sec3 = ps.get("Pset_VertoSection3D", {})
            rel = {"i": False, "j": False}
            for r in cm.ConnectedBy or []:
                c = r.AppliedCondition
                if c and c.is_a("IfcBoundaryNodeCondition") and c.RotationalStiffnessY and \
                        getattr(c.RotationalStiffnessY, "wrappedValue", None) is False:
                    rel["i" if r.RelatedStructuralConnection.id() == a.id() else "j"] = True
            members.append(dict(id=cm.Name, a=a, b=b, sec=sec, sec3=sec3,
                                kind="truss" if cm.PredefinedType == "PIN_JOINED_MEMBER" else "frame", rel=rel))
        for pc in f.by_type("IfcStructuralPointConnection"):
            supports[pc.id()] = pc.AppliedCondition
        groups = {g.id(): g.Name for g in f.by_type("IfcStructuralLoadGroup")}
        act_case = {}
        for rel in f.by_type("IfcRelAssignsToGroup"):
            if rel.RelatingGroup.is_a("IfcStructuralLoadGroup"):
                for o in rel.RelatedObjects:
                    act_case[o.id()] = rel.RelatingGroup.Name
        for rel in f.by_type("IfcRelConnectsStructuralActivity"):
            act = rel.RelatedStructuralActivity
            loads.append((rel.RelatingElement, act, act_case.get(act.id(), "G")))
        pts = {pc.id(): node_xyz[pc.id()][0] for pc in f.by_type("IfcStructuralPointConnection")}
        name_of = {pc.id(): (pc.Name or f"N{pc.id()}") for pc in f.by_type("IfcStructuralPointConnection")}
    else:
        pts, name_of = {}, {}
        for el in [*f.by_type("IfcBeam"), *f.by_type("IfcColumn"), *f.by_type("IfcMember")]:
            M = up.get_local_placement(el.ObjectPlacement)
            M[:3, 3] *= ls
            L = None
            for rep in el.Representation.Representations if el.Representation else []:
                for it in rep.Items:
                    if it.is_a("IfcExtrudedAreaSolid"):
                        L = it.Depth * ls
                        prof = it.SweptArea
                    if it.is_a("IfcPolyline") and rep.RepresentationIdentifier == "Axis":
                        L = float(np.linalg.norm(np.array(it.Points[-1].Coordinates) - np.array(it.Points[0].Coordinates))) * ls
            if L is None:
                avisos.append(f"{el.is_a()} {el.Name}: sem eixo/extrusão — ignorado.")
                continue
            P1 = M[:3, 3]
            P2 = P1 + M[:3, 2] * L
            ps = _psets(el)
            sec = dict(ps.get("Pset_VertoSection", {}))
            if not sec and prof.is_a("IfcRectangleProfileDef"):
                b, h = prof.XDim * ls, prof.YDim * ls
                sec = {"A": b * h, "I": b * h**3 / 12, "h": h, "Secao": prof.ProfileName or f"{b:.2f}x{h:.2f}"}
            mat_E = None
            import ifcopenshell.util.element as ue
            m = ue.get_material(el)
            if m is not None:
                mp = ue.get_psets(m).get("Pset_MaterialMechanical", {})
                if "YoungModulus" in mp:
                    mat_E = mp["YoungModulus"] / KN
                sec.setdefault("Material", m.Name)
            if "E_kN_m2" not in sec:
                if mat_E is None and default_E_kN_m2 is None:
                    raise ValueError(f"{el.Name}: material sem módulo E — informe default_E_kN_m2.")
                sec["E_kN_m2"] = mat_E or default_E_kN_m2
                avisos.append(f"{el.Name}: E = {sec['E_kN_m2']:.3g} kN/m² ({'arquivo' if mat_E else 'padrão'}).")
            idA, idB = f"p{len(pts)}", f"p{len(pts) + 1}"
            pts[idA], pts[idB] = P1, P2
            name_of[idA], name_of[idB] = idA, idB
            members.append(dict(id=el.Name or f"E{el.id()}", a=idA, b=idB, sec=sec, sec3={},
                                kind="truss" if el.is_a("IfcMember") else "frame", rel={"i": False, "j": False}))
        avisos.append("Modelo físico importado: apoios e cargas devem ser definidos no verto_struct.")

    # ---------------- fusão de nós coincidentes
    keys = list(pts)
    canon, coords = {}, []
    for k in keys:
        p = pts[k]
        for ci, q in enumerate(coords):
            if np.linalg.norm(p - q) < tol:
                canon[k] = ci
                break
        else:
            canon[k] = len(coords)
            coords.append(p)
    coords = np.array(coords)
    planar = (not force_3d) and np.allclose(coords[:, 1], 0.0, atol=tol) and all(not m["sec3"] for m in members)
    node_name = {}
    for k in keys:
        ci = canon[k]
        node_name.setdefault(ci, name_of.get(k) if isinstance(name_of.get(k), str) else f"N{ci}")

    from ..model import Material, Model, Section
    from ..frame3d import Model3D, Section3D
    mats = {}

    def mat(sec):
        key = (sec.get("Material", "mat"), sec["E_kN_m2"])
        if key not in mats:
            mats[key] = Material(key[0], key[1], sec.get("nu", 0.2))
        return mats[key]

    if planar:
        mdl = Model(f"IFC: {path.split('/')[-1]}")
        for ci, c in enumerate(coords):
            mdl.node(node_name[ci], c[0], c[2])
    else:
        mdl = Model3D(f"IFC: {path.split('/')[-1]}")
        for ci, c in enumerate(coords):
            mdl.node(node_name[ci], *c)
    kid = lambda x: canon[x.id()] if hasattr(x, "id") else canon[x]
    for m in members:
        s = m["sec"]
        na, nb = node_name[kid(m["a"])], node_name[kid(m["b"])]
        if planar:
            sec = Section(s.get("Secao", "sec"), s["A"], s.get("I", 0.0), s.get("h", 0.0))
            mdl.element(m["id"], na, nb, mat(s), sec, m["kind"], m["rel"]["i"], m["rel"]["j"])
        else:
            s3 = m["sec3"]
            if s3:
                sec = Section3D(s.get("Secao", "sec"), s["A"], s3["Iy"], s3["Iz"], s3["J"])
            else:
                h = s.get("h") or 0.1
                b = s["A"] / h
                sec = Section3D.rectangle(b, h, s.get("Secao"))
            mdl.element(m["id"], na, nb, mat(s), sec, m["kind"], s3.get("roll", 0.0) if s3 else 0.0)
    # apoios
    for pid, cond in supports.items():
        if cond is None:
            continue
        nm = node_name[canon[pid]]
        val = lambda v: (v is not None and getattr(v, "wrappedValue", v) is True)
        stiff = lambda v: (float(v.wrappedValue) / KN if v is not None and not isinstance(v.wrappedValue, bool) else 0.0)
        c = cond
        if planar:
            mdl.support(nm, val(c.TranslationalStiffnessX), val(c.TranslationalStiffnessZ), val(c.RotationalStiffnessY),
                        kx=stiff(c.TranslationalStiffnessX), ky=stiff(c.TranslationalStiffnessZ),
                        kr=stiff(c.RotationalStiffnessY))
        else:
            comps = [c.TranslationalStiffnessX, c.TranslationalStiffnessY, c.TranslationalStiffnessZ,
                     c.RotationalStiffnessX, c.RotationalStiffnessY, c.RotationalStiffnessZ]
            mdl.support(nm, *[val(v) for v in comps], springs=[stiff(v) for v in comps])
    # cargas
    for elem, act, case in loads:
        L = act.AppliedLoad
        if act.is_a("IfcStructuralPointAction") and L.is_a("IfcStructuralLoadSingleForce"):
            v = np.array([L.ForceX or 0, L.ForceY or 0, L.ForceZ or 0, L.MomentX or 0, L.MomentY or 0,
                          L.MomentZ or 0], float) / KN
            nm = node_name[canon[elem.id()]]
            if planar:
                mdl.load_node(nm, Fx=v[0], Fy=v[2], Mz=-v[4], case=case)
            else:
                mdl.load_node(nm, *v, case=case)
        elif act.is_a("IfcStructuralCurveAction") and L.is_a("IfcStructuralLoadLinearForce"):
            q = np.array([L.LinearForceX or 0, L.LinearForceY or 0, L.LinearForceZ or 0], float) / KN
            if planar:
                mdl.load_element(elem.Name, qx=q[0], qy=q[2], system="global", case=case)
            else:
                mdl.load_element(elem.Name, *q, system="global", case=case)
        else:
            avisos.append(f"Ação {act.is_a()} / {L.is_a()} não suportada — ignorada.")
    return mdl, avisos
