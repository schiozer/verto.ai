"""Fundações — parte 3: recalque por adensamento de argila (Terzaghi) e radier (placa sobre base elástica).

Adensamento unidimensional: acréscimo de tensão sob o centro da sapata/radier por Boussinesq (retângulo flexível,
fórmula de Newmark/Holl por superposição de 4 cantos), tensão efetiva inicial com nível d'água, argila normalmente
adensada ou pré-adensada (Cr até σ'p, Cc depois), subcamadas ≤ 0,5 m; evolução no tempo pela solução de Terzaghi
U(Tv) = 1 − Σ 2/M²·e^(−M²·Tv), M = π(2m + 1)/2.

Radier: placa MITC4 sobre molas de Winkler (coeficiente de reação vertical k informado pelo engenheiro/geotécnico),
pilares como cargas concentradas; pressão no solo k·w; Wood-Armer nas duas faces; punção nos pilares internos com
o alívio da pressão do solo dentro do contorno; distorção angular entre pilares vizinhos.

Unidades: m, kN, kPa; cv em m²/ano.
"""
from __future__ import annotations

import math

import numpy as np

from .materials import Concrete, Step, Steel

GAMMA_W = 10.0


def _canto(m, n):
    """Fator de influência de Newmark para o canto de um retângulo (m = B/z, n = L/z)."""
    s = m * m + n * n + 1
    a = 2 * m * n * math.sqrt(s)
    return (a / (s + m * m * n * n) * (s + 1) / s + math.atan2(a, s - m * m * n * n)) / (4 * math.pi)


def acrescimo_centro(q: float, B: float, L: float, z: float) -> float:
    """Δσz sob o centro de um retângulo B × L com carga uniforme q (Boussinesq)."""
    if z <= 1e-9:
        return q
    return 4 * q * _canto(B / 2 / z, L / 2 / z)


def grau_adensamento(Tv: float) -> float:
    if Tv <= 0:
        return 0.0
    U = 1.0
    for k in range(200):
        M = math.pi * (2 * k + 1) / 2
        U -= 2 / M**2 * math.exp(-M**2 * Tv)
    return max(min(U, 1.0), 0.0)


def recalque_adensamento(B: float, L: float, q: float, Df: float, camadas: list, NA: float = 0.0,
                         tempos=(0.5, 1, 2, 5, 10, 20), sub: float = 0.5) -> dict:
    """camadas: lista de dicts de cima para baixo (a partir da superfície):
    {"h": espessura, "gamma": peso específico (sat. abaixo do NA), "tipo": "argila" | "areia",
     argila: "e0", "Cc", "Cr", "sigma_p" (kPa) ou "OCR", "cv" (m²/ano), "drenagem": "dupla" | "simples"}.
    q: tensão média aplicada na cota de apoio Df; o alívio da escavação (σv0 em Df) é descontado."""
    # tensão vertical total e efetiva
    def sigma_v(z):
        s, topo = 0.0, 0.0
        for c in camadas:
            dz = min(max(z - topo, 0.0), c["h"])
            s += dz * c["gamma"]
            topo += c["h"]
            if z <= topo:
                break
        return s

    def u(z):
        return max(z - NA, 0.0) * GAMMA_W

    q_liq = q - sigma_v(Df)
    if q_liq <= 0:
        raise ValueError("Carga líquida nula ou negativa (a escavação alivia mais do que a carga): sem adensamento.")
    passos = [Step("Carga líquida na cota de apoio", f"q − σv0(Df = {Df:g} m)", q_liq, "kPa", "")]
    total, por_camada, topo = 0.0, [], 0.0
    for idx, c in enumerate(camadas):
        base = topo + c["h"]
        if c.get("tipo", "argila") != "argila" or base <= Df:
            topo = base
            continue
        z0 = max(topo, Df)
        H = base - z0
        n = max(1, math.ceil(H / sub))
        rho = 0.0
        for k in range(n):
            zm = z0 + (k + 0.5) * H / n
            s0 = sigma_v(zm) - u(zm)
            ds = acrescimo_centro(q_liq, B, L, zm - Df)
            sf = s0 + ds
            sp = c.get("sigma_p") or s0 * c.get("OCR", 1.0)
            sp = max(sp, s0)
            if sf <= sp:
                eps = c["Cr"] * math.log10(sf / s0)
            else:
                eps = c["Cr"] * math.log10(sp / s0) + c["Cc"] * math.log10(sf / sp)
            rho += H / n / (1 + c["e0"]) * eps
        Hd = H / 2 if c.get("drenagem", "dupla") == "dupla" else H
        evol = [(t, rho * grau_adensamento(c.get("cv", 1.0) * t / Hd**2)) for t in tempos]
        t90 = 0.848 * Hd**2 / c.get("cv", 1.0)
        por_camada.append({"camada": idx + 1, "de": z0, "ate": base, "rho": rho, "Hd": Hd, "t90": t90, "evol": evol})
        passos += [Step(f"Camada {idx + 1}: recalque final", f"Σ H/(1+e0)·[Cr·log(σ'p/σ'0) + Cc·log(σ'f/σ'p)], {n} subcamadas",
                        rho * 1e3, "mm", "Terzaghi"),
                   Step(f"Camada {idx + 1}: t90", f"0,848·Hd²/cv, Hd = {Hd:.2f} m", t90, "anos", "")]
        total += rho
        topo = base
    tempos_tot = [(t, sum(dict(c_["evol"])[t] for c_ in por_camada)) for t in tempos]
    passos.append(Step("Recalque por adensamento (final)", "soma das camadas de argila", total * 1e3, "mm", ""))
    return {"total": total * 1e3, "camadas": por_camada, "tempos": [(t, r * 1e3) for t, r in tempos_tot], "q_liq": q_liq,
            "passos": passos}


# ====================================================================== radier
def radier(Lx: float, Ly: float, h: float, pilares: list, k: float, sigma_adm: float, c: Concrete, s: Steel,
           cob: float = 0.04, div: float = 0.25, lim_distorcao: float = 1 / 500) -> dict:
    """Radier liso de espessura h sob pilares [{"x", "y", "c1", "c2", "G", "Q"}] (cargas de serviço, kN).

    k: coeficiente de reação vertical [kN/m³]; sigma_adm: tensão admissível do solo [kPa]."""
    from ..fem.mesh import Mesh2D
    from ..fem.plate import PlateModel, wood_armer
    from .slab import armadura_laje, puncao_pilar_interno

    if not pilares:
        raise ValueError("Informe ao menos um pilar.")
    xs = {0.0, Lx}
    ys = {0.0, Ly}
    for p in pilares:
        if not (0 <= p["x"] <= Lx and 0 <= p["y"] <= Ly):
            raise ValueError(f"Pilar em ({p['x']}, {p['y']}) fora do radier.")
        xs.add(round(p["x"], 6))
        ys.add(round(p["y"], 6))

    def grade(pontos):
        pontos = sorted(pontos)
        out = [pontos[0]]
        for a, b in zip(pontos[:-1], pontos[1:]):
            n = max(1, math.ceil((b - a) / div))
            out += list(np.linspace(a, b, n + 1)[1:])
        return np.array(out)
    X, Y = grade(xs), grade(ys)
    nxn, nyn = len(X), len(Y)
    XX, YY = np.meshgrid(X, Y)
    mesh = Mesh2D(np.column_stack([XX.ravel(), YY.ravel()]),
                  np.array([[j * nxn + i, j * nxn + i + 1, (j + 1) * nxn + i + 1, (j + 1) * nxn + i]
                            for j in range(nyn - 1) for i in range(nxn - 1)], int))
    pp = 25.0 * h

    def modelo(fG, fQ, peso):
        pm = PlateModel(mesh, c.Ecs, 0.2, h, "radier")
        pm.elastic_foundation(k)
        if peso:
            pm.pressure(peso)
        for p in pilares:
            pm.point_load(p["x"], p["y"], fG * p["G"] + fQ * p["Q"])
        return pm.solve()
    serv = modelo(1.0, 1.0, pp)
    elu = modelo(1.4, 1.4, 0.0)                     # peso próprio uniforme não gera flexão em base de Winkler
    w = serv.deflection
    press = k * w
    nd = elu.nodal()
    wa = wood_armer(nd["mx"], nd["my"], nd["mxy"])
    d1 = h - cob - 0.008
    d2 = d1 - 0.012
    arm = {}
    memo = []
    for nome, mval, dd, tipo in (("x inferior", wa["mx_inf"].max(), d1, "positiva_bidirecional"),
                                 ("y inferior", wa["my_inf"].max(), d2, "positiva_bidirecional"),
                                 ("x superior", -wa["mx_sup"].min(), d1, "negativa"),
                                 ("y superior", -wa["my_sup"].min(), d2, "negativa")):
        r = armadura_laje(float(mval), h, dd, c, s, tipo)
        arm[nome] = {"md": float(mval), "As": r["As_cm2_m"], "sug": r["sugestao"], "ok": r["ok"]}
        memo.append((f"Armadura {nome} (md = {mval:.1f} kN·m/m, Wood-Armer)", r))
    # punção
    pun = []
    ok = True
    for p in pilares:
        interno = (p["x"] - p["c1"] / 2 > 1e-6 + 2 * d1 and p["x"] + p["c1"] / 2 < Lx - 2 * d1 and
                   p["y"] - p["c2"] / 2 > 2 * d1 and p["y"] + p["c2"] / 2 < Ly - 2 * d1)
        item = {"pilar": p.get("id", f"({p['x']:g}; {p['y']:g})"), "interno": bool(interno)}
        if interno:
            # pressão do solo (ELU) dentro do contorno C' alivia a força
            nn = mesh.closest(p["x"], p["y"])
            p_elu = k * float(elu.deflection[nn])
            area_c = p["c1"] * p["c2"] + 2 * 2 * d1 * (p["c1"] + p["c2"]) + math.pi * (2 * d1) ** 2
            Fsd = 1.4 * (p["G"] + p["Q"]) - p_elu * area_c
            dmed = (d1 + d2) / 2
            rho = min(math.sqrt(arm["x superior"]["As"] * arm["y superior"]["As"]) * 1e-4 / dmed, 0.02)
            pr = puncao_pilar_interno(max(Fsd, 0.0), p["c1"], p["c2"], dmed, rho, rho, c)
            item.update({"Fsd": Fsd, "util": pr["utilizacao"], "ok": pr["ok"], "passos": pr["passos"]})
            ok &= bool(pr["ok"])
        pun.append(item)
    # distorção angular entre pilares vizinhos
    recs = [(p, float(w[mesh.closest(p["x"], p["y"])])) for p in pilares]
    dist = 0.0
    for i, (a, wa_) in enumerate(recs):
        for b, wb_ in recs[i + 1:]:
            Lab = math.hypot(a["x"] - b["x"], a["y"] - b["y"])
            if Lab > 0:
                dist = max(dist, abs(wa_ - wb_) / Lab)
    pmax, pmin = float(press.max()), float(press.min())
    ok &= pmax <= sigma_adm and pmin >= 0 and dist <= lim_distorcao and all(a["ok"] for a in arm.values())
    soma = sum(p["G"] + p["Q"] for p in pilares) + pp * Lx * Ly
    passos = [Step("Malha", f"{nxn - 1} × {nyn - 1} elementos (≈ {div:g} m)", Lx, f"× {Ly:g} m; h = {h:g} m", ""),
              Step("Carga total de serviço", "Σ pilares + peso próprio", soma, "kN", ""),
              Step("Pressão média", "carga/área", soma / (Lx * Ly), "kPa", ""),
              Step("Pressão no solo máx. / mín.", "k·w (serviço)", pmax, f"/ {pmin:.1f} kPa (σadm = {sigma_adm:g})", "NBR 6122:2022"),
              Step("Recalque máx. / mín. (molas)", "w de serviço", float(w.max()) * 1e3, f"/ {float(w.min()) * 1e3:.1f} mm", "Winkler"),
              Step("Distorção angular máx. entre pilares", "Δw/L", dist, f"(lim. 1/{1 / lim_distorcao:.0f})", "Bjerrum — CONFERIR")]
    avisos = ["k (coeficiente de reação vertical) deve vir do estudo geotécnico; o modelo de Winkler não transmite "
              "cisalhamento entre molas — compare com recalques calculados (aba Recalque).",
              "Punção verificada só em pilares internos (bordas e cantos: Emenda 1:2026 — não implementado).",
              "Pilares como cargas num nó: os momentos sob os pilares são valores de pico (a favor da segurança)."]
    if pmin < 0:
        avisos.append("Há pressão negativa (tração) no solo: o radier descola — aumente h ou o balanço nas bordas.")
    return {"ok": bool(ok), "pmax": pmax, "pmin": pmin, "wmax": float(w.max()) * 1e3, "wmin": float(w.min()) * 1e3,
            "distorcao": dist, "arm": arm, "puncao": pun, "passos": passos, "memo": memo, "avisos": avisos,
            "mapa": {"x": X.tolist(), "y": Y.tolist(), "pressao": press.reshape(nyn, nxn).tolist(),
                     "mx": (nd["mx"] / 1.4).reshape(nyn, nxn).tolist()}}
