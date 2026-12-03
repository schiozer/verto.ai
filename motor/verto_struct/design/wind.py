"""Vento — forças estáticas por pavimento (ABNT NBR 6123:2023, errata 2025).

Velocidade característica Vk = V0·S1·S2·S3; pressão dinâmica q = 0,613·Vk² (N/m²); força de arrasto Fa = Ca·q·Ae.
S2 = b·Fr·(z/10)^p com parâmetros da tabela de S2 (categorias I–V, classes A/B/C) — mesma forma da edição 1988;
CONFERIR os valores na edição 2023. V0 (isopletas), S1 (topografia) e Ca (ábacos de arrasto) são ENTRADAS:
o motor não os estima.
"""
from __future__ import annotations

import math

from .materials import Step

# (b, p) por categoria e classe; Fr só da categoria II   — CONFERIR NBR 6123:2023
S2_PARAM = {
    1: {"A": (1.10, 0.06), "B": (1.11, 0.065), "C": (1.12, 0.07)},
    2: {"A": (1.00, 0.085), "B": (1.00, 0.09), "C": (1.00, 0.10)},
    3: {"A": (0.94, 0.10), "B": (0.94, 0.105), "C": (0.93, 0.115)},
    4: {"A": (0.86, 0.12), "B": (0.85, 0.125), "C": (0.84, 0.135)},
    5: {"A": (0.74, 0.15), "B": (0.73, 0.16), "C": (0.71, 0.175)},
}
FR = {"A": 1.00, "B": 0.98, "C": 0.95}
ZG = {1: 250.0, 2: 300.0, 3: 350.0, 4: 420.0, 5: 500.0}          # altura gradiente (m)
S3 = {1: 1.10, 2: 1.00, 3: 0.95, 4: 0.88, 5: 0.83}                # grupos 1–5 — CONFERIR
CATEGORIAS = {1: "I — mar calmo, lagos, superfícies lisas", 2: "II — campo aberto, poucos obstáculos",
              3: "III — granjas, subúrbios esparsos, casas baixas", 4: "IV — cidade, subúrbio denso, zona industrial",
              5: "V — centro de grandes cidades, obstáculos altos"}


def classe(maior_dim: float) -> str:
    """Classe da edificação pela maior dimensão horizontal ou vertical: A ≤ 20 m, B ≤ 50 m, C > 50 m."""
    return "A" if maior_dim <= 20 else "B" if maior_dim <= 50 else "C"


def fator_s2(z: float, categoria: int, cls: str) -> float:
    b, p = S2_PARAM[categoria][cls]
    z = min(max(z, 5.0), ZG[categoria])          # tabela da norma começa em z ≤ 5 m
    return b * FR[cls] * (z / 10.0) ** p


def forcas_vento(V0: float, alturas: list, largura: float, Ca: float, categoria: int, S1: float = 1.0,
                 grupo_s3: int = 2, profundidade: float | None = None) -> dict:
    """Forças de arrasto por pavimento (kN) para vento perpendicular à fachada de largura 'largura'.

    alturas: cotas dos pavimentos acima do solo (m), crescentes. Área de influência: meia altura acima e abaixo
    (último pavimento: só a metade de baixo). Ca: coeficiente de arrasto do ábaco da norma (baixa ou alta turbulência).
    """
    H = alturas[-1]
    cls = classe(max(H, largura, profundidade or 0.0))
    s3 = S3[grupo_s3]
    linhas, passos = [], []
    zs = [0.0] + list(alturas)
    for i, z in enumerate(alturas):
        h_inf = (z - zs[i]) / 2
        h_sup = (alturas[i + 1] - z) / 2 if i + 1 < len(alturas) else 0.0
        s2 = fator_s2(z, categoria, cls)
        Vk = V0 * S1 * s2 * s3
        q = 0.613 * Vk**2 / 1e3                          # kN/m²
        F = Ca * q * largura * (h_inf + h_sup)
        linhas.append({"z": z, "S2": s2, "Vk": Vk, "q": q, "F": F})
    Ftot = sum(l["F"] for l in linhas)
    M0 = sum(l["F"] * l["z"] for l in linhas)
    b, p = S2_PARAM[categoria][cls]
    passos += [Step("Classe da edificação", "maior dimensão ≤ 20 / ≤ 50 / > 50 m", max(H, largura), f"m → classe {cls}", "NBR 6123"),
               Step("S2 = b·Fr·(z/10)^p", f"cat. {categoria}, classe {cls}: b = {b}, Fr = {FR[cls]}, p = {p}",
                    linhas[-1]["S2"], "(no topo)", "NBR 6123 — tabela S2, CONFERIR 2023"),
               Step("S1 · S3", f"S3 grupo {grupo_s3}", S1 * s3, "", "NBR 6123 — CONFERIR"),
               Step("Vk no topo", "V0·S1·S2·S3", linhas[-1]["Vk"], "m/s", "NBR 6123"),
               Step("q no topo", "0,613·Vk²", linhas[-1]["q"], "kN/m²", "NBR 6123"),
               Step("Força total de arrasto", "Σ Ca·q·Ae", Ftot, "kN", f"Ca = {Ca:g} (entrada)"),
               Step("Momento de tombamento na base", "Σ F·z", M0, "kN·m", "")]
    return {"classe": cls, "pavimentos": linhas, "F_total": Ftot, "M_base": M0, "passos": passos, "ok": True}
