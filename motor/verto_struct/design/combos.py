"""Combinações de ações — ABNT NBR 8681 e NBR 6118:2023 (11.7, 11.8; tabelas 11.1 e 11.2).

Gera dicionários {caso: fator} prontos para solve(model, factors=...).
Os coeficientes são PARÂMETROS com valores padrão usuais (γg = γq = 1,4; γεq = 1,2; ψ da tabela 11.2).
CONFERIR: a tabela 11.1 foi revisada na NBR 6118:2023 (possibilidade de redução de γg condicionada à
NBR 8681). O engenheiro deve confirmar os coeficientes do projeto.
"""
from __future__ import annotations

from dataclasses import dataclass

PSI = {   # (ψ0, ψ1, ψ2) — tabela 11.2
    "residencial": (0.5, 0.4, 0.3),
    "comercial": (0.7, 0.6, 0.4),          # escritórios, lojas, locais com elevada concentração de pessoas
    "biblioteca": (0.8, 0.7, 0.6),         # bibliotecas, arquivos, oficinas, garagens
    "vento": (0.6, 0.3, 0.0),
    "temperatura": (0.6, 0.5, 0.3),
}


@dataclass
class Action:
    case: str
    kind: str            # "G" permanente | "Q" variável | "T" deformação imposta (temperatura/retração)
    category: str = ""   # chave de PSI para variáveis


def elu_normais(actions: list[Action], gamma_g=1.4, gamma_g_fav=1.0, gamma_q=1.4, gamma_eq=1.2,
                incluir_favoraveis: bool = True) -> dict[str, dict]:
    """Combinações últimas normais: cada variável como principal; permanentes desfavoráveis e favoráveis."""
    G = [a for a in actions if a.kind == "G"]
    V = [a for a in actions if a.kind in ("Q", "T")]
    out = {}
    gammas_G = [("Gdesf", gamma_g)] + ([("Gfav", gamma_g_fav)] if incluir_favoraveis else [])
    for gname, gg in gammas_G:
        if not V:
            out[f"ELU {gname}"] = {a.case: gg for a in G}
        for p in V:
            f = {a.case: gg for a in G}
            for a in V:
                g = gamma_eq if a.kind == "T" else gamma_q
                psi0 = PSI[a.category][0]
                f[a.case] = g * (1.0 if a is p else psi0)
            out[f"ELU {gname} — principal {p.case}"] = f
    return out


def els(actions: list[Action]) -> dict[str, dict]:
    """Quase permanente (deformações — ELS-DEF) e frequentes (fissuração/vibração — ELS-F, ELS-W), 11.8.3.1."""
    G = [a for a in actions if a.kind == "G"]
    V = [a for a in actions if a.kind in ("Q", "T")]
    qp = {a.case: 1.0 for a in G}
    for a in V:
        qp[a.case] = PSI[a.category][2]
    out = {"ELS quase permanente": qp}
    for p in V:
        f = {a.case: 1.0 for a in G}
        for a in V:
            f[a.case] = PSI[a.category][1] if a is p else PSI[a.category][2]
        out[f"ELS frequente — principal {p.case}"] = f
    return out
