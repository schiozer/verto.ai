"""Soluções analíticas clássicas para benchmarking (Resistência dos Materiais / Teoria das Estruturas).

Fonte: fórmulas consagradas de vigas e pórticos elásticos lineares (Timoshenko & Gere;
Süssekind, Curso de Análise Estrutural; Kleinlogel para pórticos). Não são requisitos normativos.
Convenção: w e P como intensidades positivas (sentido da gravidade); flechas positivas para baixo.
"""
from __future__ import annotations

import math


def ss_beam_udl(w, L, E, I):
    """Viga biapoiada, carga uniforme w."""
    return {"R": w * L / 2, "M_max": w * L**2 / 8, "delta_max": 5 * w * L**4 / (384 * E * I),
            "theta_apoio": w * L**3 / (24 * E * I)}


def ss_beam_point_mid(P, L, E, I):
    """Viga biapoiada, carga concentrada P no meio do vão."""
    return {"R": P / 2, "M_max": P * L / 4, "delta_max": P * L**3 / (48 * E * I)}


def cantilever_point(P, L, E, I):
    """Balanço com carga P na extremidade livre."""
    return {"R": P, "M_engaste": P * L, "delta": P * L**3 / (3 * E * I), "theta": P * L**2 / (2 * E * I)}


def cantilever_udl(w, L, E, I):
    """Balanço com carga uniforme w."""
    return {"R": w * L, "M_engaste": w * L**2 / 2, "delta": w * L**4 / (8 * E * I),
            "theta": w * L**3 / (6 * E * I)}


def fixed_fixed_udl(w, L, E, I):
    """Viga biengastada, carga uniforme w."""
    return {"R": w * L / 2, "M_apoio": w * L**2 / 12, "M_vao": w * L**2 / 24,
            "delta_max": w * L**4 / (384 * E * I)}


def propped_cantilever_udl(w, L, E, I):
    """Viga engastada-apoiada, carga uniforme w (engaste em x=0)."""
    return {"R_engaste": 5 * w * L / 8, "R_apoio": 3 * w * L / 8, "M_engaste": w * L**2 / 8,
            "M_vao_max": 9 * w * L**2 / 128, "x_Mmax": 5 * L / 8}


def two_span_udl(w, L):
    """Viga contínua de dois vãos iguais L, carga uniforme w em ambos."""
    return {"R_extremo": 3 * w * L / 8, "R_central": 5 * w * L / 4, "M_central": w * L**2 / 8,
            "M_vao_max": 9 * w * L**2 / 128}


def fixed_fixed_settlement(delta, L, E, I):
    """Viga biengastada com recalque diferencial delta de um apoio."""
    return {"M_apoio": 6 * E * I * delta / L**2, "V": 12 * E * I * delta / L**3}


def apex_truss(P, a, h, E, A):
    """Duas barras inclinadas simétricas (vão 2a, altura h), carga P no topo, apoios fixos."""
    Ld = math.hypot(a, h)
    sin = h / Ld
    N = -P / (2 * sin)
    return {"N_barra": N, "delta_topo": P * Ld / (2 * E * A * sin**2), "L_barra": Ld}


def portal_fixed_lateral(H, h, L, Ic, Ib):
    """Pórtico biengastado (Kleinlogel), carga horizontal H no nível da viga, sem deformação axial.

    k = (Ib/L)/(Ic/h). Momentos em valor absoluto: base (A, D) e topo dos pilares (B, C).
    """
    k = (Ib / L) / (Ic / h)
    return {"k": k, "M_base": H * h / 2 * (3 * k + 1) / (6 * k + 1),
            "M_topo": H * h / 2 * 3 * k / (6 * k + 1), "V_pilar": H / 2}


def ss_beam_point(P, a, L, E, I):
    """Viga biapoiada, carga P a uma distância a do apoio A."""
    b = L - a
    return {"R_A": P * b / L, "R_B": P * a / L, "M_carga": P * a * b / L,
            "delta_carga": P * a**2 * b**2 / (3 * E * I * L)}


def fixed_fixed_point(P, a, L):
    """Viga biengastada, carga P a uma distância a de A (momentos de engaste em valor absoluto)."""
    b = L - a
    return {"M_A": P * a * b**2 / L**2, "M_B": P * a**2 * b / L**2,
            "R_A": P * b**2 * (3 * a + b) / L**3, "R_B": P * a**2 * (a + 3 * b) / L**3}


def ss_beam_triangular(w, L, E, I):
    """Viga biapoiada, carga triangular de 0 (em A) a w (em B)."""
    xd = L * math.sqrt(1 - math.sqrt(8 / 15))
    y = w * xd * (7 * L**4 - 10 * L**2 * xd**2 + 3 * xd**4) / (360 * E * I * L)
    return {"R_A": w * L / 6, "R_B": w * L / 3, "M_max": w * L**2 / (9 * math.sqrt(3)),
            "x_Mmax": L / math.sqrt(3), "delta_max": y, "x_delta": xd}


def fixed_fixed_triangular(w, L):
    """Viga biengastada, carga triangular de 0 (em A) a w (em B)."""
    return {"M_A": w * L**2 / 30, "M_B": w * L**2 / 20, "R_A": 3 * w * L / 20, "R_B": 7 * w * L / 20}


def cantilever_beam_column(P, H, L, E, I):
    """Pilar em balanço com compressão P e força horizontal H no topo (solução exata de 2ª ordem)."""
    k = math.sqrt(P / (E * I))
    delta = H * (math.tan(k * L) - k * L) / (k * P)
    return {"delta": delta, "M_base": H * L + P * delta, "Pcr": math.pi**2 * E * I / (4 * L**2)}


def euler(E, I, Lfl):
    """Carga crítica de Euler para comprimento de flambagem Lfl = K·L."""
    return math.pi**2 * E * I / Lfl**2
