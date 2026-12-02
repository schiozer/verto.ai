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
