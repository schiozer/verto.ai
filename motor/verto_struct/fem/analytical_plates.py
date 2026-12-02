"""Soluções de referência para placas retangulares (benchmarking do MEF).

- Navier (série dupla) para placa simplesmente apoiada: Kirchhoff e correção de Mindlin
  (Timoshenko & Woinowsky-Krieger, Theory of Plates and Shells, cap. 5; Wang, Reddy & Lee,
  Shear Deformable Beams and Plates, 2000: w_M = w_K + ℳ/(κGh) para placa poligonal apoiada).
- Placa quadrada engastada, carga uniforme, ν = 0,3: valores de alta precisão
  (Taylor & Govindjee, 2004 — w = 0,00126532 qa⁴/D) e Timoshenko (tabela 35, momentos).
Convenção: q e P para baixo positivos; flecha positiva para baixo; momento positivo traciona embaixo.
"""
from __future__ import annotations

import math

import numpy as np


def navier_ss(a, b, D, x, y, q=None, P=None, x0=None, y0=None, nu=0.3, terms=199,
              shear_rigidity=None):
    """Placa a×b simplesmente apoiada. Carga uniforme q ou concentrada P em (x0, y0).

    shear_rigidity = κ·G·h para incluir deformação por cortante (Mindlin). Retorna w, mx, my
    (momentos só para carga uniforme — a série de momentos sob carga pontual diverge no ponto).
    """
    w = mx = my = 0.0
    for m in range(1, terms + 1):
        for n in range(1, terms + 1):
            if q is not None:
                if m % 2 == 0 or n % 2 == 0:
                    continue
                qmn = 16 * q / (math.pi**2 * m * n)
            else:
                qmn = 4 * P / (a * b) * math.sin(m * math.pi * x0 / a) * math.sin(n * math.pi * y0 / b)
            lam = (m / a) ** 2 + (n / b) ** 2
            Wk = qmn / (D * math.pi**4 * lam**2)
            Ws = qmn / (shear_rigidity * math.pi**2 * lam) if shear_rigidity else 0.0
            s = math.sin(m * math.pi * x / a) * math.sin(n * math.pi * y / b)
            w += (Wk + Ws) * s
            if q is not None:
                mx += D * math.pi**2 * Wk * ((m / a) ** 2 + nu * (n / b) ** 2) * s
                my += D * math.pi**2 * Wk * (nu * (m / a) ** 2 + (n / b) ** 2) * s
    return {"w": w, "mx": mx, "my": my}


def clamped_square_udl(q, a, D):
    """Placa quadrada engastada nas 4 bordas, carga uniforme, ν = 0,3 (Kirchhoff)."""
    return {"w_centro": 0.00126532 * q * a**4 / D,
            "m_centro": 0.0229 * q * a**2,         # Timoshenko 0,0231 (tabela); valor refinado 0,0229
            "m_borda_meio": -0.0513 * q * a**2}
