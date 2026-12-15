"""Método das faixas finitas (FSM) semianalítico para perfis de parede fina — flambagem elástica.

Faixas com extremidades simplesmente apoiadas e uma meia-onda senoidal de comprimento L (formulação de Cheung,
como no CUFSM de Schafer & Ádány). Cada linha nodal tem 4 graus de liberdade: u (no plano da faixa, transversal),
v (longitudinal), w (normal à faixa) e θ (rotação em torno do eixo longitudinal).

Uso típico: curva de assinatura (fator de carga crítico × meia-onda) para identificar os mínimos local,
distorcional e global e obter Ndist / Mdist da ABNT NBR 14762:2010 (9.7.3 e 9.8.2.3), que exige análise de
estabilidade elástica para esses valores.

Unidades: as do chamador (coerentes). Tensão de referência positiva = compressão.
"""
from __future__ import annotations

import math

import numpy as np

_GP = np.polynomial.legendre.leggauss(4)


def _matrizes_faixa(b, t, E, nu, k, T1, T2):
    """Rigidez elástica e geométrica (8×8) de uma faixa, gl [u1 v1 w1 θ1 u2 v2 w2 θ2], já integradas em y (fator L/2
    omitido, comum a todas as faixas)."""
    D = E / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    Db = D * t**3 / 12
    Ke = np.zeros((8, 8))
    Kg = np.zeros((8, 8))
    iu, iv, iw = [0, 4], [1, 5], [2, 3, 6, 7]
    for xg, wg in zip(*_GP):
        xi = (xg + 1) / 2
        dx = wg * b / 2
        Nl = np.array([1 - xi, xi])
        dNl = np.array([-1.0, 1.0]) / b
        # Hermite em x: w = H·[w1, θ1, w2, θ2]
        H = np.array([1 - 3 * xi**2 + 2 * xi**3, b * (xi - 2 * xi**2 + xi**3), 3 * xi**2 - 2 * xi**3, b * (-xi**2 + xi**3)])
        dH = np.array([-6 * xi + 6 * xi**2, b * (1 - 4 * xi + 3 * xi**2), 6 * xi - 6 * xi**2, b * (-2 * xi + 3 * xi**2)]) / b
        d2H = np.array([-6 + 12 * xi, b * (-4 + 6 * xi), 6 - 12 * xi, b * (-2 + 6 * xi)]) / b**2
        # membrana: εx (sen), εy (sen), γxy (cos)
        Bm = np.zeros((3, 8))
        Bm[0, iu] = dNl
        Bm[1, iv] = -k * Nl
        Bm[2, iu] = k * Nl
        Bm[2, iv] = dNl
        # flexão: κx (sen), κy (sen), κxy (cos)
        Bb = np.zeros((3, 8))
        Bb[0, iw] = -d2H
        Bb[1, iw] = k**2 * H
        Bb[2, iw] = 2 * k * dH
        Ke += (t * Bm.T @ D @ Bm + Bb.T @ Db @ Bb) * dx
        sig = T1 * (1 - xi) + T2 * xi
        Gu = np.zeros(8); Gu[iu] = Nl
        Gv = np.zeros(8); Gv[iv] = Nl
        Gw = np.zeros(8); Gw[iw] = H
        Kg += sig * t * k**2 * (np.outer(Gu, Gu) + np.outer(Gv, Gv) + np.outer(Gw, Gw)) * dx
    return Ke, Kg


def flambagem(nos, faixas, t, E, nu, tensoes, L, n_modos=1):
    """Fatores de carga críticos para meia-onda L.

    nos: (n, 2) coordenadas da linha média; faixas: [(i, j), ...]; tensoes: tensão de referência em cada nó.
    Devolve (fatores crescentes, modos) — o fator multiplica as tensões de referência.
    """
    nos = np.asarray(nos, float)
    n = len(nos)
    K = np.zeros((4 * n, 4 * n))
    G = np.zeros((4 * n, 4 * n))
    k = math.pi / L
    for i, j in faixas:
        dX, dZ = nos[j] - nos[i]
        b = math.hypot(dX, dZ)
        c, s = dX / b, dZ / b
        Ke, Kg = _matrizes_faixa(b, t, E, nu, k, tensoes[i], tensoes[j])
        R = np.zeros((8, 8))
        for a in (0, 4):           # local [u v w θ] ← global [X Y Z θ]
            R[a, a], R[a, a + 2] = c, s
            R[a + 1, a + 1] = 1
            R[a + 2, a], R[a + 2, a + 2] = -s, c
            R[a + 3, a + 3] = 1
        idx = [4 * i + q for q in range(4)] + [4 * j + q for q in range(4)]
        K[np.ix_(idx, idx)] += R.T @ Ke @ R
        G[np.ix_(idx, idx)] += R.T @ Kg @ R
    # K·φ = λ·G·φ; G pode ser indefinida → resolver G·φ = (1/λ)·K·φ (K positiva definida)
    Lc = np.linalg.cholesky(K)                   # só numpy (o navegador carrega o scipy apenas em algumas abas)
    Li = np.linalg.inv(Lc)
    mu, W = np.linalg.eigh(Li @ G @ Li.T)
    V = Li.T @ W
    pos = mu > 1e-14
    lam = 1 / mu[pos]
    V = V[:, pos]
    ordem = np.argsort(lam)
    return lam[ordem][:n_modos], V[:, ordem][:, :n_modos]


def malha_ue(bw, bf, D, t, div=(4, 8, 4)):
    """Linha média de U (D = 0) ou Ue com cantos vivos. Coordenadas (X, Z): Z ao longo da alma, alma em X = 0,
    abas para +X. Devolve (nos, faixas). div = (enrijecedor, alma, aba) subdivisões."""
    h = bw - t
    b = bf - (t if D else t / 2)
    d = D - t / 2 if D else 0.0
    pts = []
    if D:
        pts += [(b, -h / 2 + d * (1 - q / div[0])) for q in range(div[0])]
    pts += [(b * (1 - q / div[2]), -h / 2) for q in range(div[2])]
    pts += [(0.0, -h / 2 + h * q / div[1]) for q in range(div[1])]
    pts += [(b * q / div[2], h / 2) for q in range(div[2] + (0 if D else 1))]
    if D:
        pts += [(b, h / 2 - d * q / div[0]) for q in range(div[0] + 1)]
    nos = np.array(pts)
    return nos, [(i, i + 1) for i in range(len(nos) - 1)]


def assinatura(nos, faixas, t, E, nu, tensoes, Ls):
    """Curva de assinatura: menor fator de carga para cada meia-onda."""
    return np.array([flambagem(nos, faixas, t, E, nu, tensoes, L)[0][0] for L in Ls])


def minimos(Ls, lam):
    """Índices dos mínimos locais interiores da curva (em ordem de L)."""
    return [i for i in range(1, len(lam) - 1) if lam[i] < lam[i - 1] and lam[i] <= lam[i + 1]]


def _refinar(f, a, b, it=25):
    """Mínimo de f em [a, b] por seção áurea (em log L)."""
    g = (math.sqrt(5) - 1) / 2
    la, lb = math.log(a), math.log(b)
    c, d = lb - g * (lb - la), la + g * (lb - la)
    fc, fd = f(math.exp(c)), f(math.exp(d))
    for _ in range(it):
        if fc < fd:
            lb, d, fd = d, c, fc
            c = lb - g * (lb - la)
            fc = f(math.exp(c))
        else:
            la, c, fc = c, d, fd
            d = la + g * (lb - la)
            fd = f(math.exp(d))
    x = math.exp((la + lb) / 2)
    return x, f(x)


def distorcional_ue(bw, bf, D, t, E, nu, carga="compressao", Lm=None):
    """Carga crítica distorcional elástica de perfil Ue (dimensões externas; unidades coerentes).

    carga: "compressao" → devolve Ndist (força); "flexao" → Mdist (momento em torno do eixo de maior inércia,
    aba em Z > 0 comprimida). Lm: comprimento entre travamentos que impedem a distorção (limita a meia-onda).
    Devolve dict com valor crítico, meia-onda distorcional Ld e a curva de assinatura.
    """
    if not D:
        raise ValueError("Flambagem distorcional só se aplica a perfil com enrijecedor de borda (Ue).")
    nos, fx = malha_ue(bw, bf, D, t)
    h = bw - t
    if carga == "compressao":
        tens = np.ones(len(nos))
    else:
        tens = nos[:, 1] / (bw / 2)              # σ = 1 na fibra externa comprimida
    L_ = np.array([np.linalg.norm(nos[j] - nos[i]) for i, j in fx])
    A = t * L_.sum()
    zc = sum(t * Lk * (nos[i, 1] + nos[j, 1]) / 2 for Lk, (i, j) in zip(L_, fx)) / A
    Ix = sum(t * Lk * (((nos[i, 1] - zc) ** 2 + (nos[i, 1] - zc) * (nos[j, 1] - zc) + (nos[j, 1] - zc) ** 2) / 3)
             for Lk, (i, j) in zip(L_, fx))
    ref = A if carga == "compressao" else Ix / (bw / 2)     # P = λ·A·1 ; M = λ·W·1
    Ls = np.geomspace(0.3 * min(bf, h), 30 * bw, 34)
    lam = assinatura(nos, fx, t, E, nu, tens, Ls)
    mins = minimos(Ls, lam)
    f = lambda L: flambagem(nos, fx, t, E, nu, tens, L)[0][0]
    # mínimo distorcional: entre os mínimos com meia-onda > 1,5·(maior entre aba e enrijecedor), o mais próximo
    # (em escala log) da meia-onda analítica de Schafer (AISI S100, Apêndice 2)
    La = _ld_analitico(bw, bf, D, t, nu)
    cand = [i for i in mins if Ls[i] > 1.5 * max(bf, D) and Ls[i] < 6 * La]
    if cand:
        i = min(cand, key=lambda q: abs(math.log(Ls[q] / La)))
        Ld, lam_d = _refinar(f, Ls[i - 1], Ls[i + 1], it=18)
        distinto = True
    else:
        # sem mínimo distinto: meia-onda distorcional estimada pela expressão analítica (Schafer, AISI S100 App. 2)
        Ld = La
        lam_d = f(Ld)
        distinto = False
    limitado = False
    if Lm and Lm < Ld:
        lam_d, Ld, limitado = f(Lm), Lm, True
    return {"critico": lam_d * ref, "Ld": Ld, "distinto": distinto, "limitado": limitado,
            "curva": (Ls, lam * ref), "ref": ref}


def _ld_analitico(bw, bf, D, t, nu):
    ho, b, d = bw - t, bf - t, D - t / 2
    Ixf = t * (t**2 * b**2 + 4 * b * d**3 + t**2 * b * d + d**4) / (12 * (b + d))
    Iyf = t * (b**4 + 4 * d * b**3) / (12 * (b + d))
    Ixyf = t * b**2 * d**2 / (4 * (b + d))
    xo = b**2 / (2 * (b + d))
    hx = -(b**2 + 2 * d * b) / (2 * (b + d))
    return (6 * math.pi**4 * ho * (1 - nu**2) / t**3 * (Ixf * (xo - hx) ** 2 - Ixyf**2 / Iyf * (xo - hx) ** 2)) ** 0.25
