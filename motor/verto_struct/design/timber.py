"""Peças de madeira de seção retangular — ABNT NBR 7190-1:2022 (base Eurocode 5).

Escopo: resistências de cálculo (kmod, γw), compressão paralela com estabilidade (kc, βc), flexão simples
e oblíqua, estabilidade lateral de vigas, cisalhamento e flexo-compressão.
Propriedades da madeira devem ser informadas pelo engenheiro (classe/espécie, NBR 7190-1 tabelas e
NBR 7190-3/4). Itens marcados CONFERIR (valores de kmod, βM, E0,05 padrão, fmk padrão) seguem a prática
consolidada e devem ser confirmados no texto oficial de 2022.
Unidades: dimensões em m, tensões em MPa, esforços em kN e kN·m.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .materials import Step

KMOD1 = {"permanente": 0.60, "longa": 0.70, "media": 0.80, "curta": 0.90, "instantanea": 1.10}   # CONFERIR
KMOD2 = {1: 1.0, 2: 1.0, 3: 0.8, 4: 0.8}                                                           # CONFERIR
GAMMA_W_NORMAL, GAMMA_W_CISALH = 1.4, 1.8


@dataclass
class Timber:
    fc0k: float               # MPa
    E0med: float              # MPa
    fv0k: float               # MPa
    fmk: float | None = None  # MPa (padrão = fc0k — CONFERIR)
    ft0k: float | None = None
    E005: float | None = None # MPa (padrão = 0,7·E0,med — CONFERIR)
    beta_c: float = 0.2       # 0,2 madeira serrada; 0,1 MLC
    name: str = ""

    def __post_init__(self):
        self.fmk = self.fc0k if self.fmk is None else self.fmk
        self.ft0k = self.fc0k if self.ft0k is None else self.ft0k
        self.E005 = 0.7 * self.E0med if self.E005 is None else self.E005


def kmod(duracao: str = "longa", classe_umidade: int = 2) -> float:
    return KMOD1[duracao] * KMOD2[classe_umidade]


def resistencias(m: Timber, km: float) -> dict:
    return {"fc0d": km * m.fc0k / GAMMA_W_NORMAL, "ft0d": km * m.ft0k / GAMMA_W_NORMAL,
            "fmd": km * m.fmk / GAMMA_W_NORMAL, "fv0d": km * m.fv0k / GAMMA_W_CISALH, "E0ef": km * m.E0med}


def kc_fator(m: Timber, L0: float, i: float):
    lam = L0 / i
    lrel = lam / math.pi * math.sqrt(m.fc0k / m.E005)
    if lrel <= 0.3:
        return 1.0, lam, lrel
    k = 0.5 * (1 + m.beta_c * (lrel - 0.3) + lrel**2)
    return 1 / (k + math.sqrt(k * k - lrel**2)), lam, lrel


def flexo_compressao(m: Timber, b: float, h: float, Nd: float, L0y: float, L0z: float,
                     Myd: float = 0.0, Mzd: float = 0.0, duracao: str = "longa", classe_umidade: int = 2,
                     km_ret: float = 0.7) -> dict:
    """Pilar retangular b × h (h na direção de y: My flete em torno de y? convenção: My usa W = b·h²/6).

    L0y: comprimento de flambagem para flambagem no plano de h (usa i = h/√12); L0z: no plano de b.
    Nd > 0 compressão [kN]; momentos [kN·m]. Retorna utilizações e kc.
    """
    km = kmod(duracao, classe_umidade)
    f = resistencias(m, km)
    A = b * h
    sN = Nd / A / 1e3
    sMy = abs(Myd) / (b * h**2 / 6) / 1e3
    sMz = abs(Mzd) / (h * b**2 / 6) / 1e3
    kcy, lamy, lry = kc_fator(m, L0y, h / math.sqrt(12))
    kcz, lamz, lrz = kc_fator(m, L0z, b / math.sqrt(12))
    if max(lamy, lamz) > 140:
        raise ValueError(f"Esbeltez {max(lamy, lamz):.0f} > 140: não permitido para peças comprimidas (CONFERIR limite).")
    if max(lry, lrz) <= 0.3:
        u1 = (sN / f["fc0d"]) ** 2 + sMy / f["fmd"] + km_ret * sMz / f["fmd"]
        u2 = (sN / f["fc0d"]) ** 2 + km_ret * sMy / f["fmd"] + sMz / f["fmd"]
        criterio = "resistência (λrel ≤ 0,3)"
    else:
        u1 = sN / (kcy * f["fc0d"]) + sMy / f["fmd"] + km_ret * sMz / f["fmd"]
        u2 = sN / (kcz * f["fc0d"]) + km_ret * sMy / f["fmd"] + sMz / f["fmd"]
        criterio = "estabilidade (kc)"
    u = max(u1, u2)
    passos = [Step("kmod", "kmod1·kmod2", km, "", "NBR 7190-1 — CONFERIR"),
              Step("fc0,d", "kmod·fc0,k/γw", f["fc0d"], "MPa", "γw = 1,4"),
              Step("fm,d", "kmod·fm,k/γw", f["fmd"], "MPa", ""),
              Step("λrel,y / λrel,z", "λ/π·√(fc0,k/E0,05)", lry, f"/ {lrz:.3f}", ""),
              Step("kc,y / kc,z", "1/(k + √(k² − λrel²)), k = 0,5[1 + βc(λrel − 0,3) + λrel²]", kcy, f"/ {kcz:.3f}", ""),
              Step("σN,d", "Nd/A", sN, "MPa", ""),
              Step("σMy,d / σMz,d", "M/W", sMy, f"/ {sMz:.3f} MPa", ""),
              Step(f"Utilização ({criterio})", "σN/(kc·fc0d) + σMy/fmd + km·σMz/fmd", u, "", "km = 0,7 (retangular)")]
    return {"util": u, "ok": u <= 1.0, "kcy": kcy, "kcz": kcz, "lambda_rel": (lry, lrz), "fd": f, "passos": passos}


def viga(m: Timber, b: float, h: float, Md: float, Vd: float, L1: float, duracao: str = "longa",
         classe_umidade: int = 2, gamma_f: float = 1.4, beta_E: float = 4.0) -> dict:
    """Viga retangular b × h: flexão, cisalhamento e estabilidade lateral (L1 = distância entre travamentos).

    βM pela expressão clássica βM = (1/0,26π)·(βE/γf)·(h/b)^1,5/(h/b − 0,63)^0,5 — CONFERIR tabela 8 da 2022.
    """
    km = kmod(duracao, classe_umidade)
    f = resistencias(m, km)
    sM = abs(Md) / (b * h**2 / 6) / 1e3
    tau = 1.5 * abs(Vd) / (b * h) / 1e3
    hb = h / b
    betaM = (1 / (0.26 * math.pi)) * (beta_E / gamma_f) * hb**1.5 / math.sqrt(hb - 0.63) if hb > 0.63 else 0.0
    lim = f["E0ef"] / (betaM * f["fmd"]) if betaM > 0 else float("inf")
    ok_lat = L1 / b <= lim
    passos = [Step("kmod", "kmod1·kmod2", km, "", "CONFERIR"),
              Step("σM,d", "Md/W", sM, "MPa", f"≤ fm,d = {f['fmd']:.2f} MPa"),
              Step("τd", "1,5·Vd/(b·h)", tau, "MPa", f"≤ fv0,d = {f['fv0d']:.2f} MPa (γw = 1,8)"),
              Step("βM", "(1/0,26π)(βE/γf)(h/b)^1,5/(h/b − 0,63)^0,5", betaM, "", "CONFERIR"),
              Step("L1/b", "≤ E0,ef/(βM·fm,d)", L1 / b, f"(lim {lim:.1f})", "estabilidade lateral")]
    if not ok_lat:
        passos.append(Step("Estabilidade lateral", "não atendida: verificar com kcrit ou travar a viga", 0, "", ""))
    ok = sM <= f["fmd"] and tau <= f["fv0d"] and ok_lat
    return {"ok": ok, "util_M": sM / f["fmd"], "util_V": tau / f["fv0d"], "ok_lateral": ok_lat, "passos": passos}
