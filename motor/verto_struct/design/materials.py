"""Materiais para concreto armado — ABNT NBR 6118:2023 (+ Emenda 1:2026).

Unidades de ENTRADA: fck, fyk em MPa (prática de projeto). Propriedades em kN/m² (SI do motor),
com espelhos em MPa (sufixo _MPa). Cada grandeza indica o item da norma de onde vem.

ATENÇÃO: os valores e expressões seguem a NBR 6118:2023. Itens cuja redação de 2023/2026 não foi
conferida no texto oficial estão marcados com "CONFERIR" — o engenheiro responsável deve validá-los.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

NORMA = "ABNT NBR 6118:2023 + Emenda 1:2026"


@dataclass
class Step:
    """Passo rastreável de cálculo (vai para o memorial)."""
    descricao: str
    formula: str
    valor: float
    unidade: str = ""
    ref: str = ""

    def md(self) -> str:
        v = f"{self.valor:.4g}" if isinstance(self.valor, (int, float)) else str(self.valor)
        return f"| {self.descricao} | `{self.formula}` | {v} {self.unidade} | {self.ref} |"


@dataclass
class Concrete:
    fck: float                 # MPa
    gamma_c: float = 1.4       # 12.4.1 (combinações normais)
    alpha_E: float = 1.0       # 8.2.8: 1,2 basalto/diabásio; 1,0 granito/gnaisse; 0,9 calcário; 0,7 arenito
    name: str = ""

    def __post_init__(self):
        if not 20 <= self.fck <= 90:
            raise ValueError("NBR 6118 cobre C20 a C90.")
        self.name = self.name or f"C{self.fck:g}"

    # ---- resistências (MPa)
    @property
    def fcd_MPa(self):
        return self.fck / self.gamma_c

    @property
    def eta_c(self):
        """Coeficiente de fragilidade (8.2.10.1, NBR 6118:2023): 1 para fck ≤ 40; (40/fck)^(1/3) acima."""
        return 1.0 if self.fck <= 40 else (40.0 / self.fck) ** (1.0 / 3.0)

    @property
    def fctm_MPa(self):   # 8.2.5
        return 0.3 * self.fck ** (2 / 3) if self.fck <= 50 else 2.12 * math.log(1 + 0.11 * self.fck)

    @property
    def fctk_inf_MPa(self):
        return 0.7 * self.fctm_MPa

    @property
    def fctk_sup_MPa(self):
        return 1.3 * self.fctm_MPa

    @property
    def fctd_MPa(self):
        return self.fctk_inf_MPa / self.gamma_c

    # ---- módulos (MPa)  8.2.8
    @property
    def Eci_MPa(self):
        if self.fck <= 50:
            return self.alpha_E * 5600 * math.sqrt(self.fck)
        return 21.5e3 * self.alpha_E * (self.fck / 10 + 1.25) ** (1 / 3)

    @property
    def alpha_i(self):
        return min(0.8 + 0.2 * self.fck / 80, 1.0)

    @property
    def Ecs_MPa(self):
        return self.alpha_i * self.Eci_MPa

    # ---- diagrama parábola-retângulo  8.2.10.1
    @property
    def eps_c2(self):
        return 2.0e-3 if self.fck <= 50 else (2.0 + 0.085 * (self.fck - 50) ** 0.53) * 1e-3

    @property
    def eps_cu(self):
        return 3.5e-3 if self.fck <= 50 else (2.6 + 35 * ((90 - self.fck) / 100) ** 4) * 1e-3

    @property
    def n_parab(self):
        return 2.0 if self.fck <= 50 else 1.4 + 23.4 * ((90 - self.fck) / 100) ** 4

    @property
    def sigma_cd(self):
        """Tensão de pico de cálculo [kN/m²]: 0,85 · ηc · fcd."""
        return 0.85 * self.eta_c * self.fcd_MPa * 1e3

    def stress(self, eps):
        """σc(ε) de cálculo [kN/m²], compressão POSITIVA para ε > 0 (encurtamento)."""
        import numpy as np
        e = np.asarray(eps, float)
        s = np.where(e <= 0, 0.0,
                     np.where(e < self.eps_c2, self.sigma_cd * (1 - (1 - np.clip(e / self.eps_c2, 0, 1)) ** self.n_parab),
                              self.sigma_cd))
        return s

    # ---- diagrama retangular simplificado  17.2.2
    @property
    def lam(self):
        return 0.8 if self.fck <= 50 else 0.8 - (self.fck - 50) / 400

    @property
    def alpha_c(self):
        return 0.85 if self.fck <= 50 else 0.85 * (1 - (self.fck - 50) / 200)

    @property
    def sigma_rect(self):
        """Tensão do bloco retangular [kN/m²]: αc · ηc · fcd (seção cuja largura não diminui para a borda comprimida)."""
        return self.alpha_c * self.eta_c * self.fcd_MPa * 1e3

    @property
    def xd_lim(self):
        """Limite de ductilidade x/d em vigas e lajes sem redistribuição (14.6.4.3)."""
        return 0.45 if self.fck <= 50 else 0.35

    # SI
    @property
    def fcd(self):
        return self.fcd_MPa * 1e3

    @property
    def fctm(self):
        return self.fctm_MPa * 1e3

    @property
    def fctd(self):
        return self.fctd_MPa * 1e3

    @property
    def Ecs(self):
        return self.Ecs_MPa * 1e3

    @property
    def Eci(self):
        return self.Eci_MPa * 1e3

    def steps(self) -> list[Step]:
        return [Step("fcd", "fck/γc", self.fcd_MPa, "MPa", "12.3.3"),
                Step("ηc (fragilidade)", "(40/fck)^(1/3) ≤ 1", self.eta_c, "", "8.2.10.1 (2023)"),
                Step("fctm", "0,3·fck^(2/3)" if self.fck <= 50 else "2,12·ln(1+0,11fck)", self.fctm_MPa, "MPa", "8.2.5"),
                Step("fctd", "0,7·fctm/γc", self.fctd_MPa, "MPa", "8.2.5"),
                Step("Eci", "αE·5600·√fck" if self.fck <= 50 else "21,5·10³·αE·(fck/10+1,25)^(1/3)", self.Eci_MPa, "MPa", "8.2.8"),
                Step("Ecs", "αi·Eci", self.Ecs_MPa, "MPa", "8.2.8")]


@dataclass
class Steel:
    fyk: float = 500.0         # MPa (CA-50)
    gamma_s: float = 1.15      # 12.4.1
    Es_MPa: float = 210000.0   # 8.3.5
    eps_su: float = 10e-3      # alongamento último convencional (17.2.2)
    eta1: float = 2.25         # coef. de conformação superficial — barras nervuradas (8.3.2, tabela 8.3)
    name: str = "CA-50"

    @property
    def fyd(self):
        return self.fyk / self.gamma_s * 1e3   # kN/m²

    @property
    def fyd_MPa(self):
        return self.fyk / self.gamma_s

    @property
    def Es(self):
        return self.Es_MPa * 1e3

    @property
    def eps_yd(self):
        return self.fyd / self.Es

    def stress(self, eps):
        """σs(ε) de cálculo [kN/m²], elastoplástico perfeito; tração e compressão com o sinal de ε."""
        import numpy as np
        e = np.asarray(eps, float)
        return np.clip(self.Es * e, -self.fyd, self.fyd)


def bar_area(phi_mm: float) -> float:
    """Área de uma barra [m²] a partir do diâmetro em mm."""
    return math.pi * (phi_mm / 1000) ** 2 / 4


BITOLAS = (5.0, 6.3, 8.0, 10.0, 12.5, 16.0, 20.0, 25.0, 32.0, 40.0)


def choose_bars(As_m2: float, phis=(10.0, 12.5, 16.0, 20.0, 25.0), n_min: int = 2, n_max: int = 12):
    """Sugere arranjos (n × φ) com área ≥ As, ordenados pela menor sobra."""
    out = []
    for phi in phis:
        n = max(n_min, math.ceil(As_m2 / bar_area(phi) - 1e-12))
        if n <= n_max:
            out.append((n, phi, n * bar_area(phi)))
    return sorted(out, key=lambda t: t[2])
