"""Barras de aço — ABNT NBR 8800:2024. Perfis I (H) duplamente simétricos, laminados ou soldados.

Escopo deliberadamente restrito ao que é estável entre 2008 e 2024 e verificável:
  - tração (escoamento da seção bruta e ruptura da seção líquida efetiva);
  - compressão com χ (curva única, inalterada em 2024) e Ne por flexão (x, y) e torção (z);
  - flexão em torno do eixo de maior inércia: FLT, FLM, FLA (alma não esbelta);
  - cortante na alma sem enrijecedores; interação N + M.
Seções com elementos ESBELTOS na compressão (b/t acima do limite) NÃO são calculadas: a NBR 8800:2024
substituiu o fator Q pela área efetiva (larguras efetivas) — a rotina levanta erro explícito.
CONFERIR: a NBR 8800:2024 trouxe novo cálculo de Mcr (FLT). Aqui se usa a expressão teórica clássica de
Mcr para perfil I duplamente simétrico com carga no centro de torção, que deve ser confirmada no Anexo da 2024.
Unidades: entrada de dimensões em mm, tensões em MPa; esforços em kN e kN·m.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .materials import Step

GAMMA_A1, GAMMA_A2 = 1.10, 1.35      # 4.8.2 (combinações normais)
E_ACO, G_ACO = 200000.0, 77000.0     # MPa


class SlenderSectionError(ValueError):
    pass


@dataclass
class SteelGrade:
    fy: float = 345.0        # MPa (ex.: ASTM A572 Gr.50)
    fu: float = 450.0
    name: str = "A572 Gr.50"


@dataclass
class ISection:
    """Perfil I duplamente simétrico: d, bf, tf, tw em mm. Propriedades por chapas (sem raios de concordância —
    ligeiramente conservador para laminados; usar valores de catálogo quando disponíveis via override)."""
    d: float
    bf: float
    tf: float
    tw: float
    tipo: str = "laminado"   # "laminado" | "soldado"
    name: str = ""

    def __post_init__(self):
        d, bf, tf, tw = self.d, self.bf, self.tf, self.tw
        h = d - 2 * tf
        self.h = h
        self.A = 2 * bf * tf + h * tw                                              # mm²
        self.Ix = (bf * d**3 - (bf - tw) * h**3) / 12
        self.Iy = 2 * tf * bf**3 / 12 + h * tw**3 / 12
        self.Wx = self.Ix / (d / 2)
        self.Wy = self.Iy / (bf / 2)
        self.Zx = bf * tf * (d - tf) + tw * h**2 / 4
        self.Zy = tf * bf**2 / 2 + h * tw**2 / 4
        self.J = (2 * bf * tf**3 + (d - tf) * tw**3) / 3
        self.Cw = self.Iy * (d - tf) ** 2 / 4
        self.rx, self.ry = math.sqrt(self.Ix / self.A), math.sqrt(self.Iy / self.A)
        self.name = self.name or f"I {d:g}x{bf:g}x{tf:g}x{tw:g}"


def _cls_compressao(s: ISection, a: SteelGrade):
    """Limites b/t para elementos comprimidos (tabela de largura/espessura) — retorna (ok, detalhes)."""
    E, fy = E_ACO, a.fy
    b_t = (s.bf / 2) / s.tf
    h_tw = s.h / s.tw
    if s.tipo == "laminado":
        lim_f = 0.56 * math.sqrt(E / fy)
    else:
        kc = min(max(4 / math.sqrt(h_tw), 0.35), 0.76)
        lim_f = 0.64 * math.sqrt(E / (fy / kc))
    lim_w = 1.49 * math.sqrt(E / fy)
    return b_t <= lim_f and h_tw <= lim_w, {"b/t mesa": b_t, "lim mesa": lim_f, "h/tw": h_tw, "lim alma": lim_w}


def tracao(s: ISection, a: SteelGrade, An_mm2: float | None = None, Ct: float = 1.0) -> dict:
    An = s.A if An_mm2 is None else An_mm2
    N1 = s.A * a.fy / GAMMA_A1 / 1e3
    N2 = Ct * An * a.fu / GAMMA_A2 / 1e3
    passos = [Step("Escoamento da seção bruta", "Ag·fy/γa1", N1, "kN", "5.2.2"),
              Step("Ruptura da seção líquida efetiva", "Ct·An·fu/γa2", N2, "kN", "5.2.2")]
    return {"Nt_Rd": min(N1, N2), "passos": passos}


def compressao(s: ISection, a: SteelGrade, KxLx: float, KyLy: float, KzLz: float | None = None,
               area_efetiva: bool = False) -> dict:
    """KL em metros. Retorna Nc,Rd (kN), χ, λ0 e as forças de flambagem elástica.

    area_efetiva=True: elementos esbeltos tratados por larguras efetivas (método da área efetiva, princípio adotado
    na NBR 8800:2024). Implementado conforme AISC 360-16, E7: be = b·(1 − c1·√(Fel/σ))·√(Fel/σ),
    Fel = (c2·λr/λ)²·fy, σ = χ·fy; alma (AA) c1 = 0,18, c2 = 1,31; mesas (AL) c1 = 0,22, c2 = 1,49.
    CONFERIR coeficientes e procedimento no texto da NBR 8800:2024."""
    ok, det = _cls_compressao(s, a)
    if not ok and area_efetiva:
        r = compressao(ISection(s.d, s.bf, s.tf, s.tw, s.tipo, s.name), a, KxLx, KyLy, KzLz, area_efetiva=None)
        chi = r["chi"]
        sig = chi * a.fy
        def be(b, t, lim, c1, c2):
            lam = b / t
            if lam <= lim * math.sqrt(a.fy / sig):
                return b
            Fel = (c2 * lim / lam) ** 2 * a.fy
            k = math.sqrt(Fel / sig)
            return min(b * (1 - c1 * k) * k, b)
        h_ef = be(s.h, s.tw, det["lim alma"], 0.18, 1.31)
        bf_ef = 2 * be(s.bf / 2, s.tf, det["lim mesa"], 0.22, 1.49)
        Aef = s.A - (s.h - h_ef) * s.tw - 2 * (s.bf - bf_ef) * s.tf
        N = chi * Aef * a.fy / GAMMA_A1 / 1e3
        r["passos"] = r["passos"][:-1] + [
            Step("Elementos esbeltos", "h/tw; b/t", det["h/tw"], f"(lim {det['lim alma']:.1f}); mesa {det['b/t mesa']:.1f} (lim {det['lim mesa']:.1f})", "tabela de b/t"),
            Step("Largura efetiva da alma", "be = h·(1 − 0,18√(Fel/σ))·√(Fel/σ)", h_ef, f"mm de {s.h:.0f}", "área efetiva — AISC 360-16 E7, CONFERIR NBR 8800:2024"),
            Step("Aef / Ag", "", Aef / s.A, "", ""),
            Step("Nc,Rd", "χ·Aef·fy/γa1", N, "kN", "5.3")]
        r.update({"Nc_Rd": N, "Aef": Aef, "esbelta": True})
        return r
    if not ok and area_efetiva is not None:
        raise SlenderSectionError(f"{s.name}: elemento esbelto na compressão {det}. A NBR 8800:2024 exige área "
                                  "efetiva (larguras efetivas) — não implementado; escolher perfil compacto.")
    E, G = E_ACO, G_ACO
    KzLz = KyLy if KzLz is None else KzLz
    Lx, Ly, Lz = KxLx * 1e3, KyLy * 1e3, KzLz * 1e3
    Nex = math.pi**2 * E * s.Ix / Lx**2 / 1e3
    Ney = math.pi**2 * E * s.Iy / Ly**2 / 1e3
    r0_2 = s.rx**2 + s.ry**2
    Nez = (math.pi**2 * E * s.Cw / Lz**2 + G * s.J) / r0_2 / 1e3
    Ne = min(Nex, Ney, Nez)
    lam0 = math.sqrt(s.A * a.fy / 1e3 / Ne)
    chi = 0.658**(lam0**2) if lam0 <= 1.5 else 0.877 / lam0**2
    esb = max(Lx / s.rx, Ly / s.ry)
    N = chi * s.A * a.fy / GAMMA_A1 / 1e3
    passos = [Step("Nex", "π²EIx/(KxLx)²", Nex, "kN", "anexo de Ne"),
              Step("Ney", "π²EIy/(KyLy)²", Ney, "kN", "anexo de Ne"),
              Step("Nez", "[π²ECw/(KzLz)² + GJ]/r0²", Nez, "kN", "anexo de Ne"),
              Step("λ0", "√(A·fy/Ne)", lam0, "", "5.3.3"),
              Step("χ", "0,658^(λ0²) | 0,877/λ0²", chi, "", "5.3.3"),
              Step("KL/r máx", "≤ 200", esb, "", "5.3.4"),
              Step("Nc,Rd", "χ·A·fy/γa1 (seção não esbelta)", N, "kN", "5.3.2")]
    return {"Nc_Rd": N, "chi": chi, "lambda0": lam0, "Nex": Nex, "Ney": Ney, "Nez": Nez,
            "ok_esbeltez": esb <= 200, "passos": passos}


def _interp(Mpl, Mr, lam, lp, lr):
    return Mpl - (Mpl - Mr) * (lam - lp) / (lr - lp)


def flexao_x(s: ISection, a: SteelGrade, Lb: float, Cb: float = 1.0) -> dict:
    """Momento resistente em torno de x (maior inércia). Lb em m. Retorna MRd (kN·m) e estado-limite que governa."""
    E, G, fy = E_ACO, G_ACO, a.fy
    sr = 0.3 * fy
    Mpl = s.Zx * fy
    Mlim = 1.5 * s.Wx * fy
    res = {}
    # FLT
    Lb_mm = Lb * 1e3
    lam = Lb_mm / s.ry
    lp = 1.76 * math.sqrt(E / fy)
    b1 = (fy - sr) * s.Wx / (E * s.J)
    lr = 1.38 * math.sqrt(s.Iy * s.J) / (s.ry * s.J * b1) * math.sqrt(1 + math.sqrt(1 + 27 * s.Cw * b1**2 / s.Iy))
    Mr = (fy - sr) * s.Wx
    Mcr = Cb * math.pi**2 * E * s.Iy / Lb_mm**2 * math.sqrt(s.Cw / s.Iy * (1 + 0.039 * s.J * Lb_mm**2 / s.Cw))
    if lam <= lp:
        Mn = Mpl
    elif lam <= lr:
        Mn = min(Cb * _interp(Mpl, Mr, lam, lp, lr), Mpl)
    else:
        Mn = min(Mcr, Mpl)
    res["FLT"] = Mn
    # FLM
    lamf = (s.bf / 2) / s.tf
    lpf = 0.38 * math.sqrt(E / fy)
    if s.tipo == "laminado":
        lrf = 0.83 * math.sqrt(E / (fy - sr))
        Mcrf = 0.69 * E * s.Wx / lamf**2
    else:
        kc = min(max(4 / math.sqrt(s.h / s.tw), 0.35), 0.76)
        lrf = 0.95 * math.sqrt(E / ((fy - sr) / kc))
        Mcrf = 0.90 * E * kc * s.Wx / lamf**2
    res["FLM"] = Mpl if lamf <= lpf else (_interp(Mpl, Mr, lamf, lpf, lrf) if lamf <= lrf else Mcrf)
    # FLA
    lamw = s.h / s.tw
    lpw, lrw = 3.76 * math.sqrt(E / fy), 5.70 * math.sqrt(E / fy)
    if lamw > lrw:
        raise SlenderSectionError(f"{s.name}: alma esbelta (h/tw = {lamw:.1f} > {lrw:.1f}) — vigas de alma esbelta "
                                  "não implementadas.")
    res["FLA"] = Mpl if lamw <= lpw else _interp(Mpl, fy * s.Wx, lamw, lpw, lrw)
    gov = min(res, key=res.get)
    MRd = min(res[gov], Mlim) / GAMMA_A1 / 1e6
    passos = [Step("Mpl", "Zx·fy", Mpl / 1e6, "kN·m", ""),
              Step("FLT: λ = Lb/ry", "λp = 1,76√(E/fy)", lam, f"(λp {lp:.1f}, λr {lr:.1f})", "anexo FLT"),
              Step("FLT: Mcr", "Cb·π²EIy/Lb²·√[Cw/Iy·(1 + 0,039·J·Lb²/Cw)]", Mcr / 1e6, "kN·m", "anexo FLT — CONFERIR 2024"),
              Step("FLM: λ = bf/2tf", "λp = 0,38√(E/fy)", lamf, f"(λp {lpf:.1f}, λr {lrf:.1f})", "anexo"),
              Step("FLA: λ = h/tw", "λp = 3,76√(E/fy)", lamw, f"(λp {lpw:.1f}, λr {lrw:.1f})", "anexo"),
              Step(f"MRd (governa {gov})", "mín(Mn)/γa1 ≤ 1,5·W·fy/γa1", MRd, "kN·m", "5.4.2")]
    return {"MRd": MRd, "governa": gov, "Mn_kNm": {k: v / 1e6 for k, v in res.items()}, "Mcr": Mcr / 1e6,
            "passos": passos}


def flexao_y(s: ISection, a: SteelGrade) -> dict:
    """Momento em torno do eixo de menor inércia (sem FLT): FLM; MRd ≤ 1,5·Wy·fy/γa1."""
    E, fy = E_ACO, a.fy
    Mpl = s.Zy * fy
    lamf = (s.bf / 2) / s.tf
    lpf = 0.38 * math.sqrt(E / fy)
    lrf = 0.83 * math.sqrt(E / (fy - 0.3 * fy))
    Mr = 0.7 * fy * s.Wy
    Mn = Mpl if lamf <= lpf else (_interp(Mpl, Mr, lamf, lpf, lrf) if lamf <= lrf else 0.69 * E * s.Wy / lamf**2)
    MRd = min(Mn, 1.5 * s.Wy * fy) / GAMMA_A1 / 1e6
    return {"MRd": MRd, "passos": [Step("MRd,y", "mín(Mn; 1,5·Wy·fy)/γa1", MRd, "kN·m", "5.4.2")]}


def cortante_alma(s: ISection, a: SteelGrade, kv: float = 5.0) -> dict:
    E, fy = E_ACO, a.fy
    lam = s.h / s.tw
    lp, lr = 1.10 * math.sqrt(kv * E / fy), 1.37 * math.sqrt(kv * E / fy)
    Vpl = 0.6 * s.d * s.tw * fy
    if lam <= lp:
        V = Vpl
    elif lam <= lr:
        V = lp / lam * Vpl
    else:
        V = 1.24 * (lp / lam) ** 2 * Vpl
    VRd = V / GAMMA_A1 / 1e3
    return {"VRd": VRd, "passos": [Step("Vpl", "0,6·d·tw·fy", Vpl / 1e3, "kN", "5.4.3"),
                                    Step("VRd", "Vpl·(λp/λ)ⁿ/γa1", VRd, "kN", f"5.4.3 (λ = {lam:.1f}, λp = {lp:.1f})")]}


def interacao(NSd, NRd, MxSd, MxRd, MySd=0.0, MyRd=1.0) -> dict:
    """Flexo-compressão / flexo-tração (5.5.1.2)."""
    r = NSd / NRd
    m = abs(MxSd) / MxRd + abs(MySd) / MyRd
    val = r + 8 / 9 * m if r >= 0.2 else r / 2 + m
    return {"util": val, "ok": val <= 1.0,
            "passos": [Step("Interação N + M", "N/NRd + 8/9·ΣM/MRd (N/NRd ≥ 0,2) | N/(2NRd) + ΣM/MRd", val, "", "5.5.1.2")]}
