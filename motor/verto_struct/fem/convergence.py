"""Estudo de convergência de malha: extrapolação de Richardson e GCI (Roache, 1994/1998)."""
from __future__ import annotations

import math


def richardson(f_coarse: float, f_medium: float, f_fine: float, r: float = 2.0, Fs: float = 1.25) -> dict:
    """Três malhas com razão de refinamento r constante (h_coarse = r·h_medium = r²·h_fine).

    Retorna ordem observada p, valor extrapolado, GCI da malha fina (incerteza relativa estimada)
    e se as malhas estão no regime assintótico (GCI_medium ≈ r^p · GCI_fine).
    """
    e21, e32 = f_fine - f_medium, f_medium - f_coarse
    if e21 == 0:
        return {"p": float("inf"), "extrapolado": f_fine, "GCI_fina": 0.0, "assintotico": True,
                "monotonica": True}
    ratio = e32 / e21
    monotonic = ratio > 0
    p = math.log(abs(ratio)) / math.log(r)
    f_ext = f_fine + e21 / (r**p - 1)
    gci_f = Fs * abs(e21 / f_fine) / (r**p - 1)
    gci_m = Fs * abs(e32 / f_medium) / (r**p - 1)
    return {"p": p, "extrapolado": f_ext, "GCI_fina": gci_f, "GCI_media": gci_m,
            "assintotico": abs(gci_m / (r**p * gci_f) - 1) < 0.05, "monotonica": monotonic}


def mesh_study(run, levels=(4, 8, 16, 32), r: float = 2.0) -> dict:
    """Executa run(n) para cada nível de malha (n elementos por lado) e aplica Richardson às 3 finas.

    run(n) deve retornar um float (grandeza de interesse). Critério do projeto: variação < 2 %
    entre as duas malhas mais finas e GCI_fina < 1 %.
    """
    vals = [float(run(n)) for n in levels]
    rich = richardson(*vals[-3:], r=r)
    var = abs(vals[-1] - vals[-2]) / max(abs(vals[-1]), 1e-30)
    return {"niveis": list(levels), "valores": vals, "variacao_ultimas": var, **rich,
            "aceito": var < 0.02 and rich["GCI_fina"] < 0.01}


def format_study(st: dict, nome: str, unidade: str = "") -> str:
    L = [f"### Convergência de malha — {nome}", "",
         "| Malha (n×n) | Valor |", "|---|---|"]
    for n, v in zip(st["niveis"], st["valores"]):
        L.append(f"| {n}×{n} | {v:.6g} {unidade} |")
    L += ["", f"- Ordem observada p = {st['p']:.2f}; extrapolado (Richardson) = {st['extrapolado']:.6g} {unidade}",
          f"- GCI malha fina = {100*st['GCI_fina']:.3f} %; variação entre as duas mais finas = "
          f"{100*st['variacao_ultimas']:.3f} %",
          f"- Regime assintótico: {'sim' if st['assintotico'] else 'não'}; convergência "
          f"{'monotônica' if st['monotonica'] else 'oscilatória'} — **{'ACEITO' if st['aceito'] else 'REFINAR'}**"]
    return "\n".join(L)
