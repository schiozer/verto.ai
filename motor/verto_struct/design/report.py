"""Memorial de dimensionamento: tabelas de passos rastreáveis (descrição, fórmula, valor, item da norma)."""
from __future__ import annotations

import datetime as _dt

from .. import __version__
from .materials import NORMA


def secao(titulo: str, resultado: dict, resumo: dict | None = None) -> str:
    L = [f"### {titulo}", ""]
    if resumo:
        for k, v in resumo.items():
            L.append(f"- **{k}:** {v}")
        L.append("")
    L += ["| Grandeza | Expressão | Valor | Ref. NBR 6118 |", "|---|---|---|---|"]
    L += [p.md() for p in resultado.get("passos", [])]
    status = "ATENDE" if resultado.get("ok", True) else "**NÃO ATENDE**"
    L += ["", f"Situação: {status}", ""]
    return "\n".join(L)


def memorial(titulo: str, secoes: list[str], status: str = "ESTUDO PRELIMINAR / PRÉ-DIMENSIONAMENTO") -> str:
    head = [f"# {titulo}", "",
            f"**Norma:** {NORMA} · **verto_struct** {__version__} · {_dt.datetime.now():%Y-%m-%d %H:%M}  ",
            f"**Situação:** {status} — não substitui projeto assinado por engenheiro habilitado (ART).", "",
            "> Itens marcados CONFERIR no código (cortante 17.4.2.2, flecha 17.3.2.1.1, tabela 11.1, punção em "
            "pilares de borda/canto) tiveram redação revisada em 2023/2026 e devem ser validados com o texto oficial.",
            ""]
    return "\n".join(head + secoes)
