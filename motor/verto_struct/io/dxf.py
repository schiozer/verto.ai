"""Desenho de armação de viga em DXF (ASCII R12, sem dependências) — abre em AutoCAD, BricsCAD, LibreCAD, QCAD.

Unidade do desenho: centímetro. Elevação em escala real; seções transversais ampliadas 2×.
"""
from __future__ import annotations

import math

CAMADAS = {"CONCRETO": 7, "ARMADURA": 1, "ESTRIBO": 3, "COTA": 8, "TEXTO": 2, "EIXO": 4}


def _asc(t: str) -> str:
    """Texto seguro para R12: códigos %% do AutoCAD para φ e escapes Unicode para o restante."""
    t = str(t).replace("φ", "%%c").replace("×", "x").replace("–", "-").replace("—", "-")
    return "".join(ch if ord(ch) < 128 else f"\\U+{ord(ch):04X}" for ch in t)


class Dxf:
    def __init__(self):
        self.e: list[str] = []

    def _add(self, *pares):
        for cod, val in pares:
            self.e.append(f"{cod}\n{val:.3f}" if isinstance(val, float) else f"{cod}\n{val}")

    def linha(self, x1, y1, x2, y2, camada="CONCRETO"):
        self._add((0, "LINE"), (8, camada), (10, float(x1)), (20, float(y1)), (30, 0.0), (11, float(x2)), (21, float(y2)), (31, 0.0))

    def poli(self, pts, camada="CONCRETO", fechar=False):
        seq = list(pts) + ([pts[0]] if fechar else [])
        for a, b in zip(seq, seq[1:]):
            self.linha(*a, *b, camada)

    def circulo(self, x, y, r, camada="ARMADURA"):
        self._add((0, "CIRCLE"), (8, camada), (10, float(x)), (20, float(y)), (30, 0.0), (40, float(r)))

    def texto(self, x, y, t, h=5.0, camada="TEXTO", centro=False):
        pares = [(0, "TEXT"), (8, camada), (10, float(x)), (20, float(y)), (30, 0.0), (40, float(h)), (1, _asc(t))]
        if centro:
            pares += [(72, 1), (11, float(x)), (21, float(y)), (31, 0.0)]
        self._add(*pares)

    def cota(self, x1, x2, y, texto=None, h=5.0):
        self.linha(x1, y, x2, y, "COTA")
        for x in (x1, x2):
            self.linha(x, y - 3, x, y + 3, "COTA")
            self.linha(x - 2, y - 2, x + 2, y + 2, "COTA")
        self.texto((x1 + x2) / 2, y + 2, texto or f"{abs(x2 - x1):.0f}", h, "COTA", centro=True)

    def conteudo(self) -> str:
        cab = ["0\nSECTION\n2\nHEADER\n9\n$ACADVER\n1\nAC1009\n9\n$INSUNITS\n70\n5\n0\nENDSEC",
               "0\nSECTION\n2\nTABLES\n0\nTABLE\n2\nLTYPE\n70\n1\n0\nLTYPE\n2\nCONTINUOUS\n70\n0\n3\nSolid line\n72\n65\n73\n0\n40\n0.0\n0\nENDTAB",
               f"0\nTABLE\n2\nLAYER\n70\n{len(CAMADAS)}"]
        cab += [f"0\nLAYER\n2\n{n}\n70\n0\n62\n{cor}\n6\nCONTINUOUS" for n, cor in CAMADAS.items()]
        cab += ["0\nENDTAB\n0\nENDSEC", "0\nSECTION\n2\nENTITIES"]
        return "\n".join(cab + self.e + ["0\nENDSEC\n0\nEOF"]) + "\n"


def viga_dxf(det: dict, titulo: str = "VIGA") -> str:
    """Elevação, ferros retirados, seções por vão e quadro de ferros a partir de detalhar_viga()."""
    g = det["geometria"]
    bw, h, cob = g["bw"] * 100, g["h"] * 100, g["cob"] * 100
    larg = [v * 100 for v in g["larg"]]
    ap = [0.0]
    for v in g["vaos"]:
        ap.append(ap[-1] + v * 100)
    L = ap[-1]
    d = Dxf()
    d.texto(0, h + 75, f"{titulo} - {bw:.0f}x{h:.0f} cm - cobrimento {cob:.1f} cm", 9)
    d.texto(0, h + 62, "ESTUDO PRELIMINAR - conferir e assumir por engenheiro habilitado (ART). Unidade: cm", 5)

    # ---- elevação
    d.poli([(-larg[0] / 2, 0), (L + larg[-1] / 2, 0), (L + larg[-1] / 2, h), (-larg[0] / 2, h)], fechar=True)
    for j, x in enumerate(ap):
        d.poli([(x - larg[j] / 2, 0), (x - larg[j] / 2, -30)])
        d.poli([(x + larg[j] / 2, 0), (x + larg[j] / 2, -30)])
        d.linha(x, h + 15, x, -45, "EIXO")
        d.texto(x, h + 18, f"A{j}", 7, "EIXO", centro=True)
    for j in range(len(ap) - 1):
        d.cota(ap[j], ap[j + 1], h + 34)
    for e in det["estribos"]:
        x0, x1, s = e["x0"] * 100, e["x1"] * 100, e["s"] * 100
        x = x0 + 2.5
        while x <= x1 - 2.5 + 1e-6:
            d.linha(x, cob, x, h - cob, "ESTRIBO")
            x += s
        d.texto((x0 + x1) / 2, -14, f"{e['pos']} - {e['n']} {'φ'}{e['phi']:g} c/{s:.0f} C={e['comp']*100:.0f}", 5, centro=True)

    def nivel(p):
        desl = (p["camada"] - 1) * 4.0
        if p["face"] == "inf":
            return cob + 1.5 + desl
        if p["face"] == "lateral":
            return h / 2
        return h - cob - 1.5 - desl - (2.0 if p["tipo"] == "porta-estribo" else 0.0)

    for p in det["posicoes"]:
        y, x0, x1 = nivel(p), p["x0"] * 100, p["x1"] * 100
        d.linha(x0, y, x1, y, "ARMADURA")
        sg = 1 if p["face"] == "inf" else -1
        for x, gk in ((x0, p["gancho_esq"]), (x1, p["gancho_dir"])):
            if gk:
                d.linha(x, y, x, y + sg * min(gk * 100, h - 2 * cob - 2), "ARMADURA")

    # ---- ferros retirados
    yb = -55.0
    for p in det["posicoes"]:
        x0, x1 = p["x0"] * 100, p["x1"] * 100
        sg = 1 if p["face"] == "inf" else -1
        if p["tipo"] == "grampo":
            d.poli([(x1, yb), (x0, yb), (x0, yb - 6), (x1, yb - 6)], "ARMADURA")
        else:
            d.linha(x0, yb, x1, yb, "ARMADURA")
        for x, gk in ((x0, p["gancho_esq"]), (x1, p["gancho_dir"])):
            if gk:
                d.linha(x, yb, x, yb + sg * gk * 100, "ARMADURA")
                d.texto(x + 2, yb + sg * gk * 50, f"{gk*100:.0f}", 4)
        d.texto((x0 + x1) / 2, yb + 3, f"{p['pos']} - {p['n']} φ{p['phi']:g} C={p['comp']*100:.0f} ({p['tipo']} {p['local']})", 5, centro=True)
        d.texto(x0, yb - 11, f"x={x0:.0f}", 3.5, "COTA", centro=True)
        d.texto(x1, yb - 11, f"x={x1:.0f}", 3.5, "COTA", centro=True)
        yb -= 30.0

    # ---- seções no meio de cada vão (2×)
    ys = yb - 2 * h - 20
    x0s = 0.0
    k = 2.0
    for i in range(len(ap) - 1):
        xm = (ap[i] + ap[i + 1]) / 200
        d.texto(x0s + k * bw / 2, ys + k * h + 10, f"SECAO V{i+1} (meio do vao)", 6, centro=True)
        d.poli([(x0s, ys), (x0s + k * bw, ys), (x0s + k * bw, ys + k * h), (x0s, ys + k * h)], fechar=True)
        c2 = k * cob
        d.poli([(x0s + c2, ys + c2), (x0s + k * bw - c2, ys + c2), (x0s + k * bw - c2, ys + k * h - c2), (x0s + c2, ys + k * h - c2)],
               "ESTRIBO", fechar=True)
        fila = {"inf": 0, "sup": 0}
        rotulos = []
        for p in det["posicoes"]:
            if p["face"] == "lateral" or p["tipo"] == "grampo" or not (p["x0"] - 1e-6 <= xm <= p["x1"] + 1e-6):
                continue
            f = p["phi"] / 10
            folga = bw - 2 * cob - 2 * g["phi_t"] / 10
            por = max(int((folga + max(2.0, f, 2.3)) // (f + max(2.0, f, 2.3))), 2)
            for _ in range(p["n"]):
                n_ = fila[p["face"]]
                cam, col = divmod(n_, por)
                xc = cob + g["phi_t"] / 10 + f / 2 + col * (folga - f) / max(por - 1, 1)
                yc = cob + g["phi_t"] / 10 + f / 2 + cam * (f + max(2.0, f))
                if p["face"] == "sup":
                    yc = h - yc
                d.circulo(x0s + k * xc, ys + k * yc, k * f / 2)
                fila[p["face"]] += 1
            rotulos.append(f"{p['pos']}: {p['n']} φ{p['phi']:g} ({'inferior' if p['face'] == 'inf' else 'superior'})")
        for r, txt in enumerate(rotulos):
            d.texto(x0s, ys - 10 - 8 * r, txt, 5)
        d.cota(x0s, x0s + k * bw, ys + k * h + 3, f"{bw:.0f}", 4)
        x0s += k * bw + 110

    # ---- quadro de ferros
    yq = ys - 90
    cols = [0, 50, 100, 150, 230, 320]
    d.texto(0, yq + 14, "QUADRO DE FERROS (CA-50; CA-60 para 5 mm)", 7)
    linhas = [("POS", "BIT (mm)", "QUANT", "C UNIT (cm)", "C TOTAL (m)", "PESO (kg)")]
    linhas += [(q["pos"], f"{q['phi']:g}", str(q["quant"]), f"{q['comp']*100:.0f}", f"{q['total']:.1f}", f"{q['peso']:.1f}")
               for q in det["quadro"]]
    linhas.append(("TOTAL", "", "", "", "", f"{det['peso_total']:.1f}"))
    for r, lin in enumerate(linhas):
        for x, t in zip(cols, lin):
            d.texto(x + 3, yq - 10 * r, t, 5)
        d.linha(0, yq - 10 * r - 3, 380, yq - 10 * r - 3, "COTA")
    return d.conteudo()
