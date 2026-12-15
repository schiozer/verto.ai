"""Desenho de armação de viga em DXF (ASCII R12, sem dependências) — abre em AutoCAD, BricsCAD, LibreCAD, QCAD.

Unidade do desenho: centímetro. Elevação em escala real; seções transversais ampliadas 2×.
Também: pilar (seção, elevação do lance e quadro), sapata (planta, corte, quadro) e conjunto de vigas e pilares do
edifício num único arquivo (desenhos empilhados).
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
        self.ox = self.oy = 0.0              # origem do desenho corrente (para empilhar vários)
        self.ymin = 0.0
        self.ymax = 0.0

    def _add(self, *pares):
        conv = {10: self.ox, 11: self.ox, 20: self.oy, 21: self.oy}
        for cod, val in pares:
            if isinstance(val, float) and cod in conv:
                val += conv[cod]
                if cod in (20, 21):
                    self.ymin = min(self.ymin, val)
                    self.ymax = max(self.ymax, val)
            self.e.append(f"{cod}\n{val:.3f}" if isinstance(val, float) else f"{cod}\n{val}")

    def proximo(self, folga=250.0):
        """Desloca a origem para baixo do que já foi desenhado."""
        self.oy = self.ymin - folga
        self.ox = 0.0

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
    d = Dxf()
    desenhar_viga(d, det, titulo)
    return d.conteudo()


def _quadro(d: Dxf, quadro, peso_total, y0):
    cols = [0, 50, 100, 150, 230, 320]
    d.texto(0, y0 + 14, "QUADRO DE FERROS (CA-50; CA-60 para 5 mm)", 7)
    linhas = [("POS", "BIT (mm)", "QUANT", "C UNIT (cm)", "C TOTAL (m)", "PESO (kg)")]
    linhas += [(q["pos"], f"{q['phi']:g}", str(q["quant"]), f"{q['comp']*100:.0f}", f"{q['total']:.1f}", f"{q['peso']:.1f}")
               for q in quadro]
    linhas.append(("TOTAL", "", "", "", "", f"{peso_total:.1f}"))
    for r, lin in enumerate(linhas):
        for x, t in zip(cols, lin):
            d.texto(x + 3, y0 - 10 * r, t, 5)
        d.linha(0, y0 - 10 * r - 3, 380, y0 - 10 * r - 3, "COTA")


def desenhar_viga(d: Dxf, det: dict, titulo: str = "VIGA"):
    g = det["geometria"]
    bw, h, cob = g["bw"] * 100, g["h"] * 100, g["cob"] * 100
    larg = [v * 100 for v in g["larg"]]
    ap = [0.0]
    for v in g["vaos"]:
        ap.append(ap[-1] + v * 100)
    L = ap[-1]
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
    _quadro(d, det["quadro"], det["peso_total"], ys - 90)


def _barras_secao(b, h, cob, phi_t, phi, n_x, n_y):
    """Centros das barras de pilar (cm), cantos incluídos."""
    c0 = cob + phi_t / 10 + phi / 20
    xs = [c0 + k * (b - 2 * c0) / (n_x - 1) for k in range(n_x)]
    ys = [c0 + k * (h - 2 * c0) / (n_y - 1) for k in range(n_y)]
    pts = {(x, ys[0]) for x in xs} | {(x, ys[-1]) for x in xs} | {(xs[0], y) for y in ys} | {(xs[-1], y) for y in ys}
    return sorted(pts)


def desenhar_pilar(d: Dxf, det: dict, titulo: str = "PILAR"):
    b, h, cob = det["b"] * 100, det["h"] * 100, det["cob"] * 100
    k = 3.0
    d.texto(0, k * h + 60, f"{titulo} - {b:.0f}x{h:.0f} cm - cobrimento {cob:.1f} cm", 9)
    d.texto(0, k * h + 47, "ESTUDO PRELIMINAR - conferir e assumir por engenheiro habilitado (ART). Unidade: cm", 5)
    # seção (3×)
    d.texto(0, k * h + 25, "SECAO (escala 3:1)", 6)
    d.poli([(0, 0), (k * b, 0), (k * b, k * h), (0, k * h)], fechar=True)
    c2 = k * (cob + det["phi_t"] / 20)
    d.poli([(c2, c2), (k * b - c2, c2), (k * b - c2, k * h - c2), (c2, k * h - c2)], "ESTRIBO", fechar=True)
    for x, y in _barras_secao(b, h, cob, det["phi_t"], det["phi"], det["n_x"], det["n_y"]):
        d.circulo(k * x, k * y, k * det["phi"] / 20)
    d.cota(0, k * b, -12, f"{b:.0f}", 5)
    d.texto(k * b + 8, k * h / 2, f"{h:.0f}", 5, "COTA")
    for r, p in enumerate(det["posicoes"]):
        d.texto(0, -30 - 9 * r, f"{p['pos']} - {p['texto']}", 5)
    # elevação do lance (escala 1:1 vertical, largura real)
    x0 = max(k * b + 90, 380)
    pe, n, l0, hv = det["pe_direito"] * 100, det["n_pav"], det["l0"] * 100, det["h_viga"] * 100
    H = n * pe
    d.texto(x0, H + l0 + 30, "ELEVACAO DO LANCE", 6)
    d.poli([(x0, 0), (x0 + b, 0), (x0 + b, H), (x0, H)], fechar=True)
    for q in range(1, n + 1):
        d.linha(x0 - 25, q * pe, x0 + b + 25, q * pe, "EIXO")
        if hv:
            d.poli([(x0 - 25, q * pe - hv), (x0, q * pe - hv)])
            d.poli([(x0 + b, q * pe - hv), (x0 + b + 25, q * pe - hv)])
        y = (q - 1) * pe + 5
        while y <= q * pe - hv - 2:
            d.linha(x0 + cob, y, x0 + b - cob, y, "ESTRIBO")
            y += det["s_t"] * 100
    for xb in (x0 + cob + 1, x0 + b - cob - 1):
        d.linha(xb, 0, xb, H + l0, "ARMADURA")
    d.cota(x0 + b + 40, x0 + b + 40, 0, "")
    d.texto(x0 + b + 30, H + l0 / 2, f"traspasse {l0:.0f}", 5, "COTA")
    d.linha(x0 + b + 28, H, x0 + b + 28, H + l0, "COTA")
    d.texto(x0 + b + 30, H / 2, f"lance {H:.0f}", 5, "COTA")
    _quadro(d, det["quadro"], det["peso_total"], -30 - 9 * len(det["posicoes"]) - 30)


def pilar_dxf(det: dict, titulo: str = "PILAR") -> str:
    d = Dxf()
    desenhar_pilar(d, det, titulo)
    return d.conteudo()


def desenhar_sapata(d: Dxf, det: dict, titulo: str = "SAPATA"):
    A, B, h, h0 = det["A"] * 100, det["B"] * 100, det["h"] * 100, det["h0"] * 100
    ap, bp, cob = det["ap"] * 100, det["bp"] * 100, det["cob"] * 100
    d.texto(0, B + 70, f"{titulo} - {A:.0f}x{B:.0f} cm, h = {h:.0f} cm, h0 = {h0:.0f} cm", 9)
    d.texto(0, B + 57, "ESTUDO PRELIMINAR - conferir e assumir por engenheiro habilitado (ART). Unidade: cm", 5)
    # planta
    d.texto(0, B + 30, "PLANTA (armadura inferior)", 6)
    d.poli([(0, 0), (A, 0), (A, B), (0, B)], fechar=True)
    d.poli([((A - ap) / 2, (B - bp) / 2), ((A + ap) / 2, (B - bp) / 2), ((A + ap) / 2, (B + bp) / 2), ((A - ap) / 2, (B + bp) / 2)], fechar=True)
    for (x1, y1), (x2, y2) in ((((A - ap) / 2, (B - bp) / 2), (0, 0)), (((A + ap) / 2, (B - bp) / 2), (A, 0)),
                               (((A + ap) / 2, (B + bp) / 2), (A, B)), (((A - ap) / 2, (B + bp) / 2), (0, B))):
        d.linha(x1, y1, x2, y2)
    malhas = [p for p in det["posicoes"] if "dir" in p]
    for p in malhas:
        esp = p["esp"] * 100
        n = p["n"]
        for q in range(n):
            if p["dir"] == "x":
                y = cob + q * esp
                d.linha(cob, y, A - cob, y, "ARMADURA")
            else:
                x = cob + q * esp
                d.linha(x, cob, x, B - cob, "ARMADURA")
    d.cota(0, A, -15, f"{A:.0f}", 5)
    d.texto(A + 10, B / 2, f"{B:.0f}", 5, "COTA")
    for r, p in enumerate(det["posicoes"]):
        d.texto(A + 40, B - 10 - 9 * r, f"{p['pos']} - {p['texto']}", 5)
    # corte A-A
    y0 = -h - 70
    d.texto(0, y0 + h + 25, "CORTE (direcao x)", 6)
    d.poli([(0, y0), (A, y0), (A, y0 + h0), ((A + ap) / 2 + 2.5, y0 + h), ((A - ap) / 2 - 2.5, y0 + h), (0, y0 + h0)], fechar=True)
    d.poli([((A - ap) / 2, y0 + h), ((A - ap) / 2, y0 + h + 60)])
    d.poli([((A + ap) / 2, y0 + h), ((A + ap) / 2, y0 + h + 60)])
    if malhas:
        px = malhas[0]
        ya = y0 + cob + px["phi"] / 20
        pt = px["ponta"] * 100
        d.poli([(cob, ya + pt), (cob, ya), (A - cob, ya), (A - cob, ya + pt)], "ARMADURA")
    esp_ = [p for p in det["posicoes"] if p["tipo"] == "espera"]
    if esp_:
        e = esp_[0]
        for xb in ((A - ap) / 2 + 4, (A + ap) / 2 - 4):
            yb = y0 + h - e["dentro"] * 100
            sg = -1 if xb < A / 2 else 1
            d.poli([(xb + sg * e["pe"] * 100, yb), (xb, yb), (xb, y0 + h + e["acima"] * 100)], "ARMADURA")
        d.texto((A + ap) / 2 + 10, y0 + h + 30, f"esperas: traspasse {e['acima'] * 100:.0f}", 4.5, "COTA")
    d.cota(0, A, y0 - 15, f"{A:.0f}", 5)
    d.texto(A + 8, y0 + h0 / 2, f"h0={h0:.0f}", 4.5, "COTA")
    d.texto(A / 2 + ap / 2 + 8, y0 + h - 8, f"h={h:.0f}", 4.5, "COTA")
    _quadro(d, det["quadro"], det["peso_total"], y0 - 60)


def sapata_dxf(det: dict, titulo: str = "SAPATA") -> str:
    d = Dxf()
    desenhar_sapata(d, det, titulo)
    return d.conteudo()


def conjunto_dxf(itens: list, folga: float = 200.0) -> str:
    """Vários desenhos empilhados: itens = [("viga" | "pilar" | "sapata", det, titulo), ...]."""
    fn = {"viga": desenhar_viga, "pilar": desenhar_pilar, "sapata": desenhar_sapata}
    d = Dxf()
    fundo = 0.0
    for q, (tipo, det, titulo) in enumerate(itens):
        rasc = Dxf()
        fn[tipo](rasc, det, titulo)                 # 1ª passada: mede a altura do desenho
        d.oy = 0.0 if q == 0 else fundo - folga - rasc.ymax
        d.ymin = d.oy + rasc.ymin
        fn[tipo](d, det, titulo)
        fundo = d.oy + rasc.ymin
    return d.conteudo()
