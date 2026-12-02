"""Modelo estrutural 2D (pórticos e treliças planas).

Unidades: SI coerente -> kN, m, kN/m² (E), m² (A), m⁴ (I), kN/m (cargas distribuídas).
Eixos globais: X para a direita, Y para cima, rotação Rz anti-horária positiva.
Eixo local do elemento: x de ni para nj; y local = x local girado 90° anti-horário.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field


@dataclass
class Material:
    name: str
    E: float            # módulo de elasticidade [kN/m²]
    nu: float = 0.2     # coeficiente de Poisson

    @property
    def G(self) -> float:
        return self.E / (2.0 * (1.0 + self.nu))


@dataclass
class Section:
    name: str
    A: float            # área [m²]
    I: float            # momento de inércia em torno do eixo z local [m⁴]

    @classmethod
    def rectangle(cls, b: float, h: float, name: str | None = None) -> "Section":
        """Seção retangular b x h (h na direção do y local)."""
        return cls(name or f"Ret {b*100:.0f}x{h*100:.0f}", b * h, b * h**3 / 12.0)


@dataclass
class Node:
    id: str
    x: float
    y: float
    restraints: list = field(default_factory=lambda: [False, False, False])  # ux, uy, rz
    springs: list = field(default_factory=lambda: [0.0, 0.0, 0.0])         # kN/m, kN/m, kN·m/rad
    prescribed: list = field(default_factory=lambda: [0.0, 0.0, 0.0])      # recalques nos GL restritos


@dataclass
class Element:
    id: str
    ni: str
    nj: str
    material: Material
    section: Section
    kind: str = "frame"   # "frame" (pórtico, Euler-Bernoulli) | "truss" (biarticulado)


@dataclass
class NodalLoad:
    node: str
    Fx: float = 0.0
    Fy: float = 0.0
    Mz: float = 0.0
    case: str = "G"


@dataclass
class DistributedLoad:
    """Carga uniforme por unidade de comprimento da barra.

    system="local": qx ao longo da barra, qy perpendicular (y local).
    system="global": qx, qy nas direções X, Y globais (ex.: peso próprio qy<0).
    """
    element: str
    qx: float = 0.0
    qy: float = 0.0
    system: str = "local"
    case: str = "G"


class ModelError(ValueError):
    pass


class Model:
    def __init__(self, name: str = "modelo"):
        self.name = name
        self.nodes: dict[str, Node] = {}
        self.elements: dict[str, Element] = {}
        self.nodal_loads: list[NodalLoad] = []
        self.dist_loads: list[DistributedLoad] = []
        self.hypotheses: list[str] = [
            "Comportamento elástico-linear dos materiais.",
            "Pequenos deslocamentos; análise de 1ª ordem (sem P-Δ).",
            "Barras prismáticas; teoria de Euler-Bernoulli (sem deformação por cisalhamento).",
            "Ligações rígidas nos elementos 'frame'; articuladas nos 'truss'.",
        ]

    # ---------------- geometria ----------------
    def node(self, id: str, x: float, y: float) -> Node:
        if id in self.nodes:
            raise ModelError(f"Nó '{id}' duplicado.")
        n = Node(str(id), float(x), float(y))
        self.nodes[n.id] = n
        return n

    def element(self, id: str, ni: str, nj: str, material: Material, section: Section,
                kind: str = "frame") -> Element:
        if id in self.elements:
            raise ModelError(f"Elemento '{id}' duplicado.")
        for n in (ni, nj):
            if n not in self.nodes:
                raise ModelError(f"Elemento '{id}': nó '{n}' inexistente.")
        if kind not in ("frame", "truss"):
            raise ModelError(f"Elemento '{id}': tipo '{kind}' inválido.")
        if material.E <= 0 or section.A <= 0 or (kind == "frame" and section.I <= 0):
            raise ModelError(f"Elemento '{id}': E, A e I devem ser positivos.")
        e = Element(str(id), ni, nj, material, section, kind)
        if self.length(e) <= 0:
            raise ModelError(f"Elemento '{id}' com comprimento nulo.")
        self.elements[e.id] = e
        return e

    def geometry(self, e: Element) -> tuple[float, float, float]:
        a, b = self.nodes[e.ni], self.nodes[e.nj]
        dx, dy = b.x - a.x, b.y - a.y
        L = math.hypot(dx, dy)
        return L, dx / L, dy / L

    def length(self, e: Element) -> float:
        a, b = self.nodes[e.ni], self.nodes[e.nj]
        return math.hypot(b.x - a.x, b.y - a.y)

    # ---------------- apoios ----------------
    def support(self, node: str, ux=False, uy=False, rz=False,
                kx=0.0, ky=0.0, kr=0.0, dx=0.0, dy=0.0, drz=0.0) -> None:
        """Restrições (True), molas (k) e recalques prescritos (d*) em um nó."""
        n = self.nodes[node]
        n.restraints = [bool(ux), bool(uy), bool(rz)]
        n.springs = [float(kx), float(ky), float(kr)]
        n.prescribed = [float(dx), float(dy), float(drz)]
        for r, d in zip(n.restraints, n.prescribed):
            if d != 0.0 and not r:
                raise ModelError(f"Nó '{node}': recalque prescrito exige GL restrito.")

    def fixed(self, node: str) -> None:
        self.support(node, True, True, True)

    def pinned(self, node: str) -> None:
        self.support(node, True, True, False)

    def roller(self, node: str, direction: str = "y") -> None:
        """Apoio móvel: restringe só a direção indicada ('x' ou 'y')."""
        self.support(node, ux=(direction == "x"), uy=(direction == "y"))

    # ---------------- cargas ----------------
    def load_node(self, node: str, Fx=0.0, Fy=0.0, Mz=0.0, case: str = "G") -> None:
        if node not in self.nodes:
            raise ModelError(f"Carga em nó inexistente '{node}'.")
        self.nodal_loads.append(NodalLoad(node, Fx, Fy, Mz, case))

    def load_element(self, element: str, qx=0.0, qy=0.0, system: str = "local",
                     case: str = "G") -> None:
        if element not in self.elements:
            raise ModelError(f"Carga em elemento inexistente '{element}'.")
        if system not in ("local", "global"):
            raise ModelError("system deve ser 'local' ou 'global'.")
        self.dist_loads.append(DistributedLoad(element, qx, qy, system, case))

    @property
    def cases(self) -> list[str]:
        out: list[str] = []
        for ld in [*self.nodal_loads, *self.dist_loads]:
            if ld.case not in out:
                out.append(ld.case)
        return out
