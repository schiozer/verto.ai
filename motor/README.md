# verto_struct — Engenharia Estrutural Computacional (Verto.AI)

Motor de análise estrutural em Python, construído com validação obrigatória.
Versão 0.1.0 — Etapas 1 (fundação) e 2 (motor estrutural 2D) do roadmap.

## Arquivos (pasta `motor/`)

| Arquivo | Conteúdo |
|---|---|
| `verto_struct/__init__.py` | API pública |
| `verto_struct/model.py` | Nós, materiais, seções, barras (`frame`/`truss`), apoios, molas, recalques, cargas por caso |
| `verto_struct/solver.py` | Método da rigidez direta, detecção de mecanismo, casos e combinações, esforços N/V/M e deformada |
| `verto_struct/verification.py` | Simetria de K, resíduo, equilíbrio global e por barra, energia, compatibilidade, `compare()` |
| `verto_struct/analytical.py` | Soluções fechadas para benchmarking |
| `verto_struct/plot.py` | Diagramas N, V, M (lado tracionado) e deformada |
| `verto_struct/report.py` | Memorial de cálculo em Markdown com hash do modelo |
| `tests/test_beam.py`, `tests/test_truss_frame.py` | 27 testes: vigas, treliças, pórticos, recalque, molas, rotação, combinações, validação cruzada com PyNite |
| `examples/portico_exemplo.py` | Pórtico com casos G/Q/W, combinação, diagramas e memorial |

## Instalar numa sessão nova
1. `git clone https://github.com/schiozer/verto.ai` (o motor fica em `motor/`).
2. `pip install --break-system-packages -r motor/requirements.txt`
3. `cd verto.ai/motor && python3 -m pytest -q` → todos os testes têm de passar antes de usar.

## Uso mínimo
```python
from verto_struct import Model, Material, Section, solve, assert_all
from verto_struct.report import memorial
m = Model("Viga V1")
m.node("A", 0, 0); m.node("B", 6, 0)
m.element("V1", "A", "B", Material("C25", 25e6), Section.rectangle(0.2, 0.5))
m.pinned("A"); m.roller("B")
m.load_element("V1", qy=-12, case="G")
r = solve(m)
assert_all(r)                 # obrigatório
print(r.elements["V1"].extremes()["M"])
open("memorial.md", "w").write(memorial(r))
```

## Convenções
- Unidades: kN, m, kN·m, kN/m² (E), kN/m (cargas distribuídas).
- Global: X→, Y↑, Rz anti-horário. Local: x de i para j; y = x girado 90° anti-horário.
- N > 0 tração. M > 0 traciona a face −y local. O diagrama de M é sempre desenhado do lado tracionado;
  o sinal numérico de M num pilar depende do sentido i→j adotado.
- `f_local` = forças que os nós aplicam na barra (sinal vetorial local).

## Limitações atuais
Linear, 1ª ordem, 2D, Euler-Bernoulli, cargas uniformes na barra (cargas concentradas: criar nó).
Sem liberações internas (rótula em pórtico: usar `truss` ou nós separados — próxima versão).

## Roadmap
- [x] Etapa 1 — Fundação: modelo, álgebra linear, testes, rastreabilidade.
- [x] Etapa 2a — Pórticos e treliças planas.
- [ ] Etapa 2b — Liberações (rótulas), cargas concentradas/trapezoidais em barra, temperatura, pórtico e treliça 3D, P-Δ.
- [ ] Etapa 3 — MEF: placas/cascas (OpenSeesPy/CalculiX), convergência de malha.
- [ ] Etapa 4 — Dimensionamento (NBR 6118, 8800, 7190), integração (SAP2000/ETABS API, IFC), relatórios.
