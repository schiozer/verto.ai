---
name: dimensionamento-aco-madeira
description: Verificação de barras de aço (ABNT NBR 8800:2024, perfis I não esbeltos) e de peças de madeira (ABNT NBR 7190-1:2022, seção retangular) com o motor verto_struct, com memorial rastreável.
---

# Dimensionamento de Aço e Madeira (Skill 04b)

Pré-requisito: motor instalado e testes passando (skill `engenharia-estrutural-computacional`).
Esforços de cálculo vêm das skills de análise (combinações: `verto_struct.design.combos`, ajustando γ e ψ às
normas do material — NBR 8800 tabelas de ponderação; NBR 7190-1 para madeira).

## Aço — ABNT NBR 8800:2024 (`verto_struct.design.steel`)
```python
import sys; sys.path.insert(0, "verto.ai/motor")
from verto_struct.design import steel as st
a = st.SteelGrade(fy=345, fu=450)                     # MPa
p = st.ISection(d=250, bf=250, tf=14, tw=9)           # mm; tipo="laminado" | "soldado"
nc = st.compressao(p, a, KxLx=4.0, KyLy=4.0)          # m → Nc,Rd, χ, λ0, Nex/Ney/Nez
mx = st.flexao_x(p, a, Lb=3.0, Cb=1.0)                 # FLT, FLM, FLA → MRd e estado-limite que governa
v  = st.cortante_alma(p, a)
it = st.interacao(NSd, nc["Nc_Rd"], MxSd, mx["MRd"])  # 5.5.1.2
nt = st.tracao(p, a, An_mm2=..., Ct=...)
```
- Perfil I duplamente simétrico, propriedades por chapas (sem raios de concordância — conservador para laminados).
  Para laminados de catálogo, sobrescrever A, Ix, Iy, Zx, J, Cw com os valores do fabricante.
- **Elementos esbeltos na compressão levantam `SlenderSectionError`**: a 2024 substituiu o fator Q pela área
  efetiva — não implementado; escolher perfil compacto ou calcular à parte.
- CONFERIR: Mcr da FLT (a 2024 trouxe novo cálculo) — aqui a expressão teórica para I duplamente simétrico com
  carga no centro de torção. Cb informado pelo engenheiro (a 2024 retirou o limite de 3).
- Fora do escopo: ligações, perfis U/L/tubulares, formados a frio (NBR 14762), mistas, vigas de alma esbelta.
- Validação: Ney = autovalor de flambagem do motor de pórticos (≤ 1e-4); continuidade de χ; Mcr(λr) = Mr.

## Madeira — ABNT NBR 7190-1:2022 (`verto_struct.design.timber`)
```python
from verto_struct.design import timber as tb
m = tb.Timber(fc0k=40, E0med=19500, fv0k=6)           # MPa — valores da classe/espécie (informar!)
p = tb.flexo_compressao(m, b=0.15, h=0.15, Nd=150, L0y=2.8, L0z=2.8, Myd=2.0, duracao="longa", classe_umidade=2)
v = tb.viga(m, b=0.06, h=0.20, Md=4.0, Vd=6.0, L1=1.0)
```
- fd = kmod·fk/γw (γw = 1,4 normais; 1,8 cisalhamento); kc com βc = 0,2 (serrada) ou 0,1 (MLC);
  flexo-compressão com km = 0,7; estabilidade lateral L1/b ≤ E0,ef/(βM·fm,d).
- CONFERIR com o texto oficial: tabela de kmod, βM, E0,05 padrão (0,7·E0,med), fm,k padrão (= fc0,k), limite de esbeltez.
- Propriedades por classe não vêm embutidas (evitar valores não conferidos): informar fc0,k, E0,med, fv0,k, E0,05.
- Fora do escopo: ligações (NBR 7190-5), MLC/CLT específicos (partes 6 e 7), peças compostas.

## Regras
- Resultado é ESTUDO PRELIMINAR até revisão e ART do engenheiro responsável.
- Sempre reportar o estado-limite que governa e a utilização (≤ 1,0).
