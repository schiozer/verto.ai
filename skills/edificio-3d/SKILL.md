---
name: edificio-3d
description: Análise global de edifício de concreto em malha regular com o motor verto_struct: pórtico espacial com lajes como diafragma, vento X/Y com torção, desaprumo, γz, deslocamentos e cargas de cada pilar na fundação.
---

# Edifício 3D — análise global (verto_struct.design.building)

Repositório: schiozer/verto.ai, pasta `motor/`.

## Função
`edificio(vaos_x, vaos_y, n_pav, pe_direito, pilar=(bx, by), viga=(bw, h), t_laje, Concrete, g_rev, q, parede, V0, Ca_x, Ca_y, categoria, grupo_s3, uso, excentricidade=0.075)`
- Pilares em todos os cruzamentos (engastados), vigas em todas as linhas; lajes como diafragma (diagonais de treliça com E·t).
- Cargas das lajes pelas áreas a 45°; peso próprio de vigas e pilares; paredes em kN/m sobre todas as vigas.
- Casos G, Q, WXa/WXb, WYa/WYb (vento NBR 6123 com excentricidade ±7,5 %), DX/DY (desaprumo, 11.3.3.4.1); regra dos 30 % vento × desaprumo.
- γz por direção com 0,8·EI pilares e 0,4·EI vigas; majoração 0,95·γz quando 1,1 < γz ≤ 1,3.
- Saídas: γz, deslocamento no topo (H/1700) e entre pavimentos (h/850) em serviço, cargas na base de cada pilar (G, Q, ±W, Nd máx./mín., Md), envoltória das vigas do 1º pavimento; controle de equilíbrio.
- Limite de 400 nós (roda no navegador).
- `dimensionar=True`: dimensiona todos os pilares (por lance de `grupo_pav` pavimentos, flexão composta oblíqua + 2ª ordem
  local, triagem de 2 combinações, barras a ≤ 40 cm) e todas as vigas (flexão retangular, estribos) com a envoltória ELU;
  retorna `dim` com tabelas e taxa de aço estimada (kg/m², pilares + vigas).

## Fluxo
1. Rodar a análise global; se γz > 1,3, enrijecer antes de dimensionar.
2. Com `dimensionar=True`, revisar pilares e vigas marcados; conferir ancoragem, decalagem, fissuras e flecha das vigas na aba Viga.
3. Levar as cargas de serviço da base para Sapata/Bloco.
4. Testes: equilíbrio, simetria, rigidez lateral 12EI/h³ (confirma a orientação dos pilares), desaprumo.

## Itens CONFERIR (REVISAO_NORMATIVA.md, seção 11)
Excentricidade do vento, regra dos 30 %, θ1 e θa, limites H/1700 e h/850, majoração 0,95·γz.

## Fora do escopo
Plantas irregulares, pilares de seções diferentes, pilares-parede/núcleos, lajes sem vigas, interação solo-estrutura, efeitos construtivos (encurtamento), análise dinâmica do vento.
Resultados são estudo preliminar e exigem engenheiro habilitado com ART.
