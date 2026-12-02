---
name: integracao-software
description: Integração do motor verto_struct com BIM e softwares estruturais — salvar/abrir modelos (JSON), exportar/importar IFC4 (Revit, TQS, Eberick, Tekla) e gerar script OAPI para SAP2000/ETABS com auditoria dos resultados.
---

# Integração com Softwares de Engenharia (Skill 05)

Pré-requisito: motor instalado e testes passando (skill `engenharia-estrutural-computacional`);
`pip install --break-system-packages ifcopenshell` para IFC.

## Qual caminho usar
| Origem / destino | Caminho |
|---|---|
| Guardar, versionar ou reabrir um modelo do motor | `io.json_model.save / load` (2D e 3D) |
| Revit, Tekla, Archicad, TQS, Eberick (exportação IFC) → análise | `io.ifc.import_ifc(arquivo, default_E_kN_m2=...)` |
| Modelo do motor → BIM / conferência visual / outro software | `io.ifc.export_ifc(model, arquivo)` |
| SAP2000 / ETABS | `io.csi.gerar_script_oapi(model, "modelo.py", "SAP2000"\|"ETABS")` → rodar no Windows → `io.csi.auditar(...)` |
| Tabelas exportadas do SAP2000/ETABS (Joint Reactions / Joint Displacements, CSV) | `io.csi.auditar(model, reacoes.csv, deslocamentos.csv)` |
| TQS / Eberick sem IFC | não há API pública: exportar IFC ou tabelas e usar os caminhos acima |

## IFC4
```python
import sys; sys.path.insert(0, "verto.ai/motor")
from verto_struct.io import ifc
ifc.export_ifc(model, "saida/modelo.ifc")                 # físico (IfcBeam/IfcColumn/IfcMember) + analítico
m, avisos = ifc.import_ifc("projeto.ifc", default_E_kN_m2=26e6)
```
- Export: modelo 2D vai para o plano X-Z (Z vertical). Analítico com IfcStructuralAnalysisModel, apoios e molas
  (IfcBoundaryNodeCondition), rótulas (IfcRelConnectsStructuralMember), casos como IfcStructuralLoadGroup, cargas
  nodais e distribuídas uniformes. Propriedades exatas da seção em `Pset_VertoSection` (ida e volta exata).
- Cargas parciais/trapezoidais, concentradas no vão e temperatura NÃO vão para o IFC → aparecem em `avisos`.
- Import: prefere o modelo analítico; sem ele, lê eixos dos elementos físicos (perfil retangular → seção;
  E do `Pset_MaterialMechanical` ou `default_E_kN_m2`). **No import físico, apoios, cargas e rótulas precisam
  ser definidos no motor** — nunca presumir vinculação a partir da geometria.
- Sempre: conferir a lista de `avisos`, contar nós/barras e rodar `assert_all` após importar.
- Arquivos validados contra o esquema IFC4 (`ifcopenshell.validate`) nos testes.

## SAP2000 / ETABS (OAPI)
```python
from verto_struct.io import csi
csi.gerar_script_oapi(model, "saida/portico_sap2000.py", "SAP2000")
# No Windows com SAP2000: pip install comtypes ; python portico_sap2000.py  → reacoes.csv, deslocamentos.csv
aud = csi.auditar(model, "reacoes.csv", "deslocamentos.csv", rtol=0.02)
print(aud["relatorio"])          # tabela de divergências; aud["ok"]
```
- Unidades kN, m (InitializeNewModel(6)); 2D com DOF ativos UX, UZ, RY; Mz(2D) = −M2(SAP).
- Seções enviadas como "General" com A, I, J calculados; deformação por cortante ativa no SAP (As = 5/6·A) —
  pequenas diferenças em barras curtas/altas são esperadas (o motor é Euler-Bernoulli).
- **O script não pôde ser executado no ambiente de desenvolvimento** (sem Windows/SAP2000): validar no
  primeiro uso com um pórtico pequeno + auditoria. Se a OAPI devolver erro, o script para indicando a chamada.
- Auditoria serve também para conferir modelo feito por terceiros: exportar as tabelas do SAP/ETABS, montar o
  modelo equivalente no motor e comparar (critério padrão 2 % ou 0,05 kN).

## Regras
- A integração transporta dados; não valida engenharia. Depois de importar: equilíbrio, ordem de grandeza e
  skill `validacao-estrutural`.
- Exemplo completo: `motor/examples/etapa5_integracao.py`.
