# Verto.AI — regras do repositório

## Fonte da verdade
O git (este repositório, branch `main`) é a fonte da verdade. O Project "Verto.AI" no claude.ai só espelha.

| Git (original) | Project (cópia exata) |
|---|---|
| `docs/contexto/roadmap.md` | `claude/roadmap.md` |
| `docs/contexto/calculadora-estrutural.md` | `claude/calculadora-estrutural.md` |
| `docs/contexto/MEMORIA_PROJETO.md` | `claude/memoria-projeto.md` |
| `docs/contexto/INSTRUCOES_PROJETO.md` | instruções do Project (colar à mão: o Claude não edita esse campo) |

Fluxo:
1. Editar sempre no git; `ROADMAP.md` da raiz e `docs/contexto/roadmap.md` têm o mesmo conteúdo.
2. Commit e push na `main`.
3. Copiar os arquivos para o Project sem alterar nada (`project_write` com `local_path` do arquivo do git).
4. Nunca editar um doc do Project direto. Se o Project divergir do git, vale o git: sobrescrever o Project.
