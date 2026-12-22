# Artigo 2: modelo caixa-cinza por paciente (versão final A15 sem residência, dezembro de 2026)

Este é o código que gerou os resultados da versão atual do Artigo 2. O modelo tem estados por paciente: E, G1–G4, Q, R e V. As taxas são moduladas por uma rede neural:

> θ_nk = θ0_k · exp(a + L · tanh(·)), com L = 1,2

O custo híbrido soma duas partes:
- a verossimilhança por paciente;
- as séries do registro (custo P1b, `--Wser 10,10,10`).

O modelo não tem termo de Kaplan-Meier. O `--W 0` das linhas de comando é o peso antigo das séries, substituído por `--Wser`.

## Rodadas do artigo

As listas de comandos estão em `rodadas/`.

| Rodada | Tarefas | O que é |
|---|---|---|
| `final_a15_sr` | 280 (por câncer: principal, 50 bootstraps, 5 placebos) | Resultado principal, intervalos e controles negativos. Sem variáveis de residência (CEP, município, distâncias, IVS); o efeito regional usa a DRS do hospital |
| `temporal_a15_sr` | 20 (cortes em 2013 e 2016; com e sem as séries) | Validação temporal |
| b19 (estoques e concordância) | 5, sem treino | Estoques por estado nos cenários e concordância modelo × KM. Usa a rede treinada da `final_a15_sr` |
| b20 (significado dos estados) | 5, sem treino | Probabilidade de Q, R e V cruzada com ULTINFO, a causa do óbito e os nunca tratados |

Os blocos `b1_base` a `b11_W0` de `codigo/gera_tarefas.py` são os testes de estresse de novembro. Continuam disponíveis, mas não são a versão do artigo.

## Dados (não estão no repositório)

A tabela por paciente do RHC/SP fica **só na área do usuário no cluster**: `dados/<cancer>/<cancer>_v2.csv`, além das predições do ML e das séries do Artigo 1. Nenhum dado de paciente, rede treinada (`.pt`) ou resultado por paciente entra aqui. O `.gitignore` bloqueia esses arquivos.

`ini/` traz os pontos iniciais das taxas de base. São as taxas ajustadas pelo modelo por coorte, ou seja, parâmetros agregados.

## Como rodar no cluster Drummond

```bash
# ambiente: conda venv_coorte (tem torch 2.x CPU). Fora do Drummond: bash instalar.sh e VENV=~/venv_artigo2
SB_EXTRA="--partition=cpu --nodelist=n01" bash submeter.sh final_a15_sr temporal_a15_sr
python codigo/agrega.py                                  # resultados/resumo.md, todos.csv, cenarios.csv
SB_EXTRA="--partition=cpu --nodelist=n01" bash codigo/submete_b19_b20.sh   # depois da final_a15_sr
```

O `avalia.py` já traz os blocos do b19 e do b20. Eles só rodam com `ESTOQUES=1` ou `ESTADOS=1`, que os scripts de submissão definem.
- Os `aplica_*.py` ficaram por compatibilidade: são idempotentes e não mudam nada.
- Ao mandar resultados para fora do cluster, deixe de fora os `.pt` e qualquer arquivo por paciente.

## De onde vem cada resultado do artigo

Veja [`REPRODUCAO.md`](REPRODUCAO.md).
