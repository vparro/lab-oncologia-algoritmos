#!/usr/bin/env bash
# b19: estoques por estado latente sob os cenarios, com a rede ja treinada da rodada principal (sem treino).
# Na raiz do projeto:  bash codigo/submete_b19.sh     (SB_EXTRA="--partition=X" se precisar)
set -euo pipefail
mkdir -p logs/b19 resultados/b19_estoques
python codigo/aplica_estoques.py
python codigo/gera_b19.py resultados
N=$(grep -cv '^\s*$' tarefas/b19_estoques.txt)
J1=$(sbatch --parsable ${SB_EXTRA:-} --array=1-$N codigo/b19_slurm.sh)
J2=$(sbatch --parsable ${SB_EXTRA:-} --dependency=afterany:$J1 codigo/b19_figura_slurm.sh)
echo "estoques: job $J1 (array 1-$N) | figura: job $J2 | saida em resultados/b19_estoques/"
