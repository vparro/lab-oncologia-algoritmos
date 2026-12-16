#!/usr/bin/env bash
# b20: significado dos estados, com a rede ja treinada da rodada principal (sem treino). Na raiz do projeto:
#   bash codigo/submete_b20.sh      (SB_EXTRA="--partition=X" se precisar)
set -euo pipefail
mkdir -p logs/b20 resultados/b20_estados
python codigo/aplica_estados.py
python codigo/gera_b20.py resultados
N=$(grep -cv '^\s*$' tarefas/b20_estados.txt)
J1=$(sbatch --parsable ${SB_EXTRA:-} --array=1-$N codigo/b20_slurm.sh)
J2=$(sbatch --parsable ${SB_EXTRA:-} --dependency=afterany:$J1 codigo/b20_resumo_slurm.sh)
echo "estados: job $J1 (array 1-$N) | resumo: job $J2 | saida em resultados/b20_estados/"
