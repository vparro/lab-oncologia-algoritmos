#!/usr/bin/env bash
#SBATCH --job-name=b20_est
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/b20/%x_%A_%a.log
export FIM=263 RESID=0 NTHREADS=8 CENSURA=corte ESTADOS=1
L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" tarefas/b20_estados.txt)
echo "[b20] tarefa $SLURM_ARRAY_TASK_ID: $L"
python codigo/roda.py $L
