#!/bin/bash
# Uma tarefa = uma linha (comando completo) de tarefas/<bloco>.txt; o bloco vem em $BLOCO (submeter_B.sh).
#SBATCH --job-name=a1B
#SBATCH --partition=cpu
#SBATCH --nodelist=n01
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Ambiente: conda do cluster Drummond (padrao). Para outro ambiente: CONDA_ENV=<nome>; para um venv: VENV=<pasta>.
if [ -n "$VENV" ]; then source "$VENV/bin/activate"
else source "$HOME/miniconda3/bin/activate"; conda activate "${CONDA_ENV:-venv_coorte}"; fi
cd "${SLURM_SUBMIT_DIR}"
LINHA=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" tarefas/${BLOCO}.txt)
echo "[$(hostname)] $(date) $LINHA"
bash -c "$LINHA"
