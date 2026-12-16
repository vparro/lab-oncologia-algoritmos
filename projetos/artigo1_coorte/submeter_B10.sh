#!/bin/bash
# Pacote B10 (12/12/2026) do Artigo 1.
# Uso: bash submeter_B10.sh                          (todos os blocos do B10)
#      bash submeter_B10.sh B10_ajuste B10_boot        (so os blocos indicados)
# O B10_ajuste roda primeiro; B10_boot, B10_vies, B10_validacao e B10_cobertura esperam por ele (afterok).
set -e; mkdir -p logs resultados_B
python gera_tarefas_B10.py
BL=${*:-B10_ajuste B10_validacao B10_boot B10_vies B10_cobertura}
sub() { n=$(grep -c . tarefas/$1.txt); sbatch --parsable $2 --export=ALL,BLOCO=$1 --job-name=a1_$1 --array=0-$((n-1))%${MAXSIM:-50} slurm/tarefa_B.sh; }
j8=""
if [[ " $BL " == *" B10_ajuste "* ]]; then j8=$(sub B10_ajuste); echo "B10_ajuste: job $j8"; fi
for b in $BL; do
  case $b in
    B10_ajuste) ;;
    *) if [ -n "$j8" ]; then echo "$b: job $(sub $b --dependency=afterok:$j8)"; else echo "$b: job $(sub $b)"; fi;;
  esac
done
