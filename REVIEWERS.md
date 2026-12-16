# Guide for reviewers

This repository holds the code behind two manuscripts based on the São Paulo State Hospital Cancer Registry (RHC/SP), which is maintained by the Fundação Oncocentro de São Paulo (FOSP):

| | Manuscript | Folder |
|---|---|---|
| **Paper 1** | Cohort state-space model: transition rates and survival estimated from monthly aggregated registry tables, by clinical stage, for five cancers | [`projetos/artigo1_coorte`](projetos/artigo1_coorte) |
| **Paper 2** | Grey-box patient-level model: the same states at the patient level, with rates modulated by a neural network and a hybrid cost (individual likelihood + registry series) | [`projetos/artigo2_caixacinza`](projetos/artigo2_caixacinza) |

The rest of the repository is in Portuguese, the working language of the group. This page is enough to follow the structure, check the methods and know what to run. A glossary is at the end.

## 1. Data availability

**No patient data are in this repository.** The registry belongs to FOSP and contains individual health information protected under Brazilian law (LGPD, Law 13.709/2018). It is available from FOSP on request.

- **Paper 1** uses only aggregated inputs: monthly series by stage and Kaplan-Meier curves by stage. They will be added here once the data agreement with FOSP allows it.
- **Paper 2** needs the patient-level table. It ran only on the group's cluster.
- Trained networks (`.pt`) and per-patient outputs are never shared. All shared outputs are aggregated.

## 2. What you can run without the data (about 1 minute)

```bash
pip install numpy scipy pandas openpyxl matplotlib torch pytest
python -m pytest testes        # 10 tests on synthetic data, about 10 s
jupyter lab notebooks          # worked example with synthetic patients and known truth
```

Each test name starts with the ID of the algorithm it checks (see section 5). The tests check properties that must always hold:
- mass conservation in both models;
- the forward likelihood sums to 1 and matches the simulator;
- deconvolution recovers a known survival curve;
- Kaplan-Meier and the C-index behave correctly in limit cases.

## 3. What to run with the data

### Paper 1 (cohort model, run B10)

```bash
cd projetos/artigo1_coorte
# needs dados_2021_sem/ (series), dados_km/ and dados_km_ultinfo/ (Kaplan-Meier) next to coorte.py
bash submeter_B10.sh                 # SLURM job arrays: fit, bootstrap, bias, temporal validation, coverage
python analise/anaB10.py gw          # summary of the main variant -> anaB10_gw.json
```

A single fit runs on a laptop in a few minutes:

```bash
CUSTO=P1b REMISSAO=Q N_MESES=264 KEST=264 KMTERMO=incremento LAMBDA_KM=1 KMBASE=modelo \
  python rodar.py ajuste --cancer colo --dados dados_2021_sem --saida out --remissao Q --partidas 20
```

The two settings that define this version are:
- `KMTERMO=incremento LAMBDA_KM=1`: the Kaplan-Meier term compares increments of −log S over 17 intervals (0–60 months), each weighted by its Greenwood variance;
- `KMBASE=modelo`: bootstrap replicates are centred on the fitted model.

The recommended confidence interval is the basic bootstrap interval, [2θ̂ − q97.5, 2θ̂ − q2.5].

### Paper 2 (grey-box model, run `final_a15_sr`)

```bash
cd projetos/artigo2_caixacinza
# needs dados/<cancer>/<cancer>_v2.csv (patient-level table)
bash submeter.sh final_a15_sr temporal_a15_sr   # main fit, 50 bootstraps and 5 placebos per cancer; temporal validation
python codigo/agrega.py                         # -> resultados/todos.csv, cenarios.csv, resumo.md
bash codigo/submete_b19_b20.sh                  # state stocks, model-vs-KM agreement, meaning of latent states
```

The exact command lines of every run are in [`rodadas/`](projetos/artigo2_caixacinza/rodadas). Each task writes one `resultado.json` with aggregated results only.

## 4. Where each result comes from

| Paper 1 result | Run / variant | Script |
|---|---|---|
| Rates, S(60) by stage, distance to Kaplan-Meier | `B10_ajuste`, `gw` | `analise/anaB10.py gw` (`theta`, `S60`, `dKM`) |
| 95% intervals (basic; percentile for comparison) | `B10_boot`, `gw` (500 replicates) | same (`boot.ic_basico`, `boot.ic`) |
| Bias and coverage in the simulation study (ADEMP) | `B10_vies`, `B10_cobertura`, `gw` | same (`vies`, `cob`) |
| Temporal validation vs seasonal persistence | `B10_validacao`, `gw` | same (`val`) |
| Sensitivity: residual generator, direct progression, censoring at last contact, previous cost term | `gw_z`, `gw_par`, `dir`, `ult`, `niv` | `analise/anaB10.py <variant>` |
| Identifiability (weight scan, Fisher information, likelihood profiles) | stage A | `etapa_a.py` |

| Paper 2 result | Run | Field in `resultado.json` / script |
|---|---|---|
| C-index, calibration (deciles, ECE), series fit (WAPE) | `final_a15_sr` main | `cindex`, `calibracao_decis`, `wape` |
| Observed/expected by hospital; CACON effect by IPW vs model | `final_a15_sr` main | `calib_hospital`, `ipw_cacon` |
| Negative controls (placebos) | `final_a15_sr` `placebo1–5` | `cenarios`, `placebo_troca_hospital_mesmo_tipo` |
| Scenarios with bootstrap intervals | `final_a15_sr` main + `boot00–49` | `cenarios` → `agrega.py` |
| Temporal validation | `temporal_a15_sr` | `nll_teste`, `cindex`, `wape_teste` |
| Patients by latent state over calendar time | b19 | `estoques` → `figura_b19.py` |
| Model vs Kaplan-Meier agreement (equivalence test, ±3 pp) | b19 | `concordancia` → `concordancia_b19.py` |
| Meaning of states Q, R, V (vs vital status, cause of death) | b20 | `estados` → `resumo_b20.py` |

Full tables, in Portuguese: [Paper 1](projetos/artigo1_coorte/REPRODUCAO.md), [Paper 2](projetos/artigo2_caixacinza/REPRODUCAO.md). They also list the few figure scripts that are not yet in the repository.

## 5. Algorithm catalogue

[`algoritmos/README.md`](algoritmos/README.md) has one file per algorithm: what it does, inputs and outputs, a link to the exact lines of code, how it was validated, and its history. IDs:

- **R:** registry reconstruction;
- **C:** cohort model;
- **P:** patient model;
- **A:** evaluation;
- **S:** scenarios.

## 6. Glossary

| Portuguese | English |
|---|---|
| coorte | cohort |
| estadiamento (EC) | clinical stage (I–IV) |
| sobrevida | survival |
| taxa | rate |
| ajuste | fit |
| cobertura | coverage (of confidence intervals) |
| viés | bias |
| validação temporal | temporal (out-of-time) validation |
| censura | censoring |
| remissão | administrative remission (alive and followed for D months) |
| óbito | death |
| cenário | scenario |
| estoque | stock (patients in a state) |
| caixa-cinza | grey-box |
| dados / resultados / rodadas / tarefas | data / results / runs / task lists |
| colo, colo_utero, mama, prost(ata), pulm(ao) | colorectal, cervical, breast, prostate, lung |

States:

| State | Meaning |
|---|---|
| E | diagnosed, waiting for treatment |
| z1–z4 or G1–G4 | active disease by stage |
| Q | disease controlled after treatment |
| R | administrative remission |
| V | never treated / surveillance (Paper 2) |
