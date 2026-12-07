# Otimização de Trajetórias de Múltiplos Sobrevoos em Asteroides

Trabalho Final da disciplina **DCC136 – Inteligência Computacional** (Ciência da Computação – UFJF, 2026.3).

- **Autores:**
  - Áurea Cunha Prado (202365062AC)
  - Breno Reis Machado (202376025)
- **Repositório:** <https://github.com/AureaStar/Trabalho-de-Inteligencia-Computacional>

---

## Visão Geral

O projeto implementa, integralmente em **C++20**, uma metaheurística populacional contínua para otimizar o vetor contínuo de datas de encontro $t = (t_0, \dots, t_{M-1})$ (em *Modified Julian Date* — MJD) sobre sequências fixas de asteroides (**Etapa 2**) nos dois conjuntos de *benchmarks* impulsionais de **Zhang et al. (2025)**:

- **`GTOC4_Impulsive`:** missão com **50 corpos** (Terra + 49 asteroides, 49 arcos), com 48 sobrevoos livres e 1 *rendezvous* final, além de restrições de $V_\infty \le 4000\;\text{m/s}$, duração $\le 10\;\text{anos}$ e massa final $\ge 500\;\text{kg}$.
- **`GTOC11` (Missões 1 a 10):** 10 missões de **36 a 43 corpos** com velocidade relativa de sobrevoo limitada a $2000\;\text{m/s}$, resolvida analiticamente pelo **método cônico**.

São disponibilizados dois modos de execução sob exatamente o mesmo orçamento global de chamadas ao solucionador de Lambert (`Max_Lamberts`):

1. **`ga` (Algoritmo Genético Puro):** codificação real contínua, inicialização híbrida (50% uniforme / 50% perfil quase-linear), reparo cronológico determinístico em duas passadas, seleção por torneio ($K=3$), elitismo ($N_{\text{elite}}=2$), *crossover* BLX-$\alpha$ ($P_c=0{,}85$, $\alpha=0{,}3$), mutação adaptativa à estagnação (Gaussiana/Cauchy/reset + operador de fuga guiado por $\Delta v$ nodal e deslocamento de blocos) e imigração parcial ($30\%$ após $25$ gerações estagnadas).
2. **`ga_ls` (AG com Busca Local Incremental):** reserva os últimos $10\%$ de `Max_Lamberts` para polimento final, executa busca local periódica (*Pattern Search* por coordenadas embaralhadas) a cada 10 gerações no melhor indivíduo e em 1 indivíduo aleatório do top 25%, e realiza polimento final fino com passos `[2.0, 0.5, 0.1, 0.02]` dias usando atualização incremental (1 ou 2 Lamberts por teste) e *rollback* $O(1)$.

---

## Estrutura do Repositório

```text
.
├── AGENTS.md                               # Diretrizes operacionais de desenvolvimento
├── ROTEIRO_DESENVOLVIMENTO.md              # Roteiro técnico incremental (Fases 0 a 6)
├── Fontes/                                 # Enunciado e artigo de referência (somente leitura)
├── Multi_Flyby_Dynamic_Programming/        # Código e dados originais de Zhang et al. (somente leitura)
└── Codigo/                                 # Implementação completa, testes, build e relatório
    ├── CMakeLists.txt
    ├── grupo.txt
    ├── include/
    │   ├── astro/                          # Constantes, álgebra vetorial, Kepler, Lambert, método cônico
    │   ├── problem/                        # Leitores de catálogo, instâncias e avaliador (completo + incremental)
    │   ├── ga/                             # Configuração, indivíduo, reparo, operadores, busca local e AG
    │   └── experiment/                     # Runner (OpenMP determinístico), estatísticas e exportação CSV/TXT
    ├── src/                                # Implementações em C++20 e CLI (main.cpp)
    ├── tests/                              # 6 testes automatizados integrados ao CTest
    ├── relatorio/                          # Relatório final em LaTeX (relatorio_final_dcc136.tex)
    ├── build/                              # Diretório de compilação CMake (ignorado no git)
    └── results/                            # Saídas experimentais CSV/TXT (ignorado no git)
```

---

## Requisitos

- Sistema Linux (ou compatível POSIX)
- Compilador C++ com suporte a **C++20** (testado com GCC 16.2.1)
- **CMake** $\ge 3.16$ (testado com 4.5.1)
- **OpenMP** (opcional; habilitado automaticamente para paralelizar múltiplas execuções independentes via `--jobs`)

---

## Compilação e Testes

Na raiz do repositório:

```bash
cmake -S Codigo -B Codigo/build -DCMAKE_BUILD_TYPE=Release
cmake --build Codigo/build -j
```

Para executar toda a suíte de testes automatizados (física orbital, gate de sanidade contra `DP_result.txt`, reparo cronológico, equivalência numérica do cache incremental e determinismo de orçamento):

```bash
ctest --test-dir Codigo/build --output-on-failure
```

Todos os 6 testes (`test_build_smoke`, `test_astro_and_catalogs`, `test_sanity_physics`, `test_repair_operators`, `test_incremental_cache` e `test_budget_determinism`) devem passar em ~3 segundos.

---

## Como Executar Experimentos (`gtoc_opt`)

Consultar as opções disponíveis:

```bash
./Codigo/build/gtoc_opt --help
```

| Opção | Valores | Padrão | Descrição |
|---|---|---|---|
| `--problem` | `gtoc4 \| gtoc11 \| all` | `all` | Seleciona o conjunto de problemas |
| `--mission` | `1..10 \| all` | `all` | Seleciona qual missão do GTOC11 executar |
| `--mode` | `ga \| ga_ls \| both` | `both` | Executa AG Puro, AG com Busca Local ou ambos |
| `--budget` | inteiro $\ge M-1$ | `1000000` | Orçamento máximo de chamadas Lambert (`Max_Lamberts`) |
| `--runs` | inteiro $\ge 1$ | `30` | Número de execuções independentes (`seed = seed_base + run_id`) |
| `--seed-base` | inteiro $\ge 0$ | `42` | Semente inicial para o gerador `std::mt19937_64` |
| `--pop` | inteiro $\ge 3$ | `60` | Tamanho da população |
| `--jobs` | inteiro $\ge 1$ | `1` | Número de *threads* OpenMP entre execuções independentes |
| `--out-dir` | caminho dentro de `Codigo/` | `Codigo/results` | Diretório de saída dos arquivos CSV/TXT |

### Exemplos de Uso

1. **Teste rápido em uma única instância (1 execução em cada modo):**
   ```bash
   ./Codigo/build/gtoc_opt --problem gtoc11 --mission 1 --mode both --runs 1 --budget 100000
   ```

2. **Execução das 30 rodadas apenas no GTOC4 Impulsivo usando 8 threads:**
   ```bash
   ./Codigo/build/gtoc_opt --problem gtoc4 --mode both --runs 30 --budget 1000000 --jobs 8
   ```

3. **Campanha experimental completa (11 cenários $\times$ 2 modos $\times$ 30 rodadas):**
   ```bash
   ./Codigo/build/gtoc_opt --problem all --mission all --mode both --budget 1000000 --runs 30 --seed-base 42 --pop 60 --jobs 12
   ```

### Arquivos Gerados em `Codigo/results/`

- `comparison_summary.csv`: tabela consolidada comparando `ga` e `ga_ls` em todos os cenários executados.
- `comparison_convergence.csv`: aptidão média e viabilidade nos marcos de `10%`, `25%`, `50%`, `75%` e `100%` de `Max_Lamberts`.
- `<Instancia>/<ga|ga_ls>/`:
  - `summary_stats.csv`: estatísticas agregadas das rodadas;
  - `runs_detail.csv`: métricas finais, sementes, tempos e contagens de cada rodada;
  - `convergence_run_<id>.csv`: histórico de convergência por execução;
  - `best_trajectory.csv` e `best_trajectory.txt`: melhor trajetória viável encontrada (compatível com `DP_result.txt`).

---

## Resumo dos Resultados (30 Rodadas, `Max_Lamberts = 1.000.000`)

| Instância | BKS ($\text{m/s}$) | `ga` Viáveis | `ga_ls` Viáveis | `ga_ls` Melhor $\Delta V$ ($\text{m/s}$) | `ga_ls` Média $\Delta V$ ($\text{m/s}$) | Gap do Melhor |
|---|---:|:---:|:---:|---:|---:|---:|
| `GTOC4_Impulsive` | 25.210,4 | 0/30 | **30/30** | **25.209,60** | 25.215,36 | **-0,0032%** |
| `GTOC11_Mission_1` | 13.944,8 | 30/30 | **30/30** | 13.945,07 | 13.945,99 | +0,0019% |
| `GTOC11_Mission_2` | 17.131,1 | 30/30 | **30/30** | 17.131,35 | 17.147,14 | +0,0014% |
| `GTOC11_Mission_3` | 16.704,1 | 30/30 | **30/30** | 16.704,30 | 16.713,71 | +0,0012% |
| `GTOC11_Mission_4` | 18.351,0 | 30/30 | **30/30** | 18.352,00 | 18.364,26 | +0,0054% |
| `GTOC11_Mission_5` | 16.033,9 | 30/30 | **30/30** | 16.034,10 | 16.034,36 | +0,0013% |
| `GTOC11_Mission_6` | 19.721,8 | 30/30 | **30/30** | 19.723,70 | 19.746,17 | +0,0096% |
| `GTOC11_Mission_7` | 17.352,9 | 30/30 | **30/30** | 17.353,54 | 17.371,62 | +0,0037% |
| `GTOC11_Mission_8` | 16.331,0 | 30/30 | **30/30** | 16.331,13 | 16.349,36 | +0,0008% |
| `GTOC11_Mission_9` | 15.025,1 | 30/30 | **30/30** | 15.025,34 | 15.027,97 | +0,0016% |
| `GTOC11_Mission_10` | 16.126,6 | 30/30 | **30/30** | 16.127,27 | 16.148,58 | +0,0042% |

---

## Referência Principal

- Zhang, Z., Guo, X., Wu, D., Baoyin, H., Li, J., & Topputo, F. (2025). *Global Optimality in Multi-Flyby Asteroid Trajectory Optimization: Theory and Application Techniques*. [arXiv:2508.02904](https://arxiv.org/abs/2508.02904) | [Repositório oficial](https://github.com/zhong-zh15/Multi_Flyby_Dynamic_Programming).
