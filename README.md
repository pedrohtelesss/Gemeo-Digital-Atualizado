# TR-01 | Thermal digital model — AP2 V9

Modelo computacional offline de um transformador de potência de 20 MVA, 138/13,8 kV, em uma rede de quatro barras. Integra fluxo de potência, modelo térmico IEC 60076-7, envelhecimento da isolação, avaliação do CST (comutador sem tensão), equivalência energética e análise de incerteza com perfis históricos de Manaus e do subsistema Norte (2023–2025).

**Status:** versão candidata à revisão científica externa, não submetida ou publicada. A organização do repositório não modifica as equações, os parâmetros ou os resultados científicos da V9. A carga regional é uma aproximação normalizada, não telemetria do TR-01. O estudo não constitui autorização para intervenções no equipamento.

## Início rápido (Windows / PowerShell)

Python 3.13 ou 3.14 (64 bits); abra a pasta que contém este README.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-completo.txt
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe test_mc_consolidacao.py -v
.\.venv\Scripts\python.exe gemeo_trafo_sim.py --backend pandapower --quick --out resultados_pp
.\.venv\Scripts\python.exe -m streamlit run dashboard.py
```

Esperado: 16 + 3 testes, 45 simulações diárias, dashboard em http://localhost:8501. Atalhos Windows: `instalar.bat`, `validar.bat`, `simular.bat`, `abrir_dashboard.bat`.

## Reprodução científica

- [Roteiro completo para os coautores](docs/Roteiro_Execucao_V9.md): configuração, testes, dashboard, reprodução anual, comparação térmica externa e estatística.
- [Dados históricos](docs/DADOS_REAIS.md), [estudo anual](docs/README_P10.md), [Monte Carlo](docs/README_MC.md), [auditoria bibliográfica](docs/Auditoria_Bibliografica_V9.md). Os manuais anteriores são registros metodológicos; o roteiro V9 prevalece sobre instruções antigas.
- Para reproduzir o Monte Carlo consolidado sem sobrescrever os resultados de referência:

```powershell
.\.venv\Scripts\python.exe consolidar_mc_anual.py --samples 1024 --workers 4 --out reproducao_mc
```

- O pacote externo `transformer-thermal-model==0.7.0` exige pandas 3.x; mantenha-o em `.venv-ttm`, separado do pandapower 3.5.6 (pandas 2.3.x). Veja o roteiro.
- Os arquivos brutos INMET/ONS não estão incluídos. Acesse [INMET](https://portal.inmet.gov.br/dadoshistoricos/) e [ONS](https://dados.ons.org.br/dataset/curva-carga) para obtê-los. As séries alinhadas, resultados e hashes de origem estão incluídos para reprodução dos experimentos principais. A hipótese de fuso ONS é America/Sao_Paulo.

## Organização

| Caminho | Conteúdo |
|---|---|
| `*.py` | Motor, painel e scripts de análise; mantidos na raiz para preservar os imports e caminhos |
| `data/`, `cenarios_24h.csv` | Perfis diários de entrada |
| `tests/`, `test_mc_consolidacao.py` | Suítes de testes |
| `resultados/` | Cenários diários e comparações térmicas |
| `resultados_historicos/`, `resultados_historicos_pp/` | Referências anuais NumPy e pandapower |
| `resultados_sazonais/`, `resultados_v7/` | Avaliação do CST e equivalência energética |
| `resultados_interanuais/` | Séries tratadas e avaliação de 2023–2025 |
| `resultados_mc_consolidado/` | Amostras, intervalos, convergência e auditoria estatística |
| `manuscript_figures/` | Figuras científicas |
| `evidencias/` | Evidências de execução, com registros históricos separados |
| `docs/` | Documentação e histórico de revisão |

## Resultados e limitações

Na execução Windows da V8 mais atualização estatística, as duas suítes (16 + 3 testes) foram aprovadas. A comparação histórica NumPy/pandapower em 2025 apresentou a mesma classificação nos 45 casos; a comparação térmica com Alliander 0.7.0 apresentou diferença entre picos inferior a 0,001 °C para passo de 1 min. O Monte Carlo independente de 1.024 sorteios não demonstrou superioridade sazonal pelo P95 (intervalos bootstrap incluem zero). Os dados não calibram fisicamente o transformador e as distribuições de entrada são hipóteses, não probabilidades reais de falha. A conferência integral de normas licenciadas permanece pendente.

## Citação, direitos e publicação

Veja [CITATION.cff](CITATION.cff) (metadados candidatos, confirmar autores e versão) e [instruções de publicação](docs/PUBLICACAO.md). O DOI ainda não foi atribuído. Nenhuma licença foi escolhida sem aprovação dos autores: consulte [licença pendente](docs/LICENCA_PENDENTE.md) antes de tornar público. O manuscrito e versões legadas foram mantidos fora deste pacote. Os documentos históricos são registros de revisão, não instruções vigentes.
