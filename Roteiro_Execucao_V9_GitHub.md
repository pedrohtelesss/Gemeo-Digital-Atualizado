# Roteiro de execução — V9 organizada para o GitHub

**Projeto:** modelo digital térmico do transformador TR-01 (20 MVA)  
**Público:** coautores — Engenharia Elétrica, UEA  
**Ambiente:** Windows 10/11, VS Code e PowerShell; Python 3.13 ou 3.14 (64 bits). A execução de referência foi realizada com Python 3.14.  
**Versão:** V9, candidata à revisão científica externa.

## 1. Objetivo e ordem de execução

O projeto contém o modelo elétrico e térmico, o painel interativo, os testes automatizados, as séries históricas tratadas de 2023–2025 e os resultados científicos de referência. Cada coautor pode conferir o funcionamento sem repetir as simulações anuais completas.

| Etapa | O que executar | Necessidade |
|---|---|---|
| 2–3 | Preparação e instalação | Obrigatória |
| 4 | 19 testes automatizados | Obrigatória |
| 5 | 45 simulações de 24 horas | Obrigatória |
| 6 | Dashboard interativo | Obrigatória |
| 7 | Monte Carlo consolidado | Recomendada |
| 8 | Verificação térmica externa | Opcional |
| 9 | Reprodução dos estudos históricos | Opcional, mais demorada |

## 2. Preparar o computador

1. Instale o [Python](https://www.python.org/downloads/) 3.13 ou 3.14 de 64 bits. Se disponível, marque a opção **Add Python to PATH** no instalador.
2. Instale o [Visual Studio Code](https://code.visualstudio.com/).
3. Extraia o arquivo ZIP organizado da V9. Se estiver usando o GitHub após a publicação, baixe o ZIP do repositório em **Code > Download ZIP** e extraia-o. Não execute o código dentro do arquivo compactado.
4. No VS Code, selecione **Arquivo > Abrir Pasta** e abra a pasta `Gemeo-Digital` (ou o nome equivalente da pasta baixada do GitHub). A pasta correta é aquela que contém diretamente o `README.md`, o `gemeo_trafo_sim.py` e o `requirements-completo.txt`.
5. Selecione **Terminal > Novo Terminal**. Todos os comandos deste guia são para PowerShell e devem ser executados na raiz do projeto, não dentro de `data` ou `docs`.

Confira o local e o Python:

```powershell
Get-Location
Get-ChildItem
python --version
```

Estrutura de referência (resumida):

```text
Gemeo-Digital/
  data/                         # Perfis diários
  docs/                         # Guias, auditoria e histórico
  evidencias/                   # Registros de execução
  manuscript_figures/           # Figuras científicas
  resultados/                   # Referências diárias
  resultados_historicos/        # Série tratada de 2025 e resultados NumPy
  resultados_historicos_pp/     # Referência pandapower anual
  resultados_interanuais/       # Séries e resultados 2023–2025
  resultados_sazonais/          # Otimização do CST
  resultados_v7/                # Energia e Monte Carlo inicial
  resultados_mc_consolidado/    # Análise estatística final
  tests/                        # Testes automatizados
  README.md
  CITATION.cff
  VERSION
  requirements-completo.txt
  cenarios_24h.csv
  gemeo_trafo_sim.py
  dashboard.py
  ...                           # Demais scripts científicos e arquivos BAT
```

**Não mova os scripts nem renomeie as pastas `resultados*`.** Alguns experimentos leem diretamente essas pastas. Os arquivos brutos do INMET e ONS não são necessários para as etapas 2–8.

## 3. Instalar as dependências

Crie um ambiente virtual exclusivo para o projeto:

```powershell
python -m venv .venv
```

Instale as bibliotecas:

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements-completo.txt
```

Verifique a instalação:

```powershell
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -c "import numpy,pandas,scipy,pandapower,streamlit; print('Dependencias OK')"
```

O esperado é `No broken requirements found.` e `Dependencias OK`. Use sempre `.\.venv\Scripts\python.exe` nos comandos seguintes: não é necessário ativar o ambiente virtual nem alterar a política de execução do PowerShell.

**Importante:** não instale `transformer-thermal-model` na `.venv`. A versão 0.7.0 requer pandas 3.x, incompatível com o pandas 2.3.x exigido pelo pandapower 3.5.6. A etapa 8 utiliza outro ambiente.

## 4. Executar os testes automatizados

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

Resultado esperado: `Ran 16 tests` e `OK` (sem testes ignorados).

```powershell
.\.venv\Scripts\python.exe test_mc_consolidacao.py -v
```

Resultado esperado: `Ran 3 tests` e `OK`.

As duas suítes totalizam **19 testes**: fluxo de potência, CST, comparação pandapower × NumPy, envelhecimento, perfis, integração térmica, modelos de carga, importação de dados, continuidade térmica, políticas interanuais e estatística. Se aparecer `skipped`, `FAIL` ou `ERROR`, envie o registro ao grupo; não conte testes ignorados como aprovados.

## 5. Executar as simulações diárias

```powershell
.\.venv\Scripts\python.exe gemeo_trafo_sim.py --backend pandapower --quick --out resultados_pp
```

Esse comando executa os três cenários (C1, C2 e C3), cinco posições do CST e três modelos de carga (PQ, Z e ZIP), totalizando 45 combinações. A opção `--quick` dispensa as análises adicionais de capacidade e Monte Carlo do motor diário. A pasta `resultados_pp/` será criada localmente e não será enviada ao GitHub pelo `.gitignore`.

Saída esperada: `45/45 casos; 0 falhas`. Confira `resultados_pp/validacao_AP2.csv` e `resultados_pp/falhas_convergencia.csv` (sem registros de falhas).

Valores de referência no tape neutro, carga PQ, com pandapower:

| Cenário | Ponto quente máximo | Tensão mínima B4 | Envelhecimento equivalente |
|---|---:|---:|---:|
| C1 — Dia típico | 97,206 °C | 0,952934 pu | 2,048 h/dia |
| C2 — Sobrecarga | 141,355 °C | 0,927673 pu | 50,352 h/dia |
| C3 — Calor extremo | 120,817 °C | 0,943224 pu | 21,298 h/dia |

Pequenas diferenças numéricas entre versões de bibliotecas e computadores são possíveis. Os perfis de 15 minutos foram reconstruídos da tabela horária do AP2; não são o CSV original.

## 6. Abrir e testar o dashboard

```powershell
.\.venv\Scripts\python.exe -m streamlit run dashboard.py
```

Abra [http://localhost:8501](http://localhost:8501). O terminal permanece ocupado enquanto o servidor está ativo. Para executar outro comando, abra um segundo terminal pelo botão `+`; para fechar o painel, pressione `Ctrl+C` no terminal do servidor.

Teste os três cenários. Para verificar o funcionamento do comutador, escolha:

| Controle | Configuração |
|---|---|
| Cenário | C2 — Sobrecarga |
| CST fixo | 0, depois −1 |
| Modelo de carga | PQ |
| Motor de fluxo | pandapower |
| k21 | 2,0 |
| Papel kraft não estabilizado | Desmarcado |
| Multiplicador de demanda | 1,00 |
| Modelo térmico | IEC |

Com CST 0, o ponto quente fica próximo de 141,4 °C e a tensão mínima próxima de 0,928 pu. Com CST −1, espera-se cerca de 137 °C e 0,956 pu. Repita no modelo Z para observar que o efeito térmico do ajuste depende do comportamento da carga. Examine os gráficos e a exportação CSV.

O painel é uma simulação diária offline; as tabelas pré-calculadas não são recalculadas pelos controles. A opção `IEEE_simplificado` não equivale à implementação integral da norma IEEE C57.91.

## 7. Reproduzir o Monte Carlo consolidado

Recomendado para quem deseja conferir os resultados estatísticos finais. As séries tratadas necessárias de 2025 já estão no projeto.

```powershell
.\.venv\Scripts\python.exe consolidar_mc_anual.py --samples 1024 --workers 4 --out reproducao_mc
```

Em computadores com recursos limitados, use `--workers 2`. Mantenha 1.024 amostras e a semente padrão. O progresso aparece no terminal. Na execução Windows de referência, quatro workers levaram 119 segundos; isso não é uma previsão para outros computadores.

Compare `reproducao_mc/comparacao_pareada.csv` e `reproducao_mc/resumo.csv` com os arquivos equivalentes em `resultados_mc_consolidado/`.

| Indicador | 17 MVA | 20 MVA |
|---|---:|---:|
| Redução do P95 de envelhecimento por MWh | −0,6269% | −1,0666% |
| Intervalo bootstrap de 95% | −2,3735% a +1,9648% | −3,0066% a +0,3754% |
| Atendimento a 99% da energia do tape fixo | 38,09% | 23,44% |

Os intervalos incluem zero: a superioridade sazonal pelo critério P95 não foi demonstrada. As frequências são condicionadas às hipóteses de entrada, não probabilidades reais de falha. A pasta `reproducao_mc/` é ignorada pelo Git e não substitui os resultados científicos de referência.

## 8. Verificação térmica externa (opcional)

Para preservar os resultados originais, faça esta etapa em uma cópia local do projeto: `valida_termico.py` escreve em `resultados/`.

```powershell
.\.venv\Scripts\python.exe valida_termico.py
python -m venv .venv-ttm
.\.venv-ttm\Scripts\python.exe -m pip install transformer-thermal-model==0.7.0
.\.venv\Scripts\python.exe compara_ttm.py --export --backend pandapower
.\.venv-ttm\Scripts\python.exe compara_ttm.py --compare
```

A biblioteca externa fica isolada na `.venv-ttm`. A comparação salva os resultados em `resultados_ttm/`. Espera-se regime permanente de 72 °C no óleo e 98 °C no ponto quente; no passo de um minuto, diferença máxima entre os picos dos três cenários inferior a 0,001 °C e RMSE máximo próximo de 0,106 °C. A referência está em `evidencias/ttm_resultados_usuario.csv`.

Essa comparação verifica a implementação térmica, não constitui calibração física nem comparação integral IEC × IEEE.

## 9. Reprodução histórica completa (opcional)

Não é necessário repetir esta etapa para validar o funcionamento básico. Os resultados de referência foram preservados. Para reproduzir as simulações a partir dos arquivos brutos, baixe os dados de 2023, 2024 e 2025 nas fontes oficiais:

- INMET: https://portal.inmet.gov.br/dadoshistoricos/ (estação A101, Manaus).
- ONS: https://dados.ons.org.br/dataset/curva-carga (subsistema Norte).

Coloque os arquivos em `data/`, sem extrair os ZIPs, com os nomes:

```text
2023.zip
2024.zip
2025.zip
CURVA_CARGA_2023.csv
CURVA_CARGA_2024.csv
CURVA_CARGA_2025.csv
```

Não exclua os CSVs de perfis diários já existentes. O Git ignora os arquivos brutos. A carga do ONS é uma aproximação regional normalizada, não medição do transformador TR-01. O fuso `America/Sao_Paulo` é uma hipótese documentada para os dados ONS.

### 9.1. Simulação anual de 2025 e otimização

```powershell
.\.venv\Scripts\python.exe estudo_anual.py --ons-tz America/Sao_Paulo --backend numpy --out reproducao_historica
.\.venv\Scripts\python.exe estudo_anual.py --ons-tz America/Sao_Paulo --backend pandapower --out reproducao_historica_pp
.\.venv\Scripts\python.exe otimizar_cst.py --numpy-dir reproducao_historica --pp-dir reproducao_historica_pp --out reproducao_sazonal
```

A simulação anual com pandapower pode ser muito mais demorada do que o NumPy. Se o terminal estiver ocupado, verifique a CPU do processo Python no Gerenciador de Tarefas antes de concluir que houve travamento. As mensagens de progresso são exibidas ao finalizar cada pico de demanda.

### 9.2. Validação interanual (2023–2025)

```powershell
.\.venv\Scripts\python.exe validar_interanual.py --out reproducao_interanual
```

Esse comando usa os arquivos brutos de 2023/2024 e a série de 2025 já incluída em `resultados_historicos/`. Compare `reproducao_interanual/comparacao_interanual.csv` com o CSV de referência. São 84 avaliações, com políticas de CST mantidas fixas entre os anos. Não é necessário executar antes o pandapower anual.

### 9.3. Reproduzir a seleção inicial da V7 e a equivalência energética

Execute em uma cópia local separada da V9, pois o segundo script lê e escreve em `resultados_v7/`:

```powershell
.\.venv\Scripts\python.exe estudo_v7.py --samples 256
.\.venv\Scripts\python.exe avaliar_equivalencia.py
```

Para reproduzir a auditoria das 256 amostras iniciais nessa mesma cópia (grava em `resultados_mc_consolidado/`):

```powershell
.\.venv\Scripts\python.exe auditar_mc_original.py
```

## 10. Atalhos Windows e solução de problemas

Os arquivos `instalar.bat`, `simular.bat`, `validar.bat` e `abrir_dashboard.bat` também estão na raiz. São alternativas aos comandos manuais. Prefira os comandos acima para controlar as pastas de saída e evitar sobrescrever referências; `validar.bat` também executa `valida_termico.py`, que grava em `resultados/`.

| Problema | Como proceder |
|---|---|
| `python` não reconhecido | Verifique a instalação e reabra o VS Code; confira `python --version`. Se o launcher estiver disponível, `py -3.14 --version` também verifica a versão. |
| `requirements-completo.txt` não encontrado | Volte à raiz que contém `README.md` e `gemeo_trafo_sim.py`. |
| Conflito de pandas | Use ambientes separados `.venv` e `.venv-ttm`; não force versões incompatíveis. |
| `ModuleNotFoundError` | Confira se está usando `.venv` e execute a instalação e `pip check` novamente. |
| Terminal ocupado pelo dashboard | Abra outro terminal ou encerre apenas o servidor com `Ctrl+C`. |
| Erro de convergência ou teste reprovado | Salve o erro completo e comunique ao grupo. Não altere parâmetros para obter aprovação artificial. |
| Arquivo de 2023/2024/2025 ausente | Confira a etapa 9 e os nomes dos arquivos na pasta `data`. |

## 11. Devolutiva ao grupo

Após executar as etapas essenciais, envie aos demais coautores:

- Versão do Python e resultado de `pip check`;
- Registro das duas suítes de testes (16 + 3);
- Resultado das 45 simulações e `resultados_pp/validacao_AP2.csv`;
- Captura do dashboard em C2, CST 0 e −1;
- Se executado, `reproducao_mc/comparacao_pareada.csv` e `reproducao_mc/resumo.csv`;
- Erros ou divergências identificados.

Evite publicar caminhos pessoais, endereços de rede ou outras informações locais. Não envie ambientes virtuais, caches ou arquivos brutos ao GitHub. Preserve os CSVs e resultados científicos originais. O artigo fica separado do repositório organizado; licença, direitos de redistribuição, metadados de autoria e depósito no Zenodo ainda dependem de aprovação dos autores. O DOI não foi atribuído.

**Limitação científica:** o projeto é um modelo digital offline, com parâmetros adotados e perfis regionais. Não representa validação física do TR-01 nem autorização para intervenções em equipamentos reais.
