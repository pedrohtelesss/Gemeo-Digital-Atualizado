@echo off
cd /d "%~dp0"
set "PY=python"
if exist .venv\Scripts\python.exe set "PY=.venv\Scripts\python.exe"
%PY% -m unittest discover -s tests -v || goto fail
%PY% test_mc_consolidacao.py -v || goto fail
%PY% valida_termico.py || goto fail
%PY% gemeo_trafo_sim.py --backend pandapower --quick || goto fail
echo Confira resultados_pp\falhas_convergencia.csv e resultados_pp\validacao_AP2.csv.
pause
exit /b 0
:fail
echo Validacao interrompida. Confira o erro acima.
pause
exit /b 1
