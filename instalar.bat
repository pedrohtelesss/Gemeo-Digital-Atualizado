@echo off
cd /d "%~dp0"
python -m venv .venv || exit /b 1
.venv\Scripts\python.exe -m pip install --upgrade pip || exit /b 1
.venv\Scripts\python.exe -m pip install -r requirements-completo.txt || exit /b 1
.venv\Scripts\python.exe -c "import numpy,pandas,scipy,pandapower,streamlit; print('Dependencias OK')"
pause
