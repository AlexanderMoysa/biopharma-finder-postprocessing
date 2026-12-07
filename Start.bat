@echo off
setlocal
pushd "%~dp0" || exit /b 1
if not exist ".venv\Scripts\python.exe" goto install
if not exist "src\bpf_postprocess\ui\app.py" goto install
".venv\Scripts\python.exe" -c "import streamlit, bpf_postprocess" >nul 2>nul
if errorlevel 1 goto install
".venv\Scripts\python.exe" -m streamlit run "src\bpf_postprocess\ui\app.py" --server.address 127.0.0.1
set "result=%errorlevel%"
popd
if not "%result%"=="0" pause
exit /b %result%
:install
echo Extract the complete ZIP and run Install.bat first.
popd
pause
exit /b 1
