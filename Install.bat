@echo off
setlocal
pushd "%~dp0" || exit /b 1
if not exist "pyproject.toml" goto missing
if exist ".venv\Scripts\python.exe" goto install
where py >nul 2>nul
if errorlevel 1 goto python
py -3.12 -c "import sys" >nul 2>nul
if errorlevel 1 goto py3
py -3.12 -m venv .venv
if errorlevel 1 goto fail
goto install
:py3
py -3 -c "import sys; assert sys.version_info >= (3,10)" >nul 2>nul
if errorlevel 1 goto python
py -3 -m venv .venv
if errorlevel 1 goto fail
goto install
:python
python -c "import sys; assert sys.version_info >= (3,10)" >nul 2>nul
if errorlevel 1 goto missingpython
python -m venv .venv
if errorlevel 1 goto fail
:install
".venv\Scripts\python.exe" -c "import sys; assert sys.version_info >= (3,10)"
if errorlevel 1 goto fail
".venv\Scripts\python.exe" -m pip install -e .
if errorlevel 1 goto fail
echo Installation complete. Double-click Start.bat.
popd
pause
exit /b 0
:missingpython
echo Install Python 3.10 or later (3.12 recommended) from python.org first.
goto fail
:missing
echo Extract the complete application ZIP first.
:fail
echo Installation failed. Review the error above. If the virtual environment was copied from another PC, recreate it locally.
popd
pause
exit /b 1
