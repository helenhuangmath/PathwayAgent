@echo off
rem PathwayAgent launcher for Windows. Double-click this file to start the local web app and open it
rem in the browser. On first use it creates a Python environment in .venv\ and builds the gene-set
rem library; later starts take a few seconds. The macOS and Linux launcher is PathwayAgent.command.
rem
rem Environment variables: PATHWAYAGENT_PORT (default 8765), PATHWAYAGENT_PYTHON (Python 3.11+ to
rem create the environment with), and the PATHWAYAGENT_* paths described in docs/INSTALL.md.
setlocal EnableExtensions
title PathwayAgent
pushd "%~dp0" || goto :fail

if not defined PATHWAYAGENT_PORT set "PATHWAYAGENT_PORT=8765"
set "PORT=%PATHWAYAGENT_PORT%"
set "URL=http://127.0.0.1:%PORT%"
set "VPY=.venv\Scripts\python.exe"
rem Read and write text as UTF-8 whatever the Windows code page is.
set "PYTHONUTF8=1"

echo PathwayAgent
echo ============

rem First use: create the environment and install the package.
if exist "%VPY%" goto :have_env
set "PY="
if defined PATHWAYAGENT_PYTHON call :try "%PATHWAYAGENT_PYTHON%"
if not defined PY call :try py -3.12
if not defined PY call :try py -3.11
if not defined PY call :try py -3.13
if not defined PY call :try py -3
if not defined PY call :try python
if not defined PY call :try python3
if not defined PY goto :no_python

echo First start: installing PathwayAgent into .venv\ (a few minutes) ...
%PY% -m venv .venv
if errorlevel 1 goto :install_failed
"%VPY%" -m pip install --quiet --upgrade pip
if errorlevel 1 goto :install_failed
"%VPY%" -m pip install --quiet -e . scikit-learn
if errorlevel 1 goto :install_failed

:have_env
rem First use: build the gene-set library.
"%VPY%" -m pathwayagent db list 2>nul | findstr /c:": built " >nul
if not errorlevel 1 goto :start
echo Building the gene-set library (one time, about 5 minutes, needs internet) ...
"%VPY%" -m pathwayagent db build
if errorlevel 1 goto :build_failed

:start
echo Starting PathwayAgent at %URL%
echo Keep this window open while you work. Close it, or press Ctrl+C, to stop.
echo.
rem If PathwayAgent is already running on this port, this opens it in the browser and returns.
"%VPY%" -m pathwayagent serve --port %PORT%
if errorlevel 1 goto :fail
popd
exit /b 0

:try
rem Keep the first command that is Python 3.11 or newer.
%* -c "import sys; sys.exit(sys.version_info < (3, 11))" >nul 2>nul
if not errorlevel 1 set "PY=%*"
exit /b 0

:no_python
echo Python 3.11 or newer was not found.
echo Install it from https://www.python.org/downloads/ and tick "Add python.exe to PATH" in the
echo installer, or run:  winget install Python.Python.3.12
echo Then start this launcher again.
goto :fail

:install_failed
echo Installation failed. See the messages above.
if exist .venv rmdir /s /q .venv
goto :fail

:build_failed
echo The library build failed. See the messages above.
goto :fail

:fail
echo.
pause
popd
exit /b 1
