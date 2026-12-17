@echo off
setlocal EnableExtensions DisableDelayedExpansion
cd /d "%~dp0" || goto fail
set "VENV_PY=.venv\Scripts\python.exe"
if not exist "pyproject.toml" (
  echo Place this launcher and pyproject.toml in the main CRM1-NES-Finder-Scorer folder.
  goto fail
)
if exist "%VENV_PY%" goto check_env
if exist ".venv" (
  echo An incomplete .venv exists. Rename it to .venv_old and run again.
  goto fail
)

echo Looking for a compatible installed Python 3 runtime...
set "FOUND="
call :try_runtime py -3
if not defined FOUND call :try_runtime python
if not defined FOUND call :try_runtime python3
if not defined FOUND (
  for /f "tokens=1" %%V in ('py -0p 2^>nul') do if not defined FOUND call :try_runtime py %%V
)
if defined FOUND goto check_env

echo.
echo No compatible Python runtime found. RC1.4 requires Python 3.11 or newer.
echo Installed Python runtimes:
py -0p 2>nul
echo Install a supported Python 3 runtime from https://www.python.org/downloads/windows/
goto fail

:check_env
"%VENV_PY%" -c "import sys; sys.exit(not (sys.version_info[0] == 3 and sys.version_info[:2] >= (3,11)))" >nul 2>&1
if errorlevel 1 (
  echo Existing .venv is unusable or too old. Rename it to .venv_old and run again.
  goto fail
)
"%VENV_PY%" -c "import sys; print('Using Python',sys.version.split()[0], 'at',sys.executable)"
if not exist ".venv\rc14-installed" (
  echo Installing CRM1-NES Finder and Scorer RC1.4...
  "%VENV_PY%" -m pip install .
  if errorlevel 1 goto fail
  echo installed>".venv\rc14-installed"
)
set "PYTHONPATH=%~dp0src"
"%VENV_PY%" -m crm1_nes.verify --expected-path "%~dp0src\crm1_nes" --spawn
if errorlevel 1 goto fail
if "%~1"=="" (
  "%VENV_PY%" -m crm1_nes.cli desktop
) else (
  "%VENV_PY%" -m crm1_nes.cli %*
)
if errorlevel 1 goto fail
pause
exit /b 0

:try_runtime
if exist ".venv" exit /b 1
%* -c "import sys; sys.exit(not (sys.version_info[0] == 3 and sys.version_info[:2] >= (3,11)))" >nul 2>&1
if errorlevel 1 exit /b 1
echo Creating isolated environment using %* ...
%* -m venv .venv
if errorlevel 1 (
  echo Environment creation failed. If .venv exists, rename it before retrying.
  exit /b 1
)
if not exist "%VENV_PY%" exit /b 1
set "FOUND=1"
exit /b 0

:fail
echo Installation or analysis failed. See the message above.
pause
exit /b 1
