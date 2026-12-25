@echo off
rem run_synth_fetch.cmd: double-click in File Explorer. Downloads the inputs of the synthetic nu_eff test (Gaia DR4
rem passbands from ESA, CALSPEC Vega and Castelli-Kurucz models from STScI; ~70 small files) with
rem src\fetch_synth_inputs.py. Not the Gaia archive, so it can run alongside the epoch download. Log: logs\synth_fetch.log
cd /d "%~dp0.."
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u src\fetch_synth_inputs.py > logs\synth_fetch.log 2>&1
echo exit code %ERRORLEVEL% >> logs\synth_fetch.log
type logs\synth_fetch.log
echo.
echo Done. You can close this window.
pause
