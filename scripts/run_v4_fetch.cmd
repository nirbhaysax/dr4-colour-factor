@echo off
rem run_v4_fetch.cmd: double-click ONLY after QUESTION.md Version 4 is marked FROZEN. Downloads the V4-1 / V4-3 inputs
rem (model spectra, SFD dust map, RVS epoch parameters; about 10-30 min). Output also in logs\v4_fetch.log.
cd /d "%~dp0.."
if not exist logs mkdir logs
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u src\fetch_v4_inputs.py > logs\v4_fetch.log 2>&1
type logs\v4_fetch.log
echo.
echo Finished with exit code %ERRORLEVEL% (0 = done). Tell Claude.
pause
