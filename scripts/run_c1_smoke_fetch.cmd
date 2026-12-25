@echo off
rem run_c1_smoke_fetch.cmd: double-click in File Explorer. Selects the C1 full sample and downloads the first 10
rem [12,13) RR Lyrae (src\fetch_c1_rrl_full.py --smoke 10). Output also goes to logs\c1_smoke_fetch.log so Claude can read it.
cd /d "%~dp0.."
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u src\fetch_c1_rrl_full.py --smoke 10 > logs\c1_smoke_fetch.log 2>&1
echo exit code %ERRORLEVEL% >> logs\c1_smoke_fetch.log
type logs\c1_smoke_fetch.log
echo.
echo Done. You can close this window and tell Claude.
pause
