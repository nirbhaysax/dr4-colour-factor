@echo off
rem run_c1_followup_step1.cmd: double-click AFTER the main epoch download has finished (one request stream per host).
rem QUESTION.md amendment 2026-12-17d: lists the NSS solution types of the 252 bright NSS candidates and selects the
rem [16,17) top-up stars (archive queries only, a few minutes). Output also goes to logs\c1_followup_step1.log.
cd /d "%~dp0.."
if not exist logs mkdir logs
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u src\fetch_c1_followup.py --nss-detail --topup > logs\c1_followup_step1.log 2>&1
type logs\c1_followup_step1.log
echo.
echo Finished with exit code %ERRORLEVEL%. Tell Claude: it picks the radial-velocity-only types and writes step 2.
pause
