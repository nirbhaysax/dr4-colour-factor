@echo off
rem run_c1_followup_step2.cmd: double-click AFTER step 1 (QUESTION.md amendment 2026-12-17d). Selects the
rem radial-velocity-only NSS stars of G 12-13 by the types logged on 2026-12-18, then downloads the epoch data of those
rem stars and of the [16,17) top-up stars (about 3-4 h; resumes if run again). Log: logs\c1_followup_step2.log.
cd /d "%~dp0.."
if not exist logs mkdir logs
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u src\fetch_c1_followup.py --spectro-types logged --epoch --batch 10
echo.
echo Finished with exit code %ERRORLEVEL% (0 = complete; 2 = archive kept failing, double-click again; 3 = HTTP 403, tell Claude; other = tell Claude).
pause
