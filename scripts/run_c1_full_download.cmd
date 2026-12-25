@echo off
rem run_c1_full_download.cmd: double-click in File Explorer. Downloads the epoch data of the C1 full sample
rem (src\fetch_c1_rrl_full.py --epoch --batch 10; resumes where it stopped if run again). Progress shows below and in the
rem window title; also in logs\c1_full_download.log and logs\c1_full_progress.json. Keep the laptop on and online.
cd /d "%~dp0.."
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u src\fetch_c1_rrl_full.py --epoch --batch 10
echo.
echo Finished with exit code %ERRORLEVEL% (0 = complete; 2 = archive kept failing, double-click again to resume; 3 = HTTP 403, tell Claude; 4 = batch check failed, tell Claude).
pause
