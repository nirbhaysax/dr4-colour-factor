@echo off
rem run_v5_download.cmd: double-click in File Explorer AFTER Version 5 is frozen. Downloads the epoch data of the Version 5 Cepheids
rem (src\fetch_v5_epochs.py; resumes where it stopped if run again). Progress shows below and in the
rem window title; also in logs\v5_download.log and logs\v5_progress.json. Keep the laptop on and online.
cd /d "%~dp0.."
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u src\fetch_v5_epochs.py
echo.
echo Finished with exit code %ERRORLEVEL% (0 = complete; 2 = archive kept failing, double-click again to resume; 3 = HTTP 403, tell Claude; 4 = batch check failed, tell Claude).
pause
