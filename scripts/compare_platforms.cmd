@echo off
rem compare_platforms.cmd: double-click once (about 2-5 min). Runs a few stars through the C1 fits and injection with
rem this Windows Python, so Claude can check the numbers match the Linux runs. Writes only scratch\platform_check\windows.
cd /d "%~dp0.."
if not exist logs mkdir logs
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u scripts\_platform_check_helper.py windows > logs\platform_check_windows.txt 2>&1
type logs\platform_check_windows.txt
echo.
echo Done (exit code %ERRORLEVEL%). Tell Claude it has run.
pause
