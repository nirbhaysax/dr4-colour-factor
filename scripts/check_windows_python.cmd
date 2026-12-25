@echo off
rem check_windows_python.cmd: double-click once. Checks that the Windows Python used by the download scripts can also
rem run the C1 analysis offline (scripts\run_c1_full.cmd). Writes logs\windows_python_check.txt; changes nothing else.
cd /d "%~dp0.."
if not exist logs mkdir logs
"%LOCALAPPDATA%\Python\bin\python.exe" -I scripts\_python_check_helper.py > logs\windows_python_check.txt 2>&1
type logs\windows_python_check.txt
echo.
echo Done. Tell Claude it has run.
pause
