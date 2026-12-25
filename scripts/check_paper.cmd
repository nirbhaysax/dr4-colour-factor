@echo off
rem check_paper.cmd: double-click in File Explorer. Checks that every number offered for the paper still equals the results, and recomputes the headline numbers from the small data file. Takes a few seconds.
cd /d "%~dp0.."
set PY="%LOCALAPPDATA%\Python\bin\python.exe"
echo --- numbers.tex against the results files ---
%PY% src\paper_numbers.py --check
echo.
echo --- headline numbers recomputed ---
%PY% verify_paper.py
echo.
echo Both parts must say PASS. If one says FAIL, do not publish; ask first.
pause
