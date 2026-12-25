@echo off
rem run_c1_full.cmd: runs the C1 full analysis (src\run_c1_full.py) with this laptop's Windows Python: no internet and
rem no Claude app needed. Uses 14 processes for the injection step (results do not depend on the number; checked
rem against the Linux runs on 2026-12-18, scripts\compare_platforms.cmd). Expected time: roughly 6-8 h.
rem Keep the laptop ON THE CHARGER with sleep off. Finished steps are skipped if this is run again; a step that was
rem cut off starts again from its beginning. Output: logs\c1_full_analysis.log (the window stays quiet while it runs).
cd /d "%~dp0.."
if not exist logs mkdir logs
echo C1 full analysis started %DATE% %TIME%. Progress is written to logs\c1_full_analysis.log; leave this window open.
echo === started %DATE% %TIME% === >> logs\c1_full_analysis.log
"%LOCALAPPDATA%\Python\bin\python.exe" -I -u src\run_c1_full.py --procs 14 >> logs\c1_full_analysis.log 2>&1
echo === finished %DATE% %TIME% exit %ERRORLEVEL% === >> logs\c1_full_analysis.log
echo.
echo Finished with exit code %ERRORLEVEL% (0 = done; the last lines of logs\c1_full_analysis.log should say verify.py: ALL PASS).
pause
