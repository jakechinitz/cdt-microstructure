@echo off
cd /d "%~dp0"
type nul > PAUSE
echo Pause requested. The other window closes the runs within a minute or two. 1_START.bat resumes.
pause
