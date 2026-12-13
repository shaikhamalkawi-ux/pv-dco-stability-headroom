@echo off
cd /d "%~dp0"
where py >nul 2>nul
if errorlevel 1 goto fallback
py -3 -B app.py
if errorlevel 1 pause
exit /b
:fallback
where python >nul 2>nul
if errorlevel 1 goto missing
python -B app.py
if errorlevel 1 pause
exit /b
:missing
echo Python 3 is required. Install a supported Python 3 version from python.org.
pause
