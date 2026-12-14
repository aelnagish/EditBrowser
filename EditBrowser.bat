@echo off
rem Double-click to start EditBrowser on Windows. Needs Python 3.10 or newer
rem (python.org) and, on the first start, Rust (rustup.rs) to build its helpers.
cd /d "%~dp0"
where py >nul 2>nul
if %errorlevel%==0 (
  py -3 EditBrowser.py %*
) else (
  python EditBrowser.py %*
)
if errorlevel 1 pause
