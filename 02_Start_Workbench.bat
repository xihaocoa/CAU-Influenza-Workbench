@echo off
chcp 65001 >nul
setlocal enabledelayedexpansion
cd /d "%~dp0"

echo ========================================================================
echo   CAU Animal Influenza Research Laboratory -- Interactive Workbench v1.0
echo ========================================================================

set "PYEXE="
set "PYDIR="
if not defined PYEXE if exist "%USERPROFILE%\anaconda3\python.exe" (set "PYEXE=%USERPROFILE%\anaconda3\python.exe" & set "PYDIR=%USERPROFILE%\anaconda3")
if not defined PYEXE if exist "%USERPROFILE%\miniconda3\python.exe" (set "PYEXE=%USERPROFILE%\miniconda3\python.exe" & set "PYDIR=%USERPROFILE%\miniconda3")
if not defined PYEXE (
    for /f "delims=" %%i in ('where python 2^>nul') do (
        echo %%i | findstr /i "WindowsApps" >nul
        if errorlevel 1 if not defined PYEXE (
            set "PYEXE=%%i"
            set "PYDIR=%%~dpi"
        )
    )
)

if not defined PYEXE (
    echo [ERROR] Python not found! Run 01_Install_Environment.bat first.
    pause
    exit /b 1
)

if defined PYDIR (
    set "PATH=%PYDIR%;%PYDIR%\Library\mingw-w64\bin;%PYDIR%\Library\usr\bin;%PYDIR%\Library\bin;%PYDIR%\Scripts;%PATH%"
)
set "PYTHONUNBUFFERED=1"
set "OPENBLAS_NUM_THREADS=4"
set "OMP_NUM_THREADS=4"
echo Using Python: %PYEXE%
echo Starting local server... Browser will open automatically in ~2 seconds.
echo Keep this console window open while using the workbench.
set "CAU_OPEN_BROWSER=1"
"%PYEXE%" server.py
if errorlevel 1 (
    echo.
    echo [ERROR] Workbench server exited abnormally. See traceback above.
)
pause
