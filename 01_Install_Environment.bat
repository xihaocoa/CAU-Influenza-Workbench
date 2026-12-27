@echo off
chcp 65001 >nul
setlocal enabledelayedexpansion
cd /d "%~dp0"

echo ========================================================================
echo   CAU Animal Influenza Research Laboratory -- First-Time Installer (v1.0)
echo ========================================================================
echo.
echo This script installs all dependencies required by the workbench:
echo   [1/3] Python packages (Flask, Biopython, TreeTime, SciPy, Pandas, OpenPyXL...)
echo   [2/3] R packages (Racmacs, ggtree, ape, ggplot2, svglite)
echo   [3/3] WSL/Ubuntu Bioinfo Suite (HyPhy 2.5, MAFFT, FastTree, IQ-TREE, MrBayes, PyMOL)
echo.

set "PYEXE="
if not defined PYEXE if exist "%USERPROFILE%\anaconda3\python.exe" set "PYEXE=%USERPROFILE%\anaconda3\python.exe"
if not defined PYEXE if exist "%USERPROFILE%\miniconda3\python.exe" set "PYEXE=%USERPROFILE%\miniconda3\python.exe"
if not defined PYEXE if exist "C:\ProgramData\anaconda3\python.exe" set "PYEXE=C:\ProgramData\anaconda3\python.exe"
if not defined PYEXE (
    for /f "delims=" %%i in ('where python 2^>nul') do (
        echo %%i | findstr /i "WindowsApps" >nul
        if errorlevel 1 if not defined PYEXE set "PYEXE=%%i"
    )
)

if not defined PYEXE (
    echo [ERROR] Python not found! Please install Anaconda or Python ^>= 3.10 first:
    echo         https://www.anaconda.com/download  or  https://www.python.org/downloads/
    pause
    exit /b 1
)

echo [1/3] Installing Python dependencies via: %PYEXE%
"%PYEXE%" -m pip install -r requirements.txt
echo.

set "REXE="
if exist "C:\Program Files\R\R-4.4.3\bin\Rscript.exe" set "REXE=C:\Program Files\R\R-4.4.3\bin\Rscript.exe"
if not defined REXE (
    for /d %%d in ("C:\Program Files\R\R-*") do (
        if exist "%%d\bin\Rscript.exe" set "REXE=%%d\bin\Rscript.exe"
    )
)
if not defined REXE (
    for /f "delims=" %%i in ('where Rscript 2^>nul') do if not defined REXE set "REXE=%%i"
)

if defined REXE (
    echo [2/3] Installing R packages ^(Racmacs, ggtree, ape, ggplot2, svglite^) via: %REXE%
    "%REXE%" install_R_packages.R
) else (
    echo [2/3] Rscript not found. Please install R ^>= 4.3 from https://cran.r-project.org/
    echo       Then re-run this script to install Racmacs / ggtree.
)
echo.

echo [3/3] Bioinfo ^& Structure CLI Suite ^(HyPhy 2.5 / MAFFT / IQ-TREE / MrBayes / PyMOL^):
where wsl >nul 2>nul
if errorlevel 1 (
    echo   WSL is not enabled yet on this Windows PC.
    echo   Step A ^(run once in Administrator PowerShell, then reboot^):
    echo     wsl --install -d Ubuntu-22.04
    echo   Step B ^(run once inside Ubuntu WSL terminal^):
    echo     sudo apt-get update ^&^& sudo apt-get install -y mafft fasttree iqtree mrbayes muscle clustalo hyphy-pt pymol python3-pil python3-numpy default-jre
) else (
    echo   WSL detected! Required Ubuntu apt command:
    echo     sudo apt-get update ^&^& sudo apt-get install -y mafft fasttree iqtree mrbayes muscle clustalo hyphy-pt pymol python3-pil python3-numpy default-jre
    echo.
    set /p DO_WSL="  Install / verify these tools in WSL Ubuntu now? [y/N]: "
    if /i "!DO_WSL!"=="y" (
        echo   Running apt-get inside WSL Ubuntu ^(may prompt for your Ubuntu sudo password^)...
        wsl -- sudo apt-get update ^&^& sudo apt-get install -y mafft fasttree iqtree mrbayes muscle clustalo hyphy-pt pymol python3-pil python3-numpy default-jre
    ) else (
        echo   Skipped WSL installation. You can run the command above anytime inside Ubuntu.
    )
)

echo.
echo ========================================================================
echo   All set! Double-click "02_Start_Workbench.bat" to launch the workbench.
echo ========================================================================
pause
