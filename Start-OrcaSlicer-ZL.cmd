@echo off
setlocal
set "ZL_DATA=%LOCALAPPDATA%\OrcaSlicer-ZL"
if not exist "%ZL_DATA%" mkdir "%ZL_DATA%"
start "" "%~dp0app\orca-slicer.exe" --datadir "%ZL_DATA%" %*
