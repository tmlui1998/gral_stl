@echo off
set "GRAL_EXE=%~dp0..\..\..\gral-system-v2411\GRAL V2411\GRAL.exe"
pushd "%~dp0Computation"
"%GRAL_EXE%"
exit /b %STATUS%
