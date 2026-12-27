@echo off
set "GRAL_EXE=%~dp0..\..\..\gral-system-v2411\GRAL V2411\GRAL.exe"
pushd "%~dp0Computation"
if not exist "%GRAL_EXE%" (
    echo GRAL executable not found: "%GRAL_EXE%"
    popd
    exit /b 1
)
"%GRAL_EXE%"
set "STATUS=%ERRORLEVEL%"
popd
exit /b %STATUS%
