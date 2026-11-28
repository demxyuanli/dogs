@echo off
rem Run zz_prelack.exe with the OCCT 8.0.0 environment (PATH + CSF_* resource vars)
rem while keeping the caller's working directory.
setlocal
set "OCCT=D:\source\occt-8.0.0"
set "THIRDPARTY_DIR=%OCCT%\3rdparty-vc14-64"
pushd "%OCCT%"
call env.bat vc14 64 >nul
popd
"%~dp0zz_prelack.exe" %*
exit /b %ERRORLEVEL%
