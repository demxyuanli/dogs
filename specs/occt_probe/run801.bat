@echo off
rem Run the OCCT 8.0.1 probe (occt_probe801.exe) with the 8.0.1 DLLs first on PATH.
rem Mirrors probe.bat, but points at the local 8.0.1 build instead of the installed
rem 8.0.0 distribution, so a disputed cell can be re-measured on the version the
rem port is actually written against.
setlocal
set "OCCT801=D:\source\occt-8.0.1-build"
set "THIRDPARTY_DIR=D:\source\occt-8.0.0\3rdparty-vc14-64"
set "PATH=%OCCT801%\win64\vc14\bin;%THIRDPARTY_DIR%\tbb-2021.13.0-x64\bin;%PATH%"
set "CSF_OCCTResourcePath=D:\source\OCCT-src\resources"
cd /d "%OCCT801%"
"%~dp0occt_probe801.exe" %*
