@echo off
rem Build the OCCT ground-truth probe against the freshly built OCCT 8.0.1
rem (D:\source\occt-8.0.1-build) instead of the installed 8.0.0 distribution.
rem Source list and link set mirror build.bat; only the include/lib roots and the
rem output name differ, so `occt_probe.exe` (the record-parity oracle) is untouched.
call "C:\Program Files\Microsoft Visual Studio\2022\Professional\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 (echo vcvars failed & exit /b 1)
cd /d "%~dp0"
set "SRCS=occt_probe.cpp modes_mesh.cpp modes_pcurve.cpp modes_uv.cpp modes_faceids.cpp modes_edges.cpp modes_fix.cpp modes_report.cpp modes_boolean.cpp modes_classify.cpp modes_default.cpp modes_record.cpp delaun_probe.cpp boundary_probe.cpp structdump_probe.cpp srfparams_probe.cpp meshdbg_probe.cpp wiredbg_probe.cpp iges_probe.cpp extrema_probe.cpp"
cl /nologo /std:c++17 /EHsc /MD /O2 /MP /I "D:\source\occt-8.0.1-build\inc" /I "D:\source\OCCT-src\src\Deprecated\NCollectionAliases" %SRCS% _dbg\ZZ_TorusRangeSplitter.cxx ^
  /link /LIBPATH:"D:\source\occt-8.0.1-build\win64\vc14\lib" ^
  TKernel.lib TKMath.lib TKG2d.lib TKG3d.lib TKGeomBase.lib TKBRep.lib ^
  TKBO.lib TKBool.lib TKPrim.lib TKTopAlgo.lib TKGeomAlgo.lib TKShHealing.lib TKXSBase.lib TKDESTEP.lib TKDEIGES.lib TKMesh.lib TKOffset.lib ^
  /OUT:occt_probe801.exe
if errorlevel 1 (echo link failed & exit /b 1)
echo BUILD OK
