@echo off
setlocal
set "TEMP=%CD%"
set "TMP=%CD%"
set VSCMD_SKIP_SENDTELEMETRY=1
if not defined VSCMD_VER call "%ProgramFiles(x86)%\Microsoft Visual Studio\2019\Community\VC\Auxiliary\Build\vcvars64.bat"
if errorlevel 1 exit /b 1
cl /nologo /LD /W4 /EHsc /MT /O2 /std:c++17 bounded_join.cpp /Fe:bounded_join.dll /link /INCREMENTAL:NO
exit /b %errorlevel%
