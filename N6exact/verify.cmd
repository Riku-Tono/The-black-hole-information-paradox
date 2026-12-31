@echo off
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat"
cl /nologo /EHsc /O2 /std:c++17 /arch:AVX512 /fp:precise verify.cpp
if errorlevel 1 exit /b 1
verify.exe
