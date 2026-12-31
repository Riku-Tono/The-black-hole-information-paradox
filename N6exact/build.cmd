@echo off
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat"
cl /nologo /EHsc /O2 /std:c++17 /LD /arch:AVX512 /fp:precise compact.cpp /link /OUT:compact.dll
