@echo off
REM Windows MSVC CI script for libsecp521r1 (x64 & x86 portable int128_struct / int64)
setlocal enabledelayedexpansion

cd /d "%~dp0\.."
if not exist build mkdir build

set MODS=/DENABLE_MODULE_ECDH /DENABLE_MODULE_RECOVERY /DENABLE_MODULE_EXTRAKEYS /DENABLE_MODULE_HD /DENABLE_MODULE_SCHNORRSIG /DENABLE_MODULE_MUSIG /DENABLE_MODULE_SILENTPAYMENTS /DENABLE_MODULE_ELLSQ
set INC=/Iinclude /Isrc /I..\src /I..\include
set FLAGS=/nologo /O2 /W3 /WX /wd4146 /wd4244 /wd4267 /D_CRT_SECURE_NO_WARNINGS %MODS% %INC%

echo === [1/3] Compiling libsecp521r1 objects (MSVC int128_struct) ===
cl %FLAGS% /c src\secp521r1.c /Fobuild\secp521r1.obj || exit /b 1
cl %FLAGS% /c src\precomputed_ecmult.c /Fobuild\precomputed_ecmult.obj || exit /b 1
cl %FLAGS% /c src\precomputed_ecmult_gen.c /Fobuild\precomputed_ecmult_gen.obj || exit /b 1

echo === [2/3] Building and running test_core + test_verify + test_exhaustive ===
cl %FLAGS% /DVERIFY src\tests.c /Febuild\test_core.exe || exit /b 1
build\test_core.exe 32 || exit /b 1

cl %FLAGS% src\test_verify.c build\secp521r1.obj build\precomputed_ecmult.obj build\precomputed_ecmult_gen.obj /Febuild\test_verify.exe || exit /b 1
build\test_verify.exe || exit /b 1

cl %FLAGS% src\tests_exhaustive.c build\precomputed_ecmult.obj build\precomputed_ecmult_gen.obj /Febuild\test_exhaustive.exe || exit /b 1
build\test_exhaustive.exe || exit /b 1

echo === [3/3] Testing field_21x25 (USE_FORCE_WIDEMUL_INT64) ===
cl %FLAGS% /DUSE_FORCE_WIDEMUL_INT64 /DVERIFY src\tests.c /Febuild\test_core32.exe || exit /b 1
build\test_core32.exe 16 || exit /b 1

echo p521/ci/ci_win.bat: ALL MSVC CHECKS PASSED.
exit /b 0
