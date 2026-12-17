@echo off
rem Build gpu\mpgemm.dll (needs CUDA toolkit and MSVC). Run from the repo root.
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
nvcc -O3 -arch=sm_120 -Xptxas -v --shared -o gpu\mpgemm.dll gpu\mpgemm.cu 2> gpu\ptxas.log
if errorlevel 1 (type gpu\ptxas.log & exit /b 1)
findstr /c:"registers" gpu\ptxas.log
