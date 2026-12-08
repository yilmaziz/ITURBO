@echo off
setlocal
call "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul || exit /b 1
set ENV=C:\Users\ASUS\miniconda3\envs\bladegen
set B=C:\Users\ASUS\Documents\BladeGen\build\windows-msvc-release
set R=C:\Users\ASUS\Documents\BladeGen
cd /d "%~dp0"
cl /nologo /TP -DNOMINMAX -DTURBOLENZA_HAVE_OPENMP -DTURBOLENZA_HAVE_PARDISO -DUNICODE -D_UNICODE -DWIN32_LEAN_AND_MEAN -D_USE_MATH_DEFINES -D_CRT_SECURE_NO_WARNINGS -D_ENABLE_EXTENDED_ALIGNED_STORAGE -DHAVE_FREEIMAGE -DHAVE_FREETYPE -DHAVE_OPENGL_EXT -DHAVE_RAPIDJSON -DHAVE_VTK -DVTK_OPENGL2_BACKEND -D_CRT_NONSTDC_NO_DEPRECATE ^
 -I%R%\src\turbolenza\.. -I%R%\src\enigma\.. -I%R%\src -external:I%ENV%\Library\include\eigen3 -external:I%ENV%\Library\include -external:I%ENV%\Library\include\opencascade -external:W0 ^
 /DWIN32 /D_WINDOWS /EHsc /O2 /Ob2 /DNDEBUG -std:c++latest -MD /fp:precise -openmp /W4 /permissive- /Zc:__cplusplus /utf-8 /bigobj /wd4251 /wd4275 ^
 day2.cpp Coefficients_patched.cpp /Fe:day2.exe /link ^
 %B%\lib\turbolenza_bladegen.lib %B%\lib\turbolenza_core.lib %B%\lib\enigma_port.lib %B%\lib\bladegen_core.lib ^
 %ENV%\Library\lib\mkl_intel_lp64_dll.lib %ENV%\Library\lib\mkl_tbb_thread_dll.lib %ENV%\Library\lib\mkl_core_dll.lib %ENV%\Library\lib\tbb12.lib ^
 %ENV%\Library\lib\TKOffset.lib %ENV%\Library\lib\TKFillet.lib %ENV%\Library\lib\TKDESTEP.lib %ENV%\Library\lib\TKDEIGES.lib %ENV%\Library\lib\TKBool.lib %ENV%\Library\lib\TKXSBase.lib %ENV%\Library\lib\TKDESTL.lib %ENV%\Library\lib\TKDE.lib %ENV%\Library\lib\TKXCAF.lib %ENV%\Library\lib\TKVCAF.lib %ENV%\Library\lib\TKCAF.lib %ENV%\Library\lib\TKBO.lib %ENV%\Library\lib\TKPrim.lib %ENV%\Library\lib\TKLCAF.lib %ENV%\Library\lib\TKCDF.lib %ENV%\Library\lib\TKV3d.lib %ENV%\Library\lib\TKMesh.lib %ENV%\Library\lib\TKShHealing.lib %ENV%\Library\lib\TKService.lib %ENV%\Library\lib\TKHLR.lib %ENV%\Library\lib\TKTopAlgo.lib %ENV%\Library\lib\TKGeomAlgo.lib %ENV%\Library\lib\TKBRep.lib %ENV%\Library\lib\TKGeomBase.lib %ENV%\Library\lib\TKG3d.lib %ENV%\Library\lib\TKG2d.lib %ENV%\Library\lib\TKMath.lib %ENV%\Library\lib\TKernel.lib
