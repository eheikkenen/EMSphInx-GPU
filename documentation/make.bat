@echo off
setlocal
pushd "%~dp0" || exit /b 1
if not defined SPHINXBUILD set "SPHINXBUILD=sphinx-build"
if not defined BUILDDIR set "BUILDDIR=_build"
set "builder=%~1"
if not defined builder set "builder=help"

"%SPHINXBUILD%" -M "%builder%" . "%BUILDDIR%" %SPHINXOPTS%
set "result=%ERRORLEVEL%"
popd
exit /b %result%
