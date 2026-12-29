@echo off
setlocal
rem Runs routine3.py with the Python named in ROUTINE3_PYTHON, or with "python" on the path.
if "%ROUTINE3_PYTHON%"=="" (set "PYTHON=python") else (set "PYTHON=%ROUTINE3_PYTHON%")
"%PYTHON%" -I -B "%~dp0routine3.py" %*
exit /b %ERRORLEVEL%
