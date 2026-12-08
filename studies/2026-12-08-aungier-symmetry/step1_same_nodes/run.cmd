@echo off
set PATH=C:\Users\ASUS\miniconda3\envs\bladegen\Library\bin;C:\Users\ASUS\miniconda3\envs\bladegen;%PATH%
cd /d "%~dp0"
same_nodes.exe %*
