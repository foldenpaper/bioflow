@echo off
setlocal
chcp 65001 >nul
cd /d "%~dp0"

set "PY=python"
if exist ".venv\Scripts\python.exe" set "PY=.venv\Scripts\python.exe"

powershell -NoProfile -Command "$conns = Get-NetTCPConnection -LocalPort 8765 -State Listen -ErrorAction SilentlyContinue; foreach ($c in $conns) { $p = Get-CimInstance Win32_Process -Filter ('ProcessId=' + $c.OwningProcess) -ErrorAction SilentlyContinue; if ($p -and $p.CommandLine -like '*bioflow*notebook*') { Write-Host ('Closing old notebook server (PID ' + $p.ProcessId + ')'); Stop-Process -Id $p.ProcessId -Force; Start-Sleep -Seconds 1 } }"

"%PY%" -W ignore -m bioflow notebook --tailscale %*
if errorlevel 1 pause
