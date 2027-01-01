# usage: windows.ps1 PrimerDesign.exe OUT.png
param($App, $Out)
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Windows.Forms, System.Drawing
try { Set-DisplayResolution -Width 1920 -Height 1080 -Force } catch { Write-Host "resolution unchanged: $_" }
$p = Start-Process $App -PassThru
Start-Sleep 15
Set-Clipboard (Get-Content -Raw "$PSScriptRoot/template.fa")
if (-not (New-Object -ComObject WScript.Shell).AppActivate($p.Id)) { Write-Host '::warning::window not focused' }
Start-Sleep 2
foreach ($keys in '{TAB}', '^v', '{TAB}', '{ENTER}') {
  [System.Windows.Forms.SendKeys]::SendWait($keys)
  Start-Sleep 1
}
Start-Sleep 8
$size = [System.Windows.Forms.SystemInformation]::VirtualScreen
$image = New-Object System.Drawing.Bitmap $size.Width, $size.Height
[System.Drawing.Graphics]::FromImage($image).CopyFromScreen(0, 0, 0, 0, $image.Size)
$image.Save($Out)
if ($p.HasExited) { throw "the app closed with code $($p.ExitCode)" }
Stop-Process $p
