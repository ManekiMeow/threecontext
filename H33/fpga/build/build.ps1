# Build the H33 FPGA image on Windows: Vivado (bitstream), then bootgen (.bit.bin for fpgautil). Same as build.sh.
#   powershell -ExecutionPolicy Bypass -File H33\fpga\build\build.ps1 [-Vivado C:\Xilinx\Vivado\2024.2]
# Result: H33\fpga\out\h33.bit.bin (+ timing.rpt, utilization.rpt, vivado.log)
param([string]$Vivado = $(if ($env:XILINX_VIVADO) { $env:XILINX_VIVADO } else { 'C:\Xilinx\Vivado\2024.2' }))
$ErrorActionPreference = 'Stop'
$fpga = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
$vivadoBat = Join-Path $Vivado 'bin\vivado.bat'
$bootgenBat = Join-Path $Vivado 'bin\bootgen.bat'
if (-not (Test-Path $vivadoBat)) { throw "vivado.bat not found under $Vivado (pass -Vivado <install dir>)" }
New-Item -ItemType Directory -Force (Join-Path $fpga 'out') | Out-Null
Push-Location $fpga
try {
  & $vivadoBat -mode batch -nojournal -log out\vivado.log -source build\build.tcl
  if ($LASTEXITCODE -ne 0) { throw "Vivado failed (exit $LASTEXITCODE), see out\vivado.log" }
  Set-Location out
  Set-Content -Encoding ascii h33.bif 'all:{ h33.bit }'
  & $bootgenBat -image h33.bif -arch zynq -process_bitstream bin -o h33.bit.bin -w
  if ($LASTEXITCODE -ne 0) { throw "bootgen failed (exit $LASTEXITCODE)" }
  Get-Item h33.bit, h33.bit.bin | Format-Table Name, Length, LastWriteTime -AutoSize
  Select-String -Path vivado.log -Pattern 'H33 build'
} finally { Pop-Location }
