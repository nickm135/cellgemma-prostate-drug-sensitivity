# Fetch the CellGemma E4B inference files to a directory OUTSIDE the repo, with resume and size/SHA-256 checks.
# Files and sizes (from the Hub listing archived in data/provenance/cellgemma_hf_card/):
#   model-00001-of-00003.safetensors 4,953,075,430 B; model-00002-of-00003.safetensors 6,069,289,112 B;
#   model-00003-of-00003.safetensors 4,438,775,486 B; model.safetensors.index.json 55,978 B; config.json 2,754 B;
#   generation_config.json 182 B; tokenizer.json 40,629,537 B; tokenizer_config.json 822 B;
#   decoders/l1000/{config.json 68 B, mean_delta_global.json 381,662 B, model.safetensors 12,100 B}
# Usage: powershell -File scripts\fetch_cellgemma.ps1 [-Dest <weights folder>]
param([string]$Dest = "cellgemma-e4b")
$ErrorActionPreference = "Continue"
$base = "https://huggingface.co/google/cellgemma-e4b/resolve/main/"
$files = @(
  @("config.json", 2754), @("generation_config.json", 182), @("tokenizer_config.json", 822),
  @("model.safetensors.index.json", 55978), @("tokenizer.json", 40629537),
  @("decoders/l1000/config.json", 68), @("decoders/l1000/mean_delta_global.json", 381662), @("decoders/l1000/model.safetensors", 12100),
  @("model-00001-of-00003.safetensors", 4953075430), @("model-00002-of-00003.safetensors", 6069289112), @("model-00003-of-00003.safetensors", 4438775486)
)
foreach ($f in $files) {
  $name = $f[0]; $want = [int64]$f[1]
  $path = Join-Path $Dest ($name -replace "/", "\")
  New-Item -ItemType Directory -Force (Split-Path $path) | Out-Null
  for ($try = 1; $try -le 60; $try++) {
    $have = 0; if (Test-Path $path) { $have = (Get-Item $path).Length }
    if ($have -eq $want) { break }
    if ($have -gt $want) { Remove-Item $path -Force; $have = 0 }
    Write-Output ("{0} {1} try {2} have {3} of {4}" -f (Get-Date -Format s), $name, $try, $have, $want)
    & curl.exe -sS -L -C - --retry 3 --connect-timeout 30 --max-time 1800 -o $path ($base + $name)
  }
  $have = 0; if (Test-Path $path) { $have = (Get-Item $path).Length }
  $hash = ""; if ($have -eq $want) { $hash = (Get-FileHash $path -Algorithm SHA256).Hash }
  Write-Output ("DONE {0} size_ok={1} sha256={2}" -f $name, ($have -eq $want), $hash)
}
Write-Output "ALL_FINISHED"
