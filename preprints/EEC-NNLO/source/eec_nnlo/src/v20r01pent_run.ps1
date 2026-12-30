# One Python process at a time. Every completed colour block has its own
# atomic checkpoint inside the group file.
param([int[]]$Group=@(),[switch]$CheckOnly)
$ErrorActionPreference='Stop'
$root=Split-Path -Parent $PSScriptRoot
Push-Location -LiteralPath $root
try {
    $env:PYTHONPATH="$root\build\lib;$root\src"
    $env:OPENBLAS_NUM_THREADS=1
    $env:OMP_NUM_THREADS=1
    $env:PYTHONIOENCODING='utf-8'
    $rows=Get-Content -LiteralPath 'results\v20rmv_pen.json' -Raw -Encoding UTF8 | ConvertFrom-Json -AsHashtable
    if (-not $Group) {
        $Group=@($rows | Where-Object {-not $_.k} | Sort-Object { $_.neg.Count } | ForEach-Object { $_.id })
    }
    foreach ($id in $Group) {
        if ($rows[$id].k) {throw "row $id is outside the ordinary set"}
        if ($CheckOnly) {continue}
        $file="results\v20r01pent_{0:D2}.json" -f $id
        $legacy="results\v20rmv_pen_int_{0:D2}.json" -f $id
        if ($id -in @(0,3) -and (Test-Path -LiteralPath $legacy)) {continue}
        $done=@{}
        if (Test-Path -LiteralPath $file) {
            $done=(Get-Content -LiteralPath $file -Raw -Encoding UTF8 | ConvertFrom-Json -AsHashtable).b
        }
        $missing=@($rows[$id].counts.Keys | Where-Object {-not $done.Contains($_)})
        if (-not $missing) {continue}
        python src/v20r01pent.py $id
        if ($LASTEXITCODE -eq 78 -and $missing.Count -gt 1) {
            foreach ($color in $missing) {
                python src/v20r01pent.py "$id,$color"
                if ($LASTEXITCODE) { Write-Warning "Unfinished group $id colour $color ($LASTEXITCODE)" }
            }
        } elseif ($LASTEXITCODE) {Write-Warning "Unfinished group $id ($LASTEXITCODE)"}
    }
    python src/v20r01pent_sum.py --status
    if ($LASTEXITCODE) {throw 'Assembly coverage check failed'}
} finally {
    Pop-Location
}
