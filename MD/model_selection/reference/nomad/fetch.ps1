$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
# Wadowski et al., DOI 10.17172/NOMAD/2025.03.20-2.
# All four parent structures in the second block of AIMD heating, without
# choosing configurations by MLIP accuracy. Only the public OUTCAR is read.
$api = 'https://nomad-lab.eu/prod/v1/api/v1'
$dataset = 'uziqhPzPQUuyvqD5QSHJUQ'
$query = "entries?datasets.dataset_id=$dataset&results.material.chemical_formula_reduced=Al4Cu23Zr23&page_size=5000&include=entry_id&include=upload_id&include=mainfile"
$rows = (Invoke-RestMethod -Uri "$api/$query" -TimeoutSec 45).data
$batch = @($rows | Where-Object { $_.mainfile -match '^aimd_(train|test)_batch_[12]/sac-cool_[49]-run[0-9]+_NSW100_M3_aimd_equi2000-iter2_part2/OUTCAR$' } | Sort-Object mainfile)
if ($batch.Count -ne 4) { throw 'Check the NOMAD dataset version' }
$sha = Join-Path $PSScriptRoot 'sources.json'
foreach ($row in $batch) {
    if (($row.entry_id -notmatch '^[A-Za-z0-9_-]+$') -or ($row.upload_id -notmatch '^[A-Za-z0-9_-]+$')) { throw 'Invalid NOMAD id' }
    $path = Join-Path $PSScriptRoot ($row.entry_id + '.OUTCAR')
    $url = "$api/uploads/$($row.upload_id)/raw/$($row.mainfile)"
    if (-not (Test-Path -LiteralPath $path)) {
        Invoke-WebRequest -Uri $url -OutFile ($path + '.part') -TimeoutSec 120 -MaximumRetryCount 2
        Move-Item -LiteralPath ($path + '.part') -Destination $path
    }
    $row | Add-Member -NotePropertyName url -NotePropertyValue $url
    $row | Add-Member -NotePropertyName sha256 -NotePropertyValue (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
    Write-Output "$($row.entry_id) $($row.sha256)"
}
if (Test-Path -LiteralPath $sha) {
    $published = Get-Content -LiteralPath $sha -Raw -Encoding UTF8 | ConvertFrom-Json
    if (Compare-Object $published $batch -Property entry_id,sha256) { throw 'Source data have changed' }
} else {
    $batch | ConvertTo-Json -Depth 3 | Set-Content -LiteralPath $sha -Encoding utf8
}
