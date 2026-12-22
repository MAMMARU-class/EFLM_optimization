param(
    [string]$Category = '',
    [ValidateRange(0,2147483647)][int]$KeepRecent = 4,
    [switch]$Apply
)
$ErrorActionPreference = 'Stop'
$logRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '_logs')).Path
$categories = @(Get-ChildItem -LiteralPath $logRoot -Directory)
if ($Category) {
    $categories = @($categories | Where-Object Name -eq $Category)
    if ($categories.Count -ne 1) { throw 'Unknown log category.' }
}
$plan = @(
    foreach ($cat in $categories) {
        if ($cat.Attributes -band [IO.FileAttributes]::ReparsePoint) { continue }
        $runs = @(Get-ChildItem -LiteralPath $cat.FullName -Directory | Where-Object { $_.Name -match '^\d{8}_\d{6}_\d{3}(_\d+_\d+)?$' -and -not ($_.Attributes -band [IO.FileAttributes]::ReparsePoint) })
        $groups = @($runs | Group-Object { $_.Name.Substring(0,19) } | Sort-Object Name -Descending)
        foreach ($group in ($groups | Select-Object -Skip $KeepRecent)) {
            foreach ($run in $group.Group) {
                # Chunk records are independent, so incomplete runs need all records.
                $result = Join-Path $run.FullName 'result.mat'
                if (-not (Test-Path -LiteralPath $result -PathType Leaf)) { continue }
                $checkpoints = Join-Path $run.FullName 'checkpoints'
                if (-not (Test-Path -LiteralPath $checkpoints -PathType Container)) { continue }
                if ((Get-Item -LiteralPath $checkpoints).Attributes -band [IO.FileAttributes]::ReparsePoint) { continue }
                # Preserve the newest numbered record per series and all metadata,
                # final/latest files, start streams and unrecognized names.
                $files = @(Get-ChildItem -LiteralPath $checkpoints -File | Where-Object { $_.Name -match '^(broad|narrow)(?:_k\d+|_(?:near_)?box_\d+)?(?:_(?:points|swing|recovery))?_(\d+)\.mat$' -and -not ($_.Attributes -band [IO.FileAttributes]::ReparsePoint) })
                foreach ($series in ($files | Group-Object { $_.BaseName -replace '_\d+$','' })) {
                    $ordered = @($series.Group | Sort-Object { [long]($_.BaseName -replace '^.*_','') } -Descending)
                    foreach ($file in ($ordered | Select-Object -Skip 1)) {
                        $file
                    }
                }
            }
        }
    }
)
$bytes = ($plan | Measure-Object Length -Sum).Sum
$plan | Group-Object { $_.Directory.Parent.Parent.Name } | ForEach-Object {
    [pscustomobject]@{ Category=$_.Name; Files=$_.Count; MiB=[math]::Round(($_.Group | Measure-Object Length -Sum).Sum/1MB,2) }
} | Format-Table -AutoSize
if ($Apply) {
    foreach ($file in $plan) {
        $resolved = (Resolve-Path -LiteralPath $file.FullName).Path
        if (-not $resolved.StartsWith($logRoot+'\',[StringComparison]::OrdinalIgnoreCase) -or (Split-Path -Leaf (Split-Path -Parent $resolved)) -ne 'checkpoints') { throw "Unsafe target: $resolved" }
        if ((Get-Item -LiteralPath $resolved).Length -ne $file.Length -or (Get-Item -LiteralPath $resolved).LastWriteTimeUtc -ne $file.LastWriteTimeUtc) { throw "Checkpoint changed: $resolved" }
    }
    foreach ($file in $plan) { Remove-Item -LiteralPath $file.FullName }
    if (@($plan | Where-Object { Test-Path -LiteralPath $_.FullName }).Count) { throw 'Cleanup verification failed.' }
}
[pscustomobject]@{ Applied=[bool]$Apply; Files=$plan.Count; Bytes=[long]$bytes; GiB=[math]::Round($bytes/1GB,3) } | Format-List
