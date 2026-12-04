# Lists migration columns no platform code references. Windows PowerShell 5.1.
#   powershell -ExecutionPolicy Bypass -File scripts\platform-checks\column_audit.ps1 [REPOSITORY_ROOT]   (default: the current folder)
# Ported from column_audit.py on 2026-12-03.
param([Parameter(Position = 0)][string]$Root = (Get-Location).Path)

$ErrorActionPreference = "Stop"
$Root = (Resolve-Path $Root).Path
$ignore = [System.Text.RegularExpressions.RegexOptions]::IgnoreCase
$columnPattern = '^\s*(?:add column\s+)?([a-z_][a-z0-9_]*)\s+(bigint|integer|smallint|text|bytea|real|double|timestamptz|boolean|jsonb|date|numeric|char|varchar|float)'
$notColumns = @("primary", "unique", "check", "constraint", "create", "select", "from", "where")

$columns = New-Object Collections.Generic.List[object]
$migrations = [string[]]@(Get-ChildItem (Join-Path $Root "SequencePlatform.Core\Migrations") -Filter *.sql -File | ForEach-Object { $_.FullName })
[Array]::Sort($migrations, [StringComparer]::Ordinal)
foreach ($file in $migrations) {
    $table = $null
    foreach ($line in [IO.File]::ReadAllLines($file)) {
        $m = [regex]::Match($line, '^\s*create table (\w+)', $ignore)
        if ($m.Success) { $table = $m.Groups[1].Value; continue }
        $m = [regex]::Match($line, '^\s*alter table (\w+)', $ignore)
        if ($m.Success) { $table = $m.Groups[1].Value }
        $m = [regex]::Match($line, $columnPattern, $ignore)
        if ($m.Success -and $table -and $notColumns -notcontains $m.Groups[1].Value.ToLowerInvariant()) {
            $columns.Add([pscustomobject]@{ Migration = [IO.Path]::GetFileName($file); Table = $table; Column = $m.Groups[1].Value })
        }
    }
}

$code = New-Object Text.StringBuilder
foreach ($project in (Get-ChildItem $Root -Directory -Filter "SequencePlatform.*")) {
    foreach ($file in (Get-ChildItem $project.FullName -Recurse -Filter *.cs -File)) {
        $parts = $file.FullName.Substring($Root.Length).Split([char[]]@('\', '/'))
        if ($parts -contains "bin" -or $parts -contains "obj") { continue }
        [void]$code.Append([IO.File]::ReadAllText($file.FullName)).Append("`n")
    }
}
$code = $code.ToString()

foreach ($c in $columns) {
    if (-not [regex]::IsMatch($code, '\b' + $c.Column + '\b')) { "{0,-28} {1,-18} {2,-22} no code reference" -f $c.Migration, $c.Table, $c.Column }
}
"$($columns.Count) columns checked"
