# Origin rotation at scale, second key: the skew-minimum origin of every rotated chromosome (origin_dnaa_check.cs's CSV) against
# DoriC 12.0's oriC and, where one exists, an experimentally verified oriC. Windows PowerShell 5.1.
#
# Both keys come from Zenodo record 10888581 (van Meel 2024, CC-BY-4.0; DoriC 12.0 from Dong, Luo and Gao, NAR 2023):
#   DoriC_complete_circular.csv  md5 6fa4e6ec45927a6b613c9e6052bb5e37  (refseq = assembly, nc = chromosome accession; has oriC DNA,
#                                only coordinates are read; delete the file afterwards)
#   experimental_dataset.csv     md5 9692dcff6a0abace9745e65b7422f747
# Records match a DoriC chromosome by accession without NZ_ or version (an NZ_ RefSeq copy has the GenBank coordinates). An oriC whose
# end is below its start runs past position 0. DoriC comes from Ori-Finder, which itself weighs a Z-curve GC skew, DnaA boxes and dnaA,
# so agreement with it is not fully independent; the experimental set is. Distances in windows of 32 kbp, the level rotated chromosomes
# are scored at; the stop line (plan, 2026-11-12) is 80% within +-5.
#
# Usage: powershell -ExecutionPolicy Bypass -File origin_doric_check.ps1 S32_OriginDnaA.csv DoriC_complete_circular.csv experimental_dataset.csv
# Ported from origin_doric_check.py on 2026-12-03.
param(
    [Parameter(Mandatory = $true, Position = 0)][string]$OriginCsv,
    [Parameter(Mandatory = $true, Position = 1)][string]$DoricCsv,
    [Parameter(Mandatory = $true, Position = 2)][string]$ExperimentalCsv
)

$ErrorActionPreference = "Stop"
$invariant = [Globalization.CultureInfo]::InvariantCulture
$window = 32000
Add-Type -AssemblyName Microsoft.VisualBasic

function F([string]$format) { [string]::Format($invariant, $format, [object[]]$args) }

function Get-Left([string]$text, [int]$length) { if ($text.Length -le $length) { $text } else { $text.Substring(0, $length) } }

# Rows as hashtables keyed by the header; quoted fields, and spaces after a comma skipped (origin_dnaa_check.cs writes ", ").
function Read-CsvRows([string]$path) {
    $parser = New-Object Microsoft.VisualBasic.FileIO.TextFieldParser((Resolve-Path $path).Path)
    try {
        $parser.SetDelimiters(",")
        $parser.HasFieldsEnclosedInQuotes = $true
        $parser.TrimWhiteSpace = $true
        $header = $parser.ReadFields()
        $rows = New-Object Collections.Generic.List[object]
        while (-not $parser.EndOfData) {
            $fields = $parser.ReadFields()
            $row = @{}
            for ($i = 0; $i -lt $header.Length; $i++) { if ($i -lt $fields.Length) { $row[$header[$i]] = $fields[$i] } }
            $rows.Add($row)
        }
        , $rows
    }
    finally { $parser.Dispose() }
}

function Get-Key([string]$accession) {
    $key = $accession.Split(".")[0]
    if ($key.StartsWith("NZ_")) { $key = $key.Substring(3) }
    $key
}

function Get-Middle([long]$start, [long]$end, [long]$length) {
    if ($end -ge $start) { return [long][Math]::Floor(($start + $end) / 2) }
    ([long][Math]::Floor(($start + $end + $length) / 2)) % $length
}

function Get-Distance([long]$a, [long]$b, [long]$length) {
    $d = [Math]::Abs($a - $b) % $length
    [Math]::Min($d, $length - $d)
}

function Get-NearestDistance([long]$position, [long[]]$middles, [long]$length) {
    ($middles | ForEach-Object { Get-Distance $position $_ $length } | Measure-Object -Minimum).Minimum
}

function Format-Share([object[]]$values, [int]$windows) {
    if ($values.Count -eq 0) { return "  nan%" }
    $within = @($values | Where-Object { $_ -le $windows * $window }).Count
    F "{0,5:F1}%" (100.0 * $within / $values.Count)
}

function Format-MedianKbp([object[]]$values) {
    if ($values.Count -eq 0) { return "    nan" }
    $sorted = [double[]]$values
    [Array]::Sort($sorted)
    $half = [int][Math]::Floor($sorted.Length / 2)
    $median = $sorted[$half]
    if ($sorted.Length % 2 -eq 0) { $median = ($sorted[$half - 1] + $sorted[$half]) / 2 }
    F "{0,7:F1}" ($median / 1000)
}

function Write-Line([string]$label, [object[]]$rows) {
    $skew = @($rows | ForEach-Object { $_.SkewToDoric })
    $dnaa = @($rows | Where-Object { $null -ne $_.DnaaToDoric } | ForEach-Object { $_.DnaaToDoric })
    F "  {0,-24} n={1,5}  skew-DoriC {2} {3} median {4} kbp | dnaA-DoriC {5} {6} median {7} kbp" $label $rows.Count `
    (Format-Share $skew 1) (Format-Share $skew 5) (Format-MedianKbp $skew) (Format-Share $dnaa 1) (Format-Share $dnaa 5) (Format-MedianKbp $dnaa)
}

$records = Read-CsvRows $OriginCsv
$doric = @{}
foreach ($r in (Read-CsvRows $DoricCsv)) {
    $key = Get-Key $r["nc"]
    if (-not $doric.ContainsKey($key)) { $doric[$key] = New-Object Collections.Generic.List[object] }
    $doric[$key].Add(@([long]$r["oric_start"], [long]$r["oric_end"]))
}
$verified = @{}
foreach ($r in (Read-CsvRows $ExperimentalCsv)) {
    $key = Get-Key $r["accession"]
    if (-not $verified.ContainsKey($key)) { $verified[$key] = New-Object Collections.Generic.List[object] }
    $verified[$key].Add(@([long]$r["begin"], [long]$r["end"], [long]$r["seq_len"], $r["organism"]))
}

$matched = New-Object Collections.Generic.List[object]
foreach ($r in $records) {
    $accession = Get-Key $r["Accession"]
    $length = [long]$r["LengthBp"]
    $origin = [long]$r["OriginBp"]
    $dnaa = $null
    if ($r["DnaAStartBp"]) { $dnaa = [long]$r["DnaAStartBp"] }
    $oris = $doric[$accession]
    if (-not $oris -or @($oris | Where-Object { [Math]::Max($_[0], $_[1]) -gt $length }).Count -gt 0) { continue }
    $middles = [long[]]@($oris | ForEach-Object { Get-Middle $_[0] $_[1] $length })
    $dnaaToDoric = $null
    if ($null -ne $dnaa) { $dnaaToDoric = Get-NearestDistance $dnaa $middles $length }
    $matched.Add([pscustomobject]@{
            Phylum      = $r["Phylum"]
            Genus       = $r["Genus"]
            Skew        = [double]::Parse($r["SkewBpPerKbp"], $invariant)
            SkewToDoric = Get-NearestDistance $origin $middles $length
            DnaaToDoric = $dnaaToDoric
        })
}

F "rotated records {0:N0}; matched to a DoriC chromosome {1:N0}" $records.Count $matched.Count
"within +-1 / +-5 windows of 32 kbp; median distance"
Write-Line "all" $matched
$byPhylum = [ordered]@{}
foreach ($m in $matched) {
    if (-not $byPhylum.Contains($m.Phylum)) { $byPhylum[$m.Phylum] = New-Object Collections.Generic.List[object] }
    $byPhylum[$m.Phylum].Add($m)
}
$index = 0
$phyla = @($byPhylum.GetEnumerator() | ForEach-Object { [pscustomobject]@{ Name = $_.Key; Rows = $_.Value; Index = $index++ } }) |
    Sort-Object @{ Expression = { $_.Rows.Count }; Descending = $true }, Index | Select-Object -First 12
foreach ($phylum in $phyla) { Write-Line $phylum.Name $phylum.Rows }
foreach ($band in @(@(3, 5, "5"), @(5, 10, "10"), @(10, 20, "20"), @(20, [double]::PositiveInfinity, "inf"))) {
    Write-Line "skew [$($band[0]), $($band[2]))" @($matched | Where-Object { $band[0] -le $_.Skew -and $_.Skew -lt $band[1] })
}

"experimentally verified oriCs (same chromosome accession and length):"
foreach ($r in $records) {
    $accession = Get-Key $r["Accession"]
    $length = [long]$r["LengthBp"]
    $oris = $verified[$accession]
    if (-not $oris -or @($oris | Where-Object { $_[2] -ne $length }).Count -gt 0) { continue }
    $middles = [long[]]@($oris | ForEach-Object { Get-Middle $_[0] $_[1] $length })
    $skew = Get-NearestDistance ([long]$r["OriginBp"]) $middles $length
    $dnaa = "-"
    if ($r["DnaAStartBp"]) { $dnaa = F "{0:F1}" ((Get-NearestDistance ([long]$r["DnaAStartBp"]) $middles $length) / 1000) }
    F "  {0,-45} {1,-17} skew {2,8:F1} kbp   dnaA {3} kbp   skew strength {4:F1}" (Get-Left $oris[0][3] 45) $r["Phylum"] ($skew / 1000) `
        $dnaa ([double]::Parse($r["SkewBpPerKbp"], $invariant))
}
