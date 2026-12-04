# The API's end-to-end scenario (P4 S4.5), the one SequencePlatform.Api/Scenario.http walks through by hand. Windows PowerShell 5.1.
#
#   powershell -ExecutionPolicy Bypass -File scripts\platform-checks\e2e_scenario.ps1 prepare                 writes the scenario's FASTA files
#   powershell -ExecutionPolicy Bypass -File scripts\platform-checks\e2e_scenario.ps1 run BASE_URL KEY_FILE   sends its requests and checks the answers
#
# prepare writes plain FASTA from data/genomes/ into SequencePlatform.Api/scenario/ (git-ignored): the 29 bundled viral genomes,
# SARS-CoV-2 alone as a query, its S gene, and E. coli K-12 MG1655 with that S gene planted at 2,000,000. run expects a fresh
# database (migrated, one user), the API on BASE_URL, and the user's key in KEY_FILE; it prints each step and stops at the first
# answer that isn't the expected one. Run from the repository root. Ported from e2e_scenario.py on 2026-12-03 (prepare's files are
# byte for byte the Python version's).
param(
    [Parameter(Position = 0)][string]$Command,
    [Parameter(Position = 1)][string]$BaseUrl,
    [Parameter(Position = 2)][string]$KeyFile
)

$ErrorActionPreference = "Stop"
$invariant = [Globalization.CultureInfo]::InvariantCulture
$root = (Get-Location).Path
$out = Join-Path $root "SequencePlatform.Api\scenario"
$plantAt = 2000000
# NC_045512.2 S gene, 21563..25384 (1-based, inclusive).
$spikeStart = 21562
$spikeEnd = 25384

function F([string]$format) { [string]::Format($invariant, $format, [object[]]$args) }

function Get-Left([string]$text, [int]$length) { if ($text.Length -le $length) { $text } else { $text.Substring(0, $length) } }

function Read-Fasta([string]$path) {
    $file = [IO.File]::OpenRead($path)
    try {
        $gzip = New-Object IO.Compression.GZipStream($file, [IO.Compression.CompressionMode]::Decompress)
        $lines = (New-Object IO.StreamReader($gzip)).ReadToEnd().Replace("`r`n", "`n").Split("`n")
    }
    finally { $file.Dispose() }
    $sequence = New-Object Text.StringBuilder
    for ($i = 1; $i -lt $lines.Length; $i++) {
        $line = $lines[$i]
        if ($line.Length -gt 0 -and -not $line.StartsWith(">")) { [void]$sequence.Append($line.Trim()) }
    }
    [pscustomobject]@{ Header = $lines[0].Substring(1); Sequence = $sequence.ToString() }
}

function Write-Fasta([string]$name, [object[]]$records) {
    $writer = New-Object IO.StreamWriter((Join-Path $out $name), $false, (New-Object Text.UTF8Encoding($false)))
    $writer.NewLine = "`n"
    try {
        foreach ($record in $records) {
            $writer.WriteLine(">" + $record.Header)
            $sequence = $record.Sequence
            for ($i = 0; $i -lt $sequence.Length; $i += 80) {
                $writer.WriteLine($sequence.Substring($i, [Math]::Min(80, $sequence.Length - $i)))
            }
        }
    }
    finally { $writer.Dispose() }
}

function Invoke-Prepare {
    New-Item -ItemType Directory -Force $out | Out-Null
    $paths = [string[]]@(Get-ChildItem (Join-Path $root "data\genomes\viral") -File |
        Where-Object { $_.Name.EndsWith(".fna.gz") } | ForEach-Object { $_.FullName })
    [Array]::Sort($paths, [StringComparer]::Ordinal)
    $viruses = @($paths | ForEach-Object { Read-Fasta $_ })
    Write-Fasta "viruses.fna" $viruses
    $sars = $viruses | Where-Object { $_.Header.StartsWith("NC_045512") } | Select-Object -First 1
    Write-Fasta "sars_cov_2.fna" @($sars)
    $spike = $sars.Sequence.Substring($spikeStart, $spikeEnd - $spikeStart)
    Write-Fasta "spike.fna" @([pscustomobject]@{ Header = "S SARS-CoV-2 surface glycoprotein gene"; Sequence = $spike })
    $k12 = (Read-Fasta (Join-Path $root "data\genomes\ecoli_k12_mg1655_GCF_000005845.2.fna.gz")).Sequence
    $header = F "k12_planted E. coli K-12 MG1655 with the SARS-CoV-2 S gene at {0:N0}" $plantAt
    Write-Fasta "k12_planted.fna" @([pscustomobject]@{ Header = $header; Sequence = $k12.Substring(0, $plantAt) + $spike + $k12.Substring($plantAt) })
    foreach ($file in (Get-ChildItem $out -File | Sort-Object Name)) { F "{0,-20} {1,10:N0} bytes" $file.Name $file.Length }
}

function Send-Request([string]$method, [string]$path, [byte[]]$body, [string]$contentType) {
    $request = New-Object Net.Http.HttpRequestMessage((New-Object Net.Http.HttpMethod($method)), ($BaseUrl + $path))
    $request.Headers.Authorization = New-Object Net.Http.Headers.AuthenticationHeaderValue("Bearer", $script:key)
    if ($null -ne $body) {
        $request.Content = New-Object Net.Http.ByteArrayContent(, $body)
        if ($contentType) { $request.Content.Headers.ContentType = New-Object Net.Http.Headers.MediaTypeHeaderValue($contentType) }
    }
    $response = $script:client.SendAsync($request).GetAwaiter().GetResult()
    $text = $response.Content.ReadAsStringAsync().GetAwaiter().GetResult()
    $location = $null
    if ($response.Headers.Location) { $location = $response.Headers.Location.OriginalString }
    $json = $null
    if ($text) { $json = $text | ConvertFrom-Json }
    [pscustomobject]@{ Status = [int]$response.StatusCode; Location = $location; Body = $json }
}

function Read-Body([string]$name) { , [IO.File]::ReadAllBytes((Join-Path $out $name)) }

function Assert-Step([string]$step, [bool]$condition, [string]$detail) {
    $mark = "FAIL"
    if ($condition) { $mark = "ok  " }
    "$mark ${step}: $detail"
    if (-not $condition) { exit 1 }
}

function Wait-Search([string]$href) {
    $watch = [Diagnostics.Stopwatch]::StartNew()
    while ($true) {
        $search = (Send-Request "GET" $href).Body
        if ($search.status -eq "Done" -or $search.status -eq "Failed") { return [pscustomobject]@{ Search = $search; Seconds = $watch.Elapsed.TotalSeconds } }
        Start-Sleep -Milliseconds 100
    }
}

function Invoke-Run {
    [Net.ServicePointManager]::SecurityProtocol = [Net.ServicePointManager]::SecurityProtocol -bor [Net.SecurityProtocolType]::Tls12
    Add-Type -AssemblyName System.Net.Http
    $script:key = [IO.File]::ReadAllText((Resolve-Path $KeyFile).Path).Trim()
    $script:client = New-Object Net.Http.HttpClient

    $viruses = [IO.File]::ReadAllText((Join-Path $out "viruses.fna")).Split(">").Length - 1
    $r = Send-Request "POST" "/api/sequences?kind=virus" (Read-Body "viruses.fna") "text/x-fasta"
    $records = @($r.Body.records)
    Assert-Step "1 upload viruses" ($r.Status -eq 201 -and $records.Count -eq $viruses) (F "{0}, {1} records, Location {2}" $r.Status $records.Count $r.Location)
    $sarsId = ($records | Where-Object { $_.recordId.StartsWith("NC_045512") } | Select-Object -First 1).id

    $r = Send-Request "POST" "/api/sequences?kind=bacterium&name=E.%20coli%20K-12%20with%20a%20planted%20S%20gene" (Read-Body "k12_planted.fna") "text/x-fasta"
    $planted = @($r.Body.records)[0]
    Assert-Step "2 upload planted K-12" ($r.Status -eq 201) (F "{0}, id {1}, {2:N0} bp, {3:N0} windows" $r.Status $planted.id $planted.lengthBp $planted.windowCount)

    $r = Send-Request "GET" "/api/sequences?provider=user%20upload&limit=100"
    $items = @($r.Body.items)
    Assert-Step "3 list my uploads" ($r.Status -eq 200 -and $items.Count -eq $viruses + 1) (F "{0} records" $items.Count)

    $r = Send-Request "GET" "/api/sequences/$($planted.id)"
    $levels = (@($r.Body.levels) | ForEach-Object { $_.windowSize }) -join ", "
    Assert-Step "4 detail" ($r.Status -eq 200 -and $r.Body.owned -and $r.Body.dataClass -eq "restricted") (F "owned, {0}, levels [{1}]" $r.Body.dataClass $levels)

    $r = Send-Request "POST" "/api/searches/similar?kind=virus&top=10" (Read-Body "sars_cov_2.fna") "text/x-fasta"
    $accepted = $r.Body
    Assert-Step "5 find similar to SARS-CoV-2" ($r.Status -eq 202 -and $r.Location -eq $accepted.href) (F "{0}, {1}" $r.Status $accepted.href)
    $done = Wait-Search $accepted.href
    $search = $done.Search
    $hits = @($search.hits.items)
    Assert-Step "6 poll" ($search.status -eq "Done") (F "Done after {0:F2} s; band {1:N0}-{2:N0} bp, {3} ranked" $done.Seconds $search.summary.bandMinBp $search.summary.bandMaxBp $search.summary.rankedTotal)
    "       " + ((@($hits | Select-Object -First 5) | ForEach-Object { F "{0}. {1} ({2:F3})" $_.position (Get-Left $_.sequence.name 45) $_.score }) -join "; ")
    Assert-Step "7 read the ranked list" ($hits[0].sequenceId -eq $sarsId -and $hits[0].score -gt 0.999) "SARS-CoV-2 itself first"
    $identical = @((Send-Request "GET" ($accepted.href + "?list=Identical")).Body.hits.items | ForEach-Object { $_.sequenceId })
    Assert-Step "8 read the identical list" ($identical.Count -eq 1 -and $identical[0] -eq $sarsId) "SARS-CoV-2, by SHA-256"

    $located = (Send-Request "POST" "/api/searches/localize?record=$($planted.id)" (Read-Body "spike.fna") "text/x-fasta").Body
    $done = Wait-Search $located.href
    $top = @($done.Search.hits.items)[0]
    Assert-Step "9 localize the planted S gene" ($done.Search.status -eq "Done" -and $top.sequenceId -eq $planted.id -and [Math]::Abs($top.offsetBp - $plantAt) -le 500 -and $top.strand -eq "Forward") (F "offset {0:N0} on the {1} strand, score {2:F3}, after {3:F2} s" $top.offsetBp $top.strand $top.score $done.Seconds)

    $status = (Send-Request "DELETE" $accepted.href).Status
    $expired = (Send-Request "GET" $accepted.href).Body
    Assert-Step "10 delete the search" ($status -eq 204 -and $expired.status -eq "Expired" -and $null -eq $expired.PSObject.Properties["hits"]) (F "{0}, now {1}, summary kept" $status $expired.status)
}

if ($Command -eq "prepare") { Invoke-Prepare }
elseif ($Command -eq "run" -and $BaseUrl -and $KeyFile) { Invoke-Run }
else {
    "usage: e2e_scenario.ps1 prepare | e2e_scenario.ps1 run BASE_URL KEY_FILE   (from the repository root)"
    exit 1
}
