# S4.3: time searches through the running API and its worker on the local catalogue (results/S43_WorkerTiming.csv). Windows PowerShell 5.1.
#
# POSTs each query, polls GET until Done, and prints the POST time and POST-to-Done time. Run from the repo root with the API running
# (Release) and a key from the Ingest's add-user in a file:
#   powershell -ExecutionPolicy Bypass -File scripts\platform-checks\worker_smoke.ps1 http://localhost:5080 key.txt data\genomes
# The worker's own time per search is in the API's log ("Search ...: done in N ms"). Delete the smoke user's searches afterwards.
# Ported from worker_smoke.py on 2026-12-03.
param(
    [Parameter(Mandatory = $true, Position = 0)][string]$BaseUrl,
    [Parameter(Mandatory = $true, Position = 1)][string]$KeyFile,
    [Parameter(Mandatory = $true, Position = 2)][string]$Genomes
)

$ErrorActionPreference = "Stop"
$invariant = [Globalization.CultureInfo]::InvariantCulture
[Net.ServicePointManager]::SecurityProtocol = [Net.ServicePointManager]::SecurityProtocol -bor [Net.SecurityProtocolType]::Tls12
Add-Type -AssemblyName System.Net.Http

function F([string]$format) { [string]::Format($invariant, $format, [object[]]$args) }

function Get-Left([string]$text, [int]$length) { if ($text.Length -le $length) { $text } else { $text.Substring(0, $length) } }

$key = [IO.File]::ReadAllText((Resolve-Path $KeyFile).Path).Trim()
$client = New-Object Net.Http.HttpClient

function Send-Request([string]$method, [string]$path, [byte[]]$body, [string]$contentType) {
    $request = New-Object Net.Http.HttpRequestMessage((New-Object Net.Http.HttpMethod($method)), ($BaseUrl + $path))
    $request.Headers.Authorization = New-Object Net.Http.Headers.AuthenticationHeaderValue("Bearer", $key)
    if ($null -ne $body) {
        $request.Content = New-Object Net.Http.ByteArrayContent(, $body)
        if ($contentType) { $request.Content.Headers.ContentType = New-Object Net.Http.Headers.MediaTypeHeaderValue($contentType) }
    }
    $response = $client.SendAsync($request).GetAwaiter().GetResult()
    [void]$response.EnsureSuccessStatusCode()
    $text = $response.Content.ReadAsStringAsync().GetAwaiter().GetResult()
    if ($text) { $text | ConvertFrom-Json }
}

for ($i = 0; $i -lt 60; $i++) {
    try {
        if ($client.GetAsync($BaseUrl + "/openapi/v1.json").GetAwaiter().GetResult().IsSuccessStatusCode) { break }
    }
    catch { }
    Start-Sleep -Seconds 1
}

function Get-Query([string]$path, [int]$start = -1, [int]$length = 0) {
    $file = [IO.File]::OpenRead((Resolve-Path $path).Path)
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
    $text = $sequence.ToString()
    if ($start -ge 0) { $text = $text.Substring($start, $length) }
    , [Text.Encoding]::ASCII.GetBytes(">q`n$text`n")
}

function Measure-Search([string]$label, [string]$route, [byte[]]$body) {
    $watch = [Diagnostics.Stopwatch]::StartNew()
    $accepted = Send-Request "POST" $route $body "text/x-fasta"
    $post = $watch.Elapsed.TotalMilliseconds
    while ($true) {
        $search = Send-Request "GET" ($accepted.href + "?limit=3")
        if ($search.status -eq "Done" -or $search.status -eq "Failed") { break }
        Start-Sleep -Milliseconds 20
    }
    $total = $watch.Elapsed.TotalMilliseconds
    $hits = @()
    if ($search.hits -and $search.hits.items) { $hits = @($search.hits.items) }
    $top = (@($hits | Select-Object -First 2) | ForEach-Object {
            $score = 0
            if ($_.PSObject.Properties["score"]) { $score = $_.score }
            $offset = ""
            if ($_.PSObject.Properties["offsetBp"]) { $offset = ", off " + $_.offsetBp }
            F "{0} ({1:F3}{2})" (Get-Left $_.sequence.name 40) $score $offset
        }) -join ", "
    F "{0,-44} POST {1,6:F0} ms  POST->{2} {3,6:F0} ms  | {4}" $label $post $search.status $total $top
}

$sars = Join-Path $Genomes "viral\sars_cov_2_NC_045512.2.fna.gz"
$k12 = Join-Path $Genomes "ecoli_k12_mg1655_GCF_000005845.2.fna.gz"
Measure-Search "similar SARS-CoV-2 (cold)" "/api/searches/similar?top=10" (Get-Query $sars)
Measure-Search "similar SARS-CoV-2 (warm)" "/api/searches/similar?top=10" (Get-Query $sars)
Measure-Search "similar E. coli K-12 (cold band)" "/api/searches/similar?top=10" (Get-Query $k12)
Measure-Search "similar E. coli K-12 (warm)" "/api/searches/similar?top=10" (Get-Query $k12)
Measure-Search "localize K-12 10 kbp @1,000,000 (streamed)" "/api/searches/localize?kind=bacterium&top=5" (Get-Query $k12 1000000 10000)
Measure-Search "localize K-12 50 kbp @2,500,000 (streamed)" "/api/searches/localize?kind=bacterium&top=5" (Get-Query $k12 2500000 50000)
