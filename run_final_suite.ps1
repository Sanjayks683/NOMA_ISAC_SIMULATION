param(
    [ValidateRange(1,8)][int]$MaxWorkers = 8,
    [switch]$CheckOnly
)
# Fresh full rerun in a source snapshot, with private TEMP and no reused raw
# caches. Results are published only after all jobs and validation succeed.
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$projectRoot = [System.IO.Path]::GetFullPath($PSScriptRoot)
$matlabExe = 'S:\bin\matlab.exe'
$jobs = [System.Collections.Generic.List[object]]::new()
function Add-JobSpec([int]$stage, [string]$name, [string]$expression, [string[]]$outputs = @()) {
    $jobs.Add([pscustomobject]@{ Stage=$stage; Name=$name; Expression=$expression; Outputs=$outputs })
}
Add-JobSpec 0 'regression' 'run_tests' @()
Add-JobSpec 1 'main' 'main_simulation' @('results.mat')
Add-JobSpec 1 'clutter' 'clutter_study' @('clutter_study.mat')
Add-JobSpec 1 'window' 'window_study' @('window_study.mat')
Add-JobSpec 1 'impairments' 'impairment_study' @('impairment_study.mat')
Add-JobSpec 1 'rsma' 'rsma_miso_study(parameters_config())' @('rsma_miso_study.mat')
Add-JobSpec 1 'sar_model_check' 'sar_model_check' @('sar_model_check.mat')
foreach ($part in @('flat','multipath','iterflat','itermultipath','sensing')) {
    Add-JobSpec 1 "link_$part" "link_study('$part')" @("link_study_$part.mat")
}
for ($part=1; $part -le 6; $part++) {
    Add-JobSpec 2 "sar_$part" "sar_study($part)" @("sar_study_$part.mat")
}
for ($part=1; $part -le 6; $part++) {
    Add-JobSpec 3 "mission_$part" "search_mission($part)" @()
}
Add-JobSpec 3 'burial' 'buried_survivor_study(parameters_config())' @('buried_survivor_study.mat')
Add-JobSpec 3 'channel' 'a2g_channel_study(parameters_config())' @('a2g_channel_study.mat')
for ($seed=101; $seed -le 110; $seed++) {
    Add-JobSpec 3 "headline_$seed" "headline_uncertainty('run',$seed)" @("headline_uncertainty_seed$seed.mat")
}
for ($worker=1; $worker -le $MaxWorkers; $worker++) {
    Add-JobSpec 4 "strip_$worker" "strip_mission('run',$worker,$MaxWorkers)" @()
    Add-JobSpec 5 "strip_K_$worker" "strip_mission('run',$worker,$MaxWorkers,'K')" @()
    Add-JobSpec 6 "rubble_$worker" "rubble_study('run',$worker,$MaxWorkers)" @()
}
# The mission analysis runs before the strip analyses (stage 7), which compare
# against results/search_mission.mat.
Add-JobSpec 4 'mission_analysis' "search_mission('analyze')" @('search_mission.mat')
# The strip CFAR guard comes from an independent calibration scene, before the analyses.
Add-JobSpec 4 'strip_guard' "strip_mission('guard')" @('strip_guard_calibration.mat')
Add-JobSpec 7 'strip_analysis' "strip_mission('analyze')" @('strip_mission.mat')
Add-JobSpec 7 'strip_K_analysis' "strip_mission('analyze','K')" @('strip_mission_K.mat')
Add-JobSpec 7 'rubble_analysis' "rubble_study('analyze'); rubble_study('terrain')" @('rubble_study.mat','rubble_terrain.mat')
Add-JobSpec 7 'headline_analysis' "headline_uncertainty('analyze')" @('headline_uncertainty.mat')
Add-JobSpec 8 'final_validation' "run_tests; paper_metrics; plot_studies('all'); d=dir('*.m'); for k=1:numel(d), m=checkcode(d(k).name,'-id'); assert(~any(strcmp({m.id},'SYNER')),'Syntax error in %s',d(k).name); end" @('paper_metrics.mat','paper_claims.json')
if ($CheckOnly) {
    $jobs | Select-Object Stage,Name,Expression
    Write-Output "Plan valid: $($jobs.Count) jobs, up to $MaxWorkers MATLAB processes."
    exit 0
}
if (-not (Test-Path -LiteralPath $matlabExe -PathType Leaf)) { throw "MATLAB not found: $matlabExe" }
$statusFile = Join-Path $projectRoot 'results\final_suite_status.json'
if (Test-Path -LiteralPath $statusFile) {
    $prior = Get-Content -LiteralPath $statusFile -Raw | ConvertFrom-Json
    if ($prior.status -eq 'running' -and (Get-Process -Id $prior.controller_pid -ErrorAction SilentlyContinue)) {
        throw "A final suite is already running (controller $($prior.controller_pid))."
    }
}
$privateParent = [System.IO.Path]::GetFullPath([System.IO.Path]::GetTempPath())
$runDir = Join-Path $privateParent ('noma_isac_final_' + (Get-Date -Format 'yyyyMMdd_HHmmss') + '_' + $PID)
if (-not ([System.IO.Path]::GetFullPath($runDir).StartsWith($privateParent,[StringComparison]::OrdinalIgnoreCase))) {
    throw 'Private computation directory is outside TEMP.'
}
$sourceDir = Join-Path $runDir 'source'
$rawDir = Join-Path $runDir 'raw'
$resultDir = Join-Path $sourceDir 'results'
$logDir = Join-Path $resultDir 'final_suite_logs'
New-Item -ItemType Directory -Path $sourceDir,$rawDir,$resultDir,$logDir -Force | Out-Null
Get-ChildItem -LiteralPath $projectRoot -Filter '*.m' -File | Copy-Item -Destination $sourceDir
Copy-Item -LiteralPath (Join-Path $projectRoot 'tests') -Destination $sourceDir -Recurse
function Source-Hashes([string]$root) {
    @(Get-ChildItem -LiteralPath $root -Filter '*.m' -File -Recurse | Sort-Object FullName | ForEach-Object {
        [pscustomobject]@{ file=$_.FullName.Substring($root.Length+1); sha256=(Get-FileHash -LiteralPath $_.FullName -Algorithm SHA256).Hash }
    })
}
$sourceHashes = Source-Hashes $sourceDir
$records = [System.Collections.Generic.List[object]]::new()
$startUtc = [DateTime]::UtcNow.ToString('o')
$env:TEMP = $rawDir
$env:TMP = $rawDir
function Write-Status([string]$state, [int]$stage, [string]$message) {
    $s = [ordered]@{ status=$state; started_utc=$startUtc; updated_utc=[DateTime]::UtcNow.ToString('o'); controller_pid=$PID;
        stage=$stage; message=$message; job_count=$jobs.Count; completed_jobs=@($records | Where-Object status -eq 'complete').Count;
        max_workers=$MaxWorkers; run_dir=$runDir; jobs=@($records.ToArray()); source_hashes=$sourceHashes }
    $json = $s | ConvertTo-Json -Depth 8
    $encoding = [System.Text.UTF8Encoding]::new($false)
    [System.IO.File]::WriteAllText($statusFile+'.tmp',$json,$encoding)
    Move-Item -LiteralPath ($statusFile+'.tmp') -Destination $statusFile -Force
    [System.IO.File]::WriteAllText((Join-Path $resultDir 'final_suite_manifest.json'),$json,$encoding)
}
try {
    Write-Status 'running' 0 'Regression validation before the full rerun.'
    foreach ($stage in 0..8) {
        $pending = [System.Collections.Generic.Queue[object]]::new()
        foreach ($spec in @($jobs | Where-Object Stage -eq $stage)) { $pending.Enqueue($spec) }
        $active = [System.Collections.Generic.List[object]]::new()
        $stageFailed = $false
        while ($pending.Count -gt 0 -or $active.Count -gt 0) {
            while (-not $stageFailed -and $pending.Count -gt 0 -and $active.Count -lt $MaxWorkers) {
                $spec = $pending.Dequeue()
                $log = Join-Path $logDir ($spec.Name + '.txt')
                $stdout = Join-Path $logDir ($spec.Name + '.stdout.txt')
                $stderr = Join-Path $logDir ($spec.Name + '.stderr.txt')
                $escapedSource = $sourceDir.Replace('\','/').Replace("'","''")
                $expr = "cd('$escapedSource'); rehash toolboxreset; maxNumCompThreads(2); rng(0,'twister'); $($spec.Expression);"
                $args = @('-wait','-batch',('"'+$expr+'"'),'-logfile',('"'+$log+'"'))
                $proc = Start-Process -FilePath $matlabExe -ArgumentList $args -WorkingDirectory $sourceDir -WindowStyle Hidden -PassThru -RedirectStandardOutput $stdout -RedirectStandardError $stderr
                $null = $proc.Handle # retain the handle so Windows reports ExitCode after completion
                $record = [pscustomobject]@{ name=$spec.Name; stage=$stage; status='running'; pid=$proc.Id; started_utc=[DateTime]::UtcNow.ToString('o'); finished_utc=$null; exit_code=$null; log=$log; expression=$spec.Expression }
                $records.Add($record)
                $active.Add([pscustomobject]@{ Process=$proc; Spec=$spec; Record=$record })
                Write-Status 'running' $stage "Running $($spec.Name)."
            }
            foreach ($job in @($active.ToArray())) {
                $job.Process.Refresh()
                if (-not $job.Process.HasExited) { continue }
                $job.Process.WaitForExit()
                $exitCode = $job.Process.ExitCode
                $job.Record.exit_code = $exitCode
                $job.Record.finished_utc = [DateTime]::UtcNow.ToString('o')
                $valid = ($null -ne $exitCode -and $exitCode -eq 0)
                foreach ($output in $job.Spec.Outputs) {
                    if (-not (Test-Path -LiteralPath (Join-Path $resultDir $output) -PathType Leaf)) { $valid=$false }
                }
                if ($valid) { $job.Record.status='complete' } else { $job.Record.status='failed'; $stageFailed=$true }
                $active.Remove($job) | Out-Null
                Write-Status 'running' $stage "Finished $($job.Spec.Name): $($job.Record.status)."
                $job.Process.Dispose()
            }
            if ($stageFailed -and $active.Count -eq 0) { throw "Stage $stage failed. See final_suite_status.json and the recorded logs." }
            if ($pending.Count -gt 0 -or $active.Count -gt 0) { Start-Sleep -Seconds 5 }
        }
    }
    # Refuse to publish results if source files changed while the snapshot ran.
    $currentHashes = Source-Hashes $projectRoot
    if (($sourceHashes | ConvertTo-Json -Compress) -ne ($currentHashes | ConvertTo-Json -Compress)) {
        throw 'Project MATLAB source changed during the rerun. Snapshot results were retained and not published.'
    }
    $targetResults = Join-Path $projectRoot 'results'
    $aliases = @{ main='run_log.txt'; clutter='clutter_study_log.txt'; window='window_study_log.txt';
        impairments='impairment_study_log.txt'; rsma='rsma_miso_study_log.txt'; burial='buried_survivor_study_log.txt';
        channel='a2g_channel_study_log.txt'; mission_analysis='search_mission_analysis_log.txt';
        strip_analysis='strip_mission_analysis_log.txt'; strip_K_analysis='strip_mission_K_analysis_log.txt';
        rubble_analysis='rubble_study_analysis_log.txt'; headline_analysis='headline_uncertainty_log.txt';
        final_validation='tests_log.txt'; sar_model_check='sar_model_check_log.txt'; strip_guard='strip_guard_calibration_log.txt' }
    foreach ($record in $records) {
        $name = $record.name
        $alias = $null
        if ($aliases.ContainsKey($name)) { $alias=$aliases[$name] }
        elseif ($name -like 'link_*') { $alias='link_study_'+$name.Substring(5)+'_log.txt' }
        elseif ($name -match '^sar_(\d+)$') { $alias='sar_study_'+$Matches[1]+'_log.txt' }
        elseif ($name -match '^mission_(\d+)$') { $alias='search_mission_'+$Matches[1]+'_log.txt' }
        elseif ($name -match '^strip_K_(\d+)$') { $alias='strip_K_worker_'+$Matches[1]+'_log.txt' }
        elseif ($name -match '^strip_(\d+)$') { $alias='strip_worker_'+$Matches[1]+'_log.txt' }
        elseif ($name -match '^rubble_(\d+)$') { $alias='rubble_worker_'+$Matches[1]+'_log.txt' }
        if ($alias) { Copy-Item -LiteralPath $record.log -Destination (Join-Path $resultDir $alias) -Force }
        $duplicate = Join-Path $logDir ($name+'.stdout.txt')
        if (Test-Path -LiteralPath $duplicate) { Remove-Item -LiteralPath $duplicate -Force }
        $empty = Join-Path $logDir ($name+'.stderr.txt')
        if ((Test-Path -LiteralPath $empty) -and (Get-Item -LiteralPath $empty).Length -eq 0) { Remove-Item -LiteralPath $empty -Force }
    }
    Copy-Item -LiteralPath (Join-Path $logDir 'rubble_analysis.txt') -Destination (Join-Path $resultDir 'rubble_terrain_log.txt') -Force
    Get-ChildItem -LiteralPath $logDir -Filter 'headline_1*.txt' -File | Sort-Object Name | Get-Content |
        Set-Content -LiteralPath (Join-Path $resultDir 'headline_uncertainty_runs_log.txt') -Encoding utf8
    # Existing final datasets remain available until the complete suite passes.
    Get-ChildItem -LiteralPath $resultDir -File | Copy-Item -Destination $targetResults -Force
    Copy-Item -LiteralPath $logDir -Destination $targetResults -Recurse -Force
    foreach ($record in $records) { $record.log=Join-Path $targetResults ('final_suite_logs\'+$record.name+'.txt') }
    Write-Status 'complete' 9 'All studies regenerated and validated; final datasets published.'
    Copy-Item -LiteralPath (Join-Path $resultDir 'final_suite_manifest.json') -Destination $targetResults -Force
    # Remove only this validated, private computation tree after publication.
    $checkedRun = [System.IO.Path]::GetFullPath($runDir)
    if ($checkedRun.StartsWith($privateParent,[StringComparison]::OrdinalIgnoreCase) -and
        [System.IO.Path]::GetFileName($checkedRun).StartsWith('noma_isac_final_')) {
        try { Remove-Item -LiteralPath $checkedRun -Recurse -Force }
        catch { Write-Warning "Final results are complete; private cleanup could not finish: $checkedRun" }
    } else { throw 'Private-tree cleanup path validation failed.' }
} catch {
    Write-Status 'failed' -1 $_.Exception.Message
    throw
}
