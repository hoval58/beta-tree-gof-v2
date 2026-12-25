param(
  [Parameter(Mandatory = $true)]
  [int]$WaitForPid
)

$ErrorActionPreference = 'Stop'
$ProjectRoot = Split-Path -Parent $PSScriptRoot
$QueueDirectory = Join-Path $PSScriptRoot 'queue'
New-Item -ItemType Directory -Force -Path $QueueDirectory | Out-Null
$LogPath = Join-Path $QueueDirectory 'queued_workflow.log'
$StatusPath = Join-Path $QueueDirectory 'queued_workflow_status.txt'

if (Test-Path -LiteralPath $StatusPath) {
  throw "Queue status already exists: $StatusPath"
}

Start-Transcript -Path $LogPath -Force | Out-Null
try {
  Set-Location -LiteralPath $ProjectRoot
  Set-Content -LiteralPath $StatusPath -Value "waiting_for_candidate_range_pid=$WaitForPid"
  $process = Get-Process -Id $WaitForPid -ErrorAction SilentlyContinue
  if ($null -ne $process) {
    Wait-Process -Id $WaitForPid
  }

  function Invoke-RStep {
    param([string]$Label, [string[]]$Arguments)
    Set-Content -LiteralPath $StatusPath -Value "running=$Label"
    Write-Host "[$(Get-Date -Format o)] START $Label"
    & Rscript @Arguments
    if ($LASTEXITCODE -ne 0) {
      throw "$Label failed with exit code $LASTEXITCODE"
    }
    Write-Host "[$(Get-Date -Format o)] DONE $Label"
  }

  Invoke-RStep 'validate_candidate_range_full' @(
    'simulations/mixture_candidate_sensitivity/validate_mixture_candidate_sensitivity.R',
    'final_B1000'
  )
  Invoke-RStep 'run_localized_pilot' @(
    'simulation_localized_comparison/scripts/run_localized_comparison.R',
    '50', 'pilot_B50', '10', '1000', 'true'
  )
  Invoke-RStep 'validate_localized_pilot' @(
    'simulation_localized_comparison/scripts/validate_localized_comparison.R',
    'pilot_B50', '50'
  )
  Invoke-RStep 'summarize_localized_pilot' @(
    'simulation_localized_comparison/scripts/summarize_localized_comparison.R',
    'pilot_B50'
  )
  Invoke-RStep 'run_localized_full' @(
    'simulation_localized_comparison/scripts/run_localized_comparison.R',
    '1000', 'final_B1000', '10', '1000', 'false'
  )
  Invoke-RStep 'validate_localized_full' @(
    'simulation_localized_comparison/scripts/validate_localized_comparison.R',
    'final_B1000', '1000'
  )
  Invoke-RStep 'summarize_localized_full' @(
    'simulation_localized_comparison/scripts/summarize_localized_comparison.R',
    'final_B1000'
  )
  Invoke-RStep 'plot_localized_full' @(
    'simulation_localized_comparison/scripts/plot_localized_comparison.R',
    'final_B1000'
  )
  Set-Content -LiteralPath $StatusPath -Value "complete=$(Get-Date -Format o)"
} catch {
  Set-Content -LiteralPath $StatusPath -Value @(
    "failed=$(Get-Date -Format o)",
    "message=$($_.Exception.Message)"
  )
  throw
} finally {
  Stop-Transcript | Out-Null
}
