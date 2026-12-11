<#
.SYNOPSIS
    Run the whole MMIEF pipeline for one parameter file: environment setup,
    simulation, tail and ringdown fits, QNM comparison, and every plot/movie.

.DESCRIPTION
    Steps, in order (each one is a script of scripts/, see README.md):
      0. Setup        instantiate the core environment and the viz/ (GLMakie) one
      1. Simulation   scripts/run.jl                  -> results/<name>/
      2. Tail fit     scripts/fit_tail.jl             -> tail_fit.csv, tail_fit_two.csv (D = 6), tail_fit_<obs>.csv
      3. Ringdown     scripts/fit_ringdown.jl         -> ringdown_fit.csv, ringdown_fit_<obs>.csv
      4. Waveforms    scripts/analyze_waveforms.jl    (printed single-mode fits)
      5. QNM check    scripts/check_qnm_vs_theory.jl  -> qnm_comparison.csv + interpretation
      6. Plots (viz environment):
           render_tail.jl              -> tail_loglog.png
           render_ringdown.jl          -> ringdown_<obs>.png
           render_constrained.jl       -> constrained_history.png, dashboard.png
                                          (+ dashboard.mp4, scalar_pulse_absorption.mp4)
           render_observer_history.jl  -> observer_history_<obs>....png
           render_qnm_visualization.jl -> qnm_overview.png, qnm_fit_J<J>.png
           render_amplitude_scan.jl    -> amplitude_scan/ (only with -ScanRuns): |phi|/eps of every
                                          run, linear/cubic split, local slopes
    (<obs> = J30, r30, ...: observers at fixed areal radius J or grid coordinate r.)

    Steps 3, 5, 6b and 6e compare with the scalar l = 0 QNM of the dimension,
    tabulated for D = 4 (Schwarzschild) and D = 6 (Tangherlini) in
    scripts/reference_values.jl; they are skipped for other dimensions.
    Steps 0-5 stop the pipeline on failure. A failed plot (e.g. no OpenGL) is
    reported and the remaining plots still run, since the data are saved.
    Works in Windows PowerShell 5.1 and PowerShell 7 (pwsh) on any OS.

.PARAMETER ParamFile
    The TOML parameter file of the run (default params/example.toml).
.PARAMETER TailTMin
    Start of the tail fit window (fit_tail.jl --tmin). Default: the script's own.
.PARAMETER RingdownT1
    Start of the ringdown window at J = 30 (fit_ringdown.jl --t1).
.PARAMETER RingdownT2
    End of the ringdown window at J = 30 (fit_ringdown.jl --t2).
.PARAMETER ScanRuns
    Run folders of the same setup with other pulse amplitudes (e.g. the
    params/amplitude_scan/ runs). With them, step 6f draws the amplitude-scan
    figures of this run and those into results/<name>/amplitude_scan/.
.PARAMETER SkipSetup
    Do not instantiate the Julia environments (they are already set up).
.PARAMETER SkipRun
    Do not run the solver; analyse and plot the existing results/<name>/.
.PARAMETER SkipViz
    Stop after the analysis; render no plots (no GLMakie needed).
.PARAMETER NoMovie
    Render the PNG figures only, not the MP4 movies (much faster).
.PARAMETER Julia
    The julia executable (default: julia on the PATH).

.EXAMPLE
    .\scripts\run_all.ps1
.EXAMPLE
    .\scripts\run_all.ps1 -ParamFile params\T1000_r0_10_obs30.toml -TailTMin 250 -NoMovie
.EXAMPLE
    .\scripts\run_all.ps1 -ParamFile params\example.toml -SkipSetup -SkipRun
.EXAMPLE
    .\scripts\run_all.ps1 -ParamFile params\T1000_r0_10_obs30_f128_rmax1060.toml -SkipRun -ScanRuns results\T1000_r0_10_obs30_f128_rmax1060_amp0.5x,results\T1000_r0_10_obs30_f128_rmax1060_amp2x
#>
[CmdletBinding()]
param(
    [string]$ParamFile = "params/example.toml",
    [Nullable[double]]$TailTMin = $null,
    [Nullable[double]]$RingdownT1 = $null,
    [Nullable[double]]$RingdownT2 = $null,
    [string[]]$ScanRuns = @(),
    [switch]$SkipSetup,
    [switch]$SkipRun,
    [switch]$SkipViz,
    [switch]$NoMovie,
    [string]$Julia = "julia"
)

$ErrorActionPreference = "Stop"
$Root = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$Inv = [System.Globalization.CultureInfo]::InvariantCulture

if (-not (Get-Command $Julia -ErrorAction SilentlyContinue)) {
    throw "Julia executable '$Julia' not found. Install Julia or pass -Julia <path>."
}
if (-not (Test-Path $ParamFile)) {
    throw "Parameter file not found: $ParamFile"
}
$ParamPath = (Resolve-Path $ParamFile).Path
# Relative to the current folder, like -ParamFile (the steps run from the repository root).
$ScanDirs = @($ScanRuns | ForEach-Object { (Resolve-Path $_).Path })

$Failed = New-Object System.Collections.Generic.List[string]
$Timer = [System.Diagnostics.Stopwatch]::StartNew()

function Write-Step([string]$Title) {
    Write-Host ""
    Write-Host ("=" * 72) -ForegroundColor Cyan
    Write-Host ("[{0:hh\:mm\:ss}] {1}" -f $Timer.Elapsed, $Title) -ForegroundColor Cyan
    Write-Host ("=" * 72) -ForegroundColor Cyan
}

# Run julia with the given environment (core "." or "viz") and arguments.
# -Optional: report a failure and continue instead of stopping the pipeline.
function Invoke-Julia([string]$Project, [string[]]$Arguments, [switch]$Optional) {
    $all = @("--project=$Project") + $Arguments
    Write-Host ("> $Julia " + ($all -join " ")) -ForegroundColor DarkGray
    & $Julia @all
    if ($LASTEXITCODE -ne 0) {
        $msg = "julia $($Arguments -join ' ') (exit code $LASTEXITCODE)"
        if ($Optional) {
            Write-Warning "Failed: $msg; continuing."
            $script:Failed.Add($msg)
        } else {
            throw "Failed: $msg"
        }
    }
}

function Format-Num([double]$x) { return $x.ToString($Inv) }

Push-Location $Root
try {
    # ---- 0. Environments ---------------------------------------------------
    if (-not $SkipSetup) {
        Write-Step "0. Instantiate the core environment"
        Invoke-Julia "." @("-e", "using Pkg; Pkg.instantiate()")
        if (-not $SkipViz) {
            Write-Step "0. Instantiate the viz (GLMakie) environment"
            # pwd() is the repository root here; avoids nested quotes on the command line.
            Invoke-Julia "viz" @("-e", "using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate()")
        }
    }

    # ---- Output folder results/<name>/ (same rule as scripts/run.jl) -------
    # Prints two lines, the run name ([output] name or the file name) and D.
    # No double quotes in the -e code: Windows PowerShell 5.1 mangles them.
    $info = @(& $Julia --project=. -e 'using MMIEF; p, n, _ = read_parameters(ARGS[1]); println(n); println(p.dimension)' $ParamPath)
    if ($LASTEXITCODE -ne 0 -or $info.Count -lt 2) {
        throw "Could not read the parameters from $ParamFile"
    }
    $name = "$($info[-2])".Trim()
    $Dimension = [int]"$($info[-1])".Trim()
    # The ringdown/QNM steps need a reference mode (scripts/reference_values.jl):
    # fit_ringdown.jl and check_qnm_vs_theory.jl refuse other dimensions.
    $HasQnmReference = ($Dimension -eq 4) -or ($Dimension -eq 6)
    $RunDir = Join-Path (Join-Path $Root "results") $name
    Write-Host "Parameter file: $ParamPath"
    Write-Host "Run directory:  $RunDir"
    Write-Host "Dimension:      D = $Dimension"
    if (-not $HasQnmReference) {
        Write-Host "D = $($Dimension): skipping the ringdown fit, the QNM comparison and their plots (QNM reference tabulated for D = 4 and 6 only)." -ForegroundColor Yellow
    }

    # ---- 1. Simulation -----------------------------------------------------
    if (-not $SkipRun) {
        Write-Step "1. Simulation (scripts/run.jl)"
        Invoke-Julia "." @("scripts/run.jl", $ParamPath)
    }
    if (-not (Test-Path (Join-Path $RunDir "observers.csv"))) {
        throw "No run output in $RunDir; run without -SkipRun first."
    }

    # ---- 2-5. Analysis (core environment) ----------------------------------
    Write-Step "2. Late-time tail fit (scripts/fit_tail.jl)"
    $tailArgs = @("scripts/fit_tail.jl", $RunDir)
    if ($null -ne $TailTMin) { $tailArgs += @("--tmin", (Format-Num $TailTMin)) }
    Invoke-Julia "." $tailArgs

    if ($HasQnmReference) {
        Write-Step "3. Ringdown + tail fit (scripts/fit_ringdown.jl)"
        # Plotted in step 6 instead (--no-plot), so all GLMakie work is in one place.
        $ringArgs = @("scripts/fit_ringdown.jl", $RunDir, "--no-plot")
        if ($null -ne $RingdownT1) { $ringArgs += @("--t1", (Format-Num $RingdownT1)) }
        if ($null -ne $RingdownT2) { $ringArgs += @("--t2", (Format-Num $RingdownT2)) }
        Invoke-Julia "." $ringArgs
    }

    Write-Step "4. Single-mode waveform fits (scripts/analyze_waveforms.jl)"
    Invoke-Julia "." @("scripts/analyze_waveforms.jl", $RunDir)

    if ($HasQnmReference) {
        Write-Step "5. QNM comparison with theory + interpretation (scripts/check_qnm_vs_theory.jl)"
        Invoke-Julia "." @("scripts/check_qnm_vs_theory.jl", $RunDir)
    }

    # ---- 6. Visualization (viz environment) --------------------------------
    if (-not $SkipViz) {
        Write-Step "6a. Tail log-log plot (render_tail.jl)"
        Invoke-Julia "viz" @("scripts/render_tail.jl", $RunDir) -Optional

        if ($HasQnmReference) {
            Write-Step "6b. Ringdown fit plots (render_ringdown.jl)"
            Invoke-Julia "viz" @("scripts/render_ringdown.jl", $RunDir) -Optional
        }

        $label = "6c. Constraint history + dashboard"
        $consArgs = @("scripts/render_constrained.jl", $RunDir)
        if (-not $NoMovie) {
            $consArgs += "--movie"
            $label += " + dashboard and pulse movies"
        }
        Write-Step "$label (render_constrained.jl)"
        Invoke-Julia "viz" $consArgs -Optional

        Write-Step "6d. Observer waveform history (render_observer_history.jl)"
        Invoke-Julia "viz" @("scripts/render_observer_history.jl", $RunDir) -Optional

        if ($HasQnmReference) {
            Write-Step "6e. QNM fit plots (render_qnm_visualization.jl)"
            Invoke-Julia "viz" @("scripts/render_qnm_visualization.jl", $RunDir) -Optional
        }

        if ($ScanRuns.Count -gt 0) {
            Write-Step "6f. Amplitude scan over this run and -ScanRuns (render_amplitude_scan.jl)"
            $scanArgs = @("scripts/render_amplitude_scan.jl", $RunDir) + $ScanDirs +
                        @("--out", (Join-Path $RunDir "amplitude_scan"))
            Invoke-Julia "viz" $scanArgs -Optional
        }
    }
}
finally {
    Pop-Location
}

Write-Step "Done"
Write-Host "Results: $RunDir"
if ($Failed.Count -gt 0) {
    Write-Warning ("{0} plot step(s) failed:" -f $Failed.Count)
    $Failed | ForEach-Object { Write-Warning "  $_" }
    exit 1
}
