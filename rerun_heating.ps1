param(
    [ValidateRange(1, 999)][int]$Case,
    [switch]$BuildOnly,
    [ValidateRange(1, 32)][int]$Jobs = 4
)

$ErrorActionPreference = 'Stop'
Push-Location $PSScriptRoot
try {
    $build = Join-Path $PSScriptRoot "build/rerun_heating/$PID-$([guid]::NewGuid().ToString('N'))"
    New-Item -ItemType Directory -Path $build -Force | Out-Null
    $source = Get-Content -LiteralPath 'src/main.cpp' -Raw
    $caseRows = [regex]::Matches($source, '(?m)^\s*\{"([^"]+)",\s*(\d+),\s*h0,\s*([\d.]+),\s*(-?[\d.]+),\s*(-?[\d.]+),')
    if ($caseRows.Count -lt 2 -or $caseRows[1].Groups[1].Value -ne 'BiPara_Base') {
        throw 'Expected BiPara_Base in slot 2 of src/main.cpp.'
    }
    if ($Case -gt $caseRows.Count) { throw "Case $Case is outside the current case list." }

    # Match saved cases by their names and inputs because the previous sweep used different numbering.
    $sweep = 'data/parallel_timeout_sweep/20261208_110505'
    $saved = @{}
    foreach ($catalog in @('results.csv', "$sweep/results.csv")) {
        foreach ($row in (Import-Csv -LiteralPath $catalog)) {
            $saved[$row.name] = @{ Row = $row; Catalog = $catalog }
        }
    }
    $inputs = Join-Path $build 'inputs.txt'
    $lines = for ($id = 1; $id -le $caseRows.Count; $id++) {
        if ($id -eq 2 -or ($Case -and $id -ne $Case)) { continue }
        $g = $caseRows[$id - 1].Groups
        $name = $g[1].Value
        $entry = $saved[$name]
        if (!$entry) { throw "No saved results entry for $name." }
        $row = $entry.Row
        if ([int]$row.type -ne [int]$g[2].Value -or [double]$row.V0_m_s -ne [double]$g[3].Value -or
            [double]$row.gamma0_deg -ne [double]$g[4].Value -or [double]$row.AoA_deg -ne [double]$g[5].Value) {
            throw "Saved settings do not match src/main.cpp for $name."
        }
        $old = [int]$row.case
        $root = 'data'
        if ($entry.Catalog -ne 'results.csv') {
            $root = "$sweep/{0:D2}_$name" -f $old
        }
        $trajectory = "$root/trajectory/trajectory_$old.csv"
        $stag = "$root/heating/heating_stag_$old.txt"
        Get-Item -LiteralPath $trajectory, $stag | Out-Null
        "$id $old `"$trajectory`" `"$stag`" $($row.stag_peak_W_cm2) $($row.stag_peak_s) $($row.stag_load_J_cm2)"
    }
    [IO.File]::WriteAllLines($inputs, [string[]]@($lines | Where-Object { $_ }), [Text.Encoding]::ASCII)

    # Generate a temporary driver from the real case list and output code.
    $loader = @'
struct SavedCase {
    int oldId = 0;
    string trajectory, stag;
    vector<double> totals = {0, 0, 0};
};

static vector<vector<double>> loadHistory(const SavedCase& saved, const Case& c, double d2r)
{
    ifstream trajectory(saved.trajectory), stag(saved.stag);
    string line;
    if (!getline(trajectory, line) || line != "case,time_s,V_m_s,gamma_rad,h_m")
        throw runtime_error("Invalid trajectory header for " + c.name);
    if (!getline(stag, line)) throw runtime_error("Missing stagnation history for " + c.name);
    vector<vector<double>> history;
    while (getline(trajectory, line))
    {
        istringstream row(line);
        char comma;
        int id;
        double t, V, gamma, h, ts, rho, P, Vs, q, load;
        if (!(row >> id >> comma >> t >> comma >> V >> comma >> gamma >> comma >> h) ||
            id != saved.oldId || !isfinite(t) || !isfinite(V) || !isfinite(gamma) || !isfinite(h) ||
            !(stag >> ts >> rho >> P >> Vs >> q >> load) ||
            abs(t - ts) > 1e-6 || abs(V - Vs) > 1e-6 ||
            (!history.empty() && abs(t - history.back()[0] - 0.2) > 1e-6))
            throw runtime_error("Trajectory and stagnation histories do not align for " + c.name);
        history.push_back({t, V, gamma, h});
    }
    if (stag >> line || history.empty() || history.back()[3] > 0.0 ||
        history.front()[0] != 0.0 || history.front()[1] != c.V0 || history.front()[3] != c.h0 ||
        abs(history.front()[2] - c.gamma_deg * d2r) > 1e-10)
        throw runtime_error("Saved history is incomplete or has wrong initial conditions for " + c.name);
    return history;
}
'@
    function Replace-Once([string]$old, [string]$new) {
        if ([regex]::Matches($script:source, [regex]::Escape($old)).Count -ne 1) {
            throw "The helper could not locate this line in src/main.cpp: $old"
        }
        $script:source = $script:source.Replace($old, $new)
    }
    $source = "#include <cmath>`n#include <map>`n#include <sstream>`n#include <stdexcept>`n" + $source
    Replace-Once 'int main()' ($loader + "`nint main(int argc, char* argv[])")
    Replace-Once '    const filesystem::path traj_dir = "data/trajectory", heat_dir = "data/heating";' @'
    if (argc != 5) return 2;
    const int selected = stoi(argv[1]);
    const filesystem::path output = argv[2];
    const bool checkOnly = string(argv[4]) == "check";
    ifstream input(argv[3]);
    if (!input) throw runtime_error("Cannot open the saved case list");
    map<int, SavedCase> saved;
    for (int id; input >> id;)
    {
        auto& s = saved[id];
        if (!(input >> s.oldId >> quoted(s.trajectory) >> quoted(s.stag) >>
              s.totals[0] >> s.totals[1] >> s.totals[2]))
            throw runtime_error("Invalid saved case entry");
        s.totals[0] *= 1e4;
        s.totals[2] *= 1e4;
    }
    for (int id = 1; id <= static_cast<int>(cases.size()); ++id)
    {
        if (id == 2 || (selected && id != selected)) continue;
        loadHistory(saved.at(id), cases[id - 1], d2r);
    }
    if (checkOnly) return 0;
    const filesystem::path traj_dir = output / "trajectory", heat_dir = output / "heating";
'@
    Replace-Once 'ofstream results("results.csv");' 'ofstream results(output / "results.csv");'
    Replace-Once 'const string sid = to_string(++id);' ("const string sid = to_string(++id);`n        if (selected && id != selected) continue;")
    Replace-Once 'const auto history = trajectory(c.type, c.h0, c.V0, c.gamma_deg * d2r, c.AoA_deg * d2r, c.m, c.Sref);' @'
const auto history = id == 2
            ? trajectory(c.type, c.h0, c.V0, c.gamma_deg * d2r, c.AoA_deg * d2r, c.m, c.Sref)
            : loadHistory(saved.at(id), c, d2r);
'@
    Replace-Once 'traj_file << setprecision(12)' 'traj_file << setprecision(17)'
    Replace-Once 'ofstream stag_file(heat_dir / ("heating_stag_" + sid + ".txt"));' @'
traj_file.close();
        const auto stag_path = heat_dir / ("heating_stag_" + sid + ".txt");
        vector<double> stag;
        if (id == 2)
        {
            ofstream stag_file(stag_path);
            stag = heating(history, c.rnose, stag_file);
        }
        else
        {
            filesystem::copy_file(saved.at(id).stag, stag_path);
            stag = saved.at(id).totals;
        }
'@
    Replace-Once 'const auto stag = heating(history, c.rnose, stag_file);' ''
    Replace-Once 'const auto ref = refTempHeating' 'ref_file << unitbuf; const auto ref = refTempHeating'
    Replace-Once '<< ref[2] / 1e4 << ''\n'';' '<< ref[2] / 1e4 << ''\n'' << flush;'
    Set-Content -LiteralPath (Join-Path $build 'rerun_main.cpp') -Value $source -Encoding utf8

    $vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio/Installer/vswhere.exe'
    $vs = & $vswhere -latest -version '[18.0,19.0)' -products '*' -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath
    if (!$vs) { throw 'Visual Studio 2026 x64 C++ build tools are required.' }
    $sources = (Get-ChildItem src -Filter '*.cpp' | Where-Object Name -ne 'main.cpp' |
        ForEach-Object { '"..\..\..\src\' + $_.Name + '"' }) -join ' '
    @"
@echo off
call "$vs\Common7\Tools\VsDevCmd.bat" -no_logo -arch=x64 -host_arch=x64
if errorlevel 1 exit /b %errorlevel%
pushd "%~dp0"
cl /nologo /std:c++20 /EHsc /O2 /MD /utf-8 /I..\..\..\EquilFlow /I..\..\..\src rerun_main.cpp $sources ..\..\..\EquilFlow\Release\EquilFlowLib.lib /Fe:rerun_heating.exe /link /IGNORE:4099
exit /b %errorlevel%
"@ | Set-Content -LiteralPath (Join-Path $build 'compile.cmd') -Encoding ascii
    & (Join-Path $build 'compile.cmd')
    if ($LASTEXITCODE -ne 0) { throw 'Helper build failed.' }
    $output = Join-Path $PSScriptRoot ("data/ref_heating_rerun_{0:yyyyMMdd_HHmmss}" -f (Get-Date))
    $exe = Join-Path $build 'rerun_heating.exe'
    & $exe ([int]$Case) $output $inputs check
    if ($LASTEXITCODE -ne 0) { throw "Helper exited with code $LASTEXITCODE." }
    if ($BuildOnly) {
        Write-Host 'Build and saved-history checks passed.'
        return
    }

    New-Item -ItemType Directory -Path $output | Out-Null
    Write-Host "Saving rerun outputs to $output"
    $pending = [Collections.Generic.Queue[int]]::new()
    if ($Case) { $pending.Enqueue($Case) }
    else { foreach ($id in 1..$caseRows.Count) { $pending.Enqueue($id) } }
    $running = @{}
    $failed = @()
    $completed = @()
    while ($pending.Count -or $running.Count) {
        while ($pending.Count -and $running.Count -lt $Jobs) {
            $id = $pending.Dequeue()
            $folder = Join-Path $output ('{0:D2}_{1}' -f $id, $caseRows[$id - 1].Groups[1].Value)
            New-Item -ItemType Directory -Path $folder | Out-Null
            $process = Start-Process -FilePath $exe -ArgumentList @($id, "`"$folder`"", "`"$inputs`"", 'run') `
                -WorkingDirectory $PSScriptRoot -WindowStyle Hidden -PassThru `
                -RedirectStandardOutput (Join-Path $folder 'run.log') `
                -RedirectStandardError (Join-Path $folder 'shock.log')
            $running[$id] = @{ Process = $process; Folder = $folder }
            Write-Host "Started case $id"
        }
        foreach ($id in @($running.Keys)) {
            $job = $running[$id]
            if (!$job.Process.HasExited) { continue }
            $job.Process.WaitForExit()
            $results = Join-Path $job.Folder 'results.csv'
            $rows = @(if (Test-Path -LiteralPath $results) { Import-Csv -LiteralPath $results })
            if ($job.Process.ExitCode -eq 0 -and $rows.Count -eq 1) {
                $completed += $rows
                Write-Host "Finished case $id"
            }
            else {
                $failed += $id
                Write-Warning "Case $id failed. See $($job.Folder)"
            }
            $job.Process.Dispose()
            $running.Remove($id)
        }
        if ($running.Count) { Start-Sleep -Milliseconds 500 }
    }
    if ($completed.Count) {
        $completed | Sort-Object { [int]$_.case } | Export-Csv -NoTypeInformation (Join-Path $output 'results.csv')
    }
    if ($failed.Count) { throw "Failed cases: $($failed -join ', ')." }
}
finally {
    Pop-Location
}
