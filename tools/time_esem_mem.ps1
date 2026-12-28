# dwlsmv -- D13d: the scale check's memory figure (E-089)
#
# Executed 2026-12-22 (all modes). Run from the root of the repo copy:  powershell -File tools/time_esem_mem.ps1
#
# For P-30 and P-40 at both N: the peak working set of a fresh Stata process that loads the library, reads the data and
# runs the command once (tools/time_esem.do mem ... cmd), minus that of the same process without the command (nocmd).
# Uses the library an earlier mode of time_esem.do built in this copy, so run one first (again after any change to src/).
# One run each. The do-file sleeps 20 s after writing the marker file; the operating system's peak counter is read then.
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

$ErrorActionPreference = 'Stop'
$stata = 'C:\Program Files\Stata18\StataMP-64.exe'
$repo  = (Get-Location).Path
$tdir  = Join-Path $repo 'fixtures\replication\timing'
$flag  = Join-Path $tdir 'esem_mem.flag'
$wrap  = Join-Path $tdir 'mem_wrap'
New-Item -ItemType Directory -Force $wrap | Out-Null

foreach ($label in 'P-30', 'P-40') {
    foreach ($n in 1000, 10000) {
        $peak = @{}
        foreach ($what in 'nocmd', 'cmd') {
            if (Test-Path $flag) { Remove-Item $flag }
            $name = "mem_$($label.Replace('-', ''))_${n}_$what"
            $do = "version 16`r`ncd `"$($repo.Replace('\', '/'))`"`r`nset processors 6`r`ndo tools/time_esem.do mem $label $n $what`r`n"
            [IO.File]::WriteAllText((Join-Path $wrap "$name.do"), $do)
            $p = Start-Process -FilePath $stata -ArgumentList '/e', 'do', "$name.do" -WorkingDirectory $wrap -PassThru
            while (-not (Test-Path $flag) -and -not $p.HasExited) { Start-Sleep -Milliseconds 500 }
            if ($p.HasExited) { throw "$name ended before its marker file; see $wrap\$name.log" }
            Start-Sleep -Seconds 2
            $p.Refresh()
            $peak[$what] = $p.PeakWorkingSet64 / 1MB
            $p.WaitForExit()
        }
        '{0}|{1}|N {2}|peak MB with the command {3:N0}|without {4:N0}|added {5:N0}' -f 'TE|mem', $label, $n, $peak['cmd'], $peak['nocmd'], ($peak['cmd'] - $peak['nocmd'])
    }
}
'TE|done|mem'
