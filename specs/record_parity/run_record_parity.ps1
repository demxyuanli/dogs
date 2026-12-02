# Source-level RECORD parity: same pipeline on both sides, no external model.
#
#   occt_probe   (specs/occt_probe, compiled from the OCCT sources/libraries)
#   record_dump  (crates/occt-topo/examples/record_dump.rs, the port)
#
# Both sides run the same pipeline from the same source file. `read` compares
# the two readers. `rt-iges`, `rt-iges1`, `rt-step` and `rt-brep` each write
# with that side's own writer and read the result back. `x-iges`, `x-iges1`,
# `x-step` and `x-brep` have both readers open the file the port just wrote.
# `-Set` picks the seed ladder (default `data` is `data\*.step`).
#
#   powershell -File specs\record_parity\run_record_parity.ps1 [-Only Cube,rev]
#       [-Set l0|l1|l2|occ|iges|brep|flex|all] [-Modes read,rt-brep,rt-step,rt-iges,x-brep]
#       [-Deflection 0.1] [-Angle 0.5] [-Profile debug|release]
#
# Records land in .target-gate/record/ as <stem>.<side>.<mode>.txt so a failure
# can be inspected by hand. Fields are graded in four bands (see `Classify`):
#   STRUCT  a decision differs (counts, validity, types, orientation sign)
#   REAL    geometry differs above the noise floor
#   THRESH  mesh node/triangle totals differ (deflection tie-break, not a defect)
#   TINY    floating fields below 1e-6 relative (last-digit noise)
#   KNIFE   a REAL cell whose exact pair is listed in specs\record_parity\
#           knife_edge.txt with its evidence: a discontinuity on both sides of
#           which the same input lands on different samples. Reported, not a
#           failure; the entry stops matching as soon as either value moves.
# A record the run never produced is not a verdict: a non-zero side exit code,
# a missing record or a record older than its own input is reported as FAIL and
# fails the gate instead of being diffed. Each printed row labels its bands
# (`REAL:a,b  THRESH:c  TINY:d`) so a real cell cannot be mistaken for a tie-break.
# Exit code is the number of STRUCT + REAL + FAIL records; THRESH and TINY are
# printed for the record only.

param(
    [string[]] $Only = @(),
    [double] $Deflection = 0.1,
    [double] $Angle = 0.5,
    [string[]] $Modes = @('read', 'rt-iges'),
    # data: data\*.step (historical default). Ladder sets are ordered simple to complex.
    [string] $Set = 'data',
    # Cargo profile of the port binary. The pipeline and the record format are
    # the same in either profile; only the wall clock differs, which matters for
    # the flex set (30 MB and 86 MB solids: minutes per mode under `debug`).
    [string] $Profile = 'debug',
    # OCCT ground-truth launcher. The default is the installed 8.0.0 oracle. Pass
    # `specs\occt_probe\run801.bat` (or similar) to grade the same inputs against
    # a different OCCT build, which answers "is this cell a port gap or an oracle
    # version difference?" without touching the port. Grading is unchanged.
    [string] $ProbeLauncher = ''
)

$ErrorActionPreference = 'Stop'
$Repo = Split-Path -Parent (Split-Path -Parent (Split-Path -Parent $PSCommandPath))
$Work = Join-Path $Repo '.target-gate\record'
$Probe =
    if ($ProbeLauncher) { (Resolve-Path $ProbeLauncher).Path }
    else { Join-Path $Repo 'specs\occt_probe\probe.bat' }
$Port = Join-Path $Repo "target\$Profile\examples\record_dump.exe"
New-Item -ItemType Directory -Force -Path $Work | Out-Null

$inv = [System.Globalization.CultureInfo]::InvariantCulture

# Reproducibility: the port and the probe both read diagnostic switches from the
# environment (`debug_flags::value`, `std::env::var` in `crates/*/src`). A shell
# that still carries one of them from an investigation makes every child print
# megabytes of trace to stderr and turns a three-minute flex model into a
# ten-minute one; it also changes what the record contains when the switch is
# one of the dump modes. Clear them here so a run is graded on the default
# pipeline, and print what was cleared instead of silently dropping it.
$script:DiagEnvPattern = '^(ZZ|DOGS_|OCC_|PROBE_|CLS_|IGES_|PORT_|RECORD_|FSTAT_|PCDUMP|MAT2D_|FSRDBG|DBG|SPLIT_DBG|PLNDBG|SFS_PROBE|SHARING_CENSUS|UVISO|UVEDGE|PCRAW|PCREV|PCINIT|PCSET|PCPROJ|EDGEBOX|FACEBOX|FG$|DOVR|DUMP_OBJ|CHKDBG|EDEFPROBE|EINFO|EPROBE|POSTFACE|PREDC|ICF_TRACE|INF3D_TRACE|GCFTRACE|GEXT_DBG|MSHFACEDBG)'
$script:ClearedEnv = @(Get-ChildItem Env: | Where-Object { $_.Name -match $script:DiagEnvPattern } | ForEach-Object { $_.Name })
foreach ($n in $script:ClearedEnv) { Remove-Item ("Env:" + $n) -ErrorAction SilentlyContinue }
if ($script:ClearedEnv.Count -gt 0) {
    Write-Host ("env      cleared diagnostic switches: {0}" -f ($script:ClearedEnv -join ',')) -ForegroundColor DarkGray
}

# KNIFE band: a REAL cell whose two values are reproduced *exactly* by an entry
# in specs\record_parity\knife_edge.txt. The entry names the model, the mode,
# the cell label and both values, so it stops matching the moment any of the
# three moves: a knife-edge record cannot hide a later regression, it only says
# "this exact pair of numbers is a documented discontinuity, not a defect".
# The cells are printed as KNIFE and do not fail the gate, but they are not
# silently dropped either (a new pair needs a new line with its evidence).
$script:KnifePath = Join-Path $PSScriptRoot 'knife_edge.txt'
$script:Knife = @{}
$script:CurModel = ''
$script:CurMode = ''
if (Test-Path -LiteralPath $script:KnifePath) {
    foreach ($raw in Get-Content -LiteralPath $script:KnifePath) {
        $line = $raw.Trim()
        if ($line -eq '' -or $line.StartsWith('#')) { continue }
        $f = $line -split '\|', 6
        if ($f.Count -lt 5) { throw "knife_edge.txt: bad line: $line" }
        $note = if ($f.Count -ge 6) { $f[5].Trim() } else { '' }
        $script:Knife["$($f[0].Trim())|$($f[1].Trim())|$($f[2].Trim())|$($f[3].Trim())|$($f[4].Trim())"] = $note
    }
}

function Knife-Note([string] $label, [string] $aText, [string] $bText) {
    $key = "$script:CurModel|$script:CurMode|$label|$aText|$bText"
    if ($script:Knife.ContainsKey($key)) { return $script:Knife[$key] }
    return $null
}

function Num([string] $s) {
    $v = 0.0
    if ([double]::TryParse($s, [System.Globalization.NumberStyles]::Float, $inv, [ref] $v)) { return $v }
    return [double]::NaN
}

function Near([double] $a, [double] $b) {
    if ([double]::IsNaN($a) -and [double]::IsNaN($b)) { return $true }
    return ([Math]::Abs($a - $b) -le (1e-7 + 1e-9 * [Math]::Abs($b)))
}

# Band of one floating field. `Near` is the exactness band a record can hold:
# 1e-7 absolute plus 1e-9 relative. Anything above it is graded by magnitude,
# because the two causes are different work:
#   TINY  <= 1e-4 absolute or <= 1e-6 relative: last-digit noise from summation
#         order or from the text precision of the two writers. Reported, never
#         a failure.
#   REAL  above that: a geometry deviation that has to be explained. Failure.
function Classify([double] $a, [double] $b) {
    if ([double]::IsNaN($a) -or [double]::IsNaN($b)) { return 'REAL' }
    if (Near $a $b) { return 'OK' }
    $abs = [Math]::Abs($a - $b)
    $mag = [Math]::Max([Math]::Abs($a), [Math]::Abs($b))
    $rel = if ($mag -gt 0.0) { $abs / $mag } else { 0.0 }
    if ($abs -le 1e-4 -or $rel -le 1e-6) { return 'TINY' }
    return 'REAL'
}

# Record cells are text, but a parsed face carries doubles; format those with the
# same invariant G17 the record writer uses so `Num` never sees a locale decimal
# separator (a mis-parse would read as NaN == NaN and pass silently).
function Cell($v) {
    if ($v -is [string]) { return $v }
    if ($v -is [System.Collections.IEnumerable]) {
        return (@($v) | ForEach-Object { ([double] $_).ToString('G17', $inv) }) -join ' '
    }
    return ([double] $v).ToString('G17', $inv)
}

function Grade($Bands, [string] $label, $aText, $bText, [string] $detail = '') {
    $aT = Cell $aText
    $bT = Cell $bText
    $line = "$label  occ=$aT  port=$bT"
    if ($detail) { $line += "  $detail" }
    switch (Classify (Num $aT) (Num $bT)) {
        'REAL' {
            $note = Knife-Note $label $aT $bT
            if ($null -ne $note) { $Bands.knife.Add("$line  [$note]") } else { $Bands.real.Add($line) }
        }
        'TINY' { $Bands.tiny.Add($line) }
    }
}

# Multi-component field (a centroid, a box, a parameter triple): the record is
# graded by its worst component.
function GradeList($Bands, [string] $label, $aText, $bText, [string] $detail = '') {
    $aT = Cell $aText
    $bT = Cell $bText
    $line = "$label  occ=$aT  port=$bT"
    if ($detail) { $line += "  $detail" }
    $a = @($aT.Split(' ') | Where-Object { $_ -ne '' } | ForEach-Object { Num $_ })
    $b = @($bT.Split(' ') | Where-Object { $_ -ne '' } | ForEach-Object { Num $_ })
    if ($a.Count -ne $b.Count) { $Bands.real.Add($line); return }
    $band = 'OK'
    for ($i = 0; $i -lt $a.Count; $i++) {
        $c = Classify $a[$i] $b[$i]
        if ($c -eq 'REAL') { $band = 'REAL'; break }
        if ($c -eq 'TINY') { $band = 'TINY' }
    }
    if ($band -eq 'REAL') {
        $note = Knife-Note $label $aT $bT
        if ($null -ne $note) { $Bands.knife.Add("$line  [$note]") } else { $Bands.real.Add($line) }
    }
    elseif ($band -eq 'TINY') { $Bands.tiny.Add($line) }
}

function ParseFace([string] $line) {
    $m = [regex]::Match($line, '^FACE type=(\S+) area=(\S+) wires=(\d+) edges=(\d+) bbox=(\S+) (\S+) (\S+) (\S+) (\S+) (\S+)$')
    if (-not $m.Success) { return $null }
    $bb = @()
    for ($k = 5; $k -le 10; $k++) { $bb += (Num $m.Groups[$k].Value) }
    return [pscustomobject]@{
        Type  = $m.Groups[1].Value
        Area  = Num $m.Groups[2].Value
        Wires = [int] $m.Groups[3].Value
        Edges = [int] $m.Groups[4].Value
        BBox  = $bb
        Key   = (($bb | ForEach-Object { '{0:F6}' -f $_ }) -join ',') + '|' + $m.Groups[1].Value
        Text  = $line
    }
}

function Parse-Record([string] $path) {
    $scal = @{}
    $faces = @()
    foreach ($line in Get-Content -LiteralPath $path) {
        if ($line.StartsWith('FACE ')) {
            $f = ParseFace $line
            if ($f) { $faces += $f }
            continue
        }
        $i = $line.IndexOf(' ')
        if ($i -gt 0) { $scal[$line.Substring(0, $i)] = $line.Substring($i + 1) }
        else { $scal[$line] = '' }
    }
    return [pscustomobject]@{ Scalars = $scal; Faces = $faces }
}

function Counts([string] $s) {
    $out = @{}
    foreach ($m in [regex]::Matches($s, '([A-Z]+)=(\d+)')) { $out[$m.Groups[1].Value] = [int] $m.Groups[2].Value }
    return $out
}

function Compare-Record([string] $occPath, [string] $portPath) {
    # Four bands, in the order a reader should care about them:
    #   struct  decisions differ (counts, validity, types, orientation signs)
    #   real    geometry differs above the noise floor
    #   thresh  mesh node/triangle totals differ: the output of a deflection
    #           threshold, so equality is not a property of correct behavior
    #   tiny    floating fields below the noise floor
    $struct = New-Object System.Collections.Generic.List[string]
    $real = New-Object System.Collections.Generic.List[string]
    $thresh = New-Object System.Collections.Generic.List[string]
    $tiny = New-Object System.Collections.Generic.List[string]
    $knife = New-Object System.Collections.Generic.List[string]
    $bands = @{ real = $real; thresh = $thresh; tiny = $tiny; knife = $knife }
    $a = Parse-Record $occPath
    $b = Parse-Record $portPath

    foreach ($k in @('STAGE', 'TYPE', 'VALID')) {
        if ($a.Scalars[$k] -ne $b.Scalars[$k]) {
            $struct.Add("$k  occ=$($a.Scalars[$k])  port=$($b.Scalars[$k])")
        }
    }
    $ca = Counts $a.Scalars['COUNTS']
    $cb = Counts $b.Scalars['COUNTS']
    foreach ($k in @('V', 'E', 'W', 'F', 'SH', 'SO', 'CS', 'C')) {
        if ($ca[$k] -ne $cb[$k]) { $struct.Add("COUNTS.$k  occ=$($ca[$k])  port=$($cb[$k])") }
    }
    $va = Num $a.Scalars['VOLUME']
    $vb = Num $b.Scalars['VOLUME']
    if ([double]::IsNaN($va) -or [double]::IsNaN($vb)) {
        $struct.Add("VOLUME  occ=$($a.Scalars['VOLUME'])  port=$($b.Scalars['VOLUME'])")
    }
    elseif (($va -ne 0) -and ($vb -ne 0) -and ([Math]::Sign($va) -ne [Math]::Sign($vb))) {
        # A sign flip is an orientation defect, not a precision difference.
        $struct.Add("VOLUME.sign  occ=$($a.Scalars['VOLUME'])  port=$($b.Scalars['VOLUME'])")
    }
    else {
        Grade $bands 'VOLUME' $a.Scalars['VOLUME'] $b.Scalars['VOLUME']
    }
    Grade $bands 'AREA' $a.Scalars['AREA'] $b.Scalars['AREA']
    GradeList $bands 'CENTROID' $a.Scalars['CENTROID'] $b.Scalars['CENTROID']
    GradeList $bands 'BBOX' $a.Scalars['BBOX'] $b.Scalars['BBOX']

    # Faces are paired per type by nearest bounding box, not by a sorted text
    # key. A 6-decimal key splits on values that are already inside the noise
    # band: measured on data/occ/a3n00.stp (rt-step), the two sides agree on
    # every face's type, wire and edge count, and on area to 4e-12 relative,
    # but their bounding boxes differ by up to 3e-5 - enough to move a key past
    # its neighbour and report a `type` mismatch for two faces that are both
    # present. The pairing here only decides which occt face is graded against
    # which port face; the bands themselves are unchanged, so a real type or
    # count difference still lands in STRUCT.
    $byTypeA = @{}
    foreach ($f in $a.Faces) { $byTypeA[$f.Type] = @($byTypeA[$f.Type]) + $f }
    $byTypeB = @{}
    foreach ($f in $b.Faces) { $byTypeB[$f.Type] = @($byTypeB[$f.Type]) + $f }
    $types = @($byTypeA.Keys + $byTypeB.Keys | Sort-Object -Unique)
    $idx = 0
    foreach ($t in $types) {
        $ta = @($byTypeA[$t] | Where-Object { $_ })
        $tb = @($byTypeB[$t] | Where-Object { $_ })
        if ($ta.Count -ne $tb.Count) {
            $struct.Add("FACE type=$t count  occ=$($ta.Count)  port=$($tb.Count)")
        }
        $taken = New-Object 'bool[]' ([Math]::Max($tb.Count, 1))
        foreach ($x in $ta) {
            $best = -1
            $bestD = [double]::MaxValue
            $bestStruct = [int]::MaxValue
            $bestArea = [double]::MaxValue
            for ($j = 0; $j -lt $tb.Count; $j++) {
                if ($taken[$j]) { continue }
                $d = 0.0
                for ($k = 0; $k -lt 6; $k++) { $d += [Math]::Abs($tb[$j].BBox[$k] - $x.BBox[$k]) }
                $da = [Math]::Abs($tb[$j].Area - $x.Area)
                $ds = 0
                if ($tb[$j].Wires -ne $x.Wires) { $ds++ }
                if ($tb[$j].Edges -ne $x.Edges) { $ds++ }
                if ($d -lt $bestD - 1e-9) {
                    $bestD = $d; $bestStruct = $ds; $bestArea = $da; $best = $j
                }
                elseif ([Math]::Abs($d - $bestD) -le 1e-9) {
                    # Identical bounding boxes leave several candidates at the
                    # same distance (motoc FACE 179/193: two planar faces that
                    # differ only in area). Break the tie on a structural match
                    # first: coincident duplicates hold the same wire/edge
                    # counts as a multiset, and their areas differ only in the
                    # last bits, so an area-keyed tie-break would settle a
                    # STRUCT field on 1e-16 of noise. Area stays the last
                    # resort, and a wrong area still shows up as a REAL delta
                    # for whichever pair holds it.
                    if ($ds -lt $bestStruct -or
                        (($ds -eq $bestStruct) -and ($da -lt $bestArea))) {
                        $bestStruct = $ds; $bestArea = $da; $best = $j
                    }
                }
            }
            if ($best -lt 0) { $struct.Add("FACE[$idx] missing  occ=$($x.Key)"); $idx++; continue }
            $taken[$best] = $true
            $y = $tb[$best]
            if ($x.Wires -ne $y.Wires) { $struct.Add("FACE[$idx] wires  occ=$($x.Wires)  port=$($y.Wires)  $($x.Key)") }
            if ($x.Edges -ne $y.Edges) { $struct.Add("FACE[$idx] edges  occ=$($x.Edges)  port=$($y.Edges)  $($x.Key)") }
            Grade $bands "FACE[$idx] area" $x.Area $y.Area $x.Key
            GradeList $bands "FACE[$idx] bbox" $x.BBox $y.BBox $x.Key
            $idx++
        }
        for ($j = 0; $j -lt $tb.Count; $j++) {
            if (-not $taken[$j]) { $struct.Add("FACE[$idx] extra  port=$($tb[$j].Key)"); $idx++ }
        }
    }

    $ma = @{}
    foreach ($m in [regex]::Matches($a.Scalars['MESH'], '(\w+)=(\S+)')) { $ma[$m.Groups[1].Value] = $m.Groups[2].Value }
    $mb = @{}
    foreach ($m in [regex]::Matches($b.Scalars['MESH'], '(\w+)=(\S+)')) { $mb[$m.Groups[1].Value] = $m.Groups[2].Value }
    foreach ($k in @('nv', 'nf')) {
        # Node/triangle totals come out of `BRepMesh_DelaunayDeflectionControlMeshAlgo`,
        # whose split decision is `deviation > deflection`. A link that lands on the
        # threshold flips on summation order alone, and every flipped node adds two
        # triangles: measured on data\Shape.step, per-face deltas satisfy
        # dnf = 2*dnv on all 31 faces. Integer equality there describes the float
        # path, not the port, so it is reported and does not fail the gate.
        if ([int] $ma[$k] -ne [int] $mb[$k]) { $thresh.Add("MESH.$k  occ=$($ma[$k])  port=$($mb[$k])") }
    }
    foreach ($k in @('area', 'defl', 'angle')) {
        # `MESH.area` is the sum of the triangulation's triangle areas, i.e. a
        # property of the generated mesh and not of the surface: it moves with
        # whatever node set the deflection split accepted. When `MESH.nv` /
        # `MESH.nf` above are already in the threshold band the two sides hold
        # different samplings of the same surface, and the area follows that
        # sampling (measured on data\Shape-2.step: 8 extra nodes, dnf = 2*dnv,
        # area -5.7e-6 relative). The surface itself is covered by the exact
        # `AREA`, `VOLUME` and `FACE[i] area` records, which are graded strictly
        # in both cases. So the mesh area is graded in the same band as the mesh
        # counts it is computed from; with equal counts it stays strict.
        if ($k -eq 'area' -and $thresh.Count -gt 0 -and (Num $ma[$k]) -ne (Num $mb[$k])) {
            $thresh.Add("MESH.area  occ=$($ma[$k])  port=$($mb[$k])  (follows MESH.nv/nf)")
            continue
        }
        Grade $bands "MESH.$k" $ma[$k] $mb[$k]
    }
    return [pscustomobject]@{ Struct = $struct; Real = $real; Thresh = $thresh; Tiny = $tiny; Knife = $knife }
}

function Get-RoundtripModels([string] $Repo, [string] $Set) {
    $data = Join-Path $Repo 'data'
    $names = switch ($Set) {
        'data' { return @(Get-ChildItem -LiteralPath $data -Filter *.step | Sort-Object Name) }
        'l0' { @('Cube.step', 'Cylinder.step', 'Cone.step', 'Sphere.step', 'Torus.step') }
        'l1' { @('Extrusion.step', 'rev.step', 'OffsetPlaneHoleEdge.step', 'HoledPlate.step') }
        'l2' { @('Offset.step', 'screw.step', 'Shape.step', 'Shape-1.step', 'Shape-2.step', 'linkrods.step') }
        'occ' {
            return @(Get-ChildItem -LiteralPath (Join-Path $data 'occ') -File |
                Where-Object { $_.Extension -match '^\.(step|stp)$' } |
                Sort-Object Length)
        }
        'flex' { @('occ\flex\Honda GX390 horizontal shaft.stp', 'occ\flex\end4.stp') }
        'iges' { @('iges\hammer.iges', 'iges\bearing.iges') }
        'brep' {
            return @(Get-ChildItem -LiteralPath (Join-Path $data 'modeling') -Filter *.brep |
                Sort-Object Length)
        }
        'all' {
            $ordered = @()
            foreach ($part in @('l0', 'l1', 'l2', 'occ', 'iges', 'brep', 'flex')) {
                $ordered += @(Get-RoundtripModels $Repo $part)
            }
            return $ordered
        }
        default { throw "unknown -Set $Set" }
    }
    $out = @()
    foreach ($name in $names) {
        $path = Join-Path $data $name
        if (-not (Test-Path -LiteralPath $path)) { throw "missing seed $path" }
        $out += Get-Item -LiteralPath $path
    }
    return $out
}

$models = @(Get-RoundtripModels $Repo $Set)
$want = @($Only | ForEach-Object { $_ -split ',' } | ForEach-Object { $_.Trim() } | Where-Object { $_ })
$Modes = @($Modes | ForEach-Object { $_ -split ',' } | ForEach-Object { $_.Trim() } | Where-Object { $_ })
if ($want.Count -gt 0) {
    $models = $models | Where-Object { $want -contains $_.BaseName }
}

$bad = 0
$realBad = 0
$knifeOnly = 0
$threshOnly = 0
$tinyOnly = 0
$rows = @()
foreach ($m in $models) {
    $stem = $m.BaseName
    $src = $m.FullName
    foreach ($mode in $Modes) {
        $script:CurModel = $stem
        $script:CurMode = $mode
        $occRec = Join-Path $Work "$stem.occ.$mode.txt"
        $portRec = Join-Path $Work "$stem.port.$mode.txt"
        # A killed or crashed run must not leave the previous run's record in
        # place: the `Test-Path` guard below only proves that a file exists, so
        # a stale record would be diffed against a freshly written one and read
        # as a bogus STRUCTURAL regression (T0M occ rt-step: the port wrote its
        # .step at 12:45, its record stayed at the previous day's, and the diff
        # reported VALID 1/0 plus 40 face deltas that reproduce as VALID 1 and
        # TINY-only when the record is regenerated).
        Remove-Item -LiteralPath $occRec, $portRec -Force -ErrorAction SilentlyContinue
        $ext = switch ($mode) {
            'rt-iges' { 'iges' }
            'rt-iges1' { 'iges' }
            'rt-step' { 'step' }
            'rt-brep' { 'brep' }
            'x-iges' { 'iges' }
            'x-iges1' { 'iges' }
            'x-step' { 'step' }
            'x-brep' { 'brep' }
            default { $null }
        }
        $fmt = switch ($mode) {
            'rt-iges' { 'iges' }
            'rt-iges1' { 'iges1' }
            'rt-step' { 'step' }
            'rt-brep' { 'brep' }
            'x-iges' { 'iges' }
            'x-iges1' { 'iges1' }
            'x-step' { 'step' }
            'x-brep' { 'brep' }
            default { $null }
        }
        # Every side is a native process, so `$LASTEXITCODE` is the only proof a
        # run reached its own record write. A killed side (timeout, OOM, Ctrl-C)
        # used to leave the previous record behind and be graded as a geometry
        # diff against data it never produced; two STRUCTURAL alarms in this
        # effort came from exactly that. Record the side and the code instead of
        # comparing, and fail the record.
        $sideErrors = New-Object System.Collections.Generic.List[string]
        # The file each record is derived from: a record older than its own input
        # is stale by definition, whatever its contents look like.
        $occInput = $src
        $portInput = $src
        $LASTEXITCODE = 0
        if ($mode -eq 'read') {
            & cmd /c "`"$Probe`" `"$src`" --record `"$occRec`" $Deflection $Angle" | Out-Null
            if ($LASTEXITCODE -ne 0) { $sideErrors.Add("occ exit=$LASTEXITCODE") }
            $LASTEXITCODE = 0
            & $Port $src $portRec --defl $Deflection --angle $Angle | Out-Null
            if ($LASTEXITCODE -ne 0) { $sideErrors.Add("port exit=$LASTEXITCODE") }
        }
        elseif ($mode -like 'rt-*') {
            $occMid = Join-Path $Work "$stem.occ.$mode.$ext"
            $portMid = Join-Path $Work "$stem.port.$mode.$ext"
            & cmd /c "`"$Probe`" `"$src`" --record-rt $fmt `"$occMid`" `"$occRec`" $Deflection $Angle" | Out-Null
            if ($LASTEXITCODE -ne 0) { $sideErrors.Add("occ exit=$LASTEXITCODE") }
            $LASTEXITCODE = 0
            & $Port $src $portRec --rt $fmt --mid $portMid --defl $Deflection --angle $Angle | Out-Null
            if ($LASTEXITCODE -ne 0) { $sideErrors.Add("port exit=$LASTEXITCODE") }
        }
        elseif ($mode -like 'x-*') {
            # Both sides read the file the port just wrote. STAGE stays `read` on
            # each record, so a format the OCCT reader rejects shows up as a
            # missing record or a STRUCT/REAL diff rather than a stage-name mismatch.
            $portMid = Join-Path $Work "$stem.port.$mode.$ext"
            $scratch = Join-Path $Work "$stem.port.$mode.scratch.txt"
            & $Port $src $scratch --rt $fmt --mid $portMid --defl $Deflection --angle $Angle | Out-Null
            if ($LASTEXITCODE -ne 0) { $sideErrors.Add("port-write exit=$LASTEXITCODE") }
            $LASTEXITCODE = 0
            & cmd /c "`"$Probe`" `"$portMid`" --record `"$occRec`" $Deflection $Angle" | Out-Null
            if ($LASTEXITCODE -ne 0) { $sideErrors.Add("occ exit=$LASTEXITCODE") }
            $LASTEXITCODE = 0
            & $Port $portMid $portRec --defl $Deflection --angle $Angle | Out-Null
            if ($LASTEXITCODE -ne 0) { $sideErrors.Add("port exit=$LASTEXITCODE") }
            # Both records are derived from the file the port wrote, not from the seed.
            $occInput = $portMid
            $portInput = $portMid
        }
        else {
            throw "unknown mode $mode"
        }

        $fail = $null
        if ($sideErrors.Count -gt 0) {
            $fail = "SIDE-FAILURE $stem ($mode): " + ($sideErrors -join '; ')
        }
        else {
            foreach ($chk in @(@('occ', $occRec, $occInput), @('port', $portRec, $portInput))) {
                $side = $chk[0]
                $rec = $chk[1]
                $inp = $chk[2]
                if (-not (Test-Path -LiteralPath $rec)) {
                    $fail = "SIDE-FAILURE $stem ($mode): $side produced no record"
                    break
                }
                if (Test-Path -LiteralPath $inp) {
                    $recTime = (Get-Item -LiteralPath $rec).LastWriteTimeUtc
                    $inpTime = (Get-Item -LiteralPath $inp).LastWriteTimeUtc
                    if ($recTime -lt $inpTime) {
                        $fail = "STALE-RECORD $stem ($mode): $side record $([IO.Path]::GetFileName($rec)) predates its input $([IO.Path]::GetFileName($inp))"
                        break
                    }
                }
            }
        }

        $diffPath = Join-Path $Work "$stem.$mode.diff.txt"
        # A clean record must not leave the previous run's diff behind: the file
        # is what a reader inspects by hand, and a stale one reads as a live
        # failure for a model that now passes.
        Remove-Item -LiteralPath $diffPath -Force -ErrorAction SilentlyContinue
        if ($fail) {
            # Not a geometry verdict: the run did not complete, so there is
            # nothing to grade. Fail loudly rather than diffing whatever record
            # happens to be on disk.
            Set-Content -LiteralPath $diffPath -Value @("RECORD parity $stem ($mode)", 'NOT COMPARED (run did not complete)', $fail)
            $rows += [pscustomobject]@{ Model = $stem; Mode = $mode; Result = 'FAIL'; Fields = $fail }
            $bad++
            continue
        }

        $cmp = Compare-Record $occRec $portRec
        if ($cmp.Struct.Count -eq 0 -and $cmp.Real.Count -eq 0 -and $cmp.Thresh.Count -eq 0 -and $cmp.Tiny.Count -eq 0 -and $cmp.Knife.Count -eq 0) {
            $rows += [pscustomobject]@{ Model = $stem; Mode = $mode; Result = 'OK'; Fields = '' }
        }
        else {
            $lines = @("RECORD parity $stem ($mode)")
            if ($cmp.Struct.Count -gt 0) { $lines += 'STRUCTURAL (decision differs)'; $lines += $cmp.Struct }
            if ($cmp.Real.Count -gt 0) { $lines += 'REAL (geometry differs above the noise floor)'; $lines += $cmp.Real }
            if ($cmp.Knife.Count -gt 0) { $lines += 'KNIFE (documented discontinuity: exact pair is in knife_edge.txt)'; $lines += $cmp.Knife }
            if ($cmp.Thresh.Count -gt 0) { $lines += 'THRESHOLD (mesh counts: deflection tie-break, not a defect)'; $lines += $cmp.Thresh }
            if ($cmp.Tiny.Count -gt 0) { $lines += 'TINY (below 1e-6 relative: last-digit noise)'; $lines += $cmp.Tiny }
            Set-Content -LiteralPath $diffPath -Value $lines
            $groups = @()
            if ($cmp.Struct.Count -gt 0) { $groups += @{ Name = 'STRUCT'; List = $cmp.Struct } }
            if ($cmp.Real.Count -gt 0) { $groups += @{ Name = 'REAL'; List = $cmp.Real } }
            if ($cmp.Knife.Count -gt 0) { $groups += @{ Name = 'KNIFE'; List = $cmp.Knife } }
            if ($cmp.Thresh.Count -gt 0) { $groups += @{ Name = 'THRESH'; List = $cmp.Thresh } }
            if ($cmp.Tiny.Count -gt 0) { $groups += @{ Name = 'TINY'; List = $cmp.Tiny } }
            # One prefixed group per band: the summary column used to concatenate
            # REAL, THRESH and TINY, so a real geometry cell was printed as just
            # another name in the same list as a mesh-count tie-break.
            $fields = @($groups | ForEach-Object {
                $names = @($_.List | ForEach-Object { ($_ -split ' {2,}')[0] })
                $_.Name + ':' + ($names -join ',')
            })
            $result = $groups[0].Name
            $rows += [pscustomobject]@{ Model = $stem; Mode = $mode; Result = $result; Fields = ($fields -join '  ') }
            switch ($result) {
                'STRUCT' { $bad++ }
                'REAL' { $realBad++ }
                'KNIFE' { $knifeOnly++ }
                'THRESH' { $threshOnly++ }
                'TINY' { $tinyOnly++ }
            }
        }
    }
}

$rows | ForEach-Object {
    $row = $_
    switch ($row.Result) {
        'OK' { Write-Host ("OK      {0,-22} {1}" -f $row.Model, $row.Mode) -ForegroundColor Green }
        'THRESH' { Write-Host ("THRESH  {0,-22} {1}  {2}" -f $row.Model, $row.Mode, $row.Fields) -ForegroundColor DarkGray }
        'TINY' { Write-Host ("TINY    {0,-22} {1}  {2}" -f $row.Model, $row.Mode, $row.Fields) -ForegroundColor Yellow }
        'KNIFE' { Write-Host ("KNIFE   {0,-22} {1}  {2}" -f $row.Model, $row.Mode, $row.Fields) -ForegroundColor Cyan }
        'REAL' { Write-Host ("REAL    {0,-22} {1}  {2}" -f $row.Model, $row.Mode, $row.Fields) -ForegroundColor Magenta }
        'FAIL' { Write-Host ("FAIL    {0,-22} {1}  {2}" -f $row.Model, $row.Mode, $row.Fields) -ForegroundColor Red }
        default { Write-Host ("STRUCT  {0,-22} {1}  {2}" -f $row.Model, $row.Mode, $row.Fields) -ForegroundColor Red }
    }
}
Write-Host ("records: {0}  structural: {1}  real: {2}  knife-only: {3}  threshold-only: {4}  tiny-only: {5}  detail: {6}" -f $rows.Count, $bad, $realBad, $knifeOnly, $threshOnly, $tinyOnly, $Work)
# Failing = a decision differs, or geometry differs above the noise floor.
# KNIFE/THRESH/TINY are printed for the record and do not fail the gate.
exit ($bad + $realBad)
