param(
    [Parameter(ValueFromRemainingArguments = $true)]
    [string[]]$Args
)

$ErrorActionPreference = "Stop"
$RepoRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$WslRoot = (wsl wslpath -a $RepoRoot).Trim()
$JoinedArgs = ($Args | ForEach-Object { "'" + ($_ -replace "'", "'\''") + "'" }) -join " "

$Cmd = @"
if [ -f /opt/intel/oneapi/setvars.sh ]; then
    source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1
fi
cd '$WslRoot'
python3 reproduce.py $JoinedArgs
"@

wsl bash -c $Cmd
if ($LASTEXITCODE -ne 0) {
    exit $LASTEXITCODE
}
