<# Publish the complete extracted source to a new GitHub release branch.
   Does not force-push, modify main, or create a new repository.
   Review the source and included test fixtures before publishing publicly.
   Requires Git plus an authenticated Git credential manager or gh auth setup-git.
#>
param(
    [string]$Repository = 'https://github.com/AlexanderMoysa/biopharma-finder-postprocessing.git',
    [string]$Branch = 'release/v0.4.26',
    [switch]$IncludeReferenceFixtures
)
$ErrorActionPreference = 'Stop'
$source = $PSScriptRoot
if (-not (Get-Command git -ErrorAction SilentlyContinue)) { throw 'Git for Windows is required.' }
if (-not (Test-Path (Join-Path $source 'pyproject.toml'))) { throw 'Extract the entire archive first.' }
function Invoke-Git {
    & git @args
    if ($LASTEXITCODE -ne 0) { throw "Git command failed: $args" }
}
$dest = Join-Path ([System.IO.Path]::GetTempPath()) ('bpf-release-' + [guid]::NewGuid().ToString('N'))
Invoke-Git clone --branch main $Repository $dest
Push-Location $dest
try {
    Invoke-Git switch -c $Branch
    foreach ($folder in @('src','docs','tests')) {
        $target = Join-Path $dest $folder
        if (Test-Path $target) { Remove-Item -Recurse -Force $target }
        Copy-Item (Join-Path $source $folder) $target -Recurse
    }
    # The supplied archive contains experimental reference CSVs. Do not upload
    # them to a public repository unless the operator explicitly opts in.
    if (-not $IncludeReferenceFixtures) {
        $fixtures = Join-Path $dest 'tests/fixtures'
        if (Test-Path $fixtures) { Remove-Item -Recurse -Force $fixtures }
        Write-Warning 'Experimental reference fixtures omitted. Use -IncludeReferenceFixtures only after reviewing disclosure permissions; fixture-dependent tests may need local files.'
    }
    foreach ($file in @('README.md','pyproject.toml','.gitignore','publish_to_github.ps1','publish_release.ps1','RELEASE_NOTES.md')) {
        Copy-Item (Join-Path $source $file) (Join-Path $dest $file) -Force
    }
    $settings = Join-Path $dest '.streamlit'
    New-Item -ItemType Directory -Force $settings | Out-Null
    Copy-Item (Join-Path $source '.streamlit/config.toml') (Join-Path $settings 'config.toml') -Force
    Invoke-Git add -A
    Invoke-Git diff --cached --stat
    Invoke-Git commit -m 'Release v0.4.26: missed cleavage analysis and extended peptide mapping diagnostics'
    Invoke-Git push -u origin $Branch
    Write-Host "Published $Branch. Review and merge it into main on GitHub."
    Write-Host "Working copy: $dest"
} finally { Pop-Location }
