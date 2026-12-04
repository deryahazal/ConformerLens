#!/usr/bin/env bash
# Run the Windows build of ORCA from WSL, for run_molecule.sh:
#   ORCA="$PWD/validation/pipeline/orca_windows.sh" bash validation/pipeline/run_molecule.sh work/P001 6
# Parallel ORCA needs to be started by its full Windows path, and its scratch files belong on a
# Windows disk. The molecule folders stay on the Linux disk, where CREST runs about five times
# faster than under /mnt/c. This script copies the input and conf.xyz to a folder under the
# Windows %TEMP%, runs ORCA there, writes ORCA's output to stdout and removes the folder.
# Set ORCA_WIN to change the executable (default C:\ORCA_6.1.1\orca.exe).
set -uo pipefail
INP="$1"
ORCA_WIN="${ORCA_WIN:-C:\\ORCA_6.1.1\\orca.exe}"
WIN_TEMP="$(cd /mnt/c && cmd.exe /c 'echo %TEMP%' 2>/dev/null | tr -d '\r')"
TMP="$(wslpath "$WIN_TEMP")/conformerlens-orca-$$-$RANDOM"
mkdir -p "$TMP" || exit 1
cp "$INP" "$TMP/" && { [ ! -e conf.xyz ] || cp conf.xyz "$TMP/"; } || { rm -rf "$TMP"; exit 1; }
( cd "$TMP" && cmd.exe /c "$ORCA_WIN" "$(basename "$INP")" )
STATUS=$?
rm -rf "$TMP"
exit $STATUS
