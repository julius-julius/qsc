# Date: 2026-12-23
# check_sha.sh
# Checks the program and its source before a run; sourced by the job file.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
#
# It reads three variables:
#   PKG         the package root, the folder with core/ and run/ (by default the one that holds this file)
#   ENGINE      the build of the program: standard (the default) or ampx0
#   CLN_PREFIX  the install prefix of the modified CLN library (by default $HOME/local/cln-1.3.7-threadsafe)
# It returns 7, after a line "GUARD: ...", unless
#   1. core/<program> has the SHA-256 recorded in core/<program>.sha256;
#   2. core/TypeI_core.cpp has the SHA-256 recorded in run/SHA256SUMS.txt;
#   3. ldd shows that the program loads libcln.so.6 from $CLN_PREFIX/lib and finds all its libraries.
_PKG=${PKG:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}
_eng=${ENGINE:-standard}
_cln=${CLN_PREFIX:-$HOME/local/cln-1.3.7-threadsafe}
case "$_eng" in
  standard) _bn=TypeI_exec.out ;;
  ampx0)    _bn=TypeI_exec_ampx0.out ;;
  *) echo "GUARD: unknown engine '$_eng' (standard | ampx0)"; return 7 ;;
esac
_bwant=$(awk '{print $1}' "$_PKG/core/$_bn.sha256" 2>/dev/null)
_bgot=$(sha256sum "$_PKG/core/$_bn" 2>/dev/null | awk '{print $1}')
if [ -z "$_bwant" ] || [ "$_bwant" != "$_bgot" ]; then
  echo "GUARD: $_bn binary SHA-256 ${_bgot:-missing} != recorded ${_bwant:-missing}"; return 7
fi
_src=TypeI_core.cpp
_lst=SHA256SUMS.txt
_w=$(awk -v f="/$_src" 'substr($2, length($2) - length(f) + 1) == f {print $1}' "$_PKG/run/$_lst" 2>/dev/null)
_g=$(sha256sum "$_PKG/core/$_src" 2>/dev/null | awk '{print $1}')
if [ -z "$_w" ] || [ "$_w" != "$_g" ]; then
  echo "GUARD: $_src SHA-256 ${_g:-missing} != recorded ${_w:-missing} ($_lst)"; return 7
fi
_ldd=$(LC_ALL=C ldd "$_PKG/core/$_bn" 2>&1)
if ! printf '%s\n' "$_ldd" | grep -qF "libcln.so.6 => $_cln/lib/libcln.so.6 " \
   || printf '%s\n' "$_ldd" | grep -q "not found"; then
  echo "GUARD: $_PKG/core/$_bn does not load the patched CLN"; return 7
fi
echo "SHA OK: engine $_eng, binary $_bn ${_bgot:0:16}... + $_src ${_g:0:16}... (${_lst%.txt}) + the patched CLN (ldd)"
return 0
