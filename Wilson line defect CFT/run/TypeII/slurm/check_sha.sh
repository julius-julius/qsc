# Date: 2026-12-23
# check_sha.sh
# The checks of the slurm job of a Type II run before the driver starts, sourced by the job script.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
#
# It returns 7 with a line "GUARD: ..." when one of the checks fails for the build $ENGINE (pinamp, the default, amp or pin0):
#   1. the SHA-256 of core/TypeII_core.cpp is the one listed in run/SHA256SUMS.txt;
#   2. the SHA-256 of the program is the one recorded at its compilation in core/<program>.sha256;
#   3. the program loads the modified CLN library, installed under $CLN_PREFIX (default $HOME/local/cln-1.3.7-threadsafe),
#      and ldd finds every library.
# $PKG is the root of this sub-repository (default: found from the place of this file).
_PKG=${PKG:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}
_eng=${ENGINE:-pinamp}
case "$_eng" in
  pinamp) _bn=TypeII_exec.out ;;
  amp) _bn=TypeII_exec_amp.out ;;
  pin0) _bn=TypeII_exec_pin0.out ;;
  *) echo "GUARD: unknown engine '$_eng' (pinamp | amp | pin0)"; return 7 ;;
esac
_want=$(awk '/TypeII_core\.cpp/ {print $1}' "$_PKG/run/SHA256SUMS.txt" 2>/dev/null)
_got=$(sha256sum "$_PKG/core/TypeII_core.cpp" 2>/dev/null | awk '{print $1}')
if [ -z "$_want" ] || [ "$_want" != "$_got" ]; then
  echo "GUARD: engine source SHA-256 ${_got:-missing} != recorded ${_want:-missing} (SHA256SUMS.txt)"; return 7
fi
_bwant=$(awk '{print $1}' "$_PKG/core/$_bn.sha256" 2>/dev/null)
_bgot=$(sha256sum "$_PKG/core/$_bn" 2>/dev/null | awk '{print $1}')
if [ -z "$_bwant" ] || [ "$_bwant" != "$_bgot" ]; then
  echo "GUARD: $_bn binary SHA-256 ${_bgot:-missing} != recorded ${_bwant:-missing}"; return 7
fi
_ldd=$(LC_ALL=C ldd "$_PKG/core/$_bn" 2>&1)
if ! printf '%s\n' "$_ldd" | grep -qF "libcln.so.6 => ${CLN_PREFIX:-$HOME/local/cln-1.3.7-threadsafe}/lib/libcln.so.6 " \
   || printf '%s\n' "$_ldd" | grep -q "not found"; then
  echo "GUARD: $_bn does not load the patched CLN"; return 7
fi
_omp=" + the patched CLN (ldd)"
echo "SHA OK: engine $_eng, source ${_got:0:16}... (SHA256SUMS), binary $_bn ${_bgot:0:16}...$_omp [TII-J9]"
return 0
