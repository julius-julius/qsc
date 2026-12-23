# Date: 2026-12-23
# typeI_point.py
# One call of the program core/TypeI_core.cpp: its arguments, its output and the record of the call.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeI_point.py -- run the Type I program at one coupling and one truncation, and read its output.

  python3 typeI_point.py --state <State ID> --g p/q --start FILE --out RECORD.json [--start-g p/q]
          [--engine standard | ampx0] [--binary FILE] [--timeout s] [--parse-timeout s]
          [--prec --N0 --NCb --NI --lc --DH --precDelta --precssf --maxiter --mult --multnew]

--start: a record of an earlier call or a file {"gamma": .., "c": [[..] x4]} (.json), or a file of solutions in the
Mathematica layout of `typeI_db.py export`, read at the coupling --start-g (by default --g).

THE BUILDS (the table ENGINES; "engine" is the name of a build of the program in all scripts):
  standard   core/TypeI_exec.out, built with -DOPT_F4 -DOPT_F5 -DOPT_F6 (the default)
  ampx0      core/TypeI_exec_ampx0.out, the same with -DAMPX0
Before a call the source core/TypeI_core.cpp is compared with run/SHA256SUMS.txt.  The SHA-256 of a program is recorded
in core/<program>.sha256; a program recorded for the other build is refused.

THE ARGUMENTS of the program, in its order (README.md, "The arguments"):
  prec N0 NCb NI lc DH precssf precDelta maxiter S0 R1 R2 Delta0 mult multnew g gamma,
  then c_{1,n}, c_{2,n}, c_{3,n}, c_{4,n}, each for n = 0..N0,
  with prec = pontossag, NI = NIcutoff, S0 = S, gamma = Delta - Delta0.  Strings have prec + 10 significant digits.

THE RECORD (JSON): the arguments ("argv", and by name in "knobs"), the hashes of source and program, the time and the
memory of the call, and the output of the program (README.md, "The output"): errorcode, gamma, c, "diagnostics" (the
entry 9), dev_shift and dev_glue (the entries 10 and 11: a number for the starting values and one per iteration), Delta.
An output that cannot be read, that holds a number with an exponent beyond mma_text.MAX_ABS_EXPONENT (a diverging
iteration), or that takes longer than --parse-timeout to read, is a failure: exit 3, |E|^2 = "inf".

Exit codes: 0 error code 0; 2 error code 1 (the last allowed iteration was reached); 3 failure of the program or of a
check; 4 timeout.
"""
from __future__ import print_function

import argparse
import datetime
import glob
import hashlib
import json
import os
import re
import signal
import socket
import subprocess
import sys
import threading
import time
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mma_text as M
import typeI_layout as L

PROD = os.path.dirname(os.path.dirname(HERE))
ENGINE_DIR = os.path.join(PROD, "core")
ENGINES = {
    "standard": dict(src="TypeI_core.cpp", sha_file="SHA256SUMS.txt", bin_linux="TypeI_exec.out",
                     bin_mac="TypeI_exec.out", gauge="r3=1+R2"),
    "ampx0": dict(src="TypeI_core.cpp", sha_file="SHA256SUMS.txt", bin_linux="TypeI_exec_ampx0.out",
                  bin_mac="TypeI_exec_ampx0.out", gauge="r3=1+R2"),
}
ENGINES["standard"]["residual"] = "E-idx aligned"
ENGINES["ampx0"]["residual"] = "E-idx aligned"
DEFAULT_ENGINE = "standard"
ENGINE_SRC = os.path.join(ENGINE_DIR, ENGINES["standard"]["src"])
SHA_FILE = os.path.join(PROD, "run", ENGINES["standard"]["sha_file"])

DEFAULT_KNOBS = dict(prec=186, N0=10, NCb=25, NI=50, lc=None, DH=30, precDelta=36, precssf=64, maxiter=14,
                     mult=2, multnew=1)
DIAG_NAMES = ["iterations", "E_norm2", "dDelta", "N0", "NCb", "NI", "lc_eff", "DH", "prec", "precDelta", "precssf",
              "maxiter", "Ev_norm2"]
EXIT_CONVERGED, EXIT_MAXITER, EXIT_FAILURE, EXIT_TIMEOUT = 0, 2, 3, 4
# The process id of the program that runs now, None between calls, for the signal handler of a driver.
CURRENT_CHILD = None


def _engine_entry(engine=None):
    name = engine or DEFAULT_ENGINE
    if name not in ENGINES:
        raise ValueError("unknown engine %r (table: %s)" % (name, ", ".join(sorted(ENGINES))))
    return ENGINES[name]


def binary_name(engine=None):
    """The file name of the program of a build for this platform."""
    e = _engine_entry(engine)
    return e["bin_mac"] if sys.platform == "darwin" else e["bin_linux"]


def default_binary(engine=None):
    return os.path.join(ENGINE_DIR, binary_name(engine))


def engine_gauge(engine=None):
    """The gauge of the program: 'r3=1+R2' when it sets c_{3,1+R2} = 0, 'r3=1+R1' when it sets c_{3,1+R1} = 0.  Both
    builds of the table have 'r3=1+R2', the gauge of the stored solutions."""
    return _engine_entry(engine)["gauge"]


def engine_residual(engine=None):
    """'E-idx aligned' when the vector E and its Jacobian use the same index in every row, as both builds of the
    table do; otherwise 'E-idx mismatch'."""
    return _engine_entry(engine)["residual"]


def index_mismatch_reached(state):
    """True for the states, R1+R2 >= 2 or R2 >= 3, whose equations reach the branch in which a program with 'E-idx
    mismatch' uses a different index for E and for its Jacobian."""
    s = L.as_state(state)
    return s.R1 + s.R2 >= 2 or s.R2 >= 3


def index_mismatch_warning(state, engine=None):
    """The warning for such a state with a program that has 'E-idx mismatch'; None otherwise, so for both builds of
    the table."""
    s = L.as_state(state)
    eng = engine or DEFAULT_ENGINE
    if engine_residual(eng) != "E-idx mismatch" or not index_mismatch_reached(s):
        return None
    return ("WARNING the residual/Jacobian index mismatch is reached for this state: use --engine standard (state %s: R1+R2 "
            "= %d, R2 = %d; engine %s writes the residual's `else` branch of QtoEtypeIInewton N00 slots low)"
            % (s.name, s.R1 + s.R2, s.R2, eng))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_engine_sha(engine=None):
    """(ok, sha) of the source of a build against its line in run/SHA256SUMS.txt."""
    e = _engine_entry(engine)
    want = None
    with open(os.path.join(PROD, "run", e["sha_file"])) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) == 2 and os.path.basename(parts[1]) == e["src"]:
                want = parts[0]
    got = sha256_file(os.path.join(ENGINE_DIR, e["src"]))
    return (want is not None and got == want), got


def recorded_binary_sha(fname, bindir=None):
    """(sha, where) recorded for the program file `fname`: the first word of <bindir>/<fname>.sha256, or else a file
    core/BUILD*.md in which the name is followed by "SHA-256 `<64 hex digits>`"; (None, None) when neither exists."""
    bindir = bindir or ENGINE_DIR
    p = os.path.join(bindir, fname + ".sha256")
    if os.path.isfile(p):
        with open(p) as fh:
            toks = fh.read().split()
        if toks and re.match(r"^[0-9a-f]{64}$", toks[0]):
            return toks[0], p
    rx = re.compile(r"(?<![A-Za-z0-9_])" + re.escape(fname) + r"(?![A-Za-z0-9_.])`?[^`]{0,160}?SHA-256\s*`([0-9a-f]{64})`",
                    re.S)
    for bp in sorted(glob.glob(os.path.join(ENGINE_DIR, "BUILD*.md"))):
        with open(bp) as fh:
            m = rx.search(fh.read())
        if m:
            return m.group(1), bp
    return None, None


def known_binary_shas(binary=None):
    """[(build, file name, sha, where)] of every program of the table with a recorded hash, looked up beside
    `binary`, if given, and in core/."""
    dirs = []
    if binary:
        dirs.append(os.path.dirname(os.path.abspath(binary)))
    dirs.append(ENGINE_DIR)
    out = []
    for name, e in sorted(ENGINES.items()):
        for fname in (e["bin_linux"], e["bin_mac"]):
            for d in dirs:
                sha, where = recorded_binary_sha(fname, d)
                if sha:
                    out.append((name, fname, sha, where))
                    break
    return out


def engine_for(binary, sha=None):
    """The build whose recorded hash equals the SHA-256 of `binary`; 'unknown' when the file is missing or its hash
    is recorded for no build."""
    if not binary or not os.path.isfile(binary):
        return "unknown"
    got = sha or sha256_file(binary)
    for name, _fname, want, _where in known_binary_shas(binary):
        if want == got:
            return name
    return "unknown"


def resolve_engine(engine=None, binary=None, sha=None):
    """The build of a call: `engine` if named; otherwise the one read off the hash of the program; the default build
    when that is unknown."""
    if engine:
        _engine_entry(engine)
        return engine
    e = engine_for(binary, sha) if binary else "unknown"
    return e if e in ENGINES else DEFAULT_ENGINE


def full_knobs(knobs):
    k = dict(DEFAULT_KNOBS)
    k.update({a: b for a, b in (knobs or {}).items() if b is not None})
    if k.get("lc") is None:
        k["lc"] = 2 * int(k["N0"]) + 2
    return k


def dstr(d):
    """The string d.ddd..e<exp> of a Decimal with all its digits; '0' for zero."""
    d = Decimal(d)
    if d == 0:
        return "0"
    sign, digits, exp = d.as_tuple()
    ds = "".join(str(x) for x in digits)
    e10 = exp + len(ds) - 1
    return ("-" if sign else "") + ds[0] + ("." + ds[1:] if len(ds) > 1 else "") + "e" + str(e10)


def nstr(x):
    """A number of the output as a string; exact integers as integers."""
    if isinstance(x, Fraction):
        return str(x.numerator) if x.denominator == 1 else "%d/%d" % (x.numerator, x.denominator)
    if isinstance(x, M.MReal):
        return dstr(x.value)
    raise TypeError("not a real number: %r" % (x,))


def cpair(x):
    return [nstr(M.real_part(x)), nstr(M.imag_part(x))]


def resolve_start(start, state, g, knobs):
    """The starting values as (gamma string, [c1, c2, c3, c4] strings, meta).  start is one of
      {'gamma': str, 'c': [[..] x4]}   strings for the program, padded by zeros or truncated to N0
      {'record': path or dict}         the record of an earlier call
      {'bank': path, 'g': 'p/q'}       a file of solutions, read at g (by default the g of the call)
    or a path: '.json' for the first two forms, any other file for the third."""
    s = L.as_state(state)
    k = full_knobs(knobs)
    N0, prec = int(k["N0"]), int(k["prec"])
    if isinstance(start, str):
        if start.endswith(".json"):
            with open(start) as fh:
                obj = json.load(fh)
            start = {"record": obj} if "argv" in obj else obj
        else:
            start = {"bank": start, "g": str(g)}

    def fit(lst):
        lst = list(lst)[:N0 + 1]
        return lst + ["0"] * (N0 + 1 - len(lst))

    if "bank" in start:
        gb = Fraction(start.get("g") or str(g))
        bank = L.load_bank(start["bank"], gs=[gb])
        vec = bank["params"][gb]
        res, info = L.bank_to_engine(vec, s, N0, prec, g=gb, return_info=True)
        meta = dict(kind="bank", path=os.path.abspath(start["bank"]), g=str(gb), bank_cutP=info["cutP"],
                    padded=info["padded"], dropped=info["dropped"],
                    bank_values=M.to_mma(bank["values"].get(gb)) if gb in bank["values"] else None,
                    bank_error=M.to_mma(bank["error"].get(gb)) if gb in bank["error"] else None)
        return res[0], [res[1], res[2], res[3], res[4]], meta
    if "record" in start:
        rec = start["record"]
        if isinstance(rec, str):
            with open(rec) as fh:
                rec = json.load(fh)
        cl = rec["c"]
        rows = [fit(x[0] for x in cl[0]), fit(x[0] for x in cl[1]), fit(x[1] for x in cl[2]),
                fit(x[1] for x in cl[3])]
        return rec["gamma"], rows, dict(kind="record", g=rec.get("g"), source=rec.get("out_json"))
    if "gamma" in start and "c" in start:
        return start["gamma"], [fit(x) for x in start["c"]], dict(kind="engine-ready")
    raise ValueError("unrecognised start %r" % (start,))


def build_argv(binary, state, g, knobs, gamma_str, clists, engine=None):
    s = L.as_state(state)
    k = full_knobs(knobs)
    if s.Delta0.denominator != 1:
        raise ValueError("Delta0 = %s is not an integer: the engine reads it with atol (bosonic Type I only)"
                         % s.Delta0)
    eng = resolve_engine(engine, binary)
    if s.R1 < s.R2 and engine_gauge(eng) == "r3=1+R1":
        raise ValueError("R1 = %d < R2 = %d: the %s engine forces c_{3,1+R1} = 0, a gauge-invariant coefficient "
                         "when R1 < R2; refused with this engine (--engine standard | ampx0 take it)"
                         % (s.R1, s.R2, eng))
    lens = set(len(x) for x in clists)
    if len(clists) != 4 or len(lens) != 1:
        raise ValueError("the four c-lists must have equal lengths, got %r" % [len(x) for x in clists])
    argv = [binary, str(k["prec"]), str(k["N0"]), str(k["NCb"]), str(k["NI"]), str(k["lc"]), str(k["DH"]),
            str(k["precssf"]), str(k["precDelta"]), str(k["maxiter"]), str(s.S0), str(s.R1), str(s.R2),
            str(s.Delta0.numerator), str(k["mult"]), str(k["multnew"]), L.g_string(Fraction(g), int(k["prec"])),
            gamma_str]
    for lst in clists:
        argv.extend(lst)
    return argv


PARSE_TIMEOUT_S = 120.0


class EngineOutputError(ValueError):
    """The output of the program cannot be read as a result: it is malformed, a number is out of range, or reading
    it took too long.  run_point turns this into a failure record."""


class ParseTimeout(EngineOutputError):
    pass


def _out_of_range(x):
    """The first number with a decimal exponent beyond mma_text.MAX_ABS_EXPONENT in a nested list, or None."""
    if isinstance(x, list):
        for y in x:
            r = _out_of_range(y)
            if r is not None:
                return r
        return None
    if isinstance(x, M.MComplex):
        return _out_of_range([x.re, x.im])
    if isinstance(x, M.MReal):
        v = x.value
        if v != 0 and abs(v.adjusted()) > M.MAX_ABS_EXPONENT:
            return "%s...E%+d" % ("".join(str(d) for d in v.as_tuple().digits[:6]), v.adjusted())
    return None


def call_with_timeout(fn, arg, timeout_s):
    """fn(arg) with a time limit in seconds (None or <= 0: none); ParseTimeout when it is exceeded.  In the main
    thread an alarm signal interrupts the call; in another thread the call runs in a helper thread that is
    abandoned."""
    if not timeout_s or timeout_s <= 0:
        return fn(arg)
    if threading.current_thread() is threading.main_thread() and hasattr(signal, "setitimer"):
        def on_alarm(_signum, _frame):
            raise ParseTimeout("the parse outran %s s" % timeout_s)
        old = signal.signal(signal.SIGALRM, on_alarm)
        signal.setitimer(signal.ITIMER_REAL, float(timeout_s))
        try:
            return fn(arg)
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, old if old is not None else signal.SIG_DFL)
    box = {}

    def work():
        try:
            box["r"] = fn(arg)
        except BaseException as exc:
            box["e"] = exc
    t = threading.Thread(target=work)
    t.daemon = True
    t.start()
    t.join(float(timeout_s))
    if t.is_alive():
        raise ParseTimeout("the parse outran %s s (worker thread abandoned)" % timeout_s)
    if "e" in box:
        raise box["e"]
    return box["r"]


def parse_engine_output(text):
    """The output of the program as a dict of strings.  Every failure to read it is an EngineOutputError."""
    try:
        return _parse_engine_output(text)
    except EngineOutputError:
        raise
    except (ValueError, ArithmeticError, RecursionError, MemoryError, TypeError, KeyError, IndexError) as exc:
        raise EngineOutputError("%s: %s" % (type(exc).__name__, exc))


def set_parse_timeout(seconds):
    """Set the time limit for reading an output (--parse-timeout)."""
    global PARSE_TIMEOUT_S
    PARSE_TIMEOUT_S = float(seconds)


def parse_guarded(text, timeout_s=None):
    """parse_engine_output under the time limit timeout_s (by default PARSE_TIMEOUT_S at the time of the call)."""
    return call_with_timeout(parse_engine_output, text, PARSE_TIMEOUT_S if timeout_s is None else timeout_s)


def _parse_engine_output(text):
    e = M.parse_expr(text)
    bad = _out_of_range(e)
    if bad is not None:
        raise EngineOutputError("exponent out of range (|exponent| > %d): a divergence, first number %s"
                                % (M.MAX_ABS_EXPONENT, bad))
    if not isinstance(e, list) or len(e) != 11:
        raise ValueError("unexpected output structure (%s entries)" % (len(e) if isinstance(e, list) else type(e)))
    err, gg, labels, gam, c1, c2, c3, c4, diag, devs, devg = e
    if len(diag) != len(DIAG_NAMES):
        raise ValueError("diagnostics vector of length %d" % len(diag))
    out = dict(errorcode=int(err), g_engine=nstr(M.real_part(gg)),
               labels=dict(Delta0=int(labels[0][0]), S0=int(labels[0][1]), R1=int(labels[0][2]),
                           R2=int(labels[0][3]), mult=int(labels[1][0]), multnew=int(labels[1][1])),
               gamma=nstr(M.real_part(gam)), gamma_im=nstr(M.imag_part(gam)),
               c=[[cpair(x) for x in row] for row in (c1, c2, c3, c4)],
               diagnostics={n: nstr(v) for n, v in zip(DIAG_NAMES, diag)},
               dev_shift=[nstr(x) for x in devs], dev_glue=[nstr(x) for x in devg])
    out["iterations"] = int(Fraction(out["diagnostics"]["iterations"]))
    return out


def _run_child(argv, stdout_path, stderr_path, timeout_s):
    """Run argv without a shell; returns (return code, seconds, peak memory in MB, whether the time limit was hit)."""
    with open(stdout_path, "wb") as fo, open(stderr_path, "wb") as fe:
        t0 = time.monotonic()
        p = subprocess.Popen(argv, stdout=fo, stderr=fe, close_fds=True)
        global CURRENT_CHILD
        CURRENT_CHILD = p.pid
        timed_out = False
        while True:
            pid, status, ru = os.wait4(p.pid, os.WNOHANG)
            if pid != 0:
                break
            if time.monotonic() - t0 > timeout_s:
                os.kill(p.pid, signal.SIGKILL)
                pid, status, ru = os.wait4(p.pid, 0)
                timed_out = True
                break
            time.sleep(0.1)
        wall = time.monotonic() - t0
        CURRENT_CHILD = None
    if os.WIFEXITED(status):
        rc = os.WEXITSTATUS(status)
    elif os.WIFSIGNALED(status):
        rc = -os.WTERMSIG(status)
    else:
        rc = -999
    p.returncode = rc
    scale = 1.0 / (1024.0 * 1024.0) if sys.platform == "darwin" else 1.0 / 1024.0
    return rc, wall, ru.ru_maxrss * scale, timed_out


def run_point(state, g, knobs, start, binary=None, timeout_s=3600, out_json=None, verbose=False, engine=None):
    """One call of the program: checks, starting values, arguments, the run, the output.  Returns the record, also
    written to out_json; the raw output lies beside it.  engine: the build ('standard' | 'ampx0'), None = read off
    the hash of `binary`. A program recorded for the other build than the one named is refused (exit 3)."""
    s = L.as_state(state)
    k = full_knobs(knobs)
    binary = os.path.abspath(binary or default_binary(engine))
    gstr = str(Fraction(g))
    rec = dict(state=s.name, g=gstr, knobs=k, lc_in=k["lc"], binary=binary, hostname=socket.gethostname(),
               timestamp=datetime.datetime.now().replace(microsecond=0).isoformat(), out_json=out_json)
    bsha = sha256_file(binary) if os.path.exists(binary) else None
    beng = engine_for(binary, bsha) if bsha else "unknown"
    eng = resolve_engine(engine, binary, bsha)
    rec.update(engine=eng, engine_gauge=engine_gauge(eng), binary_engine=beng)
    ok, sha = check_engine_sha(eng)
    rec["engine_sha256"] = sha
    rec["binary_sha256"] = bsha
    if out_json:
        base = out_json[:-5] if out_json.endswith(".json") else out_json
    else:
        base = os.path.join(os.getcwd(), "typeI_point_%s_%s" % (s.name, gstr.replace("/", "by")))
    stdout_path, stderr_path = base + ".stdout.txt", base + ".stderr.txt"
    rec["stdout_path"] = stdout_path
    if not ok:
        rec.update(exit=EXIT_FAILURE, reason="engine source SHA-256 mismatch: %s" % sha)
        return _finish(rec, out_json)
    if engine and beng in ENGINES and beng != engine:
        rec.update(exit=EXIT_FAILURE, reason="engine/binary mismatch: engine %s named, the binary %s is the %s engine"
                   % (engine, binary, beng))
        return _finish(rec, out_json)
    gamma_str, clists, meta = resolve_start(start, s, g, k)
    rec["start"] = meta
    argv = build_argv(binary, s, g, k, gamma_str, clists, engine=eng)
    rec["argv"] = argv
    rc, wall, rss, timed_out = _run_child(argv, stdout_path, stderr_path, timeout_s)
    rec.update(returncode=rc, wall_s=round(wall, 3), maxrss_mb=round(rss, 2), timeout_s=timeout_s)
    if timed_out:
        rec.update(exit=EXIT_TIMEOUT, reason="timeout after %s s (SIGKILL to PID of this run)" % timeout_s)
        return _finish(rec, out_json)
    with open(stdout_path, "rb") as fh:
        text = fh.read().decode("ascii", "replace")
    if rc != 0:
        rec.update(exit=EXIT_FAILURE, reason="engine exit status %d" % rc)
        return _finish(rec, out_json)
    t_parse = time.monotonic()
    try:
        parsed = parse_guarded(text)
    except Exception as exc:
        rec.update(exit=EXIT_FAILURE, reason="unparseable output: %s" % exc, parse_failed=type(exc).__name__,
                   parse_s=round(time.monotonic() - t_parse, 3), diagnostics={"E_norm2": "inf"})
        return _finish(rec, out_json)
    rec["parse_s"] = round(time.monotonic() - t_parse, 3)
    rec.update(parsed)
    rec["Delta"] = dstr(M._EXACT.add(M._EXACT.divide(Decimal(s.Delta0.numerator), Decimal(s.Delta0.denominator)),
                                     Decimal(parsed["gamma"])))
    rec["exit"] = EXIT_CONVERGED if parsed["errorcode"] == 0 else EXIT_MAXITER
    if os.path.exists(stderr_path) and os.path.getsize(stderr_path) == 0:
        os.remove(stderr_path)
    return _finish(rec, out_json)


def _finish(rec, out_json):
    if out_json:
        with open(out_json, "w") as fh:
            json.dump(rec, fh, indent=1)
    return rec


def kv_lines(rec):
    keys = [("errorcode", rec.get("errorcode")), ("iterations", rec.get("iterations")),
            ("gamma", rec.get("gamma")), ("Delta", rec.get("Delta")),
            ("dev_shift_last", (rec.get("dev_shift") or [None])[-1]),
            ("dev_glue_last", (rec.get("dev_glue") or [None])[-1]),
            ("wall_s", rec.get("wall_s")), ("maxrss_mb", rec.get("maxrss_mb")), ("exit", rec.get("exit"))]
    return ["KV||%s||%s" % (a, b) for a, b in keys]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Run the Type I engine at one coupling.")
    ap.add_argument("--state", required=True)
    ap.add_argument("--engine", choices=sorted(ENGINES), default=DEFAULT_ENGINE,
                    help="standard (default; core/TypeI_exec.out) | ampx0 (core/TypeI_exec_ampx0.out, built with -DAMPX0)")
    ap.add_argument("--g", required=True, help="exact coupling, e.g. 7/2000")
    for name in ("prec", "N0", "NCb", "NI", "lc", "DH", "precDelta", "precssf", "maxiter", "mult", "multnew"):
        ap.add_argument("--" + name, type=int, default=None)
    ap.add_argument("--start", required=True, help="engine-ready/record JSON, or a bank .mx file")
    ap.add_argument("--start-g", default=None, help="bank coupling to start from (default: --g)")
    ap.add_argument("--binary", default=None)
    ap.add_argument("--timeout", type=float, default=3600.0)
    ap.add_argument("--parse-timeout", dest="parse_timeout", type=float, default=PARSE_TIMEOUT_S)
    ap.add_argument("--out", required=True, help="output JSON path")
    a = ap.parse_args(argv)
    set_parse_timeout(a.parse_timeout)
    knobs = {n: getattr(a, n) for n in ("prec", "N0", "NCb", "NI", "lc", "DH", "precDelta", "precssf", "maxiter",
                                         "mult", "multnew")}
    start = a.start
    if not start.endswith(".json"):
        start = {"bank": a.start, "g": a.start_g or a.g}
    warn = index_mismatch_warning(a.state, a.engine)
    if warn:
        print("KV||warning||%s" % warn)
        sys.stdout.flush()
    rec = run_point(a.state, a.g, knobs, start, a.binary, a.timeout, a.out, engine=a.engine)
    for line in kv_lines(rec):
        print(line)
    if rec.get("reason"):
        print("KV||reason||%s" % rec["reason"])
    return rec["exit"]


if __name__ == "__main__":
    sys.exit(main())
