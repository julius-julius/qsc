# Date: 2026-12-23
# typeII_point.py
# One call of the Type II program TypeII_core.cpp at one value of the coupling: the arguments, the checks
# before the call, the reader of the output, and the record of the result.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeII_point -- one call of the Type II program ("the engine" in the messages) at one coupling, and its record.

  python3 typeII_point.py --state <state> --g p/q --start FILE --out FILE.json [options]
    --engine pinamp|amp|pin0    the build: core/TypeII_exec.out (default), core/TypeII_exec_amp.out or
                          core/TypeII_exec_pin0.out (table ENGINES)
    --binary FILE         another program file
    --prec --N0 --NCb --NI --lc --DH --precDelta --precssf --maxiter --mult --multnew    arguments of the program
                          (README.md, section Execution); defaults in DEFAULT_KNOBS, lc_default and the labels T, sol
    --N0in n              the starting coefficients per row are n + 1 (default N0; the program adds zeros up to N0)
    --start FILE          a record of this script or a perturbative data file (.json), or a text bank (another ending)
    --start-g p/q         the coupling of the text bank from which to start (default --g)
    --seeds-dir DIR       the perturbative data (default data/perturbative/TypeII), read here to check s4
    --timeout S --parse-timeout S    time limits of the call (default 14400) and of the reading of its output (120)

BEFORE THE CALL the script compares the SHA-256 of core/TypeII_core.cpp with run/SHA256SUMS.txt and that of the program
with the file <program>.sha256 beside it, to be written after the compilation (sha256sum <program> > <program>.sha256);
a program without this file is refused.  It also refuses, without starting the program: an odd N0, for which the program
does not impose the highest odd order of the condition P_a P^a = 0; N0 < 6 + 2R1 + 2R2, for which its index lists are
too short; a start that violates the gauge zeros (typeII_layout) or has rows of a wrong length; a coupling that
is not a positive rational number; and an s4 other than (-1)^(S0+1).

THE RECORD, written to --out and returned by run_point, holds the state, g, the arguments (argv), the parameters (knobs),
the hashes, the wall time, the memory and the entries of the output: errorcode, gamma = Delta - Delta0, c (four rows of
[re, im]), diagnostics, and per iteration q_shift_dev (the difference between the Q_i computed with NI and with NI - 1
steps of the pull-down) and glue_dev (the deviation of the gluing).  converged is "errorcode0", or "quirk" when the
iteration met both bars only in its last allowed step, where the program returns the error code 1.  Beside the record lie
the raw output, FILE.stdout.txt, and FILE.stderr.txt.  An output that cannot be read, or that holds a number whose
decimal exponent exceeds MAX_ABS_EXPONENT of mma_text (a divergence), counts as a failure of the program.

EXIT CODES: 0 converged; 2 not converged after maxiter iterations; 3 failure of the program (exit status, unreadable
output, or a source file with another hash); 4 time limit; 7 refused before the call.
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
import typeII_layout as L

PROD = os.path.dirname(os.path.dirname(HERE))
ENGINE_DIR = os.path.join(PROD, "core")
ENGINES = {
    "pinamp": dict(src="TypeII_core.cpp", sha_file="SHA256SUMS.txt", bin_linux="TypeII_exec.out",
                   bin_mac="TypeII_exec.out", gauge="row4"),
}
ENGINES["pinamp"]["residual"] = "n/a"
ENGINES["amp"] = dict(ENGINES["pinamp"], src="TypeII_core.cpp", sha_file="SHA256SUMS.txt",
                      bin_linux="TypeII_exec_amp.out", bin_mac="TypeII_exec_amp.out")
ENGINES["pin0"] = dict(ENGINES["pinamp"], src="TypeII_core.cpp", sha_file="SHA256SUMS.txt",
                       bin_linux="TypeII_exec_pin0.out", bin_mac="TypeII_exec_pin0.out")
DEFAULT_ENGINE = "pinamp"
ENGINE_SRC = os.path.join(ENGINE_DIR, ENGINES[DEFAULT_ENGINE]["src"])
SHA_FILE = os.path.join(PROD, "run", ENGINES[DEFAULT_ENGINE]["sha_file"])
SEEDS_DIR = os.path.join(PROD, "data", "perturbative", "TypeII")

DEFAULT_KNOBS = dict(prec=186, N0=16, NCb=36, NI=100, lc=None, DH=50, precDelta=36, precssf=64, maxiter=14,
                     mult=None, multnew=None, N0in=None)
DIAG_NAMES = ["iterations", "E_norm2", "dDelta", "N0", "NCb", "NI", "lc_eff", "DH", "prec", "precDelta", "precssf",
              "maxiter", "Ev_norm2"]
EXIT_CONVERGED, EXIT_MAXITER, EXIT_FAILURE, EXIT_TIMEOUT, EXIT_GUARD = 0, 2, 3, 4, 7
CURRENT_CHILD = None


def _engine_entry(engine=None):
    name = engine or DEFAULT_ENGINE
    if name not in ENGINES:
        raise ValueError("unknown engine %r (table: %s)" % (name, ", ".join(sorted(ENGINES))))
    return ENGINES[name]


def binary_name(engine=None):
    """The file name of the program of a build in the table ENGINES."""
    e = _engine_entry(engine)
    return e["bin_mac"] if sys.platform == "darwin" else e["bin_linux"]


def default_binary(engine=None):
    return os.path.join(ENGINE_DIR, binary_name(engine))


def engine_gauge(engine=None):
    """The gauge of the build: "row4", the gauge zeros of typeII_layout.gauge_zeros."""
    return _engine_entry(engine)["gauge"]


def engine_residual(engine=None):
    """The attribute "residual" of the build, "n/a" for Type II (it distinguishes builds of Type I only)."""
    return _engine_entry(engine)["residual"]


def index_mismatch_reached(state):
    """Always False: the case that this function tests exists for Type I only."""
    return False


def index_mismatch_warning(state, engine=None):
    """Always None: no such warning exists for Type II."""
    return None


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_engine_sha(engine=None):
    """(True when the SHA-256 of the source file of the build equals the one in run/SHA256SUMS.txt, the SHA-256
    found)."""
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
    """(hash, file) recorded at the compilation for the program file fname: the first word of <bindir>/<fname>.sha256,
    else a line in a file BUILD*.md beside the sources; (None, None) without a record. bindir: default core/."""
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
    """[(build, file name, recorded hash, file of the record)] for the programs of the table ENGINES, looked up beside
    `binary` (when given) and in core/."""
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
    """The build whose recorded hash equals the SHA-256 of the file `binary`, or "unknown"."""
    if not binary or not os.path.isfile(binary):
        return "unknown"
    got = sha or sha256_file(binary)
    for name, _fname, want, _where in known_binary_shas(binary):
        if want == got:
            return name
    return "unknown"


def resolve_engine(engine=None, binary=None, sha=None):
    """The build of a call: `engine` when it is named (it must be in the table), else the one recognised by the hash
    of the program, else DEFAULT_ENGINE."""
    if engine:
        _engine_entry(engine)
        return engine
    e = engine_for(binary, sha) if binary else "unknown"
    return e if e in ENGINES else DEFAULT_ENGINE


def lc_default(N0, state):
    """The default number of nodes on the cut: N0 + max(10, max_a |mt_a| + 2), with mt_a of typeII_layout."""
    mt = L.mtilde(state)
    return int(N0) + max(10, max(abs(x) for x in mt) + 2)


def full_knobs(knobs, state=None):
    """The parameters with the defaults filled in; lc, mult and multnew follow from the state when it is given."""
    k = dict(DEFAULT_KNOBS)
    k.update({a: b for a, b in (knobs or {}).items() if b is not None})
    s = L.as_state(state) if state is not None else None
    if k.get("lc") is None:
        k["lc"] = lc_default(k["N0"], s) if s is not None else int(k["N0"]) + 10
    if k.get("mult") is None and s is not None:
        k["mult"] = s.T
    if k.get("multnew") is None and s is not None:
        k["multnew"] = s.sol
    return k


class GuardError(ValueError):
    """A call that is refused before the program starts (exit code 7); .messages lists the reasons."""

    def __init__(self, messages):
        self.messages = list(messages)
        ValueError.__init__(self, "; ".join(self.messages))


def seed_export_s4(state, seeds_dir=None):
    """(s4, path) from the perturbative data file of the state; s4 is None when the file holds none, and both are None
    without a file."""
    s = L.as_state(state)
    p = os.path.join(seeds_dir or SEEDS_DIR, "perturbative_data_%s.json" % s.name)
    if not os.path.isfile(p):
        return None, None
    try:
        with open(p) as fh:
            obj = json.load(fh)
        v = obj.get("s4")
        return (int(v) if v not in (None, "") else None), p
    except (ValueError, TypeError, AttributeError) as exc:
        raise GuardError(["the seed export %s is unreadable: %s: %s [TW-R3]" % (p, type(exc).__name__, exc)])


def resolve_s4(state, s4=None, seeds_dir=None):
    """The s4 of a call as (s4, note): (-1)^(S0+1). An s4 in the perturbative data file or an explicit s4 must agree
    with it (GuardError otherwise)."""
    s = L.as_state(state)
    rule = L.s4_rule(s)
    msgs = []
    ex, path = seed_export_s4(s, seeds_dir)
    if ex is not None and ex != rule:
        msgs.append("the seed export %s carries s4 = %d, the rule (-1)^(S0+1) gives %d for %s: refused [TII-P2]"
                    % (path, ex, rule, s.name))
    if s4 is not None and int(s4) != rule:
        msgs.append("s4 = %d named for %s, the state's s4 is %d ((-1)^(S0+1)): refused [TII-P2]" % (int(s4), s.name, rule))
    if msgs:
        raise GuardError(msgs)
    note = "rule (-1)^(S0+1) = %+d%s" % (rule, (", = the seed export's s4 (%s)" % os.path.basename(path)) if ex is not None
                                         else (", the seed export carries no s4" if path else ", no seed export"))
    return rule, note


def _real_coupling(g):
    """The coupling as a positive Fraction, or None when it is not one."""
    try:
        gf = Fraction(str(g)) if not isinstance(g, Fraction) else g
    except (ValueError, TypeError, ZeroDivisionError):
        return None
    return gf if gf > 0 else None


def guard_messages(state, g, knobs, clists=None):
    """The reasons to refuse a call (module docstring), as a list of messages; the empty list allows it. clists: the
    four rows of starting coefficients, when they are known."""
    s = L.as_state(state)
    k = full_knobs(knobs, s)
    out = []
    N0 = int(k["N0"])
    if N0 % 2 != 0:
        out.append("odd N0 = %d: the engine does not impose the top odd P.P^up condition (F3); use an "
                   "even N0 [TII-P4]" % N0)
    if (2 * s.Delta0).denominator != 1:
        out.append("2 Delta0 = %s is not an integer: the engine reads it with atol [TW-E]" % (2 * s.Delta0))
    nmin = 6 + 2 * s.R1 + 2 * s.R2
    if N0 < nmin:
        out.append("N0 = %d < 6 + 2R1 + 2R2 = %d: the engine's index lists overrun (F7; the margin 2 ASSUMED) [TII-P4]"
                   % (N0, nmin))
    if _real_coupling(g) is None:
        out.append("the coupling %r is not a positive real rational: refused (the engine reads a real g) [TII-P4]" % (g,))
    n0in = N0 if k.get("N0in") is None else int(k["N0in"])
    if not 0 <= n0in <= N0:
        out.append("N0in = %d outside 0 .. N0 = %d [TII-P8]" % (n0in, N0))
    elif clists is not None:
        if len(clists) != 4 or any(len(x) != n0in + 1 for x in clists):
            out.append("the c-lists must be four lists of N0in + 1 = %d strings, got %r [TII-P4][TII-P8]"
                       % (n0in + 1, [len(x) for x in clists]))
        else:
            bad = []
            for (a, n) in L.gauge_zeros(s):
                if n <= n0in and not L._is_zero_value(clists[a - 1][n]):
                    bad.append("c_{%d,%d} = %s" % (a, n, str(clists[a - 1][n])[:30]))
            if bad:
                out.append("the start violates the row-4 gauge zeros %s: %s [TII-P4]"
                           % (["c_{%d,%d}" % x for x in L.gauge_zeros(s)], bad))
    return out


def dstr(d):
    """A Decimal as a string with all its digits, d.ddd...e<exponent> ("0" for zero)."""
    d = Decimal(d)
    if d == 0:
        return "0"
    sign, digits, exp = d.as_tuple()
    ds = "".join(str(x) for x in digits)
    e10 = exp + len(ds) - 1
    return ("-" if sign else "") + ds[0] + ("." + ds[1:] if len(ds) > 1 else "") + "e" + str(e10)


def nstr(x):
    """A real number read from the output as a string (an integer as an integer, a rational number as p/q)."""
    if isinstance(x, Fraction):
        return str(x.numerator) if x.denominator == 1 else "%d/%d" % (x.numerator, x.denominator)
    if isinstance(x, M.MReal):
        return dstr(x.value)
    raise TypeError("not a real number: %r" % (x,))


def cpair(x):
    return [nstr(M.real_part(x)), nstr(M.imag_part(x))]


def resolve_start(start, state, g, knobs):
    """The starting values as (gamma, [c1, c2, c3, c4] as strings, a dict on their origin). start: {"gamma": .., "c":
    ..} (strings, as they are), {"record": path or dict} (the solution of an earlier call), {"bank": path, "g": "p/q"}
    (a point of a text bank) or {"seed": path} (the perturbative solution at g); a string is a path, whose kind is
    read off its ending and content."""
    s = L.as_state(state)
    k = full_knobs(knobs, s)
    N0, prec = int(k["N0"]), int(k["prec"])
    N0 = N0 if k.get("N0in") is None else int(k["N0in"])
    if isinstance(start, str):
        if start.endswith(".json"):
            with open(start) as fh:
                obj = json.load(fh)
            if "argv" in obj:
                start = {"record": obj}
            elif str(obj.get("schema", "")).startswith("typeII_seed_export"):
                start = {"seed": start}
            else:
                start = obj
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
                    padded=info["padded"], dropped=info["dropped"], Delta_im=info["Delta_im"],
                    delta_mode=info["delta_mode"], residual=info["residual"],
                    bank_im_over_re=info["bank_im_over_re"],
                    bank_values=M.to_mma(bank["values"].get(gb)) if gb in bank["values"] else None,
                    bank_error=M.to_mma(bank["error"].get(gb)) if gb in bank["error"] else None)
        return res[0], [res[1], res[2], res[3], res[4]], meta
    if "seed" in start:
        import typeII_seed as SD
        try:
            sd = SD.load_seed(start["seed"])
        except ValueError as exc:
            raise GuardError(["the seed export %s: %s [TW-R3]" % (start["seed"], exc)])
        v = SD.from_pert(sd, Fraction(g), N0, prec)
        gam, rows = v.to_engine(prec)
        meta = dict(kind="seed", path=os.path.abspath(start["seed"]), sha256=sd.sha256, route=v.route,
                    seed_source_sha256=sd.source_sha256, g=str(Fraction(g)), N0=N0)
        return gam, rows, meta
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


def build_argv(binary, state, g, knobs, gamma_str, clists, engine=None, s4=None, seeds_dir=None):
    """The command line of a call, checked first (GuardError when a check fails); s4: None for the value of the
    state."""
    s = L.as_state(state)
    k = full_knobs(knobs, s)
    msgs = guard_messages(s, g, k, clists)
    try:
        s4v, _note = resolve_s4(s, s4, seeds_dir)
    except GuardError as exc:
        msgs.extend(exc.messages)
        s4v = None
    if msgs:
        raise GuardError(msgs)
    resolve_engine(engine, binary)
    argv = [binary, str(k["prec"]), str(k["N0"]), str(k["NCb"]), str(k["NI"]), str(k["lc"]), str(k["DH"]),
            str(k["precssf"]), str(k["precDelta"]), str(k["maxiter"]), str(s.S0), str(s.R1), str(s.R2),
            str(int(2 * s.Delta0)), str(k["mult"]), str(k["multnew"]), L.g_string(_real_coupling(g), int(k["prec"])),
            gamma_str]
    for lst in clists:
        argv.extend(lst)
    argv.append("%d" % s4v)
    return argv


PARSE_TIMEOUT_S = 120.0


class EngineOutputError(ValueError):
    """The output of the program cannot be read as a result, holds a number out of range, or took too long to read;
    run_point records it as a failure (exit code 3)."""


class ParseTimeout(EngineOutputError):
    pass


def _out_of_range(x):
    """The first number in the output whose decimal exponent exceeds MAX_ABS_EXPONENT of mma_text, or None."""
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
    """fn(arg) with a limit of timeout_s seconds of wall time (none when it is 0 or None); ParseTimeout beyond it. In
    the main thread a timer interrupts the call, in another thread the call is abandoned."""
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
    """The output of the program as a dict of strings (the entries of the record in the module docstring); every
    failure to read it is an EngineOutputError."""
    try:
        return _parse_engine_output(text)
    except EngineOutputError:
        raise
    except (ValueError, ArithmeticError, RecursionError, MemoryError, TypeError, KeyError, IndexError) as exc:
        raise EngineOutputError("%s: %s" % (type(exc).__name__, exc))


def set_parse_timeout(seconds):
    """Set the time limit for reading an output, in seconds (the option --parse-timeout)."""
    global PARSE_TIMEOUT_S
    PARSE_TIMEOUT_S = float(seconds)


def parse_guarded(text, timeout_s=None):
    """parse_engine_output with the time limit timeout_s (default PARSE_TIMEOUT_S)."""
    return call_with_timeout(parse_engine_output, text, PARSE_TIMEOUT_S if timeout_s is None else timeout_s)


def _parse_engine_output(text):
    n_tc = len(re.findall(r",\s*\}", text))
    if n_tc != 1:
        raise EngineOutputError("the output holds %d trailing-comma lists ',}' (the Type II output has exactly one, in the "
                                "labels) [TII-P5]" % n_tc)
    text = re.sub(r",(\s*)\}", r",\1Null}", text, count=1)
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
    if len(labels) != 2 or len(labels[0]) != 6 or not isinstance(labels[0][5], M.Sym) or labels[0][5].name != "Null":
        raise ValueError("unexpected labels %r (want {{2Delta0,S0,R1,R2,s4,Null},{mult,multnew}}) [TII-P5]" % (labels,))
    out = dict(errorcode=int(err), g_engine=nstr(M.real_part(gg)), g_engine_im=nstr(M.imag_part(gg)),
               labels=dict(twoDelta0=int(labels[0][0]), S0=int(labels[0][1]), R1=int(labels[0][2]),
                           R2=int(labels[0][3]), s4=int(labels[0][4]), mult=int(labels[1][0]),
                           multnew=int(labels[1][1])),
               gamma=nstr(M.real_part(gam)), gamma_im=nstr(M.imag_part(gam)),
               c=[[cpair(x) for x in row] for row in (c1, c2, c3, c4)],
               diagnostics={n: nstr(v) for n, v in zip(DIAG_NAMES, diag)},
               q_shift_dev=[nstr(x) for x in devs], glue_dev=[nstr(x) for x in devg])
    out["iterations"] = int(Fraction(out["diagnostics"]["iterations"]))
    if not len(out["q_shift_dev"]) == len(out["glue_dev"]) == out["iterations"] + 1:
        raise EngineOutputError("per-iteration lists of %d and %d entries for %d iterations (want it + 1 each) [TW-D]"
                                % (len(out["q_shift_dev"]), len(out["glue_dev"]), out["iterations"]))
    return out


def convergence_verdict(rec):
    """"errorcode0", "quirk" or None for a record, by the bars precssf and precDelta of its own parameters (module
    docstring)."""
    if rec.get("errorcode") is None:
        return None
    if rec["errorcode"] == 0:
        return "errorcode0"
    k = rec.get("knobs") or {}
    d = rec.get("diagnostics") or {}
    try:
        if int(rec.get("iterations")) != int(k["maxiter"]):
            return None
        ok = (Decimal(d["E_norm2"]) < Decimal(10) ** (-int(k["precssf"]))
              and abs(Decimal(d["dDelta"])) < Decimal(10) ** (-int(k["precDelta"])))
    except (KeyError, TypeError, ValueError, ArithmeticError):
        return None
    return "quirk" if ok else None


def output_residual(rec):
    """Per row, the largest value of the part that should vanish (imaginary for the rows 1, 2, real for the rows 3, 4)
    over the largest value of the other part, for n >= 1, as strings."""
    out = {}
    for a in (1, 2, 3, 4):
        kept, lost = Decimal(0), Decimal(0)
        for re_s, im_s in (rec.get("c") or [[], [], [], []])[a - 1][1:]:
            re_, im_ = Decimal(re_s if "/" not in re_s else str(Fraction(re_s))), Decimal(im_s if "/" not in im_s else
                                                                                          str(Fraction(im_s)))
            p, q = (re_, im_) if a in (1, 2) else (im_, re_)
            kept, lost = max(kept, abs(p)), max(lost, abs(q))
        out[str(a)] = L._rel(lost, kept)
    return out


def _run_child(argv, stdout_path, stderr_path, timeout_s):
    """Run argv without a shell, killed after timeout_s seconds: (return code, wall time in s, largest memory in MB,
    True when the time limit was reached)."""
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


def run_point(state, g, knobs, start, binary=None, timeout_s=14400, out_json=None, verbose=False, engine=None, s4=None,
              seeds_dir=None):
    """One call of the program for `state` at the coupling g with the parameters knobs, from `start` (resolve_start);
    returns the record (module docstring) and writes it to out_json. binary, engine: the program file and the build;
    timeout_s: the time limit; s4, seeds_dir: as in resolve_s4. A refused call returns a record with exit 7 and the
    reasons under "guard"."""
    s = L.as_state(state)
    k = full_knobs(knobs, s)
    binary = os.path.abspath(binary or default_binary(engine))
    gf = _real_coupling(g)
    gstr = str(gf) if gf is not None else str(g)
    rec = dict(state=s.name, qsc_type="II", g=gstr, knobs=k, lc_in=k["lc"], binary=binary, hostname=socket.gethostname(),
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
        base = os.path.join(os.getcwd(), "typeII_point_%s_%s" % (s.name, gstr.replace("/", "by")))
    stdout_path, stderr_path = base + ".stdout.txt", base + ".stderr.txt"
    rec["stdout_path"] = stdout_path
    if not ok:
        rec.update(exit=EXIT_FAILURE, reason="engine source SHA-256 mismatch: %s" % sha)
        return _finish(rec, out_json)
    if engine and beng in ENGINES and beng != engine:
        rec.update(exit=EXIT_FAILURE, reason="engine/binary mismatch: engine %s named, the binary %s is the %s engine"
                   % (engine, binary, beng))
        return _finish(rec, out_json)
    if beng not in ENGINES:
        msg = ("the binary %s (sha256 %s) is recorded for no engine of the table (no .sha256 beside it, no BUILD record) "
               "[TW-C]" % (binary, bsha))
        rec.update(exit=EXIT_GUARD, reason="GUARD " + msg, guard=[msg])
        return _finish(rec, out_json)
    try:
        if gf is None:
            raise GuardError(guard_messages(s, g, k))
        gamma_str, clists, meta = resolve_start(start, s, gf, k)
        rec["start"] = meta
        argv = build_argv(binary, s, gf, k, gamma_str, clists, engine=eng, s4=s4, seeds_dir=seeds_dir)
    except (GuardError, L.GaugeError) as exc:
        msgs = exc.messages if isinstance(exc, GuardError) else [str(exc)]
        rec.update(exit=EXIT_GUARD, reason="GUARD " + "; ".join(msgs), guard=msgs)
        return _finish(rec, out_json)
    rec["s4"] = int(argv[-1])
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
    rec["converged"] = convergence_verdict(rec)
    rec["out_residual"] = output_residual(rec)
    lab = parsed["labels"]
    rec["labels_ok"] = bool(lab["twoDelta0"] == int(2 * s.Delta0) and lab["S0"] == s.S0 and lab["R1"] == s.R1
                            and lab["R2"] == s.R2 and lab["s4"] == rec["s4"])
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
            ("converged", rec.get("converged")), ("gamma", rec.get("gamma")), ("Delta", rec.get("Delta")),
            ("E_norm2", (rec.get("diagnostics") or {}).get("E_norm2")),
            ("q_shift_dev_last", (rec.get("q_shift_dev") or [None])[-1]),
            ("glue_dev_last", (rec.get("glue_dev") or [None])[-1]),
            ("wall_s", rec.get("wall_s")), ("maxrss_mb", rec.get("maxrss_mb")), ("exit", rec.get("exit"))]
    return ["KV||%s||%s" % (a, b) for a, b in keys]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Run the Type II engine (TypeII_core.cpp) at one coupling.")
    ap.add_argument("--state", required=True)
    ap.add_argument("--engine", choices=sorted(ENGINES), default=DEFAULT_ENGINE, help="pinamp (TypeII_exec.out, the default), amp (TypeII_exec_amp.out) or pin0 (TypeII_exec_pin0.out) [TII-P1]")
    ap.add_argument("--g", required=True, help="exact coupling, e.g. 7/1000")
    for name in ("prec", "N0", "NCb", "NI", "lc", "DH", "precDelta", "precssf", "maxiter", "mult", "multnew", "N0in"):
        ap.add_argument("--" + name, type=int, default=None)
    ap.add_argument("--start", required=True, help="a record / engine-ready / seed-export JSON, or a bank .mx file")
    ap.add_argument("--start-g", default=None, help="bank coupling to start from (default: --g)")
    ap.add_argument("--binary", default=None)
    ap.add_argument("--seeds-dir", dest="seeds_dir", default=None, help="the seed exports (default <pkg>/data/perturbative/TypeII)")
    ap.add_argument("--timeout", type=float, default=14400.0)
    ap.add_argument("--parse-timeout", dest="parse_timeout", type=float, default=PARSE_TIMEOUT_S)
    ap.add_argument("--out", required=True, help="output JSON path")
    a = ap.parse_args(argv)
    set_parse_timeout(a.parse_timeout)
    knobs = {n: getattr(a, n) for n in ("prec", "N0", "NCb", "NI", "lc", "DH", "precDelta", "precssf", "maxiter",
                                         "mult", "multnew", "N0in")}
    start = a.start
    if not start.endswith(".json"):
        start = {"bank": a.start, "g": a.start_g or a.g}
    rec = run_point(a.state, a.g, knobs, start, a.binary, a.timeout, a.out, engine=a.engine, seeds_dir=a.seeds_dir)
    for line in kv_lines(rec):
        print(line)
    if rec.get("reason"):
        print("KV||reason||%s" % rec["reason"])
    if rec.get("converged"):
        return EXIT_CONVERGED
    return rec["exit"]


if __name__ == "__main__":
    sys.exit(main())
