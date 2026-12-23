# Date: 2026-12-23
# typeII_run_odd.py
# The driver of a Type II run for the two doublets whose perturbative series contains odd powers of the coupling g:
# it computes the doublet as a function of g, call by call, and stores the solutions.  Log lines carry short tags in
# square brackets; they label the rule of the driver that wrote the line.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeII_run_odd -- compute a doublet of Type II whose perturbative series contains odd powers of the coupling g.

  python3 typeII_run_odd.py --state <state> --engine pin0 --odd-export SERIES --start-file START --gmax p/q [options]

The two doublets with Delta0 = 4, S = 0, (R1,R2) = (0,1) and T = 4 (Delta04_S0_R10_R21_twist4_sol16 and ..._sol17) have an
expansion in all powers of g, the odd ones included.  This driver works as typeII_run.py, but it builds the starting values
from such a series (--odd-export), and it takes those of the first call from a file (--start-file).  It treats the failure
class P in another way (below), and it does not have the options --bank-max-.., --switch-.., --NI-reset-once and
--shift-max-inc of typeII_run.py.  The couplings are exact: 1/400, 91/800, 2.

The driver starts at g0 and goes up in g to gmax.  At each g it builds starting values, calls the program, tests the result,
stores it and chooses the next g.  It checks the truncation N0 as it goes and raises it when needed.  In the messages
"engine" is the program, "seed" the file with the perturbative data, "odd export" or "OddSeed" the series in all powers of g,
"bank" a stored solution, "walk" or "chain" the run in g, and "legacy" a start from a text bank.  Log lines carry short tags
in square brackets; they label the rule of the driver that wrote the line.

OPTIONS
  the run        --state (the State ID as in the file names), --g0 1/400, --dg 1/400 (the first step), --dg-max 1/50, --gmax,
                 --good 1/20 (also compute every multiple of it that a step crosses; 0 = off), --max-points
  the series     --odd-export FILE (data/perturbative/TypeII/perturbative_data_<state>.json)
  the first call --start-file FILE (data/start/TypeII/start_<state>_g1by400_N016.json)
  the program    --N0 16, --NCb 50, --NI 100, --DH 30, --prec 186, --precDelta 36, --precssf 64, --maxiter 8: its arguments
                 (README.md, section Execution); N0 must be even; NCb >= 36 and NI >= 100 (a lower value is raised)
                 --lc-rule offset|double|triple: the number of nodes N0 + max(10, max_a |mt_a| + 2), 2 N0 + 2 or 3 N0;
                 --lc n fixes it;  --timeout 14400 (seconds per call), --parse-timeout 120 (to read its output)
  the start      --inter-order 6, --thin-route probe|weak|in, --scan o1,o2,.., --pert-max 1/100; --weak-fixed is refused
                 together with --odd-export
  acceptance     --glue-accept 1e-8, --glue-drop 0, --glue-floor 1e-30
  N0             --probe-every 8, --probe-tol 1e-24, --probe-glue 1e-20
  NI             --shift-tol 32
  a text bank    --start-bank FILE, --start-g p/q, --start-rows 1
  files          --engine pinamp|amp|pin0 (core/TypeII_exec.out, core/TypeII_exec_amp.out or core/TypeII_exec_pin0.out; the
                 two doublets need pin0, which is not the default), --binary FILE, --pkg DIR (the root of this
                 sub-repository), --run-root DIR (default <pkg>/data/output/TypeII)
  --resume       continue an existing run from its status.json (a new run folder starts from the options)
  --dry-run      make the checks and print the next start and the arguments; no call, nothing written
  --gauge-map    off is the only value

THE INPUT.  Three files belong to a doublet:
  data/start/TypeII/perturbative_data_<state>.json is a short file with the labels of the state, the gauge zeros, s4, the
    terms of Delta up to g^4 and the terms a[0] to a[4] of the gluing amplitude; its list of the coefficients cg is empty.
    The driver finds it by its name, opens it first and checks it against the State ID.
  The file of --odd-export holds the series of Delta and of the coefficients c[a,k] in all powers of g (class OddSeed of
    typeII_seed_odd).  It is given at every start of the driver.
  The file of --start-file holds a coupling g, the starting value gamma of Delta - Delta0 and the four rows c of starting
    coefficients, as the strings that the program takes as its arguments.  In the files of data/start/TypeII these values are
    the terms of the series without free symbols (below), evaluated at g = 1/400.

THE FIRST CALL.  The fifth order of the series still contains free symbols, constants that are not determined, and the
driver has no rule that evaluates such a series as a starting vector: FromPert, the first start of the other doublets, is
refused for it.  The first call of a run without stored solutions is therefore made from the values of the start file,
digit for digit.  The state, the coupling (it must be --g0), the truncation (it must be --N0) and the gauge zeros of the
file are checked first.  A run has one start file, whose path, SHA-256, g and N0 are kept in status.json.  When the driver
is started again, it accepts the same file only, and once a solution is stored the file may also be left out.  A start file
is refused for a run that began without one (exit 1).  When the first call fails, and what follows for the classes S and P
below does not help, the run stops (exit 5): the driver tries no smaller coupling.

EVERY LATER START at (g, N0) is built from the stored solutions at the same N0, the pool, and from the series
(typeII_seed_odd.best_start).  All extrapolations are in g, where those of typeII_run.py are in g^2.
  At least inter-order points: InterpolateIn, the extrapolation in g through the inter-order nearest ones, each coefficient
  divided by its leading power of g.  This is the power of the lowest term of the series whose coefficient is a nonzero
  number; for a c[a,k] without such a term it is one power above the lowest one of its expansion.  With --scan every order
  listed is built and tried, and the best one is taken.
  Fewer points: InterpolateIn and InterpolateWeak are both built; a call with maxiter 0 gives |E|^2 at each, and the smaller
  one starts.  InterpolateWeak keeps the terms of the series whose coefficients are numbers.  Its unknowns are the orders
  that the series does not contain and those whose coefficients depend on a free symbol; as many of the lowest ones as there
  are points are fitted, for each c[a,k] and for Delta.  A c[a,k] of which the series holds no term is extrapolated as by
  InterpolateIn.  --thin-route weak or in takes one of the two starts directly.
  Empty pool: InterpolateIn through the solutions at lower N0 when g >= pert-max; otherwise the run stops (exit 7).

ACCEPTANCE.  A result is stored when
  - the program met its two bars, |E|^2 < 10^-precssf and |change of Delta| < 10^-precDelta (error code 0, or "quirk": both
    bars met in the last allowed iteration, where the program returns the error code 1), and
  - the gluing deviation of the last iteration (the last entry of glue_dev) is below --glue-accept; with --glue-drop d > 0
    it must also have fallen by d decades since the start or lie below --glue-floor.

THE STEP.  After three consecutive solutions with at most 3 iterations dg is doubled, up to --dg-max.  A result that is not
accepted is classified, and the line FAILURE CLASS gives the letter:
  S  the change of Delta is below 1e-12 but above its bar: the same g is continued once from the values reached;
  P  the change of Delta met its bar and |E|^2 did not: when the rule for NI below raises NI, the same g is computed once
     more from the values reached; otherwise it is computed at N0 + 2 from them, and when that result is accepted N0 is
     raised;
  G  the gluing deviation is too large;  H  every other failure, among them a failure of the program and the time limit.
After G and H, and when S or P ends without a solution, dg is halved and the next g is the last stored one plus the new dg.
Four consecutive failures stop the run (exit 5).  A failed multiple of --good is tried once more after the next solution and
is then listed in status.json (good_gaps).

THE TRUNCATION.  The program needs an even N0, so N0 moves in steps of 2.  Every --probe-every steps, and at every step
whose gluing deviation exceeds --probe-glue, the same g is computed at N0 + 2 from the stored vector padded with zeros, with
the NI and NCb of that solution (a "probe").  When |Delta(N0 + 2) - Delta(N0)| > --probe-tol, N0 is raised: the inter-order
nearest lower points are recomputed at N0 + 2 (the "ladder"; a point already stored there is not repeated), and the run goes
on at N0 + 2.  A ladder point that fails stops the run (exit 5); a probe that fails changes nothing.

NI.  After a step whose result is stored, with s = log10 of the last entry of q_shift_dev (the difference between the Q_i
computed with NI and with NI - 1 steps of the pull-down): when s > -shift-tol, NI grows by (s + shift-tol)/0.4 rounded up to
an even number, from the next step in g on.  NCb is not changed.

A START FROM A TEXT BANK (--start-bank, --start-g, --start-rows) follows the rules given in typeII_run.py.  It excludes
--start-file, and a new run with --odd-export cannot begin in this way.

FILES in the run folder <run root>/<state>:
  data/bank_<state>_N0<n>.jsonl    the solutions at the truncation n (typeII_db.py)
  logs/<state>_run.log             one line per decision; the lines ARGV hold the arguments of every call
  logs/<state>_g<p>o<q>_N0<n>*     of each call the record (.json, typeII_point.py), the raw output (.log) and the lines
                       written to standard error (.stderr.txt).  The suffix names the purpose of the call: none for a step in
                       g, _good, _probe, _lad (ladder), _cont (class S), _shift (class P), _scan<o>, _thinweak<o> and
                       _thinin<o> (starts with maxiter 0), _probe_lg (the probe of the first call from a text bank), _r<k>
                       for a repetition
  state/status.json    the next g, dg, N0, NI, NCb, the counts, the options and the last results; --resume reads it
  state/STOPPED        the reasons for which the run stopped.  While it exists no call is made: remove it, after a review, to
                       continue.  Write it by hand to stop a run before its next call.
  state/lock           "host pid job" of the driver that runs

THE LOCK.  One driver per run folder.  A lock whose slurm job is running ends the new driver with exit 0; a live process on
this host, or a job that slurm lists in another state, with exit 1.  The lock of this same job (after a requeue) is replaced.
The lock of a job that has ended is taken over, and the old file is kept as state/lock.stale_<time>.  The driver asks squeue
and scontrol, sacct where it answers, and sinfo for the host of the lock: it does not take over while the job is completing,
after a node failure, or when the host does not respond, because processes of the job may still run there.  It then asks again
every 10 s for up to 120 s and leaves with exit 1.

A signal (TERM, INT, HUP) kills the call in progress and releases the lock, and the driver leaves with 128 + the number of the
signal.  A job killed after a solution was stored continues behind it: the solution is not computed again.

EXIT CODES
  0  g has passed --gmax (STOPPED is written), --max-points is reached, another job runs this state, or a dry run
  1  setup error, a lock that is not taken over, no short file in data/start/TypeII, a start file that is refused, or
     --odd-export without --start-file in a run that has no stored solution
  4  STOPPED exists
  5  the run stalled: four consecutive failures, a failed ladder point, or a failed first call from the start file or from a
     text bank (STOPPED)
  7  refused: an odd N0 or N0 < 6 + 2R1 + 2R2, another s4 than (-1)^(S0+1), a hash of the source or of the program that is
     not the recorded one, a series that is not valid for the state, a violation of the gauge zeros by a result, a start from
     an empty pool with --odd-export, or a first call from a text bank that ends at another Delta
"""
from __future__ import print_function

import argparse
import datetime
import errno
import hashlib
import json
import math
import os
import signal
import socket
import subprocess
import sys
import time
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import typeII_layout as L
import typeII_point as P
import typeII_seed as S
import typeII_db as DBM
import mma_text as M

PROD = os.path.dirname(os.path.dirname(HERE))
NCB_FLOOR, NI_FLOOR = 36, 100
LC_RULES = ("offset", "double", "triple")
EXIT_DONE, EXIT_SETUP, EXIT_STOPPED, EXIT_STALLED, EXIT_GUARD = 0, 1, 4, 5, 7


class Stop(Exception):
    def __init__(self, code, msg, write_stopped=False):
        Exception.__init__(self, msg)
        self.code, self.msg, self.write_stopped = code, msg, write_stopped


def now():
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def fstr(x):
    return S.frac_str(x)


def ftag(g):
    g = Fraction(g)
    return "g%do%d" % (g.numerator, g.denominator)


def _start_rows(x):
    """The type of --start-rows: an integer K >= 1, else an error of argparse."""
    try:
        k = int(x)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError("--start-rows %r: an integer >= 1 [LR-1]" % (x,))
    if k < 1:
        raise argparse.ArgumentTypeError("--start-rows %r: an integer >= 1 (1 = the start row alone) [LR-1]" % (x,))
    return k


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description="Type II walk driver (one state, one engine call at a time) [TII-R1]")
    F = Fraction
    ap.add_argument("--state", required=True)
    ap.add_argument("--g0", type=F, default=F(1, 400))
    ap.add_argument("--dg", type=F, default=F(1, 400))
    ap.add_argument("--gmax", type=F, required=True)
    ap.add_argument("--dg-max", dest="dg_max", type=F, default=F(1, 50))
    ap.add_argument("--good", type=F, default=F(1, 20), help="also compute every multiple crossed (0 = off)")
    ap.add_argument("--N0", type=int, default=None, help="the starting N0, EVEN (default 16 [TII-R9]; [LC-R54] with "
                                                         "--start-bank the legacy point's cutP [TII-R6], an explicit "
                                                         "--N0 must equal it)")
    ap.add_argument("--prec", type=int, default=186)
    ap.add_argument("--NCb", type=int, default=50, help="Type II unit (every power of 1/u); floor %d [TII-R5]" % NCB_FLOOR)
    ap.add_argument("--NI", type=int, default=100, help="floor %d [TII-R5]" % NI_FLOOR)
    ap.add_argument("--lc", type=int, default=0, help="0 = the rule of --lc-rule at the call's N0; > 0 a fixed value [TII-R7]")
    ap.add_argument("--lc-rule", dest="lc_rule", choices=LC_RULES, default="offset",
                    help="offset: N0 + max(10, max|mt_a| + 2) (default); double: 2 N0 + 2; triple: 3 N0 [TII-R7]")
    ap.add_argument("--DH", type=int, default=30)
    ap.add_argument("--precDelta", type=int, default=36)
    ap.add_argument("--precssf", type=int, default=64)
    ap.add_argument("--shift-tol", dest="shift_tol", type=int, default=32)
    ap.add_argument("--maxiter", type=int, default=8)
    ap.add_argument("--pert-max", dest="pert_max", type=F, default=F(1, 100))
    ap.add_argument("--inter-order", dest="inter_order", type=int, default=6)
    ap.add_argument("--scan", default="off", help="off | a comma list of extrapolation orders")
    ap.add_argument("--probe-every", dest="probe_every", type=int, default=8, help="0 = no probes")
    ap.add_argument("--probe-tol", dest="probe_tol", type=Decimal, default=Decimal("1e-24"))
    ap.add_argument("--probe-glue", dest="probe_glue", type=Decimal, default=Decimal("1e-20"),
                    help="a WALK bank whose final raw |glue_dev[-1]| [TII-R4] exceeds this gets the "
                         "same-g probe at N0+2 [TII-R3] at once, regardless of --probe-every (default 1e-20; a value >= "
                         "--glue-accept never triggers)")
    ap.add_argument("--timeout", type=float, default=14400.0, help="seconds per engine call (default 14400 [TII-R9])")
    ap.add_argument("--parse-timeout", dest="parse_timeout", type=float, default=P.PARSE_TIMEOUT_S,
                    help="seconds allowed to parse one engine output (default 120, ASSUMED; 0 = no guard)")
    ap.add_argument("--binary", default=None)
    ap.add_argument("--engine", choices=sorted(P.ENGINES), default=P.DEFAULT_ENGINE,
                    help="pinamp (TypeII_exec.out, the default), amp (TypeII_exec_amp.out) or pin0 (TypeII_exec_pin0.out) [TII-R2]")
    ap.add_argument("--pkg", default=PROD, help="the package root (core/, data/start/TypeII/, data/output/TypeII/<state>/ run folders)")
    ap.add_argument("--run-root", dest="run_root", default=None,
                    help="the parent of the run folder <run-root>/<state> (default: <pkg>/data/output/TypeII; gate walks use a separate one)")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--dry-run", dest="dry_run", action="store_true")
    ap.add_argument("--gauge-map", dest="gauge_map", choices=("off",), default="off",
                    help="off only: no row-3 map for the Type II engine [TII-R2]")
    ap.add_argument("--max-points", dest="max_points", type=int, default=10 ** 6,
                    help="stop (exit 0) once this many walk + good banks exist in the run's counts")
    ap.add_argument("--weak-fixed", dest="weak_fixed", action="store_true",
                    help="InterpolateWeak keeps the symbolic seed coefficients at their FromPert value (the earlier "
                         "port; default: their orders are fit unknowns, the legacy-faithful set)")
    ap.add_argument("--glue-accept", dest="glue_accept", type=Decimal, default=Decimal("1e-8"),
                    help="bank only if the final raw |glue_dev[-1]| < this [TII-R4] (default 1e-8, the Type I bar)")
    ap.add_argument("--glue-drop", dest="glue_drop", type=float, default=0.0,
                    help="... and |glue_dev| fell by at least this many decades from the start; 0 = no drop "
                         "requirement (default since LC-R37 2026-10-04: it refused good records whose start already "
                         "sat at its glue floor; the earlier gate was 6) ...")
    ap.add_argument("--glue-floor", dest="glue_floor", type=Decimal, default=Decimal("1e-30"),
                    help="... or the final raw glue is below this (default 1e-30) [TII-R4]")
    ap.add_argument("--thin-route", dest="thin_route", choices=("weak", "in", "probe"), default="probe",
                    help="thin same-N0 pool (1 <= #pool < inter-order), any g: probe = build InterpolateWeak and "
                         "InterpolateIn at order #pool, a maxiter-0 engine probe each, the smaller E0 starts (ties -> "
                         "weak); weak | in = that route only, no probes (experiments)")
    ap.add_argument("--start-bank", dest="start_bank", default=None,
                    help="[LC-R54] a Type II bank numerical_data_<state>[_row4].mx in the engine's gauge [TII-R6]: the chain's first engine call is at "
                         "--start-g from its point params[g] (route LegacyBank, N0 = cutP), then the standard walk; "
                         "refused on a chain that already has bank rows")
    ap.add_argument("--start-g", dest="start_g", type=F, default=None,
                    help="[LC-R54] the coupling p/q of the legacy bank point (an exact key of the bank's params)")
    ap.add_argument("--start-rows", dest="start_rows", type=_start_rows, default=1,
                    help="[LR-1] K: with --start-bank, the K - 1 nearest lower rows of the bank with the start row's "
                         "cutP join the start pool as unbanked legacy-pool points (default 1 = the start row alone)")
    ap.add_argument("--odd-export", dest="odd_export", default=None,
                    help="[OS-5] an odd-powers export (schema typeII_oddseries_export/1) of this state: the walk's seed is "
                         "typeII_seed_odd.OddSeed(E) and every start is interpolated in g with its leading powers (default off: "
                         "the seed export of --pkg, the frozen rule)")
    ap.add_argument("--start-file", dest="start_file", default=None,
                    help="[OS-6] an engine-ready start file {g, gamma, c} (see run/README.md): the first engine call of a chain "
                         "without bank rows is made from its strings verbatim at its g (= --g0) and N0 (= --N0), route StartFile; "
                         "refused on a chain that has bank rows and no start-file record (default off)")
    a = ap.parse_args(argv)
    a.scan = [] if a.scan in ("off", "", "0") else [int(x) for x in a.scan.split(",")]
    a.N0_given = a.N0 is not None
    if a.N0 is None:
        a.N0 = 16
    return a


SLURM_QUERY_TIMEOUT_S = 60
SCONTROL_ENDED = ("TIMEOUT", "CANCELLED", "COMPLETED", "FAILED", "OUT_OF_MEMORY")
ENDED_STATES = ("COMPLETED", "TIMEOUT", "CANCELLED", "FAILED", "OUT_OF_MEMORY")
HAND_RECIPE = "Inspect the run log, then move the lock aside by hand (see run/README.md)"
LOCK_RETRY_EVERY_S = 10
LOCK_RETRY_MAX_S = 120


def _lock_sleep(seconds):
    """The wait between two rounds of questions about the job of a lock."""
    time.sleep(max(0.0, seconds))


def _slurm_query(cmd):
    """(return code, stdout, stderr) of one slurm command; the return code is None without an answer (no such command,
    or none within SLURM_QUERY_TIMEOUT_S)."""
    try:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    except OSError as exc:
        return None, "", "cannot run %s: %s" % (cmd[0], exc)
    try:
        out, err = p.communicate(timeout=SLURM_QUERY_TIMEOUT_S)
    except subprocess.TimeoutExpired:
        p.kill()
        p.communicate()
        return None, "", "%s: no answer in %s s" % (cmd[0], SLURM_QUERY_TIMEOUT_S)
    return p.returncode, out.decode("ascii", "replace"), err.decode("ascii", "replace")


def _squeue_answer(job):
    """What squeue says about a job, as (answered, state, note); state "" means that squeue does not list it. No
    answer: no command, a time-out, or an error other than "Invalid job id"."""
    rc, out, err = _slurm_query(["squeue", "-h", "-j", str(job), "-o", "%T"])
    if rc is None:
        return False, None, err
    lines = [x.strip() for x in out.splitlines() if x.strip()]
    if rc == 0:
        return True, (lines[0] if lines else ""), ("lists it %s" % lines[0] if lines else "not listed")
    if "invalid job id" in (out + " " + err).lower():
        return True, "", "not listed (Invalid job id)"
    return False, None, "squeue rc %d: %s" % (rc, " ".join((err or out).split())[:200])


def _scontrol_answer(job):
    """What `scontrol show job` says about a job, as (answered, JobState, nodes, note). An unknown job id counts as an
    answer with state None: slurm forgets a job some minutes after its end."""
    rc, out, err = _slurm_query(["scontrol", "show", "job", "-o", str(job)])
    if rc is None:
        return False, None, None, err
    if rc != 0:
        if "invalid job id" in (out + " " + err).lower():
            return True, None, None, "no slurmctld record (scontrol: Invalid job id)"
        return False, None, None, "scontrol rc %d: %s" % (rc, " ".join((err or out).split())[:200])
    want = "JobId=%s" % job
    for line in out.splitlines():
        toks = line.split()
        if want in toks:
            kv = dict(t.split("=", 1) for t in toks if "=" in t)
            state = next((t.split("=", 1)[1] for t in toks if t.startswith("JobState=")), "")
            if state:
                nodes = kv.get("NodeList") or kv.get("BatchHost") or "?"
                return True, state, nodes, "scontrol JobState=%s" % state
    return False, None, None, "scontrol rc 0 without a JobState for job %s: %s" % (
        job, " ".join((out + " " + err).split())[:200])


def _sacct_answer(job):
    """What sacct says about a job, as (answered, verdict, nodes, note) with the verdict "node_fail", "ended",
    "not_ended" or "no_record". Its answer can only prevent a takeover; without an answer it is ignored."""
    rc, out, err = _slurm_query(["sacct", "-j", str(job), "-o", "State,NodeList", "-X", "-n", "-P"])
    if rc is None:
        return False, None, None, err
    if rc != 0:
        return False, None, None, "sacct rc %d: %s" % (rc, " ".join((err or out).split())[:200])
    rows = [x.strip() for x in out.splitlines() if x.strip()]
    if not rows:
        if err.strip():
            return False, None, None, "sacct rc 0, no line, stderr: %s" % " ".join(err.split())[:200]
        return True, "no_record", None, "sacct: no record"
    fields = [r.split("|") for r in rows]
    states = [(f[0].split() or [""])[0].rstrip("+") for f in fields]
    nodes = ",".join(sorted(set(f[1] for f in fields if len(f) > 1 and f[1]))) or "?"
    shown = "sacct " + " / ".join(f[0] for f in fields)
    if "NODE_FAIL" in states:
        return True, "node_fail", nodes, shown
    if all(s in ENDED_STATES for s in states):
        return True, "ended", nodes, shown
    return True, "not_ended", nodes, shown


NODE_REFUSING = ("down", "fail", "failing")
NODE_DEAD_QUERY = ("sinfo", "-h", "-d", "-N", "-n", "<node>", "-o", "%n %T")


def _node_answer(node):
    """(answered, state) of a host from sinfo; a trailing "*" in the state means that the host does not respond."""
    rc, out, err = _slurm_query(["sinfo", "-h", "-o", "%T", "-n", str(node)])
    if rc is None or rc != 0:
        return False, " ".join((err or out).split())[:200]
    lines = [x.strip() for x in out.splitlines() if x.strip()]
    return (True, lines[0]) if lines else (False, "sinfo: no line for %s" % node)


def _node_dead(node):
    """(answered, listed, text): whether sinfo lists the host among the nodes that do not respond (sinfo --dead)."""
    rc, out, err = _slurm_query([str(node) if x == "<node>" else x for x in NODE_DEAD_QUERY])
    if rc is None or rc != 0:
        return False, False, " ".join((err or out).split())[:200]
    rows = [x.strip() for x in out.splitlines() if x.strip()]
    mine = [x for x in rows if x.split()[0] == str(node)]
    if mine:
        return True, True, mine[0]
    if rows:
        return False, False, "sinfo --dead answered without %s: %s" % (node, " | ".join(rows)[:200])
    return True, False, ""


def _node_status(node):
    """(kind, note, raw answer) of the host of a lock: "refuses" when it is down, failing or does not respond,
    "responds", or "silent" when sinfo does not answer."""
    nd_ok, nd = _node_answer(node)
    if not nd_ok:
        return "silent", "node %s: sinfo not answering, ignored (%s)" % (node, nd), nd
    if nd.endswith("*") or nd in NODE_REFUSING:
        return "refuses", "node %s is %s (its processes may live)" % (node, nd), nd
    dd_ok, listed, dd = _node_dead(node)
    if dd_ok and listed:
        return ("refuses", "node %s is %s (its processes may live) - not responding (sinfo --dead: %s)" % (node, nd, dd),
                dd)
    if dd_ok:
        return "responds", "node %s %s, responding (sinfo --dead: no line)" % (node, nd), nd
    return "silent", "node %s %s; the dead-set query: sinfo not answering, ignored (%s)" % (node, nd, dd), dd


def _node_check(node, sticky=None):
    """(True when the host of a lock forbids the takeover, note). sticky: the set of the hosts that were refused
    earlier in this wait; for them a missing answer refuses again."""
    kind, note, raw = _node_status(node)
    if kind == "refuses":
        if sticky is not None:
            sticky.add(node)
        return True, note
    if kind == "silent" and sticky is not None and node in sticky:
        return True, ("node %s: sinfo not answering after a refusal in this wait - the refusal stands [LP-P7] (%s)"
                      % (node, raw))
    if kind == "responds" and sticky is not None:
        sticky.discard(node)
    return False, note


def _judge_own_requeue(lock_host, host, sticky=None, info=None):
    """The verdict on a lock of this same job, left before a requeue, as (verdict, text, host at fault): "replace", or
    "wait" when the lock is of another host that _node_check refuses. info: a dict that receives the note on the
    host."""
    if lock_host == host:
        if info is not None:
            info["node"] = "node %s = this host, not asked (own requeue) [LC-R45 Q-B]" % host
        return "replace", "own requeue on this host", None
    refuses, note = _node_check(lock_host, sticky)
    if info is not None:
        info["node"] = note
    if refuses:
        return "wait", "own requeue, but %s" % note, lock_host
    return "replace", "own requeue, %s" % note, None


def _judge_lock_job(job, sq, host=None, self_host=None, sticky=None, info=None):
    """The verdict on the job of a lock from one round of questions (sq: the answer of squeue), as (verdict, text,
    nodes at fault): "running"; "refuse", listed in a state other than running or completing; "ended"; or "wait",
    everything that is not settled: completing, a node failure, no answer, a host that _node_check refuses. A lock of
    this host (self_host) is not checked with sinfo. sticky, info: as in _judge_own_requeue."""
    sq_ok, st, sq_note = sq
    if not sq_ok:
        return "wait", "squeue did not answer (%s)" % sq_note, None
    if st == "RUNNING":
        return "running", "squeue lists it RUNNING", None
    if st == "COMPLETING":
        return "wait", "squeue lists it COMPLETING", None
    if st:
        return "refuse", "squeue lists it %s" % st, None
    sc_ok, state, nodes, sc_note = _scontrol_answer(job)
    if not sc_ok:
        return "wait", "squeue %s, scontrol did not answer (%s)" % (sq_note, sc_note), None
    if state == "NODE_FAIL":
        return "wait", "squeue %s, %s on %s" % (sq_note, sc_note, nodes), nodes
    if state is not None and state not in SCONTROL_ENDED:
        return "wait", "squeue %s, %s" % (sq_note, sc_note), None
    sa_ok, sa_v, sa_nodes, sa_note = _sacct_answer(job)
    if sa_ok and sa_v == "node_fail":
        return "wait", "squeue %s, %s, but %s on %s" % (sq_note, sc_note, sa_note, sa_nodes), sa_nodes
    if sa_ok and sa_v == "not_ended":
        return "wait", "squeue %s, %s, but %s (not ended)" % (sq_note, sc_note, sa_note), None
    if host and self_host is not None and host == self_host:
        if info is not None:
            info["node"] = "node %s = this host, not asked (the pid test decides) [LP-P4]" % host
    elif host:
        refuses, nd_note = _node_check(host, sticky)
        if info is not None:
            info["node"] = nd_note
        if refuses:
            return "wait", "squeue %s, %s, but %s" % (sq_note, sc_note, nd_note), host
    return "ended", "%s, %s" % (sc_note, sa_note if sa_ok else "sacct not answering, ignored (%s)" % sa_note), None


def _utc_stamp():
    return datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%S")


def acquire_lock(path, log):
    host, pid, job = socket.gethostname(), os.getpid(), os.environ.get("SLURM_JOB_ID", "-") or "-"
    me = "%s %d %s" % (host, pid, job)
    tmp = path + ".tmp.%s.%d" % (host, pid)
    deadline = [None]
    sticky = set()
    for _ in range(3):
        moved = None
        if os.path.exists(path):
            try:
                txt = open(path).read()
                lh, lp, lj = txt.split()[:3]
            except (IOError, OSError, ValueError):
                time.sleep(1)
                continue
            own = lj != "-" and lj == job
            oinfo = {}
            if own:
                verdict, why, failed = _judge_own_requeue(lh, host, sticky, info=oinfo)
            else:
                sq = _squeue_answer(lj) if lj.isdigit() else (True, "", "not asked")
                if sq[1] == "RUNNING":
                    raise Stop(EXIT_DONE, "ANOTHER JOB RUNS THIS STATE (job %s on %s) - exiting 0" % (lj, lh))
                if lh == host and DBM._pid_alive(lp):
                    raise Stop(EXIT_SETUP, "LOCK %s: a driver is already running here (pid %s, job %s) - exiting 1"
                               % (path, lp, lj))
                if not lj.isdigit():
                    raise Stop(EXIT_SETUP, "STALE LOCK %s (host %s pid %s job %s: not a slurm job id) - not taken over "
                               "[LC-R45]. %s - exiting 1" % (path, lh, lp, lj, HAND_RECIPE))
                ninfo = {}
                verdict, why, failed = _judge_lock_job(lj, sq, lh, self_host=host, sticky=sticky, info=ninfo)
            t_start, waiting, changed = time.monotonic(), False, False
            while verdict == "wait":
                now = time.monotonic()
                if deadline[0] is None:
                    deadline[0] = now + LOCK_RETRY_MAX_S
                if not waiting:
                    log("LOCK wait [LC-R45]: job %s %s; re-asking every %g s for up to %g s"
                        % (lj, why, LOCK_RETRY_EVERY_S, max(0.0, round(deadline[0] - now, 3))))
                    waiting = True
                if now >= deadline[0]:
                    waited = now - t_start
                    log("LOCK wait [LC-R45]: job %s after %d s: still %s - exit 1" % (lj, round(waited), why))
                    advice = ("; node %s: check `sinfo -n %s`, then the hand recipe (see run/README.md)"
                              % (failed, failed)) if failed else ""
                    raise Stop(EXIT_SETUP, "LOCK %s: job %s (host %s pid %s): still %s after a wait of %d s (re-asked "
                               "every %g s, bound %g s) - not taken over [LC-R45]%s. %s - exiting 1"
                               % (path, lj, lh, lp, why, round(waited), LOCK_RETRY_EVERY_S, LOCK_RETRY_MAX_S, advice,
                                  HAND_RECIPE))
                _lock_sleep(min(LOCK_RETRY_EVERY_S, deadline[0] - now))
                try:
                    changed = open(path).read() != txt
                except (IOError, OSError):
                    changed = True
                if changed:
                    break
                if not own:
                    ninfo = {}
                verdict, why, failed = (_judge_own_requeue(lh, host, sticky, info=oinfo) if own else
                                        _judge_lock_job(lj, _squeue_answer(lj), lh, self_host=host, sticky=sticky,
                                                        info=ninfo))
            if waiting:
                log("LOCK wait [LC-R45]: job %s after %d s: %s" % (
                    lj, round(time.monotonic() - t_start),
                    "the lock changed meanwhile - next pass" if changed else
                    "ended (%s)" % why if verdict == "ended" else why))
            if changed:
                continue
            if own:
                with open(tmp, "w") as fh:
                    fh.write(me + "\n")
                os.rename(tmp, path)
                log("LOCK %s was left by this same job %s (host %s pid %s) before its requeue - taken over; node check: %s"
                    % (path, lj, lh, lp, oinfo.get("node", "not asked")))
                return me
            if verdict == "running":
                raise Stop(EXIT_DONE, "ANOTHER JOB RUNS THIS STATE (job %s on %s) - exiting 0" % (lj, lh))
            if verdict == "refuse":
                raise Stop(EXIT_SETUP, "LOCK %s: job %s (host %s pid %s): %s, not ended - not taken over [LC-R45] - "
                           "exiting 1" % (path, lj, lh, lp, why))
            taking = path + ".taking.%s.%d" % (host, pid)
            try:
                os.rename(path, taking)
            except OSError:
                continue
            try:
                got = open(taking).read()
            except (IOError, OSError):
                got = None
            if got != txt:
                try:
                    os.link(taking, path)
                except OSError:
                    race = ("LOCK race [LC-R45]: the lock moved aside was %r, not the stale %r, and could not be put back "
                            "(a lock exists again) - kept as %s; next pass" % ((got or "").strip(), txt.strip(), taking))
                    log(race)
                    stopfile = os.path.join(os.path.dirname(path), "STOPPED")
                    try:
                        with open(stopfile, "a") as fh:
                            fh.write("%s %s [LC-R45 (2): STOPPED on the refused put-back; rm only after review]\n"
                                     % (datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"), race))
                        log("STOPPED written: %s (the refused put-back, [LC-R45 (2)])" % stopfile)
                    except (IOError, OSError) as exc:
                        log("STOPPED could NOT be written (%s: %s) after the refused put-back [LC-R45 (2)] - review "
                            "by hand" % (stopfile, exc))
                    continue
                try:
                    os.remove(taking)
                except OSError:
                    pass
                log("LOCK race [LC-R45]: the lock moved aside was %r, not the stale %r - put back; next pass"
                    % ((got or "").strip(), txt.strip()))
                continue
            stale = stem = path + ".stale_" + _utc_stamp()
            for n in range(2, 100):
                try:
                    os.link(taking, stale)
                except OSError as exc:
                    if exc.errno == errno.EEXIST:
                        stale = "%s.%d" % (stem, n)
                        continue
                    stale = taking
                    break
                try:
                    os.remove(taking)
                except OSError:
                    pass
                break
            else:
                stale = taking
            moved = (stale, lj, why, lh, lp, ninfo.get("node", "not asked"))
        with open(tmp, "w") as fh:
            fh.write(me + "\n")
        try:
            os.link(tmp, path)
            if moved:
                log("STALE LOCK taken over (job %s: %s; host %s pid %s) - the old lock moved to %s [LC-R45]; node "
                    "check: %s" % (moved[1], moved[2], moved[3], moved[4], moved[0], moved[5]))
            return me
        except OSError:
            if os.path.exists(path) and open(path).read().strip() == me:
                return me
            if moved:
                log("STALE LOCK of job %s moved to %s, but another process created the lock first [LC-R45]"
                    % (moved[1], moved[0]))
        finally:
            try:
                os.remove(tmp)
            except OSError:
                pass
    raise Stop(EXIT_SETUP, "LOCK %s could not be acquired in 3 passes - exiting 1" % path)


def release_lock(path):
    try:
        if open(path).read().split()[:2] == [socket.gethostname(), str(os.getpid())]:
            os.remove(path)
    except (IOError, OSError, IndexError):
        pass


START_FILE_ROUTE = "StartFile"


class StartFileVec(S.Vec):
    """The vector of the start file: a Vec whose to_engine returns the strings of the file as they are (padded with zeros or
    cut to N0 + 1 per row), so that they reach the program unchanged."""

    def to_engine(self, prec):
        n = self.N0 + 1
        rows = [(list(r)[:n] + ["0"] * (n - len(list(r)[:n]))) for r in self.sf_rows]
        return self.sf_gamma, rows


def read_start_file(path, state, g0, N0, prec):
    """Read a start file and check it: (StartFileVec, record with path, sha256, g, N0, schema). ValueError when the file is
    of another kind, names no state or another one, has a coupling other than g0 or rows that do not fit N0;
    typeII_layout.GaugeError when it violates the gauge zeros."""
    with open(path) as fh:
        obj = json.load(fh)
    for k in ("bank", "seed", "record", "argv"):
        if k in obj:
            raise ValueError("the key %r: not an engine-ready start file" % k)
    if str(obj.get("schema", "")).startswith("typeII_seed_export"):
        raise ValueError("a seed export, not an engine-ready start file")
    if "gamma" not in obj or "c" not in obj or "g" not in obj or len(obj["c"]) != 4:
        raise ValueError("an engine-ready start file has g, gamma and the four rows c")
    st_file = (obj.get("provenance") or {}).get("state") or obj.get("state")
    if st_file is None:
        raise ValueError("the file names no state (neither provenance.state nor state) [OS-R2]")
    if st_file != state.name:
        raise ValueError("the file is the state %s, --state is %s" % (st_file, state.name))
    g = Fraction(str(obj["g"]))
    if g != Fraction(g0):
        raise ValueError("the file's g %s != --g0 %s" % (fstr(g), fstr(g0)))
    n0f = len(obj["c"][0]) - 1
    if any(len(r) != n0f + 1 for r in obj["c"]) or n0f != int(N0):
        raise ValueError("the file's rows hold N0 %d (lengths %s), --N0 is %d" % (n0f, [len(r) for r in obj["c"]], int(N0)))
    pairs = [[(str(x), "0") for x in obj["c"][0]], [(str(x), "0") for x in obj["c"][1]],
             [("0", str(x)) for x in obj["c"][2]], [("0", str(x)) for x in obj["c"][3]]]
    vec, info = L.engine_to_bank((str(obj["gamma"]), "0"), pairs, state, g, prec)
    v = StartFileVec.from_bank(state, vec, None, g=g)
    v.sf_gamma = str(obj["gamma"])
    v.sf_rows = [[str(x) for x in r] for r in obj["c"]]
    sha = P.sha256_file(path)
    v.route = dict(route=START_FILE_ROUTE, start_file=os.path.abspath(path), start_file_sha256=sha, g=fstr(g), N0=int(N0),
                   schema=obj.get("schema"))
    return v, dict(path=os.path.abspath(path), sha256=sha, g=fstr(g), N0=int(N0), schema=obj.get("schema"))


LEGACY_ROUTE = "LegacyBank"
LEGACY_G_RTOL = Decimal("1e-100")
LEGACY_DDELTA_FACTOR = Decimal(10)
LEGACY_DDELTA_FLOOR = Decimal("1e-30")
LEGACY_BAR_RULE = "max(%s x error, floor %s)" % (LEGACY_DDELTA_FACTOR, format(LEGACY_DDELTA_FLOOR, "g"))
LEGACY_BAR_RULE_LG1 = "max(%s x error, %s x |dDelta_probe|, floor %s)" % (LEGACY_DDELTA_FACTOR, LEGACY_DDELTA_FACTOR,
                                                                          format(LEGACY_DDELTA_FLOOR, "g"))
LEGACY_PROBE_SUFFIX = "_probe_lg"
LEGACY_PROBE_NOT_CONVERGED = "probe not converged"
LEGACY_NO_ERROR = "no error column: FINDING"


def legacy_error_value(bank, g):
    """The error that a text bank lists at g, as a positive Decimal, or None without a usable entry."""
    e = (bank.get("error") or {}).get(g)
    if not isinstance(e, (M.MReal, Fraction, int)) or isinstance(e, bool):
        return None
    try:
        d = M.dec(e, 60)
    except (TypeError, ValueError, ArithmeticError):
        return None
    return d if d > 0 else None


def legacy_ddelta_check(delta_engine, delta_legacy, error, ddelta_probe=None, probe_note=None):
    """The test of the first call from a text bank: |Delta_engine - Delta_legacy| <= max(10 x error, 10 x
    |dDelta_probe|, 1e-30), without the second term when there is no converged probe. Returns a dict with ok, the
    reason (why), the numbers compared, the bar, its terms and the name of the term that binds; without an error entry
    the test fails."""
    cx = L._ctx(400)
    out = dict(ok=False, why=None, Delta_engine=None, Delta_legacy=None, ddelta=None, error=None, bar=None,
               factor=str(LEGACY_DDELTA_FACTOR), floor=format(LEGACY_DDELTA_FLOOR, "g"), floored=None,
               term_error=None, term_probe=None, probe=None, probe_note=probe_note, rule=None, bar0=None,
               binds=None)
    try:
        dl = Decimal(delta_legacy)
        out["Delta_legacy"] = format(cx.plus(dl), ".60g")
    except (TypeError, ValueError, ArithmeticError):
        dl = None
    try:
        de = L.to_pair(delta_engine, 400)[0] if delta_engine is not None else None
    except (TypeError, ValueError, ArithmeticError):
        de = None
    if de is not None:
        out["Delta_engine"] = format(cx.plus(de), ".60g")
    if de is not None and dl is not None:
        out["ddelta"] = "%.3e" % abs(cx.subtract(de, dl))
    if error is None:
        out["why"] = LEGACY_NO_ERROR
        return out
    err = Decimal(error)
    te = cx.multiply(LEGACY_DDELTA_FACTOR, err)
    tp = None
    if ddelta_probe is not None:
        pr = abs(Decimal(ddelta_probe))
        tp = cx.multiply(LEGACY_DDELTA_FACTOR, pr)
        out["probe"], out["term_probe"] = "%.4e" % pr, "%.6e" % tp
    bar0 = max(te, LEGACY_DDELTA_FLOOR)
    bar = bar0 if tp is None else max(te, tp, LEGACY_DDELTA_FLOOR)
    binds = "error" if te >= LEGACY_DDELTA_FLOOR and (tp is None or te >= tp) else (
        "probe" if tp is not None and tp >= LEGACY_DDELTA_FLOOR else "floor")
    out["error"], out["bar"], out["bar0"], out["term_error"] = "%.6e" % err, "%.6e" % bar, "%.6e" % bar0, "%.6e" % te
    out["floored"] = binds == "floor"
    out["binds"] = binds
    out["rule"] = LEGACY_BAR_RULE_LG1 if tp is not None else LEGACY_BAR_RULE
    if de is None or dl is None:
        out["why"] = "no Delta to compare (engine %s, legacy %s)" % (delta_engine is not None, dl is not None)
        return out
    dd = abs(cx.subtract(de, dl))
    out["ok"] = bool(dd <= bar)
    if not out["ok"]:
        out["why"] = "|Delta_engine - Delta_legacy| %s > the bar %s = %s (error %s%s%s)" % (
            out["ddelta"], out["rule"], out["bar"], out["error"],
            ("; 10 x |dDelta_probe| %s" % out["term_probe"]) if tp is not None else
            ("; %s: the bar without the probe term [LG-1]" % (probe_note or LEGACY_PROBE_NOT_CONVERGED)),
            "; the floor binds [LS-R6]" if binds == "floor" else ("; the probe term binds [LG-1]" if binds == "probe"
                                                                     else ""))
    return out


def engine_zero_slots(state, engine):
    """The pairs (a, n) of the coefficients that the program sets to zero (the gauge zeros of typeII_layout)."""
    return tuple(L.gauge_zeros(state))


def start_zero_slots(state, mapped=False):
    """The pairs (a, n) that are zero in the starting vector of the driver (the same gauge zeros)."""
    return tuple(L.bank_gauge_slots(state))


def _is_zero(x):
    try:
        re_, im_ = L.to_pair(x, 60)
    except (TypeError, ValueError, ArithmeticError):
        return False
    return re_ == 0 and im_ == 0


def legacy_point(path, state, g_start, engine, mapped, prec, n0_given=None, want_sha=None, legacy_chain=False,
                 write_stopped=True):
    """The point g_start of the text bank `path` as a starting vector: (Vec, meta), after the checks of the module
    docstring; Stop with exit 1 or 7 when one fails. n0_given: an explicit --N0, which must agree; want_sha: the
    SHA-256 that the file must have before and after it is read; legacy_chain: the run was started from this file
    earlier; write_stopped: False in a dry run."""
    s = L.as_state(state)
    g = Fraction(g_start)
    path = os.path.abspath(path)
    if not os.path.isfile(path):
        raise Stop(EXIT_SETUP, "no legacy bank %s [LC-R54]%s" % (
            path, (" [LS-R4] on a legacy-started chain (sha256 %s... recorded at launch): STOPPED" % (want_sha or "")[:16])
            if legacy_chain else ""), bool(legacy_chain and write_stopped))
    try:
        bs = L.state_from_name(os.path.basename(path))
    except ValueError:
        raise Stop(EXIT_SETUP, "the legacy bank's file name %s names no state [LC-R54]" % os.path.basename(path))
    if bs.name != s.name:
        raise Stop(EXIT_SETUP, "the legacy bank %s is the state %s, --state is %s: refused [LC-R54]"
                   % (os.path.basename(path), bs.name, s.name))
    sha = P.sha256_file(path)
    if want_sha is not None and sha != want_sha:
        raise Stop(EXIT_SETUP, "[LS-R4] the legacy bank %s has sha256 %s, not the %s recorded at launch: refused before "
                   "reading it; the legacy bank must not change under a chain (review; STOPPED) [LC-R54]"
                   % (path, sha, want_sha), write_stopped)
    try:
        bank = L.load_bank(path, gs=[g])
    except Exception as exc:
        raise Stop(EXIT_SETUP, "the legacy bank %s is unreadable (%s: %s) [LC-R54]" % (path, type(exc).__name__,
                                                                                      str(exc)[:200]))
    sha_after = P.sha256_file(path) if os.path.isfile(path) else None
    if sha_after != sha:
        raise Stop(EXIT_SETUP, "[LS-R4] the legacy bank %s changed while it was read (sha256 %s before, %s after): "
                   "refused (review; STOPPED) [LC-R54]" % (path, sha, sha_after), write_stopped)
    saved = []
    for x in bank.get("saved") or []:
        try:
            saved.append(Fraction(x))
        except (TypeError, ValueError):
            pass
    if g not in bank["params"] or g not in bank["values"] or g not in saved:
        near = sorted(saved, key=lambda x: (abs(x - g), x))[:3]
        raise Stop(EXIT_SETUP, "g_start %s is not a point of the legacy bank %s (params %s, values %s, saved %s; "
                   "nearest saved: %s) [LC-R54]" % (fstr(g), os.path.basename(path), g in bank["params"],
                                                    g in bank["values"], g in saved, [fstr(x) for x in near]))
    raw = bank["params"][g]
    try:
        cutP = L.bank_cut(bank["values"][g])
    except (TypeError, ValueError, IndexError):
        raise Stop(EXIT_SETUP, "values[%s] of %s carries no cutP [LC-R54]" % (fstr(g), os.path.basename(path)))
    if cutP % 2 != 0 or len(raw) != 4 * cutP + 2:
        raise Stop(EXIT_SETUP, "the legacy point g %s: cutP %d, vector length %d (want an even cutP (F3) and 4 cutP + 2) "
                   "[LC-R54][TII-R6]" % (fstr(g), cutP, len(raw)))
    N0 = cutP
    if n0_given is not None and int(n0_given) != N0:
        raise Stop(EXIT_SETUP, "--N0 %d != the legacy point's cutP = %d (k = n; at g %s): refused [LC-R54][TII-R6]"
                   % (int(n0_given), N0, fstr(g)))
    if N0 < 6 + 2 * s.R1 + 2 * s.R2:
        raise Stop(EXIT_GUARD, "GUARD the legacy point g %s: N0 = cutP = %d < 6 + 2R1 + 2R2 = %d (F7) [TII-R6]"
                   % (fstr(g), N0, 6 + 2 * s.R1 + 2 * s.R2))
    gdec = S.fdec(g, 400)
    gp = L.to_pair(raw[0], 400)
    g_rel = abs(gp[0] - gdec) / gdec if gdec != 0 else abs(gp[0])
    if gp[1] != 0 or g_rel > LEGACY_G_RTOL:
        raise Stop(EXIT_SETUP, "the legacy point's printed coupling %s != g_start %s (relative %.2e > %s) [LC-R54]"
                   % (M_str(raw[0]), fstr(g), g_rel, LEGACY_G_RTOL))
    D = L.to_pair(raw[1], 400)
    D_im = D[1]
    D = (D[0], Decimal(0))
    lay = L.layout(s, cutP)
    zeros = [(sl["a"], sl["k"]) for sl in lay[2:] if _is_zero(raw[sl["index"]])]
    bank_g = list(L.bank_gauge_slots(s))
    not_zero = [x for x in bank_g if x not in zeros]
    if not_zero:
        raise Stop(EXIT_GUARD, "GUARD the legacy point g %s: the row-4 gauge slots %s are not zero (%s): not a bank in the "
                   "engine's gauge [LC-R54][TII-R6]"
                   % (fstr(g), ["c[%d,%d]" % x for x in bank_g], ["c[%d,%d]" % x for x in not_zero]))
    sz, ez = start_zero_slots(s, mapped), engine_zero_slots(s, engine)
    if set(sz) != set(ez):
        raise Stop(EXIT_GUARD, "GUARD gauge-slot mismatch [LC-R54][TII-R2]: the start's zeros %s are not the zeros the %s "
                   "engine forces %s" % (["c_{%d,%d}" % x for x in sz], engine, ["c_{%d,%d}" % x for x in ez]))
    work = 2 * (prec + 10) + 50
    amps = L.amplitudes(D, s, work)
    one = (Decimal(1), Decimal(0))
    mt = tuple(L.mtilde(s))
    mt_engine = (3 + s.R1 + s.R2, 2 + s.R2, -s.R2, -(1 + s.R1 + s.R2))
    bad = []
    if amps[0] != one or amps[1] != one:
        bad.append("A_1, A_2 != 1")
    for a in (2, 3):
        if amps[a][0] != 0 or amps[a][1] == 0:
            bad.append("A_%d = %s + %s I not purely imaginary and nonzero" % (a + 1, amps[a][0], amps[a][1]))
    if mt != mt_engine:
        bad.append("mtilde %s != the engine's mtint %s" % (mt, mt_engine))
    if bad:
        raise Stop(EXIT_GUARD, "GUARD the legacy point g %s: %s [LC-R54]" % (fstr(g), "; ".join(bad)))
    vec = S.Vec.from_bank(s, raw, g=g)
    if vec.N0 != N0:
        raise Stop(EXIT_GUARD, "GUARD the legacy vector has N0 %d != cutP = %d [LC-R54][TII-R6]" % (vec.N0, N0))
    vec.route = dict(route=LEGACY_ROUTE, order=None)
    res, info = L.bank_to_engine(raw, s, N0, prec, g=g, return_info=True)
    gam_w, rows_w = vec.to_engine(prec)
    want = [res[0]] + [x for row in res[1:] for x in row]
    got = [gam_w] + [x for row in rows_w for x in row]
    diff = [i for i, (x, y) in enumerate(zip(got, want)) if x != y]
    if len(got) != len(want) or diff or info["dropped"]:
        raise Stop(EXIT_GUARD, "GUARD the walker's engine strings of the legacy point differ from typeII_layout."
                   "bank_to_engine (%d vs %d entries, first differing index %s, dropped %s) [LC-R54]"
                   % (len(got), len(want), diff[:1], info["dropped"]))

    def mm(d, key):
        return M.to_mma(d[key][g])[:200] if g in d.get(key, {}) else None

    err = legacy_error_value(bank, g)
    meta = dict(route=LEGACY_ROUTE, order=None, points=1, bank=path, bank_sha256=sha, g_start=fstr(g), cutP=cutP,
                N0=N0, prec=int(prec), engine=engine, mapped=bool(mapped), legacy_state=bs.name,
                legacy_error=mm(bank, "error"), legacy_digits=mm(bank, "digits"), legacy_values=mm(bank, "values"),
                legacy_Delta=str(D[0]),
                legacy_Delta_im=str(D_im), delta_mode=info.get("delta_mode"),
                residual=info.get("residual"), qsc_type="II",
                legacy_error_value=(str(err) if err is not None else None),
                ddelta_bar=(("%.6e" % max(LEGACY_DDELTA_FACTOR * err, LEGACY_DDELTA_FLOOR)) if err is not None
                            else LEGACY_NO_ERROR),
                sha_check=dict(want=want_sha, before=sha, after=sha_after),
                gauge=dict(bank_slots=["c[%d,%d]" % x for x in bank_g],
                           start_zeros=["c_{%d,%d}" % x for x in sz], engine_zeros=["c_{%d,%d}" % x for x in ez],
                           other_zero_slots=["c[%d,%d]" % x for x in zeros if x not in bank_g]),
                amplitudes=dict(Delta=_g40(D[0]), A3_im=_g40(amps[2][1]), A4_im=_g40(amps[3][1]), mt=list(mt)),
                padded=[list(x) for x in info["padded"]],
                strings="identical to typeII_layout.bank_to_engine(vec, state, %d, %d, g=%s): %d entries"
                        % (N0, int(prec), fstr(g), len(want)))
    return vec, meta


LEGACY_POOL_KIND = "legacy-pool"
LEGACY_POOL_FLAG = ("[LR-1] an unbanked legacy-pool row: a 2021 bank row below g_start with the start row's cutP, "
                    "converted by legacy_point, in the start pool only, never written to a bank file")


LT1_ORDER_RULE = "min(#pool, inter-order)"


def lt1_order(n_pool, inter_order):
    """The number of points for the two candidates of a start whose pool holds at least inter-order points, points of
    a text bank among them: min(#pool, inter-order)."""
    return max(1, min(int(n_pool), int(inter_order)))


def vec_sha256(v):
    """The SHA-256 of a Vec in its JSON form with sorted keys."""
    return hashlib.sha256(json.dumps(v.to_json(), sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def legacy_pool_candidates(path, g_start, cutP, k):
    """The k - 1 nearest lower points (0 < g < g_start, listed in saved) of a text bank with the same cutP, nearest
    first, as (couplings, info); info counts and lists the points passed over and holds the errors of the
    candidates."""
    d = M.parse_file(path, heads={"saved", "values", "error"})
    saved = set()
    for x in d.get("saved") or []:
        try:
            saved.add(Fraction(x))
        except (TypeError, ValueError):
            pass
    vals, errs = {}, {}
    for kk, v in d.items():
        if isinstance(kk, tuple) and len(kk) == 2 and kk[0] in ("values", "error"):
            try:
                gf = Fraction(kk[1])
            except (TypeError, ValueError):
                continue
            (vals if kk[0] == "values" else errs)[gf] = v
    g0, cut = Fraction(g_start), int(cutP)
    lower = sorted((g for g in vals if g < g0), reverse=True)
    cuts, no_cut = {}, []
    for g in lower:
        try:
            cuts[g] = L.bank_cut(vals[g])
        except (TypeError, ValueError, IndexError):
            no_cut.append(g)
    same = [g for g in lower if cuts.get(g) == cut]
    cands = [g for g in same if g > 0 and g in saved][:max(0, int(k) - 1)]
    far = cands[-1] if len(cands) == max(0, int(k) - 1) and cands else None
    other = [(g, cuts[g]) for g in lower if g in cuts and cuts[g] != cut and (far is None or g > far)]
    nonpos = [g for g in same if g <= 0 and (far is None or g > far)]
    unsaved = [g for g in same if g > 0 and g not in saved and (far is None or g > far)]
    info = dict(lower=len(lower), same_cut=len(same), other_cut=other, no_cut=no_cut, nonpos=nonpos, unsaved=unsaved,
                error=dict((g, legacy_error_value(dict(error=errs), g)) for g in cands),
                lower_eligible=sum(1 for g in lower if g > 0 and g in saved),
                same_cut_eligible=sum(1 for g in same if g > 0 and g in saved))
    return cands, info


def legacy_pool_rows(path, state, start_vec, start_meta, k, engine, mapped, prec, want_sha, legacy_chain,
                     write_stopped):
    """The points of legacy_pool_candidates, each converted by legacy_point: (vectors, one dict per candidate, info).
    A point that fails a check is skipped with its reason; a file that changed or vanished meanwhile stops the driver
    (exit 1)."""
    g0, cut, n0 = start_vec.g, int(start_meta["cutP"]), int(start_vec.N0)
    cands, info = legacy_pool_candidates(path, g0, cut, k)
    info["k"] = int(k)
    info["cutP"] = cut

    def bank_gone(when):
        sha_now = P.sha256_file(path) if os.path.isfile(path) else None
        if sha_now != want_sha:
            raise Stop(EXIT_SETUP, "[LR-1] [LS-R4] the legacy bank %s %s while its pool rows were read (after the %s; "
                       "sha256 %s, the start row's %s): refused (review; STOPPED) [LC-R54]"
                       % (path, "vanished" if sha_now is None else "changed", when, sha_now, want_sha), write_stopped)
    bank_gone("candidates")
    vecs, rows = [], []
    for g in cands:
        e = info["error"].get(g)
        row = dict(g=fstr(g), cutP=cut, N0=n0, Delta=None, error=("%.6e" % e) if e is not None else None, ok=False,
                   why=None, sha256=None, kind=LEGACY_POOL_KIND)
        try:
            v, m = legacy_point(path, state, g, engine, mapped, prec, n0_given=n0, want_sha=want_sha,
                                legacy_chain=legacy_chain, write_stopped=write_stopped)
        except Stop as stop:
            bank_gone("row %s" % fstr(g))
            row["why"] = "skipped: exit %d %s" % (stop.code, stop.msg[:400])
            rows.append(row)
            continue
        v.kind = LEGACY_POOL_KIND
        v.error = None
        v.route = dict(route=LEGACY_POOL_KIND, order=None)
        sha = vec_sha256(v)
        v.rec = dict(type=LEGACY_POOL_KIND, kind=LEGACY_POOL_KIND, qsc_type="II", flag=LEGACY_POOL_FLAG, g=fstr(g), N0=v.N0,
                     sha256=sha, bank=m["bank"], bank_sha256=m["bank_sha256"])
        row.update(ok=True, why="entered the pool", sha256=sha, Delta=str(m["legacy_Delta"])[:42])
        rows.append(row)
        vecs.append(v)
    return vecs, rows, info


def _g40(x):
    return format(Decimal(x), ".25e") if x != 0 else "0"


def M_str(x):
    try:
        return M.to_mma(x)[:60]
    except Exception:
        return repr(x)[:60]


def legacy_echo_check(rec, state, engine, prec):
    """Compare the coefficients c_{a,0} in a record with A_a(Delta) g^(-mt_a) of typeII_layout and check that the
    gauge zeros of the result are zero: a dict with ok (None without a readable output), the largest relative
    deviation, the bar 10^-(prec/2) and the reason."""
    bar = Decimal(10) ** (-(int(prec) // 2))
    out = dict(ok=None, bar="1e-%d" % (int(prec) // 2))
    if rec.get("errorcode") is None or not rec.get("c"):
        out["why"] = "no parsed engine output: nothing to check"
        return out
    s = L.as_state(state)
    work = 2 * (int(prec) + 10) + 50
    cx = L._ctx(work)
    try:
        d0 = cx.divide(Decimal(s.Delta0.numerator), Decimal(s.Delta0.denominator))
        Dl = (cx.add(Decimal(rec["gamma"]), d0), Decimal(rec.get("gamma_im") or "0"))
        g = Fraction(rec["g"])
        gdec = cx.divide(Decimal(g.numerator), Decimal(g.denominator))
        amps = L.amplitudes(Dl, s, work)
        mt = L.mtilde(s)
        rels = []
        for a in range(4):
            ours = L._cmul(cx, amps[a], (cx.power(gdec, -mt[a]), Decimal(0)))
            eng = L.to_pair(rec["c"][a][0], work)
            dr, di = cx.subtract(eng[0], ours[0]), cx.subtract(eng[1], ours[1])
            num = cx.sqrt(cx.add(cx.power(dr, 2), cx.power(di, 2)))
            den = cx.sqrt(cx.add(cx.power(ours[0], 2), cx.power(ours[1], 2)))
            rels.append(num / den if den != 0 else Decimal("Infinity"))
        gauge = {}
        for (a, n) in engine_zero_slots(s, engine):
            v = L.to_pair(rec["c"][a - 1][n], work)
            gauge["c_{%d,%d}" % (a, n)] = "%.3e" % cx.sqrt(cx.add(cx.power(v[0], 2), cx.power(v[1], 2)))
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError) as exc:
        out.update(ok=False, why="unreadable engine record for the echo check: %s: %s" % (type(exc).__name__, exc))
        return out
    mx = max(rels)
    ok_amp = mx <= bar
    ok_gauge = all(Decimal(x) == 0 for x in gauge.values())
    out.update(ok=bool(ok_amp and ok_gauge), max_rel="%.3e" % mx, rel=["%.3e" % x for x in rels], gauge=gauge,
               Delta=_g40(Dl[0]))
    if not ok_amp:
        out["why"] = "the engine's c_{a,0} differ from A_a(Delta) g^-mt_a by %.3e > %s" % (mx, out["bar"])
    elif not ok_gauge:
        out["why"] = "the engine's forced zeros %s are not zero in the record" % gauge
    return out


class Driver(object):
    def __init__(self, a):
        self.a = a
        self.state = L.state_from_name(a.state)
        self.pkg = os.path.abspath(a.pkg)
        self.run = os.path.join(os.path.abspath(a.run_root or os.path.join(self.pkg, "data", "output", "TypeII")), self.state.name)
        self.dirs = {k: os.path.join(self.run, k) for k in ("data", "logs", "state")}
        self.lockfile = os.path.join(self.dirs["state"], "lock")
        self.stopfile = os.path.join(self.dirs["state"], "STOPPED")
        self.statusfile = os.path.join(self.dirs["state"], "status.json")
        self.eng = a.engine
        P.set_parse_timeout(a.parse_timeout)
        name = P.binary_name(self.eng)
        self.binary = os.path.abspath(a.binary or os.path.join(self.pkg, "core", name))
        self.binary_engine = None
        self.binary_note = None
        self.logfh = None
        self.locked = False
        self.st = None
        self.legacy = None
        self.legacy_mode = None
        self.legacy_pool = []
        self.legacy_pool_rows = None
        self.legacy_pool_info = None
        self.seeds_dir = os.path.join(self.pkg, "data", "start", "TypeII")
        self.s4, self.s4_note = None, None

    def log(self, msg):
        line = "[%s] %s" % (now(), msg)
        print(line)
        sys.stdout.flush()
        if self.logfh is not None:
            self.logfh.write(line + "\n")
            self.logfh.flush()

    def save_status(self):
        self.st["updated"] = now()
        tmp = self.statusfile + ".new"
        with open(tmp, "w") as fh:
            json.dump(self.st, fh, indent=1, default=str)
        os.rename(tmp, self.statusfile)

    def guards(self):
        s = self.state
        a = self.a
        if a.start_bank is None or a.N0_given:
            n0 = int(a.N0)
            if n0 % 2 != 0:
                raise Stop(EXIT_GUARD, "GUARD odd --N0 %d: the engine does not impose the top odd P.P^up condition (F3); N0 "
                           "moves in steps of 2 [TII-R2]" % n0)
            if n0 < 6 + 2 * s.R1 + 2 * s.R2:
                raise Stop(EXIT_GUARD, "GUARD --N0 %d < 6 + 2R1 + 2R2 = %d (F7) [TII-R2]" % (n0, 6 + 2 * s.R1 + 2 * s.R2))
        try:
            self.s4, self.s4_note = P.resolve_s4(s, None, self.seeds_dir)
        except P.GuardError as exc:
            raise Stop(EXIT_GUARD, "GUARD s4: %s [TII-R1]" % exc)
        ok, sha = P.check_engine_sha(self.eng)
        if not ok:
            raise Stop(EXIT_GUARD, "GUARD engine source SHA-256 mismatch (%s): %s" % (self.eng, sha))
        if not os.path.exists(self.binary):
            raise Stop(EXIT_SETUP, "no engine binary %s" % self.binary)
        self.binary_sha = P.sha256_file(self.binary)
        rec = os.path.join(os.path.dirname(self.binary), os.path.basename(self.binary) + ".sha256")
        recorded = False
        if os.path.exists(rec):
            want = open(rec).read().split()[0]
            if want != self.binary_sha:
                raise Stop(EXIT_GUARD, "GUARD binary SHA-256 %s != recorded %s" % (self.binary_sha, want))
            recorded = True
        self.binary_engine = P.engine_for(self.binary, self.binary_sha)
        if self.binary_engine in P.ENGINES and self.binary_engine != self.eng:
            raise Stop(EXIT_GUARD, "GUARD the binary %s (SHA-256 %s...) is the %s engine, --engine says %s"
                       % (self.binary, self.binary_sha[:16], self.binary_engine, self.eng))
        if self.binary_engine == "unknown" and not recorded:
            if not self.a.binary:
                raise Stop(EXIT_GUARD, "GUARD binary SHA-256 %s is recorded for no engine of the table (no %s.sha256 "
                           "beside it, no BUILD record); name it with --binary to run it anyway"
                           % (self.binary_sha, os.path.basename(self.binary)))
            self.binary_note = ("WARNING binary %s (SHA-256 %s) is recorded for no engine of the table; run as the %s "
                                "engine because --binary names it" % (self.binary, self.binary_sha[:16], self.eng))

    def setup(self):
        a = self.a
        self.guards()
        if not a.dry_run:
            for d in self.dirs.values():
                if not os.path.isdir(d):
                    os.makedirs(d)
            self.logfh = open(os.path.join(self.dirs["logs"], "%s_run.log" % self.state.name), "a")
        if self.binary_note:
            self.log(self.binary_note)
        sp = S.seed_path(self.state, self.seeds_dir)
        if not os.path.exists(sp):
            raise Stop(EXIT_SETUP, "no seed export %s (the perturbative data file of the state) [TII-R1]" % sp)
        try:
            self.seed = S.Seed(sp)
        except ValueError as exc:
            raise Stop(EXIT_GUARD, "GUARD the seed export %s: %s [TII-R1]" % (sp, exc))
        if self.seed.s4 is not None and self.seed.s4 != self.s4:
            raise Stop(EXIT_GUARD, "GUARD the seed export's s4 %+d != the state's %+d [TII-R1]" % (self.seed.s4, self.s4))
        if a.odd_export:
            self.odd_setup()
        if a.NCb < NCB_FLOOR or a.NI < NI_FLOOR:
            self.log("SHIFT FLOORS [TII-R5]: --NCb %d -> %d, --NI %d -> %d (the floors %d, %d)"
                     % (a.NCb, max(a.NCb, NCB_FLOOR), a.NI, max(a.NI, NI_FLOOR), NCB_FLOOR, NI_FLOOR))
            a.NCb, a.NI = max(a.NCb, NCB_FLOOR), max(a.NI, NI_FLOOR)
        self.db = DBM.DB(self.run, self.state, takeover=True, log=self.log)
        if not a.dry_run:
            if os.path.exists(self.stopfile):
                raise Stop(EXIT_STOPPED, 'STOPPED exists (%s) - rm "%s" after review to relaunch'
                           % (open(self.stopfile).read().strip()[:200], self.stopfile))
            acquire_lock(self.lockfile, self.log)
            self.locked = True
        if os.path.exists(self.statusfile) and not a.resume:
            raise Stop(EXIT_SETUP, "%s exists: relaunch with --resume (or move the run folder away)" % self.statusfile)
        self.legacy_setup(bool(a.resume and os.path.exists(self.statusfile)))
        if a.start_file or a.odd_export:
            self.start_file_setup(bool(a.resume and os.path.exists(self.statusfile)))
        if a.resume and os.path.exists(self.statusfile):
            self.st = json.load(open(self.statusfile))
            self.st.update(gmax=fstr(a.gmax), max_points=a.max_points, pid=os.getpid(), host=socket.gethostname(),
                           job=os.environ.get("SLURM_JOB_ID"), args=vars_str(a), resumed=now())
            self.st.setdefault("qsc_type", "II")
            if self.st.get("s4") is not None and int(self.st["s4"]) != self.s4:
                raise Stop(EXIT_GUARD, "GUARD the status's s4 %s != the state's %+d [TII-R1]" % (self.st["s4"], self.s4))
            self.log("RESUME %s from status: g %s dg %s N0 %s NI %s NCb %s counts %s"
                     % (self.state.name, self.st["g"], self.st["dg"], self.st["N0"], self.st["NI"], self.st["NCb"],
                        json.dumps(self.st["counts"])))
            was = (self.st.get("binary") or {}).get("engine") or P.DEFAULT_ENGINE
            self.log("ENGINE %s (gauge %s) binary %s (sha %s; SHA-256 recorded for: %s)"
                     % (self.eng, P.engine_gauge(self.eng), self.binary, self.binary_sha[:16],
                        self.binary_engine))
            if was != self.eng:
                self.log("WARNING ENGINE CHANGE on resume: this run's status says %s, this launch says %s (the banks "
                         "stay in the production gauge either way)" % (was, self.eng))
                self.st["binary"] = dict(path=self.binary, sha256=self.binary_sha, engine=self.eng,
                                         engine_gauge=P.engine_gauge(self.eng))
            self.st.setdefault("good_retry", [])
            self.st.setdefault("good_gaps", [])
            pb = self.st.get("post_bank")
            if pb:
                if Fraction(pb["g"]) in self.db.banks(int(pb["N0"])):
                    self.log("RESUME at the post-bank stage of g %s (bank at N0 %s, never re-run): probe due %s, good "
                             "points due %s, good retries %s" % (pb["g"], pb["N0"], pb.get("probe_due"),
                                                                 pb.get("good_due"), self.st["good_retry"]))
                else:
                    self.log("RESUME: post-bank marker of g %s without a bank at N0 %s - dropped, the point is re-run"
                             % (pb["g"], pb["N0"]))
                    self.st.pop("post_bank")
        else:
            g_first, n0_first, ltail = a.g0, a.N0, ""
            if self.legacy is not None:
                lv, lm = self.legacy
                g_first, n0_first = lv.g, lv.N0
                ltail = (" route: %s start-bank %s sha256 %s g_start %s cutP %d N0 %d (--g0 ignored) [LC-R54]"
                         % (LEGACY_ROUTE, lm["bank"], lm["bank_sha256"], lm["g_start"], lm["cutP"], lm["N0"]))
            self.st = dict(state=self.state.name, qsc_type="II", s4=self.s4, s4_note=self.s4_note,
                           g=fstr(g_first), dg=fstr(a.dg), N0=n0_first, NI=a.NI, NCb=a.NCb,
                           gmax=fstr(a.gmax), max_points=a.max_points, last_bank_g=None, done_good=[],
                           good_retry=[], good_gaps=[],
                           counts=dict(walk=0, good=0, probe=0, ladder=0, failures=0, consecutive_failures=0,
                                       cheap_streak=0, banks_since_probe=0, engine_calls=0, switches=0),
                           last_bank=None, last_probe=None, started=now(), host=socket.gethostname(),
                           pid=os.getpid(), job=os.environ.get("SLURM_JOB_ID"), args=vars_str(a),
                           seed=dict(path=self.seed.path, sha256=self.seed.sha256),
                           binary=dict(path=self.binary, sha256=self.binary_sha, engine=self.eng,
                                       engine_gauge=P.engine_gauge(self.eng)))
            if self.legacy is not None:
                self.st["legacy_start"] = self.legacy_record()
            if getattr(self, "sf_record", None) is not None:
                self.st["start_file"] = dict(self.sf_record)
            self.log("START %s g0 %s dg %s gmax %s N0 %d prec %d NCb %d NI %d lc %d DH %d precDelta %d precssf %d "
                     "maxiter %d pert-max %s inter-order %d scan %s probe-every %d probe-tol %s probe-glue %.1e gauge-map %s good %s "
                     "max-points %d weak-fixed %s glue-accept %.1e glue-drop %s glue-floor %.1e thin-route %s "
                     "engine %s (gauge %s) binary %s (sha %s) seed sha %s%s; qsc_type II, s4 %+d (%s), lc-rule %s [TII-R1][TII-R7]"
                     % (self.state.name, g_first, a.dg, a.gmax, n0_first, a.prec, a.NCb, a.NI, a.lc, a.DH, a.precDelta,
                        a.precssf, a.maxiter, a.pert_max, a.inter_order, a.scan or "off", a.probe_every, a.probe_tol,
                        a.probe_glue, a.gauge_map, a.good, a.max_points, a.weak_fixed, a.glue_accept, a.glue_drop, a.glue_floor,
                        a.thin_route, self.eng, P.engine_gauge(self.eng), self.binary, self.binary_sha[:16],
                        self.seed.sha256[:16], ltail, self.s4, self.s4_note, a.lc_rule))
            if self.legacy is not None:
                self.log(self.legacy_line())
                if self.legacy_pool_rows is not None:
                    self.log_legacy_pool()
        if self.legacy_mode == "pending":
            lv, lm = self.legacy
            if Fraction(self.st["g"]) != lv.g or int(self.st["N0"]) != lv.N0 or self.walk_points() != 0:
                raise Stop(EXIT_SETUP, "status g %s N0 %s (walk + good banks %d) do not match the pending legacy start "
                           "g_start %s N0 %d: refused [LC-R54]" % (self.st["g"], self.st["N0"], self.walk_points(),
                                                                   lm["g_start"], lv.N0))
            self.log("LEGACY START pending [LC-R54]: no bank row yet, the first call at g_start %s re-runs from the "
                     "legacy point (bank %s sha256 %s)" % (lm["g_start"], lm["bank"], lm["bank_sha256"]))
            self.log(self.legacy_line())
            ls = self.st.get("legacy_start") or {}
            now_ = self.legacy_pool_status() if self.legacy_pool_rows is not None else None
            was_ = (dict((x, ls.get(x)) for x in ("start_rows", "pool_rows", "pool_skipped"))
                    if any(x in ls for x in ("start_rows", "pool_rows", "pool_skipped")) else None)
            if now_ is not None:
                self.log_legacy_pool()
            if was_ is not None or now_ is not None:
                same = (was_ is not None and now_ is not None and was_.get("start_rows") == now_["start_rows"]
                        and [(r.get("g"), r.get("sha256")) for r in (was_.get("pool_rows") or [])]
                        == [(r["g"], r["sha256"]) for r in now_["pool_rows"]])
                if not same:
                    self.log("WARNING [LR-1] the legacy-pool rows of this pending relaunch (--start-rows %s: %s) differ "
                             "from the status record (start_rows %s: %s): the status takes this launch's "
                             "(legacy_start.pool_rows_previous keeps the record)"
                             % (now_["start_rows"] if now_ else 1, [r["g"] for r in now_["pool_rows"]] if now_ else [],
                                (was_ or {}).get("start_rows"), [r.get("g") for r in ((was_ or {}).get("pool_rows") or [])]))
                    if was_ is not None:
                        ls["pool_rows_previous"] = was_
                    ls.update(now_ if now_ is not None else dict(start_rows=1, pool_rows=[], pool_skipped=[]))
                    self.st["legacy_start"] = ls
        elif self.legacy_mode == "done":
            ls = self.st.get("legacy_start") or {}
            self.log("LEGACY START done earlier [LC-R54] (bank %s sha256 %s g_start %s, banked %s): the standard resume%s"
                     % (ls.get("bank"), (ls.get("bank_sha256") or "")[:16], ls.get("g_start"), ls.get("banked"),
                        "" if a.start_bank else " (launched without --start-bank)"))
        s = self.state
        self.mapped = a.gauge_map == "auto" and s.R1 > s.R2
        if s.R1 > s.R2 and not self.mapped and P.engine_gauge(self.eng) == "r3=1+R1":
            self.log("WARNING R1 > R2 with --gauge-map off: the engine forces c[3,2+2R1] = 0, the seed/bank gauge has "
                     "c[3,2+2R2] = 0; starts will not sit on the engine's solution")
        if self.mapped:
            self.log("GAUGE MAP row 3 (PROPOSED) applied before every engine call, inverted "
                     "before banking")
        warn = P.index_mismatch_warning(s, self.eng)
        if warn:
            self.log(warn)
        if not a.dry_run:
            self.save_status()

    def odd_setup(self):
        """Read the series of --odd-export and use it, with the functions of typeII_seed_odd in place of those of typeII_seed,
        for every start of the run. A series that does not fit the state, or another s4, is refused (exit 7), and so is
        --weak-fixed (exit 1)."""
        global S
        import typeII_seed_odd as SO
        try:
            seed = SO.OddSeed(self.a.odd_export, state=self.state)
        except (ValueError, KeyError, IOError, OSError) as exc:
            raise Stop(EXIT_GUARD, "GUARD the odd export %s: %s [OS-5]" % (self.a.odd_export, exc))
        if seed.s4 is not None and seed.s4 != self.s4:
            raise Stop(EXIT_GUARD, "GUARD the odd export's s4 %+d != the state's %+d [OS-5]" % (seed.s4, self.s4))
        if self.a.weak_fixed:
            raise Stop(EXIT_SETUP, "--weak-fixed with --odd-export keeps the free-part constants (Delta_5 = %s) [OS-R3]"
                       % (SO._dstr(seed.DeltaF[5])[:24] if 5 in seed.DeltaF else "none"))
        S = SO
        self.seed = seed
        self.log("ODD SEED [OS-5] %s sha256 %s (generator sha256 %s): every start in g with the export's leading powers, %d slots, "
                 "the fallback nominal + %d (typeII_seed_odd.ODD_FALLBACK_GAP), %d free-part entries as unknowns; module %s md5 %s"
                 % (seed.path, seed.sha256[:16], (seed.source_sha256 or "")[:16], len(seed.cg), SO.ODD_FALLBACK_GAP,
                    len(seed.symbolic), SO.__file__, hashlib.md5(open(SO.__file__, "rb").read()).hexdigest()))

    def start_file_setup(self, resumed):
        """Decide on the start file before the status is built. sf_mode is "fresh" (a new run), "pending" (a run begun from
        this file whose first call has stored nothing yet) or "done" (it has solutions); for "fresh" and "pending" sf is
        the starting vector and sf_record its record. Options that do not fit the state of the run are refused, among them
        --odd-export without a start file in a run that has no stored solution."""
        a, s = self.a, self.state
        self.sf, self.sf_record, self.sf_mode = None, None, None
        prev = None
        if resumed:
            try:
                with open(self.statusfile) as fh:
                    prev = (json.load(fh) or {}).get("start_file")
            except (IOError, OSError, ValueError, AttributeError):
                prev = None
        rows = self.bank_rows_all()
        rows_eff = dict((n0, len(self.db.banks(n0))) for n0 in rows if self.db.banks(n0))
        if not a.start_file:
            if prev and not rows_eff:
                raise Stop(EXIT_SETUP, "this chain was started from the start file %s (sha256 %s...) and has no unflagged bank row: "
                           "relaunch with the same --start-file after review [OS-6]" % (prev.get("path"), (prev.get("sha256") or "")[:16]))
            if a.odd_export and not rows_eff:
                raise Stop(EXIT_SETUP, "--odd-export on a chain without an unflagged bank row needs --start-file: from_pert refuses an "
                           "OddSeed [OS-4][OS-6]")
            return
        if a.start_bank is not None:
            raise Stop(EXIT_SETUP, "--start-file and --start-bank exclude each other [OS-6]")
        try:
            vec, rec = read_start_file(a.start_file, s, a.g0, a.N0, a.prec)
        except (ValueError, KeyError, IOError, OSError, L.GaugeError) as exc:
            raise Stop(EXIT_SETUP, "--start-file %s refused: %s [OS-6]" % (a.start_file, exc))
        if prev is not None:
            if prev.get("sha256") != rec["sha256"] or prev.get("g") != rec["g"] or int(prev.get("N0", -1)) != rec["N0"]:
                raise Stop(EXIT_SETUP, "this chain was started from %s (sha256 %s..., g %s, N0 %s); this launch names %s (sha256 %s..., "
                           "g %s, N0 %d): refused [OS-6]" % (prev.get("path"), (prev.get("sha256") or "")[:16], prev.get("g"),
                                                            prev.get("N0"), rec["path"], rec["sha256"][:16], rec["g"], rec["N0"]))
            if rows_eff:
                self.sf_mode = "done"
                self.log("START FILE done earlier [OS-6] (%s sha256 %s... g %s): the standard resume"
                         % (rec["path"], rec["sha256"][:16], rec["g"]))
                return
            self.sf_mode = "pending"
            try:
                with open(self.statusfile) as fh:
                    stj = json.load(fh) or {}
                stg, stn, stw = Fraction(str(stj.get("g"))), int(stj.get("N0")), int((stj.get("counts") or {}).get("walk", 0))
            except (IOError, OSError, ValueError, TypeError, AttributeError) as exc:
                raise Stop(EXIT_SETUP, "--start-file: the status %s cannot be read for the pending check (%s) [OS-R1]"
                           % (self.statusfile, exc))
            if stg != vec.g or stn != vec.N0 or stw > 0:
                raise Stop(EXIT_SETUP, "--start-file refused [OS-R1]: the status stands at g %s N0 %d with %d walk points, the start file is "
                           "for g %s N0 %d before any walk point (review; no start from another point)"
                           % (fstr(stg), stn, stw, fstr(vec.g), vec.N0))
        else:
            if rows:
                raise Stop(EXIT_SETUP, "--start-file refused: the chain already has a pool (bank rows per N0 %s, flagged ones "
                           "included) and no start-file record in its status [OS-6]" % json.dumps(rows, sort_keys=True))
            if resumed:
                raise Stop(EXIT_SETUP, "--start-file refused: %s exists without a start-file record [OS-6]" % self.statusfile)
            self.sf_mode = "fresh"
        self.sf, self.sf_record = vec, rec
        self.log("START FILE [OS-6] %s: %s sha256 %s g %s N0 %d (%s): the chain's first walk call at g %s N0 %d is made from it"
                 % (self.sf_mode, rec["path"], rec["sha256"], rec["g"], rec["N0"], rec["schema"], rec["g"], rec["N0"]))

    def start_file_first(self, g, N0, kind):
        """(vector, record of the route) from the start file, for the first step in g of the run at the coupling and the N0
        of the file; None for every other start."""
        if getattr(self, "sf", None) is None or kind != "walk":
            return None
        v0 = self.sf
        if Fraction(g) != v0.g or int(N0) != v0.N0 or self.walk_points() != 0:
            return None
        self.log("START %s g %s N0 %d route %s file %s sha256 %s [OS-6]"
                 % (kind, fstr(g), N0, START_FILE_ROUTE, self.sf_record["path"], self.sf_record["sha256"]))
        return v0, dict(v0.route)

    def dry_run_start_file(self):
        """The dry run of a run whose next call is made from the start file: its lines, then the exit. Returns when the next
        call is another one."""
        v0 = self.sf
        if Fraction(self.st["g"]) != v0.g or int(self.st["N0"]) != v0.N0 or self.walk_points() != 0:
            return
        gam, rows = v0.to_engine(self.a.prec)
        argv = P.build_argv(self.binary, self.state, v0.g, self.knobs(v0.N0, self.a.maxiter), gam, rows, engine=self.eng,
                            s4=self.s4, seeds_dir=self.seeds_dir)
        self.log("DRY RUN %s: next g %s N0 %d route %s (file %s sha256 %s; the chain's first engine call, maxiter %d) [OS-6]; argv of "
                 "%d entries, head %s" % (self.state.name, fstr(v0.g), v0.N0, START_FILE_ROUTE, self.sf_record["path"],
                                          self.sf_record["sha256"], self.a.maxiter, len(argv), argv[1:17]))
        self.log("DRY RUN seed %s" % json.dumps(self.seed.summary())[:600])
        raise Stop(EXIT_DONE, "dry run: no engine call made")

    def bank_rows_all(self):
        """{N0: the number of stored solutions}, flagged ones included."""
        out = {}
        for n0 in self.db.N0s():
            k = sum(1 for r in self.db.records(n0) if r.get("type") == "bank")
            if k:
                out[n0] = k
        return out

    def legacy_setup(self, resumed):
        """Decide on the start from a text bank before the status is built. legacy_mode is None (no such start),
        "fresh" (a new run from the file), "pending" (a run whose first call has stored nothing yet) or "done" (it has
        solutions); for "fresh" and "pending" the starting vector is read. Options that do not fit the state of the
        run are refused."""
        a, s = self.a, self.state
        prev = None
        if resumed:
            try:
                with open(self.statusfile) as fh:
                    prev = (json.load(fh) or {}).get("legacy_start")
            except (IOError, OSError, ValueError, AttributeError):
                prev = None
        rows = self.bank_rows_all()
        rows_eff = dict((n0, len(self.db.banks(n0))) for n0 in rows if self.db.banks(n0))
        k_rows = int(getattr(a, "start_rows", 1) or 1)
        if a.start_bank is None and a.start_g is None:
            if k_rows > 1:
                self.log("WARNING [LR-1] --start-rows %d without --start-bank: ignored (no legacy start, no legacy-pool "
                         "rows)" % k_rows)
            if prev:
                if not rows_eff:
                    raise Stop(EXIT_SETUP, "this chain was legacy-started (%s at g %s, sha256 %s...) and has no unflagged "
                               "bank row (bank rows per N0 %s, flagged included): relaunch with the same --start-bank and "
                               "--start-g after review (without them the walk would start from the seed) [LC-R54][LS-R2]"
                               % (os.path.basename(prev.get("bank") or "?"), prev.get("g_start"),
                                  (prev.get("bank_sha256") or "")[:16], json.dumps(rows, sort_keys=True)))
                self.legacy_mode = "done"
            return
        if a.start_bank is None or a.start_g is None:
            raise Stop(EXIT_SETUP, "--start-bank and --start-g go together (given: --start-bank %s, --start-g %s) "
                       "[LC-R54]" % (a.start_bank, fstr(a.start_g) if a.start_g is not None else None))
        path = os.path.abspath(a.start_bank)
        stop_r4 = not a.dry_run
        if not os.path.isfile(path):
            if prev is not None:
                raise Stop(EXIT_SETUP, "no legacy bank %s [LC-R54] [LS-R4]: this chain was legacy-started from %s "
                           "(sha256 %s... recorded at launch); the legacy bank must not change under a chain (review; "
                           "STOPPED)" % (path, prev.get("bank"), (prev.get("bank_sha256") or "")[:16]), stop_r4)
            raise Stop(EXIT_SETUP, "no legacy bank %s [LC-R54]" % path)
        try:
            bs = L.state_from_name(os.path.basename(path))
        except ValueError:
            raise Stop(EXIT_SETUP, "the legacy bank's file name %s names no state [LC-R54]" % os.path.basename(path))
        if bs.name != s.name:
            raise Stop(EXIT_SETUP, "the legacy bank %s is the state %s, --state is %s: refused [LC-R54]"
                       % (os.path.basename(path), bs.name, s.name))
        sha = P.sha256_file(path)
        if prev is not None:
            if prev.get("bank_sha256") != sha:
                raise Stop(EXIT_SETUP, "this chain was legacy-started from %s (sha256 %s...) at g %s; this launch names "
                           "%s (sha256 %s...) at g %s: refused [LC-R54] [LS-R4]: the bank file's sha256 %s is not the "
                           "%s recorded at launch (status legacy_start.bank_sha256); the legacy bank must not change "
                           "under a chain (review; STOPPED)"
                           % (prev.get("bank"), (prev.get("bank_sha256") or "")[:16], prev.get("g_start"), path,
                              sha[:16], fstr(a.start_g), sha, prev.get("bank_sha256")), stop_r4)
            if prev.get("g_start") != fstr(a.start_g):
                raise Stop(EXIT_SETUP, "this chain was legacy-started from %s (sha256 %s...) at g %s; this launch names "
                           "%s (sha256 %s...) at g %s: refused [LC-R54]"
                           % (prev.get("bank"), (prev.get("bank_sha256") or "")[:16], prev.get("g_start"), path,
                              sha[:16], fstr(a.start_g)))
            self.log("LEGACY BANK sha256 [LS-R4] %s = the one recorded at launch (status legacy_start.bank_sha256): ok"
                     % sha)
            if rows_eff:
                self.legacy_mode = "done"
                if k_rows > 1:
                    self.legacy_setup_done_pool(path, prev, k_rows, stop_r4)
                return
            self.legacy_mode = "pending"
        else:
            if rows:
                raise Stop(EXIT_SETUP, "--start-bank refused: the chain already has a pool (bank rows per N0 %s, flagged "
                           "ones included) and no legacy start in its status [LC-R54]"
                           % json.dumps(rows, sort_keys=True))
            if resumed:
                raise Stop(EXIT_SETUP, "--start-bank refused: %s exists without a legacy start (a chain begun from "
                           "its seed that has no bank row); after review move state/status.json aside, then launch "
                           "again [LC-R54]" % self.statusfile)
            self.legacy_mode = "fresh"
        mapped = a.gauge_map == "auto" and s.R1 > s.R2
        self.legacy = legacy_point(path, s, a.start_g, self.eng, mapped, a.prec,
                                   n0_given=(a.N0 if a.N0_given else None),
                                   want_sha=(prev.get("bank_sha256") if prev is not None else sha),
                                   legacy_chain=prev is not None, write_stopped=stop_r4)
        if self.legacy[1].get("legacy_error_value") is None:
            self.log("WARNING [LS-R3] the legacy row at g_start %s has no usable error entry: the Delta-continuity guard "
                     "of the first call cannot pass (%s); the first call will stop the chain (exit 7, STOPPED)"
                     % (fstr(a.start_g), LEGACY_NO_ERROR))
        if k_rows > 1:
            lv, lm = self.legacy
            self.legacy_pool, self.legacy_pool_rows, self.legacy_pool_info = legacy_pool_rows(
                path, s, lv, lm, k_rows, self.eng, mapped, a.prec, want_sha=lm["bank_sha256"],
                legacy_chain=prev is not None, write_stopped=stop_r4)

    def walk_banks_above(self, g):
        """The couplings above g of the stored solutions of the kinds "walk" and "good" at any N0, sorted."""
        g = Fraction(g)
        out = set()
        for n0 in self.db.N0s():
            for gg, r in self.db.banks(n0).items():
                if r.get("kind") in ("walk", "good") and Fraction(gg) > g:
                    out.add(Fraction(gg))
        return sorted(out)

    def legacy_setup_done_pool(self, path, prev, k_rows, stop_r4):
        """Read the additional points of the text bank again (--start-rows > 1) when a run is resumed after its first
        solution but before its first step in g. They are used only when they equal those recorded in the status;
        otherwise, and once a step has been stored, the pool holds the stored solutions alone."""
        a, s = self.a, self.state
        g_st = Fraction(a.start_g)
        rec_rows = [(r.get("g"), r.get("sha256")) for r in (prev.get("pool_rows") or [])]
        rec_k = prev.get("start_rows")
        pd = prev.get("pool_dropped")
        if pd:
            self.log("LEGACY POOL [LT-1] --start-rows %d: not loaded: dropped earlier (%s engine banks >= K = %s at N0 %s, at "
                     "the start of g %s, %s): the standard resume, the pool is the database's alone [LT-1] (c)"
                     % (k_rows, pd.get("engine_banks"), pd.get("K"), pd.get("N0"), pd.get("g"), pd.get("time")))
            return
        above = self.walk_banks_above(g_st)
        if above:
            self.log("WARNING [LR-1] LEGACY POOL --start-rows %d: not loaded (the legacy start is done and a walk or good bank "
                     "above g_start %s exists (%s%s): the standard resume, the pool is the database's alone; recorded at "
                     "launch: start_rows %s, %s) [LR-R2]"
                     % (k_rows, fstr(g_st), [fstr(x) for x in above[:3]], " ..." if len(above) > 3 else "", rec_k,
                        [g for g, _h in rec_rows]))
            return
        mapped = a.gauge_map == "auto" and s.R1 > s.R2
        sv, sm = legacy_point(path, s, a.start_g, self.eng, mapped, a.prec, n0_given=(a.N0 if a.N0_given else None),
                              want_sha=prev.get("bank_sha256"), legacy_chain=True, write_stopped=stop_r4)
        vecs, rows, info = legacy_pool_rows(path, s, sv, sm, k_rows, self.eng, mapped, a.prec, want_sha=sm["bank_sha256"],
                                            legacy_chain=True, write_stopped=stop_r4)
        now_rows = [(r["g"], r["sha256"]) for r in rows if r["ok"]]
        if rec_k != k_rows or rec_rows != now_rows:
            self.log("WARNING [LR-1] LEGACY POOL --start-rows %d: not loaded (the legacy start is done, no walk bank above "
                     "g_start %s yet; the rows of this launch %s differ from the status record: start_rows %s, %s): the pool "
                     "is the database's [LR-R2]"
                     % (k_rows, fstr(g_st), [g for g, _h in now_rows], rec_k, [g for g, _h in rec_rows]))
            return
        self.legacy_pool, self.legacy_pool_rows, self.legacy_pool_info = vecs, rows, info
        self.log("LEGACY POOL [LR-R2] --start-rows %d: the legacy start is done, no walk bank above g_start %s yet: the pool "
                 "rows are reloaded (the start row re-read for its meta only, the first call not re-run), equal to the "
                 "status record" % (k_rows, fstr(g_st)))
        self.log_legacy_pool()

    def legacy_record(self):
        """The entry legacy_start of the status of a new run from a text bank."""
        _v, m = self.legacy
        out = dict(bank=m["bank"], bank_sha256=m["bank_sha256"], g_start=m["g_start"], cutP=m["cutP"], N0=m["N0"],
                   prec=m["prec"], engine=self.eng, mapped=m["mapped"], started=now(), banked=False, first_call=None)
        if self.legacy_pool_rows is not None:
            out.update(self.legacy_pool_status())
        return out

    def legacy_pool_status(self):
        """The keys of legacy_start for the additional points: start_rows, pool_rows and pool_skipped."""
        rows = self.legacy_pool_rows or []
        keep = ("g", "cutP", "N0", "Delta", "error", "sha256", "kind")
        return dict(start_rows=int(self.legacy_pool_info["k"]),
                    pool_rows=[dict((x, r[x]) for x in keep) for r in rows if r["ok"]],
                    pool_skipped=[dict(g=r["g"], why=r["why"]) for r in rows if not r["ok"]])

    def log_legacy_pool(self, prefix=""):
        """One log line per additional point of the text bank and one summary line."""
        info, rows = self.legacy_pool_info, self.legacy_pool_rows or []
        k = int(info["k"])
        for r in rows:
            self.log("%sLEGACY POOL [LR-1] row g %s cutP %d N0 %d Delta %s error %s: %s%s"
                     % (prefix, r["g"], r["cutP"], r["N0"], r["Delta"] or "-", r["error"] or "none", r["why"],
                        (" (sha256 %s)" % r["sha256"]) if r["ok"] else ""))
        oc = info["other_cut"]
        cut = int(info["cutP"])
        npos, nsav = info.get("nonpos") or [], info.get("unsaved") or []

        def gl(xs):
            return [fstr(g) for g in xs[:6]] + (["..."] if len(xs) > 6 else [])
        self.log("%sLEGACY POOL [LR-1] --start-rows %d: %d of the K - 1 = %d nearest lower rows with cutP %d entered the "
                 "start pool as unbanked legacy-pool points %s, %d skipped; the bank has %d rows below g_start (%d of them "
                 "0 < g and in saved [R1-1]), %d with cutP %d (%d of them 0 < g and in saved); other cutP passed over "
                 "(never taken): %d %s; g <= 0 passed over: %d %s; not saved: %d %s "
                 "[LR-R1]%s; the first walk step's same-N0 pool: the banked start row + %d = %d points"
                 % (prefix, k, len(self.legacy_pool), k - 1, cut,
                    [fstr(v.g) for v in self.legacy_pool], sum(1 for r in rows if not r["ok"]), info["lower"],
                    info.get("lower_eligible", info["lower"]), info["same_cut"], cut,
                    info.get("same_cut_eligible", info["same_cut"]), len(oc),
                    ["%s:%d" % (fstr(g), c) for g, c in oc[:6]] + (["..."] if len(oc) > 6 else []),
                    len(npos), gl(npos), len(nsav), gl(nsav),
                    ("; no readable cutP: %s" % [fstr(g) for g in info["no_cut"][:6]]) if info["no_cut"] else "",
                    len(self.legacy_pool), 1 + len(self.legacy_pool)))

    def legacy_pool_in(self, pool):
        """The additional points whose (g, N0) the pool does not hold yet."""
        have = set((v.g, v.N0) for v in pool)
        return [v for v in self.legacy_pool if (v.g, v.N0) not in have]

    def lt1_k(self):
        """The value K of --start-rows."""
        return int(getattr(self.a, "start_rows", 1) or 1)

    def lt1_prepare(self, g, N0):
        """Update the additional points of the text bank before a start: pad them with zeros when N0 was raised before
        the first step in g, and drop them once the pool holds K solutions of the program at this N0. Both are
        recorded in the status."""
        N0 = int(N0)
        rows = self.legacy_pool
        if not rows:
            return
        K = self.lt1_k()
        ls = self.st.setdefault("legacy_start", {}) if self.st is not None else {}
        g_st = Fraction(self.a.start_g) if self.a.start_g is not None else None
        if all(v.N0 < N0 for v in rows) and g_st is not None and not self.walk_banks_above(g_st):
            new = []
            for v in rows:
                w = v.resized(N0)
                w.kind, w.error = LEGACY_POOL_KIND, None
                w.route = dict(route=LEGACY_POOL_KIND, order=None)
                w.rec = dict(v.rec or {}, N0=N0, sha256=vec_sha256(w),
                             reconverted_from=dict(N0=v.N0, sha256=(v.rec or {}).get("sha256")))
                new.append(w)
            self.legacy_pool = new
            ls["pool_reconverted"] = dict(from_N0=sorted(set(v.N0 for v in rows)), to_N0=N0,
                                          rows=[dict(g=fstr(w.g), sha256=w.rec["sha256"]) for w in new], time=now(),
                                          job=os.environ.get("SLURM_JOB_ID"))
            self.log("LEGACY POOL [LT-1] D1: the walk is at N0 %d, the %d legacy-pool rows %s at N0 %s, and no walk or good "
                     "bank lies above g_start %s yet (the start row's same-g probe switched N0 before the first walk step): "
                     "the rows are re-converted at N0 %d by zero-padding (Vec.resized, as the ladder does; the padded slots "
                     "not carried) instead of being left outside the same-N0 pool [LT-1]"
                     % (N0, len(new), [fstr(w.g) for w in new], sorted(set(v.N0 for v in rows)), fstr(g_st), N0))
            if not self.a.dry_run:
                self.save_status()
        n_eng = len(self.db.vecs(N0))
        if n_eng >= K:
            gone = self.legacy_pool
            self.legacy_pool = []
            ls["pool_dropped"] = dict(g=fstr(g), N0=N0, engine_banks=n_eng, K=K, rows=[fstr(v.g) for v in gone], time=now(),
                                      job=os.environ.get("SLURM_JOB_ID"))
            self.log("LEGACY POOL [LT-1] legacy-pool rows dropped: %d engine banks (>= K = %d in the same-N0 pool at N0 %d, at "
                     "the start of g %s): the %d rows %s leave the pool -- not the record (status legacy_start.pool_rows) -- "
                     "and the standard route rules resume [LT-1] (c)"
                     % (n_eng, K, N0, fstr(g), len(gone), ["%s (N0 %d)" % (fstr(v.g), v.N0) for v in gone]))
            if not self.a.dry_run:
                self.save_status()

    def lt1_plan(self, g, N0, pool, lpool):
        """None when no additional point lies at the N0 of the start; else a dict with the composition of the pool,
        the number of points for the two candidates and the route that the standard rule would take."""
        N0 = int(N0)
        leg = [v for v in lpool if v.N0 == N0]
        if not leg or self.seed is None:
            return None
        a = self.a
        same = [v for v in pool if v.N0 == N0]
        n = len(same)
        thin = n < a.inter_order
        rule_route, _same = S.choose_route(g, N0, pool, a.inter_order, a.pert_max)
        return dict(pool=n, engine_banks=n - len(leg), legacy_rows=len(leg), K=self.lt1_k(), thin=thin,
                    order=(n if thin else lt1_order(n, a.inter_order)),
                    order_rule=("#pool, a thin pool: [LC-R38] unchanged" if thin else LT1_ORDER_RULE),
                    standard_route=rule_route, same=same)

    @staticmethod
    def lt1_nearest(lt, g):
        """The nearest points at the N0 of the start, as many as the order of lt1_plan says."""
        return sorted(lt["same"], key=lambda v: (abs(v.g - Fraction(g)), v.g))[:lt["order"]]

    def lt1_record(self, lt):
        """The part of the dict of lt1_plan that is stored with a solution."""
        return dict((k, lt[k]) for k in ("pool", "engine_banks", "legacy_rows", "K", "thin", "order", "order_rule",
                                         "standard_route"))

    def lt1_start(self, g, N0, pool, lt, probe):
        """The start while additional points are in the pool: InterpolateWeak and InterpolateIn are compared by |E|^2
        at any size of the pool (typeII_seed)."""
        a = self.a
        self.log("LT-1 ROUTE g %s N0 %d: route by probe [LT-1]: same-N0 pool %d = %d engine banks + %d legacy-pool rows "
                 "(engine banks < K = %d): InterpolateWeak and InterpolateIn at order %d (%s)%s; %s"
                 % (fstr(g), int(N0), lt["pool"], lt["engine_banks"], lt["legacy_rows"], lt["K"], lt["order"],
                    lt["order_rule"], "" if lt["thin"] else ", in place of the standard rule (%s at order %d, no probe)"
                    % (lt["standard_route"], min(a.inter_order, lt["pool"])),
                    "each with its maxiter-0 engine probe, the smaller E0 starts" if a.thin_route == "probe" else
                    "--thin-route %s: that candidate only, no probe" % a.thin_route))
        old_head = new_head = None
        if not lt["thin"]:
            old_head = "same-N0 pool %d < inter-order %d [LC-R38]" % (lt["order"], a.inter_order)
            new_head = ("same-N0 pool %d >= inter-order %d: both candidates at order %d = %s [LC-R38 probe, LT-1]"
                        % (lt["pool"], a.inter_order, lt["order"], LT1_ORDER_RULE))

        def log2(msg):
            if msg.startswith("THIN POOL"):
                if old_head:
                    msg = msg.replace(old_head, new_head, 1)
                msg += " [LT-1] legacy rows in pool"
            self.log(msg)
        if lt["thin"]:
            vec, meta = S.best_start(self.seed, pool, g, N0, a.prec, inter_order=a.inter_order, pert_max=a.pert_max,
                                     scan=a.scan, probe=probe, log=log2, weak_fixed=a.weak_fixed, thin_route=a.thin_route)
        else:
            if a.scan:
                self.log("  --scan %s ignored: [LT-1] the probe route of a pool with legacy-pool rows"
                         % ",".join(str(o) for o in a.scan))
            vec, meta = S._thin_start(self.seed, self.lt1_nearest(lt, g), g, int(N0), a.prec, a.inter_order,
                                      lt["standard_route"], a.thin_route, probe, "g2", None, log2, a.weak_fixed)
        meta["lt1"] = self.lt1_record(lt)
        return vec, meta

    def lt1_dry(self, g, N0, pool, lt):
        """The start of lt1_start in a dry run, without calls: (the vector shown, its meta, the candidate of
        InterpolateIn)."""
        a = self.a
        pts = lt["same"] if lt["thin"] else self.lt1_nearest(lt, g)
        if lt["thin"]:
            vec, meta = S.best_start(self.seed, pool, g, N0, a.prec, inter_order=a.inter_order, pert_max=a.pert_max,
                                     weak_fixed=a.weak_fixed, thin_route=a.thin_route)
        else:
            vec, meta = S._thin_start(self.seed, pts, g, int(N0), a.prec, a.inter_order, lt["standard_route"],
                                      a.thin_route, None, "g2", None, None, a.weak_fixed)
        vi = S.build_start("InterpolateIn", self.seed, pts, g, int(N0), len(pts), a.prec, weak_fixed=a.weak_fixed)
        meta["lt1"] = self.lt1_record(lt)
        return vec, meta, vi

    def legacy_line(self):
        """The log line on the point of the text bank and its checks."""
        _v, m = self.legacy
        gz, am = m["gauge"], m["amplitudes"]
        return ("LEGACY START [LC-R54] route: %s bank %s sha256 %s g_start %s cutP %d N0 %d prec %d engine %s (gauge "
                "%s%s): the start's zeros %s = the engine's %s (bank slots %s; other exact zeros %s); A_3 = %s I, A_4 = "
                "%s I at Delta %s, mt %s; strings %s; padded %s; legacy error %s digits %s values %s; Im(Delta) of the row %s "
                "(recorded, not refused [TII-R6]); %s"
                % (LEGACY_ROUTE, m["bank"], m["bank_sha256"], m["g_start"], m["cutP"], m["N0"], m["prec"], self.eng,
                   P.engine_gauge(self.eng), ", row-3 map" if m["mapped"] else "", gz["start_zeros"],
                   gz["engine_zeros"], gz["bank_slots"], gz["other_zero_slots"], am["A3_im"], am["A4_im"], am["Delta"],
                   am["mt"], m["strings"], m["padded"], m["legacy_error"], m["legacy_digits"], m["legacy_values"],
                   m.get("legacy_Delta_im"), self.legacy_bar_text(m)))

    def legacy_bar_text(self, m):
        """The part of legacy_line that states the bar on Delta, before the probe is known."""
        ev = m.get("legacy_error_value")
        te = ("%.6e" % (LEGACY_DDELTA_FACTOR * Decimal(ev))) if ev is not None else "none"
        return ("Delta-continuity bar [LS-R3][LS-R6][LG-1] %s: 10 x error = %s, 10 x |dDelta_probe| = from the first call's "
                "probe at N0 %d [LG-1][TII-R3], floor %s; before the probe: bar [LS-R3][LS-R6] %s = %s"
                % (LEGACY_BAR_RULE_LG1, te, int(m["N0"]) + 2, format(LEGACY_DDELTA_FLOOR, "g"), LEGACY_BAR_RULE,
                   m.get("ddelta_bar")))

    def legacy_first_result(self, g, N0, rec, sol, conv, meta):
        """Judge the first call from a text bank: the check of c_{a,0} (exit 7), the comparison of Delta with the file
        (exit 7), and, when the call did not converge, the stop of the run (exit 5). It returns only when the solution
        may be stored."""
        st, c = self.st, self.st["counts"]
        echo = legacy_echo_check(rec, self.state, self.eng, self.a.prec)
        meta["echo"] = echo
        ls = st.setdefault("legacy_start", {})
        d = rec.get("diagnostics") or {}
        ls["first_call"] = dict(time=now(), tag=os.path.basename(rec.get("out_json") or "")[:-5] or None,
                                exit=rec.get("exit"), errorcode=rec.get("errorcode"),
                                iterations=rec.get("iterations"), E_norm2=d.get("E_norm2"), dDelta=d.get("dDelta"),
                                converged=conv, echo=echo)
        self.log("LEGACY ECHO [LC-R54] g %s N0 %d: the engine's c_{a,0} vs A_a(Delta) g^-mt_a, max relative deviation "
                 "%s (rows %s; bar %s); the engine's forced zeros %s: %s%s"
                 % (fstr(g), N0, echo.get("max_rel"), echo.get("rel"), echo["bar"], echo.get("gauge"),
                    {True: "ok", False: "FAIL", None: "not checked"}[echo["ok"]],
                    (" - " + echo["why"]) if echo.get("why") else ""))
        if echo["ok"] is False:
            self.save_status()
            raise Stop(EXIT_GUARD, "GUARD LEGACY ECHO FAIL at g %s: %s; nothing banked [LC-R54]"
                       % (fstr(g), echo.get("why")), True)
        if conv:
            lm = self.legacy[1] if self.legacy is not None else meta
            dp, pnote = None, None
            if lm.get("legacy_error_value") is not None:
                prb, dp = self.legacy_guard_probe(g, N0, rec, sol)
                meta["ddelta_probe"] = ls["first_call"]["ddelta_probe"] = prb
                pnote = None if dp is not None else (prb.get("why") or LEGACY_PROBE_NOT_CONVERGED)
            dc = legacy_ddelta_check(rec.get("Delta"), lm.get("legacy_Delta"), lm.get("legacy_error_value"),
                                     ddelta_probe=dp, probe_note=pnote)
            meta["ddelta_legacy"] = ls["first_call"]["ddelta_legacy"] = dc
            self.log("LEGACY DELTA [LS-R3] g %s N0 %d: Delta_engine %s Delta_legacy %s |dDelta| %s; legacy error %s, bar [LS-R6] "
                     "%s = %s without the probe term; %s: %s%s"
                     % (fstr(g), N0, dc["Delta_engine"], dc["Delta_legacy"], dc["ddelta"], dc["error"], LEGACY_BAR_RULE,
                        dc["bar0"], self.legacy_lg1_text(dc), "ok" if dc["ok"] else "FAIL",
                        (" - " + dc["why"]) if dc.get("why") else ""))
            if not dc["ok"]:
                self.save_status()
                raise Stop(EXIT_GUARD, "GUARD LEGACY JUMP at g %s N0 %d [LS-R3]: %s; Delta_engine %s, Delta_legacy %s, "
                           "|Delta_engine - Delta_legacy| %s, the legacy row's own error %s, the bar %s = %s without the "
                           "probe term, %s; nothing banked [LC-R54][LS-R3][LS-R6][LG-1]"
                           % (fstr(g), N0, dc["why"], dc["Delta_engine"], dc["Delta_legacy"], dc["ddelta"], dc["error"],
                              LEGACY_BAR_RULE, dc["bar0"], self.legacy_lg1_text(dc)), True)
            ls["banked"] = True
            self.legacy = None
            return
        cls = self.classify(rec, sol)
        c["class_" + cls] = c.get("class_" + cls, 0) + 1
        c["failures"] += 1
        c["consecutive_failures"] += 1
        c["cheap_streak"] = 0
        ls["first_call"]["class"] = cls
        self.log("FAILURE CLASS %s g %s |E|^2 %s dDelta %s NI %s N0 %d (the legacy first call [LC-R54]: no follow-up, "
                 "no halving, no retry from another point)%s"
                 % (cls, fstr(g), _e(rec, "E_norm2"), _e(rec, "dDelta"), st["NI"], N0,
                    (" non-gluing: glue_corr final %s" % rec["glue_gate"].get("final_corr")) if cls == "G" else ""))
        self.save_status()
        raise Stop(EXIT_STALLED, "LEGACY START FAILED at g %s N0 %d (class %s, |E|^2 %s, iterations %s): the chain stops "
                   "for review; no automatic retry from another point [LC-R54]"
                   % (fstr(g), N0, cls, _e(rec, "E_norm2"), rec.get("iterations")), True)

    @staticmethod
    def legacy_lg1_text(dc):
        """The bar of legacy_ddelta_check with its terms, for the log line and the message of a failure."""
        if dc.get("bar") is None:
            return "[LG-1] the bar %s: %s" % (LEGACY_BAR_RULE_LG1, dc.get("why"))
        if dc.get("term_probe") is None:
            return ("[LG-1] %s (|dDelta_probe| not available): the bar applied %s = %s"
                    % (dc.get("probe_note") or LEGACY_PROBE_NOT_CONVERGED, LEGACY_BAR_RULE, dc["bar"]))
        return ("[LG-1] with it %s = max(%s, %s, %s) = %s (|dDelta_probe| %s; binds: %s)"
                % (LEGACY_BAR_RULE_LG1, dc["term_error"], dc["term_probe"], dc["floor"], dc["bar"], dc["probe"],
                   dc["binds"]))

    def legacy_guard_probe(self, g, N0, rec, sol):
        """The probe at N0 + 2 of the first call from a text bank, which is not stored: (dict for the records,
        |Delta(N0 + 2) - Delta(N0)| or None when it did not converge)."""
        N1 = int(N0) + 2
        ni, ncb = self.rec_knobs(rec)
        prec_, _psol, pconv, _pt = self.engine(sol.resized(N1), self.a.maxiter, LEGACY_PROBE_SUFFIX, ni=ni, ncb=ncb)
        d = prec_.get("diagnostics") or {}
        kn = prec_.get("knobs") or {}
        out = dict(N0=N1, from_N0=int(N0), tag=os.path.basename(prec_.get("out_json") or "")[:-5] or None,
                   converged=pconv, exit=prec_.get("exit"), errorcode=prec_.get("errorcode"),
                   iterations=prec_.get("iterations"), E_norm2=d.get("E_norm2"), NI=kn.get("NI"), NCb=kn.get("NCb"),
                   maxiter=int(self.a.maxiter), Delta_probe=None, ddelta_probe=None, why=None)
        val = None
        if pconv:
            cx = L._ctx(400)
            try:
                dp_, de_ = L.to_pair(prec_["Delta"], 400)[0], L.to_pair(rec["Delta"], 400)[0]
                val = abs(cx.subtract(dp_, de_))
                out["Delta_probe"], out["ddelta_probe"] = format(cx.plus(dp_), ".60g"), "%.4e" % val
            except (KeyError, TypeError, ValueError, ArithmeticError) as exc:
                val = None
                out["why"] = "%s (unreadable Delta: %s)" % (LEGACY_PROBE_NOT_CONVERGED, type(exc).__name__)
        else:
            out["why"] = LEGACY_PROBE_NOT_CONVERGED
        self.log("LEGACY PROBE [LG-1] g %s N0 %d -> %d: the first call's own same-g probe (NI %s NCb %s, maxiter %d, the "
                 "first call's knobs [LC-R43]): %s%s"
                 % (fstr(g), int(N0), N1, kn.get("NI"), kn.get("NCb"), int(self.a.maxiter),
                    ("converged, Delta(N0+2) %s, |dDelta_probe| = |Delta(N0+2) - Delta(N0)| %s" % (out["Delta_probe"],
                                                                                                out["ddelta_probe"]))
                    if val is not None else out["why"],
                    "" if val is not None else " - the bar stays %s [LG-1]" % LEGACY_BAR_RULE))
        return out, val

    def knobs(self, N0, maxiter, ni=None, ncb=None):
        """The parameters of a call at N0. ni, ncb: default the current values of the run; a call that repeats a
        stored point passes those of that point."""
        a = self.a
        return dict(prec=a.prec, N0=int(N0), NCb=int(self.st["NCb"] if ncb is None else ncb),
                    NI=int(self.st["NI"] if ni is None else ni), lc=self.lc_of(N0), DH=a.DH,
                    precDelta=a.precDelta, precssf=a.precssf, maxiter=int(maxiter),
                    mult=self.state.T, multnew=self.state.sol)

    def lc_of(self, N0):
        """The number of nodes at N0: --lc when it is positive, else the rule --lc-rule."""
        a, N0 = self.a, int(N0)
        if a.lc and int(a.lc) > 0:
            return int(a.lc)
        rule = getattr(a, "lc_rule", "offset")
        if rule == "double":
            return 2 * N0 + 2
        if rule == "triple":
            return 3 * N0
        return P.lc_default(N0, self.state)

    @staticmethod
    def rec_knobs(rec):
        """(NI, NCb) of a record, for a call that repeats its point, or (None, None) when it holds none."""
        kn = (rec or {}).get("knobs") or {}
        try:
            return int(kn["NI"]), int(kn["NCb"])
        except (KeyError, TypeError, ValueError):
            return None, None

    def engine_quit(self, rec):
        """The convergence test of the program itself: "errorcode0", "quirk" or None (module docstring)."""
        if rec.get("exit") not in (P.EXIT_CONVERGED, P.EXIT_MAXITER) or rec.get("errorcode") is None:
            return None
        if rec["errorcode"] == 0:
            return "errorcode0"
        d = rec.get("diagnostics", {})
        try:
            ok = (Decimal(d["E_norm2"]) < Decimal(10) ** (-self.a.precssf)
                  and abs(Decimal(d["dDelta"])) < Decimal(10) ** (-self.a.precDelta))
        except (KeyError, ArithmeticError):
            return None
        return "quirk" if ok else None

    def glue_gate(self, rec):
        """The gluing test of a record: a dict with ok, the first and the last gluing deviation, the drop in decades,
        the bars and the reason of a failure."""
        a = self.a
        out = dict(ok=False, accept="%.1e" % a.glue_accept, drop_bar=a.glue_drop, floor="%.1e" % a.glue_floor)
        dg = rec.get("glue_dev") or []
        if not dg:
            out["why"] = "no glue_dev in the record"
            return out
        try:
            g0, gf = abs(Decimal(dg[0])), abs(Decimal(dg[-1]))
            gam = float(Decimal(rec.get("gamma", "0")))
        except (ArithmeticError, ValueError, TypeError):
            out["why"] = "unreadable glue_dev/gamma"
            return out
        sp = Decimal(1)
        f_corr, s_corr = gf / sp, g0 / sp
        if gf == 0:
            drop = float("inf")
        elif g0 == 0:
            drop = float("-inf")
        else:
            drop = float((g0 / gf).log10())
        ok_final = f_corr < a.glue_accept
        ok_drop = a.glue_drop <= 0 or drop >= a.glue_drop or f_corr < a.glue_floor
        out.update(ok=bool(ok_final and ok_drop), start="%.3e" % g0, final="%.3e" % gf, start_corr="%.3e" % s_corr,
                   final_corr="%.3e" % f_corr, drop=("%.2f" % drop), sin_pi_gamma="n/a (raw measure [TII-R4])")
        if not ok_final:
            out["why"] = "final glue_corr %.3e >= %.1e" % (f_corr, a.glue_accept)
        elif not ok_drop:
            out["why"] = "drop %.2f < %s decades and final glue_corr %.3e >= %.1e" % (drop, a.glue_drop, f_corr,
                                                                                    a.glue_floor)
        return out

    def converged(self, rec):
        """The test of the program and the gluing test together: "errorcode0", "quirk" or None. The gluing test is
        kept in rec["glue_gate"]."""
        q = self.engine_quit(rec)
        if q is None:
            return None
        gate = self.glue_gate(rec)
        rec["glue_gate"] = gate
        if not gate["ok"]:
            rec["engine_quit"] = q
            return None
        return q

    @staticmethod
    def glue_corr_final(rec):
        """The last gluing deviation of a record that passed through converged, as a Decimal, or None."""
        try:
            return Decimal(rec["glue_gate"]["final_corr"])
        except (KeyError, TypeError, ArithmeticError):
            return None

    def tag(self, g, N0, suffix=""):
        base = "%s_%s_N0%d%s" % (self.state.name, ftag(g), N0, suffix)
        t, n = base, 1
        while os.path.exists(os.path.join(self.dirs["logs"], t + ".json")):
            n += 1
            t = "%s_r%d" % (base, n)
        return t

    def engine(self, vec, maxiter, suffix, ni=None, ncb=None):
        """One call of the program from the starting vector vec: (record, solution or None, verdict of the acceptance
        tests or None, None). suffix: the ending of the log files; ni, ncb: as in knobs."""
        if os.path.exists(self.stopfile):
            raise Stop(EXIT_STOPPED, "STOPPED found before an engine call: %s" % open(self.stopfile).read().strip()[:200])
        ok, sha = P.check_engine_sha(self.eng)
        if not ok:
            raise Stop(EXIT_GUARD, "GUARD engine source SHA-256 mismatch before an engine call: %s" % sha, True)
        t = None
        v = vec
        if self.mapped:
            v, t = vec.regauge_row3()
        gam, rows = v.to_engine(self.a.prec)
        tag = self.tag(vec.g, vec.N0, suffix)
        out_json = os.path.join(self.dirs["logs"], tag + ".json")
        knobs = self.knobs(vec.N0, maxiter, ni, ncb)
        self.st["counts"]["engine_calls"] += 1
        self.st["current"] = dict(tag=tag, g=fstr(vec.g), N0=vec.N0, since=now())
        self.save_status()
        try:
            argv_preview = P.build_argv(self.binary, self.state, vec.g, knobs, gam, rows, engine=self.eng, s4=self.s4,
                                        seeds_dir=self.seeds_dir)
        except P.GuardError as exc:
            raise Stop(EXIT_GUARD, "GUARD %s: %s [TII-R2]" % (tag, exc), True)
        self.log("ENGINE %s g %s N0 %d maxiter %d NI %d NCb %d" % (tag, fstr(vec.g), vec.N0, maxiter, knobs["NI"],
                                                                   knobs["NCb"]))
        self.log("ARGV %s %s" % (tag, json.dumps(argv_preview)))
        rec = P.run_point(self.state, vec.g, knobs, {"gamma": gam, "c": rows}, binary=self.binary,
                          timeout_s=self.a.timeout, out_json=out_json, engine=self.eng, s4=self.s4,
                          seeds_dir=self.seeds_dir)
        self.st.pop("current", None)
        so = os.path.join(self.dirs["logs"], tag + ".stdout.txt")
        if os.path.exists(so):
            os.rename(so, os.path.join(self.dirs["logs"], tag + ".log"))
        if rec.get("reason", "").startswith(("engine source SHA-256 mismatch", "engine/binary mismatch")):
            raise Stop(EXIT_GUARD, "GUARD " + rec["reason"], True)
        if rec.get("exit") == P.EXIT_GUARD:
            raise Stop(EXIT_GUARD, "GUARD %s: %s [TII-R2]" % (tag, rec.get("reason")), True)
        conv = self.converged(rec)
        sol = None
        if rec.get("errorcode") is not None:
            try:
                sol, _info = S.Vec.from_engine(self.state, rec, self.a.prec)
            except L.GaugeError as exc:
                raise Stop(EXIT_GUARD, "GUARD %s: %s [TII-R2]" % (tag, exc), True)
            if self.mapped:
                sol, _t2 = sol.unregauge_row3()
        q = S.start_quality(rec, vec)
        self.log("  -> exit %s errorcode %s it %s |E|^2 %s%s dDelta %s glue %s (start raw |glue_dev[0]| [TII-R4] "
                 "%s) shift %s wall %.1f s RSS %.1f MB converged %s Delta %s%s"
                 % (rec.get("exit"), rec.get("errorcode"), rec.get("iterations"),
                    _e(rec, "E_norm2"), " (= E0, the start)" if rec.get("iterations") == 0 else "", _e(rec, "dDelta"),
                    ",".join("%.2e" % abs(Decimal(x)) for x in rec.get("glue_dev", [])), S._g(q, "glue_corr"),
                    ",".join("%.2e" % abs(Decimal(x)) for x in rec.get("q_shift_dev", [])[-1:]),
                    rec.get("wall_s", 0), rec.get("maxrss_mb", 0), conv, (rec.get("Delta") or "-")[:40],
                    (" reason: " + rec["reason"]) if rec.get("reason") else ""))
        gate = rec.get("glue_gate")
        if gate and not gate["ok"]:
            self.log("  GLUE GATE FAIL (non-gluing, not banked) %s g %s N0 %d: engine %s, |glue_dev| start %s final "
                     "%s, raw final %s (bar %s) [TII-R4], drop %s decades (bar %s, or final raw glue < %s): %s"
                     % (tag, fstr(vec.g), vec.N0, rec.get("engine_quit"), gate.get("start"), gate.get("final"),
                        gate.get("final_corr"), gate["accept"], gate.get("drop"), gate["drop_bar"], gate["floor"],
                        gate.get("why")))
        return rec, sol, conv, t

    def bank(self, kind, rec, sol, conv, start_meta, t, start_vec=None):
        q = S.start_quality(dict(rec, iterations=None), start_vec)
        r = dict(type="bank", qsc_type="II", kind=kind, g=fstr(sol.g), N0=sol.N0, vec=sol.to_json(), rec=rec, converged=conv,
                 E_norm2=rec.get("diagnostics", {}).get("E_norm2"), Delta=rec.get("Delta"), time=now(),
                 job=os.environ.get("SLURM_JOB_ID"),
                 start=dict(start_meta, start_dev_glue=S._g(q, "glue"), start_glue_corr=S._g(q, "glue_corr"),
                            gauge_map_t=(str(t) if t is not None else None)))
        self.db.append(sol.N0, r)
        self.st["counts"][kind] = self.st["counts"].get(kind, 0) + 1
        if kind in ("walk", "good"):
            self.st["last_bank"] = dict(g=fstr(sol.g), N0=sol.N0, Delta=rec.get("Delta"), kind=kind,
                                        iterations=rec.get("iterations"), E_norm2=r["E_norm2"],
                                        wall_s=rec.get("wall_s"), time=r["time"])
        self.log("BANK %s g %s N0 %d Delta %s it %s |E|^2 %s (%s)" % (kind, fstr(sol.g), sol.N0,
                                                                     (rec.get("Delta") or "")[:42],
                                                                     rec.get("iterations"), _e(rec, "E_norm2"), conv))
        self.save_status()

    def start(self, g, N0, kind):
        a = self.a
        sfv = self.start_file_first(g, N0, kind) if getattr(self, "sf", None) is not None else None
        if sfv is not None:
            return sfv
        if (self.legacy is not None and kind == "walk" and Fraction(g) == self.legacy[0].g
                and int(N0) == self.legacy[0].N0):
            lv, lm = self.legacy
            self.log("START %s g %s N0 %d route %s bank %s sha256 %s g_start %s cutP %d [LC-R54]"
                     % (kind, fstr(g), N0, LEGACY_ROUTE, lm["bank"], lm["bank_sha256"], lm["g_start"], lm["cutP"]))
            v = lv.copy()
            v.route = dict(lv.route)
            return v, dict(lm)
        pool = self.db.vecs()
        if self.legacy_pool:
            self.lt1_prepare(g, N0)
        lpool = self.legacy_pool_in(pool) if self.legacy_pool else []
        pool = pool + lpool

        def probe(v, thin=False):
            sfx = ("_thin%s%s" % ("weak" if v.route.get("route") == "InterpolateWeak" else "in", v.route.get("order"))
                   if thin else "_scan%s" % v.route.get("order"))
            rec, _sol, _c, _t = self.engine(v, 0, sfx)
            return S.start_quality(rec, v) if rec.get("errorcode") is not None else None
        lt = self.lt1_plan(g, N0, pool, lpool) if lpool else None
        if lt is not None:
            vec, meta = self.lt1_start(g, N0, pool, lt, probe)
        else:
            try:
                vec, meta = S.best_start(self.seed, pool, g, N0, a.prec, inter_order=a.inter_order, pert_max=a.pert_max,
                                         scan=a.scan, probe=probe, log=self.log, weak_fixed=a.weak_fixed,
                                         thin_route=a.thin_route)
            except ValueError as exc:
                if not getattr(self.seed, "odd", False):
                    raise
                raise Stop(EXIT_GUARD, "GUARD %s [OS-4][OS-R1]" % exc, True)
        tr = meta.get("thin_route")
        ltail = ""
        if lpool:
            used = set(meta.get("points") or [])
            ltail = (" legacy-pool rows [LR-1] in the pool %s, among the start's points %s"
                     % ([fstr(v.g) for v in lpool if v.N0 == int(N0)] + ["N0 %d: %s" % (v.N0, fstr(v.g)) for v in lpool
                                                                         if v.N0 != int(N0)],
                        [fstr(v.g) for v in lpool if fstr(v.g) in used and v.N0 == int(N0)]))
            meta["legacy_pool"] = [fstr(v.g) for v in lpool if fstr(v.g) in used and v.N0 == int(N0)]
        self.log("START %s g %s N0 %d route %s order %s points %s%s%s%s"
                 % (kind, fstr(g), N0, meta.get("route"), meta.get("order"), meta.get("points"),
                    (" zero-slots %s" % meta["zero_slots"]) if meta.get("zero_slots") else "",
                    (" thin-pool %s (E0 weak %s, in %s)" % (tr["mode"], tr["E0_weak"], tr["E0_in"])) if tr else "",
                    ltail))
        return vec, meta

    def shift_control(self, rec):
        """The rule for NI, applied to the record of a call; True when NI was raised."""
        ds = rec.get("q_shift_dev") or []
        if not ds:
            return False
        x = abs(Decimal(ds[-1]))
        if x == 0:
            return False
        l10 = float(x.log10())
        tol = float(self.a.shift_tol)
        if l10 > -tol:
            newsh = int(math.ceil((l10 + tol) / 0.4))
            inc = newsh if newsh % 2 == 0 else newsh + 1
            self.st["NI"] = int(self.st["NI"]) + inc
            self.log("SHIFT log10|q_shift_dev| = %.2f > -%.0f: NI += %d -> NI %d, NCb %d unchanged (from the next engine "
                     "call)" % (l10, tol, inc, self.st["NI"], int(self.st["NCb"])))
            return True
        return False

    def probe_at(self, sol, N1, why="probe", trigger=None, rec=None):
        """The probe of the solution sol at the truncation N1: (record, verdict). It is stored when it is accepted; a
        probe that an interrupted job has already stored is used again. rec: the record of sol, whose NI and NCb are
        used; trigger: what caused the probe."""
        b = self.db.banks(N1).get(sol.g)
        if b is not None and b.get("kind") == "probe":
            self.log("PROBE g %s N0 %d was banked before an interruption: reused, not re-run" % (fstr(sol.g), N1))
            return b["rec"], b.get("converged")
        ni, ncb = self.rec_knobs(rec)
        prec_, psol, pconv, pt = self.engine(sol.resized(N1), self.a.maxiter, "_probe", ni=ni, ncb=ncb)
        if pconv:
            meta = dict(route="probe", from_N0=sol.N0, why=why)
            if trigger is not None:
                meta["trigger"] = trigger
            self.bank("probe", prec_, psol, pconv, meta, pt, sol.resized(N1))
        return prec_, pconv

    def ladder(self, g, N0, N1, why):
        """Raise the truncation from N0 to N1: the inter-order nearest stored points below g are recomputed at N1 from
        their vectors padded with zeros, except those already stored there. A point that fails stops the run (exit
        5)."""
        a = self.a
        lower = [v for v in self.db.vecs(N0) if v.g < g]
        have = set(v.g for v in self.db.vecs(N1))
        rows = sorted(lower, key=lambda v: (g - v.g, v.g))[:a.inter_order]
        cands = [v for v in rows if v.g not in have]
        skip = [v for v in rows if v.g in have]
        self.log("SWITCH N0 %d -> %d (%s): ladder at %s%s"
                 % (N0, N1, why, [fstr(v.g) for v in cands],
                    ("; [LD-1] rows banked at N0 %d, not re-run: %s" % (N1, [fstr(v.g) for v in skip])) if skip else ""))
        banks0 = self.db.banks(N0)
        rungs = [(v,) + self.rec_knobs((banks0.get(v.g) or {}).get("rec")) for v in cands]
        self.log("LADDER knobs [LC-R43]: each rung at its bank's own NI/NCb %s (the walk now NI %s NCb %s)"
                 % ([(fstr(v.g), ni, ncb) for v, ni, ncb in rungs], self.st["NI"], self.st["NCb"]))
        for v, rni, rncb in rungs:
            lrec, lsol, lconv, lt = self.engine(v.resized(N1), a.maxiter, "_lad", ni=rni, ncb=rncb)
            if not lconv:
                self.save_status()
                raise Stop(EXIT_STALLED, "LADDER RUNG FAILED g %s -> N0 %d after %s: a finding, "
                           "the walk stops for review [LC-R16]" % (fstr(v.g), N1, why), True)
            self.bank("ladder", lrec, lsol, lconv, dict(route="ladder", from_N0=N0), lt, v.resized(N1))
        self.st["N0"] = N1
        self.st["counts"]["switches"] += 1
        self.st["counts"]["cheap_streak"] = 0
        self.log("SWITCH DONE: N0 = %d (pool at N0 %d: %d banks)" % (N1, N1, len(self.db.vecs(N1))))
        self.save_status()

    def probe_and_switch(self, sol, rec, trigger="cadence"):
        """Probe the stored solution sol at N0 + 2, record the difference of Delta, and raise N0 when it exceeds
        --probe-tol. trigger: "cadence" (--probe-every) or "glue" (--probe-glue)."""
        a = self.a
        N1 = sol.N0 + 2
        self.st["counts"]["banks_since_probe"] = 0
        prec_, pconv = self.probe_at(sol, N1, trigger=trigger, rec=rec)
        pkn = (prec_ or {}).get("knobs") or {}
        pk = "probe NI %s NCb %s (the bank's own; the walk now NI %s NCb %s) [LC-R43]" % (
            pkn.get("NI"), pkn.get("NCb"), self.st["NI"], self.st["NCb"])
        if not pconv:
            self.log("PROBE FAILED g %s N0 %d -> %d (not converged; a stalled probe says nothing): staying at N0 %d; %s"
                     % (fstr(sol.g), sol.N0, N1, sol.N0, pk))
            self.st["last_probe"] = dict(g=fstr(sol.g), N0=sol.N0, dDelta=None, converged=False, trigger=trigger,
                                         time=now())
            self.save_status()
            return
        dd = Decimal(prec_["Delta"]) - Decimal(rec["Delta"])
        if self.db.banks(sol.N0).get(sol.g, {}).get("dDelta_probe") is None:
            self.db.append(sol.N0, dict(type="annotate", qsc_type="II", g=fstr(sol.g), N0=sol.N0, dDelta_probe=str(dd), probe_N0=N1,
                                        trigger=trigger, time=now()))
        self.st["last_probe"] = dict(g=fstr(sol.g), N0=sol.N0, dDelta=str(dd), converged=pconv, trigger=trigger,
                                     time=now())
        self.log("PROBE g %s N0 %d -> %d: dDelta_probe = %.4e (tol %s, trigger %s); %s"
                 % (fstr(sol.g), sol.N0, N1, dd, a.probe_tol, trigger, pk))
        self.save_status()
        if abs(dd) <= a.probe_tol:
            return
        self.ladder(sol.g, sol.N0, N1, "|dDelta_probe| %.3e > %s at g %s" % (abs(dd), a.probe_tol, fstr(sol.g)))

    def walk_points(self):
        c = self.st["counts"]
        return c.get("walk", 0) + c.get("good", 0)

    def has_bank(self, g):
        g = Fraction(g)
        return any(g in self.db.banks(n0) for n0 in self.db.N0s())

    def crossed_good(self, g, dg):
        """The multiples of --good that the step from g to g + dg crosses and that are still to be computed."""
        a = self.a
        if a.good <= 0:
            return []
        done = set(Fraction(x) for x in self.st["done_good"])
        out, m = [], int(g // a.good) + 1
        while m * a.good < g + dg:
            hg = m * a.good
            if hg > g and hg not in done and hg <= a.gmax:
                out.append(hg)
            m += 1
        return out

    def good_attempt(self, hg):
        """One attempt at the multiple hg of --good: stored, or noted for one more attempt after the next step, or,
        after a second failure, listed in good_gaps."""
        st = self.st
        x = fstr(hg)
        if self.has_bank(hg):
            if x in st["good_retry"]:
                st["good_retry"].remove(x)
            if x not in st["done_good"]:
                st["done_good"].append(x)
            self.save_status()
            return
        retry = x in st["good_retry"]
        vec, meta = self.start(hg, int(st["N0"]), "good")
        rec, sol, conv, t = self.engine(vec, self.a.maxiter, "_good")
        if retry:
            st["good_retry"].remove(x)
        if conv:
            self.bank("good", rec, sol, conv, meta, t, vec)
            st["done_good"].append(x)
        elif retry:
            st["done_good"].append(x)
            st["good_gaps"].append(x)
            self.log("GOOD POINT g %s FAILED twice: a gap in the grid" % x)
        else:
            st["good_retry"].append(x)
            self.log("GOOD POINT g %s FAILED: retried once after the next walk bank" % x)
        self.save_status()

    def retry_good(self, g):
        """The second attempt at the multiples of --good that failed once and lie below g."""
        for x in list(self.st["good_retry"]):
            if Fraction(x) < g and self.walk_points() < self.a.max_points:
                self.log("GOOD POINT g %s RETRY after the walk bank at g %s" % (x, fstr(g)))
                self.good_attempt(Fraction(x))

    def good_points(self, g, dg):
        a, pb = self.a, self.st["post_bank"]
        for x in list(pb["good_due"]):
            hg = Fraction(x)
            if x not in self.st["done_good"] and self.walk_points() < a.max_points:
                self.log("GOOD POINT g %s crossed by the step %s -> %s" % (x, fstr(g), fstr(g + dg)))
                self.good_attempt(hg)
            pb["good_due"].remove(x)
            self.save_status()

    def banked_at(self, g, N0):
        b = self.db.banks(int(N0))[Fraction(g)]
        return S.Vec.from_json(b["vec"], self.state), b["rec"]

    def post_bank(self):
        """What follows a stored step in g: the second attempts at multiples of --good, the probe when it is due, the
        doubling of dg, the multiples of --good that the next step crosses, and the next g. Its state is in
        status.json, so that a job killed on the way continues here."""
        a, st = self.a, self.st
        c = st["counts"]
        pb = st["post_bank"]
        g, dg = Fraction(pb["g"]), Fraction(pb["dg"])
        self.retry_good(g)
        if pb.get("probe_due"):
            sol, rec = self.banked_at(g, pb["N0"])
            trig = pb.get("probe_trigger") or "cadence"
            if trig == "glue":
                self.log("PROBE TRIGGER g %s raw glue %.3e [TII-R4] > probe-glue %.1e (banks since the last probe %d, "
                         "probe-every %d): the same-g probe at N0 %d runs at this bank [LC-R39]"
                         % (fstr(g), self.glue_corr_final(rec) or 0, a.probe_glue, c["banks_since_probe"],
                            a.probe_every, int(pb["N0"]) + 2))
            self.probe_and_switch(sol, rec, trigger=trig)
            pb["probe_due"] = False
            self.save_status()
        if pb.get("good_due") is None:
            if c["cheap_streak"] >= 3 and 2 * dg <= a.dg_max:
                dg *= 2
                c["cheap_streak"] = 0
                self.log("DOUBLED dg -> %s (three consecutive banks with <= 3 iterations)" % fstr(dg))
            pb["dg"] = fstr(dg)
            pb["good_due"] = [fstr(x) for x in self.crossed_good(g, dg)]
            self.save_status()
        self.good_points(g, dg)
        st["g"], st["dg"] = fstr(g + dg), fstr(dg)
        st.pop("post_bank", None)
        self.log("NEXT g %s dg %s N0 %s" % (st["g"], st["dg"], st["N0"]))
        self.save_status()

    def classify(self, rec, sol):
        """The class of a call that was not accepted: "S", "P", "G" or "H" (module docstring)."""
        if rec.get("engine_quit") and not (rec.get("glue_gate") or {}).get("ok", True):
            return "G"
        if sol is None or rec.get("errorcode") != 1:
            return "H"
        d = rec.get("diagnostics", {})
        try:
            E, dD = abs(Decimal(d["E_norm2"])), abs(Decimal(d["dDelta"]))
            bar_d, bar_e = Decimal(10) ** (-self.a.precDelta), Decimal(10) ** (-self.a.precssf)
            if dD < bar_d and E >= bar_e:
                return "P"
            if bar_d <= dD < Decimal("1e-12"):
                return "S"
        except (KeyError, TypeError, ArithmeticError):
            pass
        return "H"

    def failure_followup(self, g, N0, rec, sol, meta):
        """Classify a failed step and make what follows for the classes S and P (module docstring). Returns None when dg
        is to be halved, else a dict on the solution that was stored, at N0 or, after a probe of class P, at N0 + 2."""
        a, c = self.a, self.st["counts"]
        cls = self.classify(rec, sol)
        c["class_" + cls] = c.get("class_" + cls, 0) + 1
        self.log("FAILURE CLASS %s g %s |E|^2 %s dDelta %s NI %s N0 %d%s"
                 % (cls, fstr(g), _e(rec, "E_norm2"), _e(rec, "dDelta"), self.st["NI"], N0,
                    (" non-gluing: raw glue final %s [TII-R4], drop %s decades -> halving [LC-R32]"
                     % (rec["glue_gate"].get("final_corr"), rec["glue_gate"].get("drop"))) if cls == "G" else ""))
        self.save_status()
        if cls == "S":
            crec, csol, cconv, ct = self.engine(sol, a.maxiter, "_cont")
            if cconv:
                self.bank("walk", crec, csol, cconv, dict(meta, followup="S: continued from the returned iterate"), ct,
                          sol)
                return dict(rec=crec, N0=N0, cheap=False, probe_done=False)
            self.log("FAILURE S g %s: the continuation did not converge -> H" % fstr(g))
            return None
        if cls != "P":
            return None
        if self.shift_control(rec):
            rrec, rsol, rconv, rt = self.engine(sol, a.maxiter, "_shift")
            if rconv:
                self.bank("walk", rrec, rsol, rconv, dict(meta, followup="P: re-run after the shift rule raised NI"),
                          rt, sol)
                return dict(rec=rrec, N0=N0, cheap=False, probe_done=False)
            self.log("FAILURE P g %s: the re-run with NI %s did not converge -> H" % (fstr(g), self.st["NI"]))
            return None
        N1 = N0 + 2
        why = "a plateau at g %s converged at N0 %d by the probe" % (fstr(g), N1)
        prec_, pconv = self.probe_at(sol, N1, why="plateau", rec=rec)
        if not pconv:
            self.log("FAILURE P g %s: the probe at N0 %d did not converge -> H" % (fstr(g), N1))
            return None
        self.st["last_probe"] = dict(g=fstr(g), N0=N0, dDelta=None, converged=pconv, plateau=True, time=now())
        self.ladder(g, N0, N1, why)
        return dict(rec=prec_, N0=N1, cheap=False, probe_done=True)

    def walk(self):
        a, st = self.a, self.st
        if st.get("post_bank"):
            self.post_bank()
        while True:
            g, dg, N0 = Fraction(st["g"]), Fraction(st["dg"]), int(st["N0"])
            if g > a.gmax:
                raise Stop(EXIT_DONE, "GMAX reached: next g %s > gmax %s" % (fstr(g), fstr(a.gmax)), True)
            if self.walk_points() >= a.max_points:
                raise Stop(EXIT_DONE, "MAX-POINTS reached: %d walk + good banks" % self.walk_points())
            vec, meta = self.start(g, N0, "walk")
            rec, sol, conv, t = self.engine(vec, a.maxiter, "")
            if meta.get("route") == LEGACY_ROUTE:
                self.legacy_first_result(g, N0, rec, sol, conv, meta)
            c = st["counts"]
            if conv:
                self.bank("walk", rec, sol, conv, meta, t, vec)
                done = dict(rec=rec, N0=N0, cheap=rec.get("iterations", 99) <= 3, probe_done=False)
            else:
                done = self.failure_followup(g, N0, rec, sol, meta)
                if done is None and meta.get("route") == START_FILE_ROUTE:
                    c["failures"] += 1
                    c["consecutive_failures"] += 1
                    self.save_status()
                    raise Stop(EXIT_STALLED, "START FILE FIRST CALL FAILED at g %s N0 %d (class %s): the chain stops for review; no "
                               "halving, no retry from another point [OS-R1]" % (fstr(g), N0, self.classify(rec, sol)), True)
            if done is not None:
                st["last_bank_g"] = fstr(g)
                c["consecutive_failures"] = 0
                c["banks_since_probe"] = 0 if done["probe_done"] else c["banks_since_probe"] + 1
                c["cheap_streak"] = c["cheap_streak"] + 1 if done["cheap"] else 0
                self.shift_control(done["rec"])
                cad = bool(a.probe_every > 0 and c["banks_since_probe"] >= a.probe_every)
                gc = None if done["probe_done"] else self.glue_corr_final(done["rec"])
                glue_hit = bool(not cad and gc is not None and gc > a.probe_glue)
                st["post_bank"] = dict(g=fstr(g), N0=done["N0"], dg=fstr(dg), good_due=None,
                                       probe_due=bool(cad or glue_hit),
                                       probe_trigger=("cadence" if cad else ("glue" if glue_hit else None)))
                self.save_status()
                self.post_bank()
                continue
            c["failures"] += 1
            c["consecutive_failures"] += 1
            c["cheap_streak"] = 0
            if c["consecutive_failures"] >= 4:
                self.save_status()
                raise Stop(EXIT_STALLED, "STALLED: four consecutive failures, the last at g %s" % fstr(g), True)
            gp = Fraction(st["last_bank_g"]) if st.get("last_bank_g") is not None else Fraction(0)
            dg = dg / 2
            st["g"], st["dg"] = fstr(gp + dg), fstr(dg)
            self.log("FAILED at g %s -> HALVED dg %s, step back to g %s (consecutive failures %d)"
                     % (fstr(g), fstr(dg), st["g"], c["consecutive_failures"]))
            self.save_status()

    def dry_run(self):
        if getattr(self, "sf", None) is not None:
            self.dry_run_start_file()
        if self.legacy is not None:
            lv, lm = self.legacy
            v = lv.regauge_row3()[0] if self.mapped else lv
            gam, rows = v.to_engine(self.a.prec)
            argv = P.build_argv(self.binary, self.state, lv.g, self.knobs(lv.N0, self.a.maxiter), gam, rows,
                                engine=self.eng, s4=self.s4, seeds_dir=self.seeds_dir)
            self.log("DRY RUN %s: next g %s N0 %d route: %s (bank %s sha256 %s g_start %s cutP %d; the chain's first "
                     "engine call, maxiter %d) [LC-R54]; argv of %d entries, head %s"
                     % (self.state.name, fstr(lv.g), lv.N0, LEGACY_ROUTE, lm["bank"], lm["bank_sha256"],
                        lm["g_start"], lm["cutP"], self.a.maxiter, len(argv), argv[1:17]))
            ev = lm.get("legacy_error_value")
            self.log("DRY RUN %s: the first call's Delta-continuity bar [LS-R3][LS-R6][LG-1] %s: 10 x error = %s, 10 x "
                     "|dDelta_probe| = measured by the first call's own probe at N0 %d (no engine call in a dry run), floor "
                     "%s; without the probe term, the first call's Delta-continuity bar [LS-R3][LS-R6] %s with the legacy "
                     "row's error %s = %s"
                     % (self.state.name, LEGACY_BAR_RULE_LG1,
                        ("%.6e" % (LEGACY_DDELTA_FACTOR * Decimal(ev))) if ev is not None else "none", lv.N0 + 2,
                        format(LEGACY_DDELTA_FLOOR, "g"), LEGACY_BAR_RULE, ev or "none", lm.get("ddelta_bar")))
            if self.legacy_pool_rows is not None:
                self.dry_run_pool(lv)
            self.log("DRY RUN seed %s" % json.dumps(self.seed.summary())[:600])
            raise Stop(EXIT_DONE, "dry run: no engine call made")
        g, N0 = Fraction(self.st["g"]), int(self.st["N0"])
        dpool = self.db.vecs()
        if self.legacy_pool:
            self.lt1_prepare(g, N0)
        dlp = self.legacy_pool_in(dpool) if self.legacy_pool else []
        dpool = dpool + dlp
        lt = self.lt1_plan(g, N0, dpool, dlp) if dlp else None
        vi = None
        if lt is not None:
            vec, meta, vi = self.lt1_dry(g, N0, dpool, lt)
        else:
            vec, meta = S.best_start(self.seed, dpool, g, N0, self.a.prec, inter_order=self.a.inter_order,
                                     pert_max=self.a.pert_max, weak_fixed=self.a.weak_fixed,
                                     thin_route=self.a.thin_route)
        v = vec.regauge_row3()[0] if self.mapped else vec
        gam, rows = v.to_engine(self.a.prec)
        argv = P.build_argv(self.binary, self.state, g, self.knobs(N0, self.a.maxiter), gam, rows, engine=self.eng,
                            s4=self.s4, seeds_dir=self.seeds_dir)
        tr, note = meta.get("thin_route"), ""
        if tr:
            note = " (thin pool, --thin-route %s: %s)" % (
                tr["mode"], ("the real run probes InterpolateWeak and InterpolateIn at maxiter 0 and starts from the "
                             "smaller E0; shown: " + tr["chosen"]) if tr["mode"] == "probe" else tr["chosen"])
        if lt is not None:
            self.log("DRY RUN %s: next g %s N0 %d route by probe [LT-1]: same-N0 pool %d = %d engine banks + %d legacy-pool "
                     "rows (engine banks < K = %d); the real run probes InterpolateWeak and InterpolateIn at order %d (%s) at "
                     "maxiter 0 and starts from the smaller E0 (--thin-route %s); shown: %s order %s points %s | "
                     "InterpolateIn order %s points %s (built); argv of %d entries, head %s"
                     % (self.state.name, fstr(g), N0, lt["pool"], lt["engine_banks"], lt["legacy_rows"], lt["K"],
                        lt["order"], lt["order_rule"], self.a.thin_route, meta.get("route"), meta.get("order"),
                        meta.get("points"), vi.route.get("order"), vi.route.get("points"), len(argv), argv[1:17]))
        else:
            self.log("DRY RUN %s: next g %s N0 %d route %s order %s%s; argv of %d entries, head %s"
                     % (self.state.name, fstr(g), N0, meta.get("route"), meta.get("order"), note, len(argv), argv[1:17]))
        self.log("DRY RUN seed %s" % json.dumps(self.seed.summary())[:600])
        raise Stop(EXIT_DONE, "dry run: no engine call made")

    def dry_run_pool(self, lv):
        """In the dry run of a start from a text bank with additional points: the route of the first step in g, with
        the point of the file in place of the solution that the first call would give."""
        a = self.a
        g1, N0 = lv.g + Fraction(a.dg), lv.N0
        pool = [lv] + list(self.legacy_pool)
        try:
            lt = self.lt1_plan(g1, N0, pool, list(self.legacy_pool)) if self.legacy_pool else None
            if lt is not None and not lt["thin"]:
                v1, m1, vi = self.lt1_dry(g1, N0, pool, lt)
            else:
                v1, m1 = S.best_start(self.seed, pool, g1, N0, a.prec, inter_order=a.inter_order, pert_max=a.pert_max,
                                      weak_fixed=a.weak_fixed, thin_route=a.thin_route)
            tr = m1.get("thin_route")
            extra = ""
            if tr and tr["mode"] == "probe":
                if lt is None or lt["thin"]:
                    vi = S.build_start("InterpolateIn", self.seed, [v for v in pool if v.N0 == N0], g1, N0, len(
                        [v for v in pool if v.N0 == N0]), a.prec, weak_fixed=a.weak_fixed)
                extra = ("; the real run probes both candidates at maxiter 0: InterpolateWeak order %s points %s | "
                         "InterpolateIn order %s points %s (built)" % (m1.get("order"), m1.get("points"),
                                                                      vi.route.get("order"), vi.route.get("points")))
            lt1 = ("; route by probe [LT-1]: %d engine bank (the stand-in) + %d legacy-pool rows, engine banks < K = %d, "
                   "order %d (%s)" % (lt["engine_banks"], lt["legacy_rows"], lt["K"], lt["order"], lt["order_rule"])
                   if lt is not None else "")
            self.log("DRY RUN %s: [LR-1] the first walk step g %s N0 %d (stand-in for the banked start row: the legacy "
                     "start vector at g_start %s): same-N0 pool %d points; route %s order %s points %s%s%s%s"
                     % (self.state.name, fstr(g1), N0, fstr(lv.g), len([v for v in pool if v.N0 == N0]),
                        m1.get("route"), m1.get("order"), m1.get("points"),
                        (" (thin pool, --thin-route %s, the pre-LC-R38 rule %s)" % (tr["mode"], tr["rule_route"]))
                        if tr else "", extra, lt1))
        except Exception as exc:
            self.log("DRY RUN %s: [LR-1] the first walk step's start could NOT be built with the legacy-pool rows: %s: "
                     "%s (a FINDING)" % (self.state.name, type(exc).__name__, str(exc)[:300]))


def _e(rec, key):
    try:
        return "%.3e" % abs(Decimal(rec["diagnostics"][key]))
    except (KeyError, TypeError, ArithmeticError):
        return "-"


def vars_str(a):
    return {k: (fstr(v) if isinstance(v, Fraction) else (str(v) if isinstance(v, Decimal) else v))
            for k, v in vars(a).items()}


def main(argv=None):
    a = parse_args(argv)
    d = Driver(a)

    def on_signal(signum, _frame):
        names = {signal.SIGTERM: "TERM", signal.SIGINT: "INT", signal.SIGHUP: "HUP"}
        child = P.CURRENT_CHILD
        if child:
            try:
                os.kill(child, signal.SIGKILL)
            except OSError:
                pass
        if d.locked:
            release_lock(d.lockfile)
            d.locked = False
        d.db.release() if getattr(d, "db", None) else None
        d.log("SIGNAL %s - engine child %s killed, lock released, no STOPPED written (a successor resumes)"
              % (names.get(signum, signum), child or "none"))
        os._exit(128 + signum)

    for sg in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(sg, on_signal)
    code = EXIT_DONE
    try:
        d.setup()
        if a.dry_run:
            d.dry_run()
        d.walk()
    except Stop as stop:
        code = stop.code
        d.log("EXIT %d: %s" % (code, stop.msg))
        if stop.write_stopped and os.path.isdir(d.dirs["state"]):
            with open(d.stopfile, "a") as fh:
                fh.write("%s %s (exit %d)\n" % (now(), stop.msg, code))
            d.log("STOPPED written: %s" % d.stopfile)
    finally:
        if d.st is not None and not a.dry_run and os.path.isdir(d.dirs["state"]) and d.locked:
            d.st["exit"] = dict(code=code, time=now())
            d.save_status()
        if getattr(d, "db", None) is not None:
            d.db.release()
        if d.locked:
            release_lock(d.lockfile)
    return code


if __name__ == "__main__":
    sys.exit(main())
