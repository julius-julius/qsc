# Date: 2026-12-23
# typeII_status.py
# The state of a Type II run on one screen.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeII_status -- the state of a Type II run on one screen.

  python3 typeII_status.py --state <state> [--pkg DIR] [--run-root DIR] [--lines 8]
  python3 typeII_status.py --all [--pkg DIR] [--run-root DIR]        every run folder under the run root

It prints the lock and the STOPPED file of the run; the next coupling g, the step dg, the truncation N0, NI and NCb; the
counts; the last stored solution (g, Delta with 20 digits, N0, iterations, |E|^2, wall time); the last probe at N0 + 2;
the call of the program in progress; the slurm job named typeII-<state>, where slurm is present; and the last lines of
the run log (--lines).

--pkg is the root of this sub-repository (default: found from the place of this file), --run-root the folder that holds
the run folders (default <pkg>/data/output/TypeII).  The script only reads: it touches neither the lock, STOPPED and
status.json nor the stored solutions.
"""
from __future__ import print_function

import argparse
import json
import os
import shutil
import socket
import subprocess
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import typeII_db as DBM

PROD = os.path.dirname(os.path.dirname(HERE))


def sh(cmd):
    try:
        return subprocess.check_output(cmd, stderr=subprocess.STDOUT, timeout=60).decode("ascii", "replace").strip()
    except Exception:
        return ""


def d20(x):
    if not x:
        return "-"
    return str(Decimal(x).quantize(Decimal(1).scaleb(-20))) if abs(Decimal(x)) < 10 ** 6 else x[:24]


def show(run, nlines):
    st = os.path.basename(run.rstrip("/"))
    print("=" * 100)
    print("%s   run %s" % (st, run))
    sp = os.path.join(run, "state", "status.json")
    s = json.load(open(sp)) if os.path.exists(sp) else None
    lk = os.path.join(run, "state", "lock")
    stop = os.path.join(run, "state", "STOPPED")
    if os.path.exists(lk):
        parts = open(lk).read().split()
        alive = ""
        if len(parts) >= 2 and parts[0] == socket.gethostname():
            alive = " (pid alive)" if DBM._pid_alive(parts[1]) else " (pid DEAD here: stale?)"
        print("lock     %s%s" % (" ".join(parts), alive))
    else:
        print("lock     none")
    print("STOPPED  %s" % (open(stop).read().strip() if os.path.exists(stop) else "no"))
    if s is None:
        print("status   no status.json")
        return
    print("next     g %s  dg %s  N0 %s  NI %s  NCb %s  gmax %s  max-points %s" % (s["g"], s["dg"], s["N0"], s["NI"],
                                                                             s["NCb"], s.get("gmax"),
                                                                             s.get("max_points")))
    print("counts   %s" % json.dumps(s["counts"]))
    lb = s.get("last_bank")
    if lb:
        print("bank     g %s (%s)  N0 %s  Delta %s  it %s  |E|^2 %s  wall %s s  at %s"
              % (lb["g"], lb.get("kind"), lb["N0"], d20(lb.get("Delta")), lb.get("iterations"),
                 ("%.2e" % Decimal(lb["E_norm2"])) if lb.get("E_norm2") else "-", lb.get("wall_s"), lb.get("time")))
    lp = s.get("last_probe")
    if lp:
        print("probe    g %s  N0 %s -> %s  dDelta %s  at %s" % (lp["g"], lp["N0"], int(lp["N0"]) + 2,
                                                              ("%.3e" % Decimal(lp["dDelta"])) if lp.get("dDelta")
                                                              else "not converged", lp.get("time")))
    cur = s.get("current")
    if cur:
        print("engine   running %s since %s" % (cur.get("tag"), cur.get("since")))
    if s.get("exit"):
        print("exit     %s" % json.dumps(s["exit"]))
    print("updated  %s  host %s pid %s job %s" % (s.get("updated"), s.get("host"), s.get("pid"), s.get("job")))
    want = "typeII-" + st
    q = sh(["squeue", "-h", "-u", os.environ.get("USER", ""), "-n", want, "-o", "%i %j %T %M %R"])
    mine = [l for l in q.split("\n") if len(l.split()) >= 2 and l.split()[1] == want]
    if q or shutil.which("squeue"):
        print("squeue   %s" % ("; ".join(mine) if mine else "no job named %s" % want))
    if s.get("job"):
        acct = sh(["sacct", "-j", str(s["job"]), "-o", "JobID,State,Elapsed,End,MaxRSS", "-n", "-P"])
        if acct:
            print("sacct    %s" % acct.replace("\n", " | "))
    lg = os.path.join(run, "logs", "%s_run.log" % st)
    if os.path.exists(lg):
        with open(lg) as fh:
            tail = [l.rstrip() for l in fh if " ARGV " not in l][-nlines:]
        print("log      " + "\n         ".join(x[:150] for x in tail))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", default=None)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--pkg", default=PROD)
    ap.add_argument("--run-root", dest="run_root", default=None)
    ap.add_argument("--lines", type=int, default=8)
    a = ap.parse_args(argv)
    root = os.path.abspath(a.run_root or os.path.join(a.pkg, "data", "output", "TypeII"))
    if a.all:
        runs = sorted(os.path.join(root, d) for d in os.listdir(root)
                      if os.path.isfile(os.path.join(root, d, "state", "status.json")))
    elif a.state:
        runs = [os.path.join(root, a.state)]
    else:
        ap.error("--state or --all")
    for r in runs:
        show(r, a.lines)
    return 0


if __name__ == "__main__":
    sys.exit(main())
