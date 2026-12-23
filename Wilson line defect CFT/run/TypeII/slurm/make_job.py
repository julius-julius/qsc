# Date: 2026-12-23
# make_job.py
# Writes the slurm job file of a Type II run from the template typeII_job.sbatch.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""make_job.py -- write the slurm job file of a Type II run from the template typeII_job.sbatch.

  python3 make_job.py --state <state> --partition <name> --args "--gmax 2 --N0 16 --DH 30" [options]
    --args "..."       the options of typeII_run.py, quoted; --gmax is required, and --state, --pkg, --run-root, --resume
                       and --engine are not allowed here, because the template sets them
    --engine pinamp|amp|pin0    the build of the program (default pinamp)
    --cpus N           the cores of the job and the threads of the program (1 to 64, default 1)
    --mem 4000M --time 1-00:00:00    the memory (a number with M or G) and the time limit of the job
    --partition NAME   the slurm partition (required)
    --job-name NAME    default typeII-<state>; a name must begin with typeII- and hold no space and no "JobState="
    --pkg DIR          the root of this sub-repository (default: found from the place of this file)
    --run-root DIR     the folder of the run folders (default <pkg>/data/output/TypeII)
    --out FILE         the job file (default <run root>/jobs/w_<state>.sbatch); --force overwrites an existing one

The script prints the path of the job file and the sbatch line that submits it.  Slurm writes the output of the job to
<run root>/jobs, a folder that must exist when the job starts; the default --out creates it.  Every job runs the driver
with --resume: a new run folder starts from the options in --args, an existing one from its status.json.

EXIT CODES: 0 written; 1 refused; 7 refused for the reasons for which the driver refuses a run: an odd --N0, --N0 below
6 + 2R1 + 2R2, or a --gauge-map other than off.
"""
from __future__ import print_function

import argparse
import datetime
import os
import re
import shlex
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import typeII_layout as L
import typeII_point as P

DEFAULT_PKG = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", required=True)
    ap.add_argument("--args", required=True, help="typeII_run.py options (quoted)")
    ap.add_argument("--pkg", default=DEFAULT_PKG)
    ap.add_argument("--run-root", dest="run_root", default=None)
    ap.add_argument("--mem", default="4000M")
    ap.add_argument("--time", default="1-00:00:00")
    ap.add_argument("--partition", required=True)
    ap.add_argument("--job-name", dest="job_name", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--engine", choices=sorted(P.ENGINES), default=P.DEFAULT_ENGINE)
    ap.add_argument("--cpus", type=int, default=1)
    a = ap.parse_args(argv)
    if not 1 <= a.cpus <= 64:
        print("REFUSED: --cpus %d: an integer 1-64 [OMP-2]" % a.cpus)
        return 1
    if a.cpus > 1 and a.engine not in ("pinamp", "amp", "pin0"):
        print("REFUSED: --cpus %d needs --engine pinamp, amp or pin0 (engine %s runs one thread) [OMP-2]" % (a.cpus, a.engine))
        return 1
    st = L.state_from_name(a.state)
    toks = shlex.split(a.args)
    for bad in ("--state", "--pkg", "--run-root", "--resume"):
        if bad in toks:
            print("REFUSED: %s is set by the template" % bad)
            return 1
    if any(x == "--engine" or x.startswith("--engine=") for x in toks):
        print("REFUSED: --engine is set by the template from make_job.py's own --engine option")
        return 1
    gm = [toks[i + 1] for i, x in enumerate(toks[:-1]) if x == "--gauge-map"] + \
         [x.split("=", 1)[1] for x in toks if x.startswith("--gauge-map=")]
    if any(x != "off" for x in gm):
        print("REFUSED: --gauge-map %s: no row-3 map for the Type II engine [TII-J2]" % gm)
        return 7
    n0s = [toks[i + 1] for i, x in enumerate(toks[:-1]) if x == "--N0"] + \
          [x.split("=", 1)[1] for x in toks if x.startswith("--N0=")]
    for x in n0s:
        try:
            n0 = int(x)
        except ValueError:
            print("REFUSED: --N0 %r is not an integer" % x)
            return 1
        if n0 % 2 != 0 or n0 < 6 + 2 * st.R1 + 2 * st.R2:
            print("REFUSED: --N0 %d: odd (F3) or below 6 + 2R1 + 2R2 = %d (F7) [TII-J4]" % (n0, 6 + 2 * st.R1 + 2 * st.R2))
            return 7
    jname = a.job_name or ("typeII-" + st.name)
    if not jname.startswith("typeII-") or jname.startswith("typeI-") or " " in jname or "JobState=" in jname:
        print("REFUSED: job name %r: it must start with typeII- and hold no space and no 'JobState=' [TII-J3][LP-P2]" % jname)
        return 1
    if "--gmax" not in toks:
        print("REFUSED: --gmax is required")
        return 1
    warn = P.index_mismatch_warning(st, a.engine)
    if warn:
        print(warn)
    pkg = a.pkg.rstrip("/")
    run_root = (a.run_root or os.path.join(pkg, "data", "output", "TypeII")).rstrip("/")
    out = a.out or os.path.join(run_root, "jobs", "w_%s.sbatch" % st.name)
    if os.path.exists(out) and not a.force:
        print("REFUSED: %s exists (--force to overwrite)" % out)
        return 1
    m = re.match(r"^(\d+)([MG])$", a.mem)
    if not m:
        print("REFUSED: --mem like 1000M or 2G")
        return 1
    mem_mb = int(m.group(1)) * (1024 if m.group(2) == "G" else 1)
    tpl = open(os.path.join(HERE, "typeII_job.sbatch")).read()
    rep = {"@MEM@": a.mem, "@MEMMB@": str(mem_mb), "@PART@": a.partition, "@TIME@": a.time,
           "@JOBNAME@": jname, "@PKG@": pkg, "@RUN@": "%s/%s" % (run_root, st.name),
           "@CPUS@": str(a.cpus),
           "@RUNROOT@": run_root, "@ENGINE@": a.engine, "@SELF@": out, "@STATE@": st.name, "@ARGS@": " ".join(shlex.quote(t) for t in toks),
           "@MADE@": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")}
    for k, v in rep.items():
        tpl = tpl.replace(k, v)
    if re.search(r"@[A-Z]+@", tpl):
        print("template placeholder left: %s" % re.findall(r"@[A-Z]+@", tpl))
        return 1
    d = os.path.dirname(out)
    if not os.path.isdir(d):
        os.makedirs(d)
    tmp = out + ".new"
    with open(tmp, "w") as fh:
        fh.write(tpl)
    os.chmod(tmp, 0o755)
    os.rename(tmp, out)
    print(out)
    print("submit: sbatch --parsable %s" % shlex.quote(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
