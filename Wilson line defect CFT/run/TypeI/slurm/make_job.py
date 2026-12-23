# Date: 2026-12-23
# make_job.py
# Writes the slurm job file of a run from the template typeI_job.sbatch.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""make_job.py -- write the slurm job file of the run of one state of Type I.  It submits nothing.

  python3 make_job.py --state <State ID> --partition NAME --args "--g0 1/400 --dg 1/400 --gmax 2 --N0 10"
          [--cpus 1] [--mem 1000M] [--time 1-00:00:00] [--engine standard | ampx0] [--job-name typeI-<state>]
          [--run-root DIR] [--pkg DIR] [--out FILE] [--force]

--args holds the options of typeI_run.py, --gmax among them, except --state, --pkg, --run-root, --resume and --engine:
the job file sets these.  Every job runs the driver with --resume, which begins a new run in a new run folder and
continues the run in an existing one.
--cpus is the number of cores of the job, 1 to 64, and the number of threads of the program.
--engine is the build of the program: standard (core/TypeI_exec.out) or ampx0 (core/TypeI_exec_ampx0.out).
--pkg is the package root, the folder with core/, run/ and data/; by default the one that holds this script.
--run-root is the parent of the run folder, by default <package root>/data/output/TypeI.

The job file is <run root>/jobs/w_<state>.sbatch, or --out; an existing file is overwritten only with --force.  slurm
writes the output of the job to <run root>/jobs/, which must exist when the job starts: the default --out creates it,
with another --out it has to be created by hand.  Use absolute paths.
The script prints the path of the job file and the command that submits it.

Exit codes: 0 written; 1 a wrong option or an existing file; 2 a wrong command line; 7 a half-integer Delta0, or
--gauge-map auto in --args.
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
import typeI_layout as L
import typeI_point as P

DEFAULT_PKG = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", required=True)
    ap.add_argument("--args", required=True, help="typeI_run.py options (quoted)")
    ap.add_argument("--pkg", default=DEFAULT_PKG)
    ap.add_argument("--run-root", dest="run_root", default=None)
    ap.add_argument("--mem", default="1000M")
    ap.add_argument("--time", default="1-00:00:00")
    ap.add_argument("--partition", required=True)
    ap.add_argument("--job-name", dest="job_name", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--engine", choices=("standard", "ampx0"), default="standard")
    ap.add_argument("--cpus", type=int, default=1, help="the cores of the job (1-64; above 1 only with standard, ampx0)")
    a = ap.parse_args(argv)
    if not 1 <= a.cpus <= 64:
        print("REFUSED: --cpus %d: an integer 1-64" % a.cpus)
        return 1
    if a.cpus > 1 and a.engine not in ("standard", "ampx0"):
        print("REFUSED: --cpus %d with --engine %s: more than one core only with the parallel engines standard, ampx0"
              % (a.cpus, a.engine))
        return 1
    st = L.state_from_name(a.state)
    if st.Delta0.denominator != 1:
        print("REFUSED: half-integer Delta0")
        return 7
    toks = shlex.split(a.args)
    for bad in ("--state", "--pkg", "--run-root", "--resume"):
        if bad in toks:
            print("REFUSED: %s is set by the template" % bad)
            return 1
    if any(x == "--engine" or x.startswith("--engine=") for x in toks):
        print("REFUSED: --engine is set by the template from make_job.py's own --engine option")
        return 1
    if a.engine in ("standard", "ampx0"):
        gm = [toks[i + 1] for i, x in enumerate(toks[:-1]) if x == "--gauge-map"] + \
             [x.split("=", 1)[1] for x in toks if x.startswith("--gauge-map=")]
        if "auto" in gm:
            print("REFUSED: --gauge-map auto with --engine %s: no map with the corrected engine" % a.engine)
            return 7
        toks = toks + ["--engine", a.engine]
    if "--gmax" not in toks:
        print("REFUSED: --gmax is required")
        return 1
    warn = P.index_mismatch_warning(st, a.engine)
    if warn:
        print(warn)
    pkg = a.pkg.rstrip("/")
    run_root = (a.run_root or os.path.join(pkg, "data", "output", "TypeI")).rstrip("/")
    out = a.out or os.path.join(run_root, "jobs", "w_%s.sbatch" % st.name)
    if os.path.exists(out) and not a.force:
        print("REFUSED: %s exists (--force to overwrite)" % out)
        return 1
    m = re.match(r"^(\d+)([MG])$", a.mem)
    if not m:
        print("REFUSED: --mem like 1000M or 2G")
        return 1
    mem_mb = int(m.group(1)) * (1024 if m.group(2) == "G" else 1)
    tpl = open(os.path.join(HERE, "typeI_job.sbatch")).read()
    rep = {"@MEM@": a.mem, "@MEMMB@": str(mem_mb), "@PART@": a.partition, "@TIME@": a.time,
           "@JOBNAME@": a.job_name or ("typeI-" + st.name), "@PKG@": pkg, "@RUN@": "%s/%s" % (run_root, st.name),
           "@RUNROOT@": run_root, "@ENGINE@": a.engine, "@CPUS@": str(a.cpus), "@SELF@": out, "@STATE@": st.name, "@ARGS@": " ".join(shlex.quote(t) for t in toks),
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
