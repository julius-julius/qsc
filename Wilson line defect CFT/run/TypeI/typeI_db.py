# Date: 2026-12-23
# typeI_db.py
# The database of the solutions of a run: one text file per truncation N0, its readers and the
# export to a Mathematica file.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeI_db.py -- the stored solutions ("banks") of one run.

  python3 typeI_db.py list   --run <run folder>                          every stored solution, one per line
  python3 typeI_db.py best   --run <run folder> --g p/q                  the solution at g with the highest N0
  python3 typeI_db.py export --run <run folder> [--out FILE]             the Mathematica file (below)
  python3 typeI_db.py flag   --run <run folder> --g p/q --N0 n --reason ".." [--kind K] [--time T] [--by WHO]
  (--state ID when the name of the run folder is not the State ID)

FILES  <run folder>/data/bank_<state>_N0<n>.jsonl, one JSON object per line.  Lines are only appended, by one writer
at a time, named in <file>.lock; a torn last line is skipped.  Two types of line:
  {"type": "bank", "kind": "walk" | "good" | "probe" | "ladder", "g": "p/q", "N0": n, "vec": the solution,
   "rec": the record of the call (typeI_point.py), "start": how the starting values were built,
   "converged": "errorcode0", or "quirk" when the last allowed iteration met both bars, "E_norm2": |E|^2 at the end,
   "Delta": .., "time": .., "job": ..}
  {"type": "annotate", "g": "p/q", "N0": n, "dDelta_probe": Delta(N0+1) - Delta(N0), "probe_N0": n+1, "time": ..}
The last bank at a coupling counts.  The kinds (typeI_run.py): walk = a step of the run, good = a point of the grid
--good, probe = a solution at N0 + 1 for comparison, ladder = a solution recomputed when N0 was raised.

FLAGS  <run folder>/data/flags_<state>.jsonl: a stored solution found to be wrong is flagged there, never edited or
deleted.  A flagged line is left out by every reader and by the export; `list` shows it with its flag.  Only the
command `flag` writes this file; use it while the run is stopped.

EXPORT  <run folder>/data/numerical_data_<state>.mx, to be read in Mathematica with Get; for every coupling the solution
with the highest N0:
  saved = {g, ..};  params[g] = the bank vector of typeI_layout.py;  error[g] = |E|^2 at the end;
  values[g] = {{2 N0, lc}, {2 NCb, NI}, {-DH, prec}};
  digits[g] = Delta(highest N0) - Delta(next lower N0), or "first data point" when there is only one N0.
The numbers of params[g] carry the working precision as their precision mark, which is not their accuracy.
"""
from __future__ import print_function

import argparse
import datetime
import errno
import getpass
import json
import os
import socket
import sys
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mma_text as M
import typeI_layout as L
import typeI_seed as S


def now_iso():
    return datetime.datetime.now().replace(microsecond=0).isoformat()


def _pid_alive(pid):
    try:
        os.kill(int(pid), 0)
    except OSError as exc:
        return exc.errno == errno.EPERM
    return True


class DB(object):
    def __init__(self, run_dir, state=None, takeover=False, log=None):
        """The database of the run folder run_dir (state: by default the folder's name).  takeover = True: the
        caller holds the lock of the run, so that a database lock left by a killed process elsewhere is taken over,
        with a line to log."""
        self.run_dir = os.path.abspath(run_dir)
        self.state = L.as_state(state or os.path.basename(self.run_dir.rstrip("/")))
        self.data_dir = os.path.join(self.run_dir, "data")
        self._locks = {}
        self.takeover = takeover
        self.log = log

    def path(self, N0):
        return os.path.join(self.data_dir, "bank_%s_N0%d.jsonl" % (self.state.name, int(N0)))

    def N0s(self):
        if not os.path.isdir(self.data_dir):
            return []
        pre = "bank_%s_N0" % self.state.name
        out = []
        for f in os.listdir(self.data_dir):
            if f.startswith(pre) and f.endswith(".jsonl"):
                try:
                    out.append(int(f[len(pre):-6]))
                except ValueError:
                    pass
        return sorted(out)

    def acquire(self, N0):
        """Create the lock of the file of N0 (atomic).  The lock of a dead process of this host is taken over; any
        other existing lock is a RuntimeError, unless takeover is set."""
        N0 = int(N0)
        if N0 in self._locks:
            return
        if not os.path.isdir(self.data_dir):
            os.makedirs(self.data_dir)
        lk = self.path(N0) + ".lock"
        me = "%s %d" % (socket.gethostname(), os.getpid())
        for _ in range(3):
            try:
                fd = os.open(lk, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
                os.write(fd, (me + "\n").encode())
                os.close(fd)
                self._locks[N0] = lk
                return
            except OSError as exc:
                if exc.errno != errno.EEXIST:
                    raise
            try:
                host, pid = open(lk).read().split()[:2]
            except (IOError, OSError, ValueError):
                continue
            if host == socket.gethostname() and not _pid_alive(pid):
                os.remove(lk)
                continue
            if host == socket.gethostname() and int(pid) == os.getpid():
                self._locks[N0] = lk
                return
            if self.takeover:
                tmp = lk + ".tmp.%d" % os.getpid()
                with open(tmp, "w") as fh:
                    fh.write(me + "\n")
                os.rename(tmp, lk)
                self._locks[N0] = lk
                if self.log:
                    self.log("DB LOCK %s of %s %s taken over (this process holds the state lock)" % (lk, host, pid))
                return
            raise RuntimeError("database %s is locked by %s %s (second writer refused)" % (self.path(N0), host, pid))
        raise RuntimeError("could not acquire %s" % lk)

    def release(self):
        for lk in list(self._locks.values()):
            try:
                if open(lk).read().split()[1] == str(os.getpid()):
                    os.remove(lk)
            except (IOError, OSError, IndexError):
                pass
        self._locks = {}

    def append(self, N0, obj):
        self.acquire(N0)
        line = json.dumps(obj, separators=(",", ":"), default=str)
        lead = ""
        p = self.path(N0)
        if os.path.exists(p) and os.path.getsize(p) > 0:
            with open(p, "rb") as fh:
                fh.seek(-1, os.SEEK_END)
                if fh.read(1) != b"\n":
                    lead = "\n"
        with open(p, "a") as fh:
            fh.write(lead + line + "\n")
            fh.flush()
            os.fsync(fh.fileno())

    def flags_path(self):
        return os.path.join(self.data_dir, "flags_%s.jsonl" % self.state.name)

    def flags(self):
        """Every flag line of the run; a torn last line is skipped."""
        p = self.flags_path()
        out = []
        if not os.path.exists(p):
            return out
        with open(p) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    out.append(json.loads(line))
                except ValueError:
                    pass
        return out

    @staticmethod
    def _row_key(N0, r):
        return (int(N0), Fraction(r["g"]), r.get("kind"), r.get("time"))

    def _flag_index(self):
        idx = {}
        for f in self.flags():
            try:
                idx[(int(f["N0"]), Fraction(f["g"]), f.get("kind"), f.get("time"))] = f
            except (KeyError, ValueError, TypeError):
                pass
        return idx

    def flag_row(self, g, N0, reason, kind=None, time=None, by=None):
        """Flag the last unflagged bank at (g, N0), if given of this kind and with this time.  Returns the line
        written; ValueError when there is no such bank."""
        g, N0 = Fraction(g), int(N0)
        idx = self._flag_index()
        cands = [r for r in self.records(N0) if r.get("type") == "bank" and Fraction(r["g"]) == g
                 and (kind is None or r.get("kind") == kind) and (time is None or r.get("time") == time)
                 and self._row_key(N0, r) not in idx]
        if not cands:
            raise ValueError("no unflagged bank row at g %s N0 %d%s%s in %s" % (
                S.frac_str(g), N0, (" kind %s" % kind) if kind else "", (" time %s" % time) if time else "",
                self.path(N0)))
        r = cands[-1]
        fl = dict(g=S.frac_str(g), N0=N0, kind=r.get("kind"), time=r.get("time"), Delta=r.get("Delta"),
                  reason=reason, date=now_iso(), by=by or "%s@%s" % (getpass.getuser(), socket.gethostname()))
        if not os.path.isdir(self.data_dir):
            os.makedirs(self.data_dir)
        with open(self.flags_path(), "a") as fh:
            fh.write(json.dumps(fl, separators=(",", ":")) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        return fl

    def records(self, N0):
        p = self.path(N0)
        out = []
        if not os.path.exists(p):
            return out
        with open(p) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    out.append(json.loads(line))
                except ValueError:
                    pass
        return out

    def banks(self, N0, include_flagged=False):
        """{g: the last unflagged bank at g, its annotations merged in} for one N0.  The annotations that follow a
        flagged line are dropped with it.  include_flagged = True keeps the flagged lines, with the key "flag"."""
        res = {}
        idx = self._flag_index()
        owner_flagged = {}
        for r in self.records(N0):
            g = Fraction(r["g"])
            if r.get("type") == "bank":
                fl = idx.get(self._row_key(N0, r))
                owner_flagged[g] = fl is not None
                if fl is not None and not include_flagged:
                    continue
                res[g] = dict(r)
                if fl is not None:
                    res[g]["flag"] = fl
            elif r.get("type") == "annotate" and g in res and (include_flagged or not owner_flagged.get(g)):
                res[g].update({k: v for k, v in r.items() if k not in ("type", "g", "N0", "time")})
                res[g]["annotated"] = r.get("time")
        return res

    def flagged_rows(self, N0):
        """Every flagged bank of one N0 in the order of the file, each with the key "flag"."""
        idx = self._flag_index()
        out = []
        for r in self.records(N0):
            if r.get("type") == "bank":
                fl = idx.get(self._row_key(N0, r))
                if fl is not None:
                    out.append(dict(r, flag=fl))
        return out

    def vecs(self, N0=None):
        out = []
        for n0 in ([int(N0)] if N0 is not None else self.N0s()):
            for g, r in sorted(self.banks(n0).items()):
                v = S.Vec.from_json(r["vec"], self.state)
                v.error = Decimal(r["E_norm2"]) if r.get("E_norm2") is not None else None
                v.rec = r
                out.append(v)
        return out

    def pool(self, g0, n, N0, same_N0=True, exclude=(), max_error=None):
        vs = self.vecs(N0 if same_N0 else None)
        if not same_N0:
            vs = [v for v in vs if v.N0 <= int(N0)]
        return S.pool(vs, g0, n, same_N0=same_N0, N0=N0, exclude=exclude, max_error=max_error)

    def best(self, g):
        g = Fraction(g)
        for n0 in reversed(self.N0s()):
            b = self.banks(n0)
            if g in b:
                return b[g]
        return None

    def listing(self):
        """The rows of the command `list`: the banks that count and the flagged ones, sorted by N0 and g."""
        rows = []
        for n0 in self.N0s():
            allr = [r for _g, r in sorted(self.banks(n0).items())] + self.flagged_rows(n0)
            allr.sort(key=lambda r: (Fraction(r["g"]), r.get("time") or ""))
            for r in allr:
                rr = r.get("rec", {})
                rows.append(dict(N0=n0, g=r["g"], kind=r.get("kind"), Delta=r.get("Delta"),
                                 iterations=rr.get("iterations"), E_norm2=r.get("E_norm2"),
                                 converged=r.get("converged"), wall_s=rr.get("wall_s"),
                                 route=(r.get("start") or {}).get("route"),
                                 dDelta_probe=r.get("dDelta_probe"), time=r.get("time"), flag=r.get("flag")))
        return rows

    def export_legacy(self, path=None):
        """Write the Mathematica file of the module docstring and return its path; the file is replaced atomically."""
        path = path or os.path.join(self.data_dir, "numerical_data_%s.mx" % self.state.name)
        allb = {}
        for n0 in self.N0s():
            for g, r in self.banks(n0).items():
                allb.setdefault(g, {})[n0] = r
        gs = sorted(allb)
        parts = ["saved = {%s}" % ", ".join(S.frac_str(g) for g in gs)]
        params, errors, values, digits = [], [], [], []
        for g in gs:
            n0 = max(allb[g])
            r = allb[g][n0]
            rec = r.get("rec", {})
            prec = int(rec.get("knobs", {}).get("prec", 186))
            v = S.Vec.from_json(r["vec"], self.state)
            gauge = set(L.bank_gauge_slots(self.state))
            ents = [_mreal(S.fdec(g, prec + 10), prec), _mreal(v.Delta, prec)]
            for slot in L.layout(self.state, v.cutP)[2:]:
                s = (slot["a"], slot["k"])
                ents.append(Fraction(0) if s in gauge else _mreal(v.c[s], prec))
            gt = S.frac_str(g)
            params.append("params[%s] = %s" % (gt, M.to_mma(ents)))
            e2 = r.get("E_norm2")
            errors.append("error[%s] = %s" % (gt, M.to_mma(_machine(e2)) if e2 is not None else "Indeterminate"))
            dg = rec.get("diagnostics", {})
            kn = rec.get("knobs", {})
            lc_eff = int(Fraction(dg.get("lc_eff", kn.get("lc", 0))))
            values.append("values[%s] = {{%d, %d}, {%d, %d}, {%d, %d}}"
                          % (gt, 2 * n0, lc_eff, 2 * int(kn.get("NCb", 0)), int(kn.get("NI", 0)),
                             -int(kn.get("DH", 0)), prec))
            lower = [m for m in allb[g] if m < n0]
            if lower:
                dd = Decimal(r["Delta"]) - Decimal(allb[g][max(lower)]["Delta"])
                digits.append("digits[%s] = %s" % (gt, M.to_mma(_machine(dd))))
            else:
                digits.append('digits[%s] = "first data point"' % gt)
        text = "\n \n".join(parts + params + errors + values + digits) + "\n"
        tmp = path + ".new"
        with open(tmp, "w") as fh:
            fh.write(text)
        os.rename(tmp, path)
        return path


def _mreal(d, prec):
    d = L._ctx(int(prec)).plus(Decimal(d))
    return Fraction(0) if d == 0 else M.MReal(d, float(prec), None, False)


def _machine(x):
    d = L._ctx(17).plus(Decimal(x))
    return M.MReal(d, None, None, True) if d != 0 else Fraction(0)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Type I bank database")
    ap.add_argument("cmd", choices=("list", "best", "export", "flag"))
    ap.add_argument("--run", required=True, help="the state's run folder <run root>/<state>")
    ap.add_argument("--state", default=None)
    ap.add_argument("--g", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--N0", type=int, default=None)
    ap.add_argument("--reason", default=None)
    ap.add_argument("--kind", default=None, help="flag: only a row of this kind")
    ap.add_argument("--time", default=None, help="flag: only the row with this 'time' field")
    ap.add_argument("--by", default=None, help="flag: who flags (default user@host)")
    a = ap.parse_args(argv)
    db = DB(a.run, a.state)
    if a.cmd == "flag":
        if a.g is None or a.N0 is None or not a.reason:
            ap.error("flag needs --g, --N0 and --reason")
        try:
            fl = db.flag_row(a.g, a.N0, a.reason, kind=a.kind, time=a.time, by=a.by)
        except ValueError as exc:
            print("FLAG REFUSED: %s" % exc)
            return 1
        print("FLAGGED %s" % json.dumps(fl))
        return 0
    if a.cmd == "list":
        rows = db.listing()
        print("%-4s %-12s %-6s %-26s %-3s %-10s %-9s %-16s %-12s %s" % ("N0", "g", "kind", "Delta", "it", "|E|^2",
                                                                       "conv", "route", "dDelta_probe", "flag"))
        for r in rows:
            fl = r.get("flag")
            print("%-4s %-12s %-6s %-26s %-3s %-10s %-9s %-16s %-12s %s"
                  % (r["N0"], r["g"], r["kind"], (r["Delta"] or "")[:26], r["iterations"],
                     ("%.2e" % Decimal(r["E_norm2"])) if r["E_norm2"] else "-", r["converged"], r["route"],
                     ("%.3e" % Decimal(r["dDelta_probe"])) if r.get("dDelta_probe") else "-",
                     ("FLAGGED %s by %s: %s" % (fl.get("date"), fl.get("by"), fl.get("reason"))) if fl else "-"))
        nfl = len([r for r in rows if r.get("flag")])
        print("%d banks in %d databases (%d flagged, excluded from pool/best/export)" % (len(rows) - nfl,
                                                                                     len(db.N0s()), nfl))
    elif a.cmd == "best":
        r = db.best(a.g)
        print(json.dumps(None if r is None else {k: r[k] for k in ("g", "N0", "kind", "Delta", "E_norm2", "converged")
                                                if k in r}, indent=1))
    else:
        print(db.export_legacy(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
