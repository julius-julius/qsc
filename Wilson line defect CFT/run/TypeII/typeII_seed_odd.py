# Date: 2026-12-23
# typeII_seed_odd.py
# The starting vectors of the Type II program for the two doublets whose perturbative series contains odd powers of
# the coupling g: the module typeII_seed.py, extended to such a series.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeII_seed_odd -- typeII_seed, extended to a perturbative series in all powers of g, the odd ones included.

The module holds everything that typeII_seed holds (the perturbative data, the vectors, the extrapolations and the choice
of the start, described in the docstring of that module) and adds the class OddSeed.  What it adds acts for an OddSeed
only: with a Seed every function does what the function of the same name in typeII_seed does.  typeII_run_odd.py uses it
for the two doublets Delta04_S0_R10_R21_twist4_sol16 and Delta04_S0_R10_R21_twist4_sol17.

THE SERIES (class OddSeed; "odd export" in the messages) is the file perturbative_data_<state>.json of
data/perturbative/TypeII for one of these two doublets.  In the notation of typeII_seed,
  c[a,k](g) = Sum_m cg[a,k,m] g^(e_a + m),  m = m0(a,k), m0(a,k) + 1, m0(a,k) + 2, ..,
in steps of 1, where the series of the other doublets has steps of 2; and Delta(g) = Delta0 + Sum_k Deltag[k] g^k.  Some
coefficients depend on the free symbols of the file, constants that the series leaves undetermined.  Their orders count as
unknown; a coefficient that the file gives as 0 counts as known.

THE START at (g, N0) (best_start) follows the rules of typeII_seed, with these differences:
  - the series is never evaluated as a starting vector: from_pert refuses an OddSeed (ValueError), and the first starting
    vector of a run comes from a start file (typeII_run_odd.py);
  - every extrapolation is in g, not in g^2;
  - InterpolateIn divides c[a,k] by g^p with the power p of the lowest term of the series whose coefficient is a nonzero
    number, also when the values of c[a,k] in the pool change sign.  Where the series has no such term, p is the lowest power
    e_a + m0(a,k) plus ODD_FALLBACK_GAP;
  - InterpolateWeak keeps the terms whose coefficients are numbers and fits the lowest unknown orders, in steps of 1.  A
    c[a,k] of which the file holds no term is taken from InterpolateIn.
"""
from __future__ import print_function

import hashlib
import json
import os
import sys
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mma_text as M
import typeII_layout as L

SHIFT = {1: 2, 2: 1, 3: -1, 4: -2}
SEED_SCHEMA = "typeII_seed_export/1"
NEXPN = 50
ODD_SCHEMA = "typeII_oddseries_export/1"
ODD_FALLBACK_GAP = 1


def _ctx(digits):
    return L._ctx(digits)


def fdec(f, digits):
    """A Fraction as a Decimal with `digits` significant digits (exact when it is an integer)."""
    f = Fraction(f)
    if f.denominator == 1:
        return Decimal(f.numerator)
    return _ctx(digits).divide(Decimal(f.numerator), Decimal(f.denominator))


def frac_str(g):
    g = Fraction(g)
    return str(g.numerator) if g.denominator == 1 else "%d/%d" % (g.numerator, g.denominator)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class Grading(object):
    """The powers of g in the perturbative towers of a state (module docstring): e[a], the exponent with which
    cg[a,k,m] multiplies g^(e[a] + m); m0(a, k), the index m of the lowest term; and the leading powers of the
    coefficients c[a,k]."""

    def __init__(self, state, tw_old=False, ell=None, nexpn=NEXPN):
        self.state = L.as_state(state)
        s = self.state
        if tw_old:
            raise ValueError("[TII-S1] the Type II grading has one label (twOld = T + S0/2): no relabel")
        self.ell = L.ell(s) if ell is None else Fraction(ell)
        self.tw_old = False
        self.tw_sym = s.T + Fraction(s.S0, 2)
        self.F = int(self.tw_sym.numerator // self.tw_sym.denominator)
        self.tw = self.tw_sym
        self.nexpn = int(nexpn)
        R1, R2 = s.R1, s.R2
        e0 = {1: 2 * R1 + 2 * R2 - (2 if self.ell == 0 else 0), 2: 2 * R2, 3: -2 * R2, 4: -2 * R1 - 2 * R2}
        self.e_raw = dict(e0)
        self.e = dict(e0)
        self.e[1] = e0[1] + (s.S0 % 2)
        self.gauge_zeros = set(L.gauge_zeros(s))

    def m0(self, a, k):
        """The index m of the lowest term (n = 0) of the tower of c[a,k]."""
        if a == 1:
            v = k - 2 * (self.tw_sym - SHIFT[1])
            if Fraction(v).denominator != 1:
                raise ValueError("non-integer tower index %s" % v)
            return int(v)
        return k - 2 * (self.F - SHIFT[a])

    def visible(self, a, k, m):
        """True when cg[a,k,m] is a term of the tower of c[a,k]: m = m0 + 2n with 0 <= n <= nexpn."""
        d = m - self.m0(a, k)
        return d >= 0 and d % 2 == 0 and d // 2 <= self.nexpn

    def nominal_power(self, a, k):
        """The power of g of the term n = 0 of c[a,k]: e[a] + m0(a, k)."""
        return self.e[a] + self.m0(a, k)

    def leading_power(self, a, k):
        return self.nominal_power(a, k)

    def known(self, a, k):
        return {}


def _dec_str(x):
    """A number of the data file, a decimal string or "p/q", as a Decimal (400 digits when p/q is not a finite
    decimal)."""
    x = str(x).strip()
    if "/" in x:
        return fdec(Fraction(x), 400)
    return Decimal(x)


class Seed(Grading):
    """The perturbative data of a state, read from its JSON file and checked against the State ID, the grading and the
    gauge zeros (ValueError when they disagree). Attributes: path, sha256, state, DeltaF {i: coefficient of g^i in
    Delta}, cg {(a, k): {m: value}}, symbolic {(a, k, m): the unknown coefficients on which the entry depends},
    ignored (the entries outside the towers), gauge_zeros, s4 (or None) and a (the amplitude)."""

    def __init__(self, path, tw_old=False, state=None):
        with open(path) as fh:
            obj = json.load(fh)
        if obj.get("schema") != SEED_SCHEMA:
            raise ValueError("seed %s: schema %r, want %r" % (path, obj.get("schema"), SEED_SCHEMA))
        st = L.as_state(state or obj["state"])
        if st.name != obj["state"]:
            raise ValueError("seed %s is the state %s, not %s" % (path, obj["state"], st.name))
        q = obj["quantum_numbers"]
        problems = []
        for key, want in (("Delta0", st.Delta0), ("S0", st.S0), ("R1", st.R1), ("R2", st.R2), ("T", st.T), ("sol", st.sol)):
            if Fraction(str(q[key])) != Fraction(want):
                problems.append("%s = %s in the export, %s in the name" % (key, q[key], want))
        if problems:
            raise ValueError("seed %s inconsistent with its name: %s" % (path, "; ".join(problems)))
        Grading.__init__(self, st, tw_old=tw_old, nexpn=int(obj.get("nexpn", NEXPN)))
        if Fraction(str(q["twOld"])) != self.tw_sym or int(q["floor_twOld"]) != self.F:
            raise ValueError("seed %s: twOld %s / Floor %s, want %s / %d" % (path, q["twOld"], q["floor_twOld"],
                                                                         self.tw_sym, self.F))
        self.path = os.path.abspath(path)
        self.sha256 = sha256_file(path)
        self.source_sha256 = (obj.get("source") or {}).get("sha256_before")
        gz = set(tuple(int(x) for x in z) for z in obj["gaugeZerosTypeII"])
        if gz != set(L.gauge_zeros(st)):
            raise ValueError("seed %s: gaugeZerosTypeII %s != the row-4 gauge zeros %s of %s [TII-S2]"
                             % (path, sorted(gz), sorted(L.gauge_zeros(st)), st.name))
        self.file_gauge_zeros = sorted(gz)
        self.gauge_zeros = set(gz)
        self.s4 = int(obj["s4"]) if obj.get("s4") not in (None, "") else None
        self.ell_in_file = Fraction(str(q["ell"])) if q.get("ell") not in (None, "") else None
        self.R_in_file = True
        self.DeltaF = {int(i): _dec_str(v) for i, v in obj["Delta"]["coefficients"].items()}
        self.a = {}
        for j, v in (obj.get("a") or {}).items():
            self.a[int(j)] = (_dec_str(v.get("re", "0")), _dec_str(v.get("im", "0")))
        self.cg, self.symbolic, self.ignored = {}, {}, []
        for a, k, m, val, refs in obj["cg"]:
            a, k, m = int(a), int(k), int(m)
            if not self.visible(a, k, m):
                self.ignored.append((a, k, m))
                continue
            if (a, k) in self.gauge_zeros:
                self.ignored.append((a, k, m))
                continue
            self.cg.setdefault((a, k), {})[m] = _dec_str(val)
            if refs:
                self.symbolic[(a, k, m)] = [tuple(int(x) for x in r) for r in refs]
        self.imag_dropped = {}
        self.hi_order = {s: max(v) for s, v in self.cg.items()}
        self.kmax = {a: max([k for (aa, k) in self.cg if aa == a] or [0]) for a in (1, 2, 3, 4)}
        self.Delta_orders = sorted(self.DeltaF)
        self.frompert_check = obj.get("frompert_check")

    def known(self, a, k):
        return self.cg.get((a, k), {})

    def leading_power(self, a, k):
        """The power of g of the lowest nonzero known term of c[a,k]; the nominal power when no nonzero term is
        known."""
        kn = self.known(a, k)
        ms = sorted(m for m, v in kn.items() if v != 0 and m >= self.m0(a, k))
        return self.e[a] + ms[0] if ms else self.nominal_power(a, k)

    def grading_check(self):
        """How the known terms sit in the towers: the number of coefficients c[a,k] whose lowest known m equals m0 or
        lies above it, and the entries outside the towers."""
        eq = above = 0
        for (a, k), kn in sorted(self.cg.items()):
            if min(kn) == self.m0(a, k):
                eq += 1
            else:
                above += 1
        return dict(tw=str(self.tw_sym), F=self.F, slots=len(self.cg), lowest_eq_m0=eq, lowest_above_m0=above,
                    ignored=len(self.ignored), ignored_first=self.ignored[:10])

    def summary(self):
        return dict(path=self.path, sha256=self.sha256, source_sha256=self.source_sha256, state=self.state.name,
                    R1=self.state.R1, R2=self.state.R2, ell=str(self.ell),
                    ell_in_file=(str(self.ell_in_file) if self.ell_in_file is not None else None),
                    nexpn=self.nexpn, tw=str(self.tw_sym), F=self.F, e=self.e, Delta_orders=self.Delta_orders,
                    n_slots=len(self.cg), kmax=self.kmax, gauge_zeros=sorted(self.gauge_zeros),
                    n_symbolic=len(self.symbolic), n_ignored=len(self.ignored), s4=self.s4,
                    file_gauge_zeros=self.file_gauge_zeros,
                    hi_order={"%d,%d" % s: m for s, m in sorted(self.hi_order.items())})


def seed_path(state, data_dir=None):
    """The path of the perturbative data file of a state in data_dir (default data/perturbative/TypeII)."""
    st = L.as_state(state)
    base = data_dir or os.path.join(os.path.dirname(os.path.dirname(HERE)), "data", "perturbative", "TypeII")
    return os.path.join(base, "perturbative_data_%s.json" % st.name)


def load_seed(state_or_path, tw_old=False, data_dir=None):
    """The Seed of a data file, given by its path or by the State ID (then looked up in data_dir as in seed_path)."""
    p = str(state_or_path)
    if not os.path.exists(p):
        p = seed_path(p, data_dir)
    return Seed(p, tw_old=tw_old)


def _odd_value(c, what, imag_ok=False):
    """The real part of a value {"re": .., "im": ..} of the series as a Decimal. ValueError when it is not a number, or when
    the imaginary part is not 0 (unless imag_ok)."""
    re_ = str(c.get("re", "")).strip()
    if re_ in ("", "NONNUMERIC"):
        raise ValueError("[OS-1] non-numeric value for %s" % what)
    if not imag_ok and str(c.get("im", "")).strip() != "0":
        raise ValueError("[OS-1] complex value for %s: im = %s" % (what, str(c.get("im"))[:60]))
    return _dec_str(re_)


class OddSeed(Seed):
    """The series of one of the two doublets in all powers of g, read from its JSON file and checked against the State ID,
    the grading and the gauge zeros (ValueError when they disagree). The attributes are those of Seed; symbolic marks the
    entries that depend on the free symbols, of which cg and DeltaF hold the constant part, and free_symbols lists these
    symbols."""
    odd = True

    def __init__(self, path, tw_old=False, state=None):
        with open(path) as fh:
            obj = json.load(fh)
        if obj.get("schema") != ODD_SCHEMA:
            raise ValueError("[OS-1] odd export %s: schema %r, want %r" % (path, obj.get("schema"), ODD_SCHEMA))
        st = L.as_state(state or obj["state"])
        if st.name != obj["state"]:
            raise ValueError("[OS-1] odd export %s is the state %s, not %s" % (path, obj["state"], st.name))
        q = obj["quantum_numbers"]
        problems = []
        for key, want in (("Delta0", st.Delta0), ("S0", st.S0), ("R1", st.R1), ("R2", st.R2), ("T", st.T)):
            if Fraction(str(q[key])) != Fraction(want):
                problems.append("%s = %s in the export, %s in the name" % (key, q[key], want))
        if problems:
            raise ValueError("[OS-1] odd export %s inconsistent with its name: %s" % (path, "; ".join(problems)))
        Grading.__init__(self, st, tw_old=tw_old, nexpn=int((obj.get("frame") or {}).get("nexpn", NEXPN)))
        run = obj.get("run") or {}
        if not (run.get("status") == "ok" and run.get("n_doublets") == 1 and run.get("doublet_status") == "valid"
                and run.get("failed_checks") == []):
            raise ValueError("[OS-1] odd export %s: the run is not a valid single-doublet chain without failed checks: %s"
                             % (path, dict((x, run.get(x)) for x in ("status", "n_doublets", "doublet_status", "failed_checks"))))
        self.path = os.path.abspath(path)
        self.sha256 = sha256_file(path)
        self.source_sha256 = (obj.get("generator") or {}).get("sha256")
        gz = set(tuple(int(x) for x in z) for z in obj["gauge_zeros"])
        if gz != set(L.gauge_zeros(st)):
            raise ValueError("[OS-1] odd export %s: gauge_zeros %s != the row-4 gauge zeros %s of %s"
                             % (path, sorted(gz), sorted(L.gauge_zeros(st)), st.name))
        self.file_gauge_zeros = sorted(gz)
        self.gauge_zeros = set(gz)
        self.s4 = int(run["s4"]) if run.get("s4") not in (None, "") else None
        self.ell_in_file = Fraction(str(q["ell"])) if q.get("ell") not in (None, "") else None
        self.R_in_file = True
        self.free_symbols = list(obj.get("free_symbols") or [])
        self.cg, self.symbolic, self.ignored = {}, {}, []
        self.DeltaF = {0: fdec(st.Delta0, 400)}
        for d in obj["Deltag"]:
            k = int(d["k"])
            if d.get("monomials"):
                self.DeltaF[k] = _odd_value(d["const"], "Delta g[%d]" % k, imag_ok=True)
                self.symbolic[("DF", k)] = [("free",) + tuple(d.get("free") or ())]
            else:
                self.DeltaF[k] = _odd_value(d["const"], "Delta g[%d]" % k)
        self.a = {}
        for d in obj.get("a") or []:
            if not d.get("monomials"):
                self.a[int(d["i"])] = (_dec_str(d["const"].get("re", "0")), _dec_str(d["const"].get("im", "0")))
        refusals = []
        for x in obj["cg"]:
            a, k, m = int(x["a"]), int(x["k"]), int(x["m"])
            label = "cg[%d,%d,%d]" % (a, k, m)
            free = bool(x.get("monomials"))
            try:
                v = _odd_value(x["const"], label, imag_ok=free)
            except ValueError as exc:
                refusals.append(str(exc))
                continue
            gp = x.get("g_power_cgT")
            if gp is None or (a, k) in self.gauge_zeros or m < self.m0(a, k):
                if v != 0 or free:
                    refusals.append("%s = %s: %s" % (label, v, "not in the generator's grading" if gp is None else
                                                     ("a gauge slot" if (a, k) in self.gauge_zeros else "below m0 = %d" % self.m0(a, k))))
                self.ignored.append((a, k, m))
                continue
            if int(gp) != self.e[a] + m:
                refusals.append("%s: e_a + m = %d != g_power_cgT %s" % (label, self.e[a] + m, gp))
                continue
            self.cg.setdefault((a, k), {})[m] = v
            if free:
                self.symbolic[(a, k, m)] = [("free",) + tuple(x.get("free") or ())]
        if refusals:
            raise ValueError("[OS-1] odd export %s: %s" % (path, "; ".join(refusals[:10])))
        self.imag_dropped = {}
        self.hi_order = {s: max(v) for s, v in self.cg.items()}
        self.kmax = {a: max([k for (aa, k) in self.cg if aa == a] or [0]) for a in (1, 2, 3, 4)}
        self.Delta_orders = sorted(self.DeltaF)
        self.frompert_check = None

    def visible(self, a, k, m):
        """True when m >= m0(a, k): the tower of c[a,k] holds every order."""
        return m - self.m0(a, k) >= 0

    def leading_power(self, a, k):
        """The power of g of the lowest term of c[a,k] whose coefficient is a nonzero number; without such a term the
        nominal power plus ODD_FALLBACK_GAP."""
        kn = self.known(a, k)
        ms = sorted(m for m, v in kn.items() if v != 0 and m >= self.m0(a, k) and not self.symbolic.get((a, k, m)))
        return self.e[a] + ms[0] if ms else self.nominal_power(a, k) + ODD_FALLBACK_GAP

    def summary(self):
        d = Seed.summary(self)
        d.update(odd=True, schema=ODD_SCHEMA, fallback_gap=ODD_FALLBACK_GAP, n_free_entries=len(self.symbolic),
                 free_symbols=self.free_symbols)
        return d


def load_odd_seed(path, state=None):
    """The OddSeed of the file at path; state: a State ID with which it must agree."""
    return OddSeed(path, state=state)


def engine_slots(N0):
    """All pairs (a, k) of the coefficients at the truncation N0: k = 1..N0 in every row."""
    return [(a, k) for a in (1, 2, 3, 4) for k in range(1, int(N0) + 1)]


def extra_slots(N0):
    """The coefficients of the program that a stored vector does not hold: none for Type II."""
    return []


class Vec(object):
    """A starting vector or a solution: state, g, N0, Delta, the coefficients c {(a, k): Decimal} in the normalisation
    of the stored vector, and carried, the set of the (a, k) that hold information, as opposed to padding with
    zeros."""

    def __init__(self, state, g, N0, Delta, c, carried=None):
        self.state = L.as_state(state)
        self.g = Fraction(g)
        self.N0 = int(N0)
        self.Delta = Decimal(Delta)
        self.c = dict(c)
        self.carried = set(self.c) if carried is None else set(carried)
        for s in engine_slots(self.N0):
            self.c.setdefault(s, Decimal(0))

    @classmethod
    def from_bank(cls, state, vec, extra=None, g=None):
        """A Vec from a stored vector (parsed numbers, Decimals or strings; the real parts are taken) and an optional
        dict extra {(a, k): value}. N0 = cutP; g: the exact coupling (default the first entry)."""
        s = L.as_state(state)
        cutP = L.cut_from_length(len(vec))
        lay = L.layout(s, cutP)
        gg = Fraction(g) if g is not None else _as_fraction_g(vec[0])
        c, carried = {}, set()
        for slot in lay[2:]:
            v = vec[slot["index"]]
            c[(slot["a"], slot["k"])] = _as_dec(v)
            carried.add((slot["a"], slot["k"]))
        for key, v in (extra or {}).items():
            a, k = _slot_key(key)
            c[(a, k)] = _as_dec(v)
            carried.add((a, k))
        return cls(s, gg, cutP, _as_dec(vec[1]), c, carried)

    @property
    def cutP(self):
        return self.N0

    @property
    def bank(self):
        """The stored vector [g, Delta, c[1,1..cutP], .., c[4,1..cutP]]."""
        out = []
        for slot in L.layout(self.state, self.cutP):
            if slot["kind"] == "g":
                out.append(self.g)
            elif slot["kind"] == "Delta":
                out.append(self.Delta)
            else:
                out.append(self.c.get((slot["a"], slot["k"]), Decimal(0)))
        return out

    @property
    def extra(self):
        return {s: self.c.get(s, Decimal(0)) for s in extra_slots(self.N0)}

    def resized(self, N0):
        """A copy at another N0, padded with zeros or truncated; the padded entries are not in carried."""
        c = {s: v for s, v in self.c.items() if s[1] <= N0}
        carried = set(s for s in self.carried if s[1] <= N0)
        return Vec(self.state, self.g, N0, self.Delta, c, carried)

    def copy(self):
        return Vec(self.state, self.g, self.N0, self.Delta, dict(self.c), set(self.carried))

    def to_json(self):
        return dict(state=self.state.name, g=frac_str(self.g), N0=self.N0, Delta=_dstr(self.Delta),
                    bank=[frac_str(self.g), _dstr(self.Delta)] + [_dstr(x) for x in self.bank[2:]],
                    extra={"%d,%d" % s: _dstr(v) for s, v in sorted(self.extra.items())},
                    carried_extra=sorted("%d,%d" % s for s in extra_slots(self.N0) if s in self.carried))

    @classmethod
    def from_json(cls, obj, state=None):
        st = state or obj["state"]
        carried_x = set(_slot_key(x) for x in obj.get("carried_extra", obj.get("extra", {}).keys()))
        ex = {k: v for k, v in obj.get("extra", {}).items() if _slot_key(k) in carried_x}
        return cls.from_bank(st, obj["bank"], ex, g=obj["g"])

    def to_engine(self, prec):
        """The strings (gamma, [c1, c2, c3, c4]) for the program, with prec + 10 significant digits
        (typeII_layout.bank_to_engine)."""
        res = L.bank_to_engine(self.bank, self.state, self.N0, prec, g=self.g)
        return res[0], [list(res[1]), list(res[2]), list(res[3]), list(res[4])]

    @classmethod
    def from_engine(cls, state, record, prec):
        """The solution in a record of typeII_point as (Vec, info) (typeII_layout.engine_to_bank, with its check of
        the gauge zeros)."""
        s = L.as_state(state)
        vec, info = L.engine_to_bank((record["gamma"], record.get("gamma_im", "0")), record["c"], s,
                                     Fraction(record["g"]), prec)
        return cls.from_bank(s, vec, None, g=Fraction(record["g"])), info

    def regauge_row3(self):
        raise NotImplementedError("[TII-S3] no row-3 gauge map for the Type II engine")

    def unregauge_row3(self):
        raise NotImplementedError("[TII-S3] no row-3 gauge map for the Type II engine")


def _slot_key(key):
    if isinstance(key, tuple):
        return (int(key[0]), int(key[1]))
    a, k = str(key).split(",")
    return (int(a), int(k))


def _as_dec(v):
    if isinstance(v, Decimal):
        return v
    if isinstance(v, str):
        return Decimal(v) if "/" not in v else fdec(Fraction(v), 400)
    if isinstance(v, (M.MReal, M.MComplex)):
        return M.dec(M.real_part(v), 400)
    if isinstance(v, (Fraction, int)):
        return fdec(Fraction(v), 400)
    raise TypeError("not a number: %r" % (v,))


def _as_fraction_g(v):
    if isinstance(v, Fraction):
        return v
    if isinstance(v, str):
        return Fraction(v)
    return Fraction(M.dec(M.real_part(v), 400))


def _dstr(d):
    d = Decimal(d)
    if d == 0:
        return "0"
    sign, digits, exp = d.as_tuple()
    ds = "".join(str(x) for x in digits)
    e10 = exp + len(ds) - 1
    return ("-" if sign else "") + ds[0] + ("." + ds[1:] if len(ds) > 1 else "") + "e" + str(e10)


def _relabel(seed, tw_old):
    """The seed itself; the perturbative towers of Type II know one labelling, so tw_old = True is refused."""
    if tw_old:
        raise ValueError("[TII-S1] no relabel of a Type II seed (twOld is the grading's own label)")
    return seed


def _pert_value(seed, a, k, g, cx):
    """The perturbative value of c[a,k] at the exact coupling g, in the Decimal context cx."""
    tot = Decimal(0)
    for m, v in sorted(seed.known(a, k).items()):
        if not seed.visible(a, k, m) or v == 0:
            continue
        tot = cx.add(tot, cx.multiply(v, fdec(Fraction(g) ** (seed.e[a] + m), cx.prec)))
    return tot


def _pert_Delta(seed, g, cx):
    tot = Decimal(0)
    for i, v in sorted(seed.DeltaF.items()):
        tot = cx.add(tot, cx.multiply(v, fdec(Fraction(g) ** i, cx.prec)))
    return tot


def from_pert(seed, g, N0, prec, tw_old=None):
    """The perturbative solution at the coupling g as a Vec at the truncation N0, computed with prec + 40 digits. An
    OddSeed is refused (ValueError)."""
    if getattr(seed, "odd", False):
        raise ValueError("[OS-4] from_pert refuses the OddSeed %s: the chain's first start comes from a start file (--start-file)"
                         % getattr(seed, "path", "?"))
    sd = _relabel(seed, tw_old)
    g = Fraction(g)
    cx = _ctx(prec + 40)
    c, carried = {}, set()
    for (a, k) in engine_slots(N0):
        if (a, k) in sd.gauge_zeros:
            c[(a, k)] = Decimal(0)
            continue
        c[(a, k)] = _pert_value(sd, a, k, g, cx)
        if sd.known(a, k):
            carried.add((a, k))
    v = Vec(sd.state, g, N0, _pert_Delta(sd, g, cx), c, carried)
    v.route = dict(route="FromPert", order=0, tw=str(sd.tw), seed_sha256=getattr(sd, "sha256", None))
    return v


def pool(db, g0, order, same_N0=True, N0=None, exclude=(), max_error=None):
    """The `order` vectors nearest to g0 (by |g - g0|, ties to the smaller g) from db, a list of Vec or an object with
    a method vecs(). same_N0: only vectors at N0 (default: the N0 of the nearest); exclude: couplings left out;
    max_error: only vectors with .error below it."""
    vecs = list(db.vecs() if hasattr(db, "vecs") else db)
    ex = set(Fraction(x) for x in exclude)
    vecs = [v for v in vecs if v.g not in ex]
    if max_error is not None:
        vecs = [v for v in vecs if getattr(v, "error", None) is not None and Decimal(v.error) < Decimal(max_error)]
    key = lambda v: (abs(v.g - Fraction(g0)), v.g)
    vecs.sort(key=key)
    if same_N0 and vecs:
        n0 = vecs[0].N0 if N0 is None else int(N0)
        vecs = [v for v in vecs if v.N0 == n0]
    return vecs[:max(0, int(order))]


def _lagrange_weights(xs, x0):
    """The exact Lagrange weights at x0 for the nodes xs (Fractions)."""
    ws = []
    for i, xi in enumerate(xs):
        w = Fraction(1)
        for j, xj in enumerate(xs):
            if j != i:
                if xj == xi:
                    raise ValueError("duplicate node %s in the extrapolation pool" % xi)
                w *= (x0 - xj) / (xi - xj)
        ws.append(w)
    return ws


def _slot_lagrange(pts, vals, g0, p, variable, cx):
    """The Lagrange interpolant of v / g^p in g^2 (variable "g2") or g through the points pts, evaluated at g0 and
    multiplied by g0^p."""
    g0 = Fraction(g0)
    xs = [(v.g * v.g if variable == "g2" else v.g) for v in pts]
    x0 = g0 * g0 if variable == "g2" else g0
    ws = _lagrange_weights(xs, x0)
    tot = Decimal(0)
    for w, v, y in zip(ws, pts, vals):
        W = w * (g0 / v.g) ** p if p else w
        tot = cx.add(tot, cx.multiply(fdec(W, cx.prec), y))
    return tot


def _sign_changes(vals):
    sg = set((y > 0) - (y < 0) for y in vals if y != 0)
    return len(sg) > 1


def _in_slot(pts, slot, g0, grading, variable, rescale, cx, notes):
    """One coefficient of interpolate_in: (value, True when at least one point carries it)."""
    a, k = slot
    car = [v for v in pts if slot in v.carried]
    if not car:
        notes["zero_slots"].append("%d,%d" % slot)
        return Decimal(0), False
    vals = [v.c[slot] for v in car]
    p = 0
    if rescale and grading is not None:
        p = grading.leading_power(a, k)
        if _sign_changes(vals):
            p = grading.nominal_power(a, k)
            notes["nominal_by_sign"].append("%d,%d" % slot)
            if getattr(grading, "odd", False):
                p = grading.leading_power(a, k)
                notes["nominal_by_sign"].pop()
                notes.setdefault("odd_sign_kept_lead", []).append("%d,%d" % slot)
    if len(car) < len(pts):
        near = car[0]
        notes["nearest_fill"].append("%d,%d" % slot)
        return _slot_lagrange([near], [near.c[slot]], g0, p, variable, cx), True
    return _slot_lagrange(car, vals, g0, p, variable, cx), True


def interpolate_in(pool_vecs, g0, order, prec, variable="g2", rescale=True, grading=None, N0=None):
    """InterpolateIn: a Vec at g0 from the `order` nearest vectors of pool_vecs. Each c[a,k] is divided by g^p, p its
    leading power in the grading (the nominal power when the values change sign, except with an OddSeed; p = 0 without
    rescale), extrapolated in g^2 (or in g) and multiplied by g0^p; Delta is extrapolated with p = 0. A coefficient that
    some points do not carry takes the value of the nearest point that does. N0: default that of the nearest point."""
    pts = sorted(pool_vecs, key=lambda v: (abs(v.g - Fraction(g0)), v.g))[:max(1, int(order))]
    if not pts:
        raise ValueError("interpolate_in: empty pool")
    N0 = pts[0].N0 if N0 is None else int(N0)
    st = pts[0].state
    zeros = grading.gauge_zeros if grading is not None else set(L.bank_gauge_slots(st))
    cx = _ctx(prec + 40)
    notes = dict(zero_slots=[], nominal_by_sign=[], nearest_fill=[])
    c, carried = {}, set()
    for slot in engine_slots(N0):
        if slot in zeros:
            c[slot] = Decimal(0)
            continue
        c[slot], ok = _in_slot(pts, slot, g0, grading, variable, rescale, cx, notes)
        if ok:
            carried.add(slot)
    D = _slot_lagrange(pts, [v.Delta for v in pts], g0, 0, variable, cx)
    v = Vec(st, g0, N0, D, c, carried)
    v.route = dict(route="InterpolateIn", order=len(pts), variable=variable, rescale=bool(rescale),
                   points=[frac_str(x.g) for x in pts], pool_N0=sorted(set(x.N0 for x in pts)),
                   tw=(grading.tw if grading is not None else None), **notes)
    return v


def _solve_exact(A, b):
    """The exact solution of the square linear system A u = b of Fractions (Gauss-Jordan elimination)."""
    n = len(A)
    Mx = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if Mx[r][col] != 0), None)
        if piv is None:
            raise ZeroDivisionError("singular InterpolateWeak system")
        Mx[col], Mx[piv] = Mx[piv], Mx[col]
        pv = Mx[col][col]
        Mx[col] = [x / pv for x in Mx[col]]
        for r in range(n):
            if r != col and Mx[r][col] != 0:
                f = Mx[r][col]
                Mx[r] = [x - f * y for x, y in zip(Mx[r], Mx[col])]
    return [Mx[i][n] for i in range(n)]


def _lsq_exact(A, b):
    """The exact least-squares solution of A u = b by the normal equations (the exact solution when A is square)."""
    if len(A) == len(A[0]):
        return _solve_exact(A, b)
    At = list(zip(*A))
    N = [[sum(x * y for x, y in zip(r1, r2)) for r2 in At] for r1 in At]
    rhs = [sum(x * y for x, y in zip(r1, b)) for r1 in At]
    return _solve_exact(N, rhs)


def _weak_tower(known, m_start, e, carriers_g, carriers_v, g0, nunk, cx):
    """One coefficient of interpolate_weak at g0: the known terms g^e Sum known[m] g^m are kept and the nunk lowest
    unknown orders m >= m_start (in steps of 2) are fitted to the points (carriers_g, carriers_v). Returns (value,
    [the fitted orders m])."""
    kn = {m: Fraction(v) for m, v in known.items() if m >= m_start}
    unk, m = [], m_start
    while len(unk) < nunk:
        if m not in kn:
            unk.append(m)
        m += 2
    A = [[gi ** (e + mj) for mj in unk] for gi in carriers_g]
    b = [Fraction(vi) - sum((cv * gi ** (e + mm) for mm, cv in kn.items()), Fraction(0))
         for gi, vi in zip(carriers_g, carriers_v)]
    u = _lsq_exact(A, b) if unk else []
    g0 = Fraction(g0)
    val = sum((cv * g0 ** (e + mm) for mm, cv in kn.items()), Fraction(0))
    val += sum((uj * g0 ** (e + mj) for uj, mj in zip(u, unk)), Fraction(0))
    return fdec(val, cx.prec), unk


def _cg_refs(sd, key):
    """The unknown coefficients cg on which an entry of the data file depends; [] for a purely numerical entry."""
    return [r for r in sd.symbolic.get(key, []) if r and r[0] != "imag-dropped"]


def _numeric_known(sd, known, keyfun):
    """`known` without the entries that depend on unknown coefficients; their orders are then fitted."""
    return {m: v for m, v in known.items() if not _cg_refs(sd, keyfun(m))}


def interpolate_weak(seed, pool_vecs, g0, order, prec, N0=None, tw_old=None, symbolic_fixed=False):
    """InterpolateWeak: a Vec at g0 from the `order` nearest vectors of pool_vecs and the perturbative data. In each
    c[a,k], and in Delta, the numerically known terms are kept and as many of the lowest unknown orders as there are
    points are fitted exactly. An order whose entry depends on unknown coefficients counts as unknown;
    symbolic_fixed=True keeps it at its value with those coefficients set to 0. A coefficient beyond the perturbative
    data is taken from InterpolateIn; an empty pool gives from_pert. An OddSeed goes to _interpolate_weak_odd."""
    if getattr(seed, "odd", False):
        return _interpolate_weak_odd(seed, pool_vecs, g0, order, prec, N0=N0, symbolic_fixed=symbolic_fixed)
    sd = _relabel(seed, tw_old)
    pts = sorted(pool_vecs, key=lambda v: (abs(v.g - Fraction(g0)), v.g))[:max(0, int(order))]
    if not pts:
        v = from_pert(sd, g0, N0 if N0 is not None else 16, prec)
        v.route["note"] = "InterpolateWeak with an empty pool -> FromPert"
        return v
    N0 = pts[0].N0 if N0 is None else int(N0)
    cx = _ctx(prec + 40)
    notes = dict(zero_slots=[], nominal_by_sign=[], nearest_fill=[], fallback_in=[])
    c, carried = {}, set()
    n_sym = 0
    for slot in engine_slots(N0):
        a, k = slot
        if slot in sd.gauge_zeros:
            c[slot] = Decimal(0)
            continue
        if not sd.known(a, k):
            notes["fallback_in"].append("%d,%d" % slot)
            c[slot], ok = _in_slot(pts, slot, g0, sd, "g2", True, cx, notes)
            if ok:
                carried.add(slot)
            continue
        car = [v for v in pts if slot in v.carried]
        known = sd.known(a, k)
        if not symbolic_fixed and car:
            known = _numeric_known(sd, known, lambda m, a=a, k=k: (a, k, m))
            n_sym += len(sd.known(a, k)) - len(known)
        val, _unk = _weak_tower(known, sd.m0(a, k), sd.e[a], [v.g for v in car], [v.c[slot] for v in car],
                                g0, len(car), cx)
        c[slot] = val
        carried.add(slot)
    knownD = sd.DeltaF if symbolic_fixed else _numeric_known(sd, sd.DeltaF, lambda i: ("DF", i))
    D, unkD = _weak_tower(knownD, 0, 0, [v.g for v in pts], [v.Delta for v in pts], g0, len(pts), cx)
    v = Vec(sd.state, g0, N0, D, c, carried)
    v.route = dict(route="InterpolateWeak", order=len(pts), points=[frac_str(x.g) for x in pts], tw=sd.tw,
                   Delta_unknowns=unkD, seed_sha256=getattr(sd, "sha256", None),
                   symbolic_fixed=bool(symbolic_fixed), symbolic_unknowns=n_sym, **notes)
    return v


def _weak_tower_odd(known, m_start, e, carriers_g, carriers_v, g0, nunk, cx):
    """_weak_tower with the unknown orders m >= m_start in steps of 1."""
    kn = {m: Fraction(v) for m, v in known.items() if m >= m_start}
    unk, m = [], m_start
    while len(unk) < nunk:
        if m not in kn:
            unk.append(m)
        m += 1
    A = [[gi ** (e + mj) for mj in unk] for gi in carriers_g]
    b = [Fraction(vi) - sum((cv * gi ** (e + mm) for mm, cv in kn.items()), Fraction(0))
         for gi, vi in zip(carriers_g, carriers_v)]
    u = _lsq_exact(A, b) if unk else []
    g0 = Fraction(g0)
    val = sum((cv * g0 ** (e + mm) for mm, cv in kn.items()), Fraction(0))
    val += sum((uj * g0 ** (e + mj) for uj, mj in zip(u, unk)), Fraction(0))
    return fdec(val, cx.prec), unk


def _interpolate_weak_odd(sd, pool_vecs, g0, order, prec, N0=None, symbolic_fixed=False):
    """interpolate_weak for an OddSeed: the unknown orders are in steps of 1, and a coefficient of which the file holds no
    term is extrapolated in g by _in_slot."""
    pts = sorted(pool_vecs, key=lambda v: (abs(v.g - Fraction(g0)), v.g))[:max(0, int(order))]
    if not pts:
        return from_pert(sd, g0, N0 if N0 is not None else 16, prec)
    N0 = pts[0].N0 if N0 is None else int(N0)
    cx = _ctx(prec + 40)
    notes = dict(zero_slots=[], nominal_by_sign=[], nearest_fill=[], fallback_in=[])
    c, carried = {}, set()
    n_sym = 0
    for slot in engine_slots(N0):
        a, k = slot
        if slot in sd.gauge_zeros:
            c[slot] = Decimal(0)
            continue
        if not sd.known(a, k):
            notes["fallback_in"].append("%d,%d" % slot)
            c[slot], ok = _in_slot(pts, slot, g0, sd, "g", True, cx, notes)
            if ok:
                carried.add(slot)
            continue
        car = [v for v in pts if slot in v.carried]
        known = sd.known(a, k)
        if not symbolic_fixed and car:
            known = _numeric_known(sd, known, lambda m, a=a, k=k: (a, k, m))
            n_sym += len(sd.known(a, k)) - len(known)
        val, _unk = _weak_tower_odd(known, sd.m0(a, k), sd.e[a], [v.g for v in car], [v.c[slot] for v in car],
                                    g0, len(car), cx)
        c[slot] = val
        carried.add(slot)
    knownD = sd.DeltaF if symbolic_fixed else _numeric_known(sd, sd.DeltaF, lambda i: ("DF", i))
    D, unkD = _weak_tower_odd(knownD, 0, 0, [v.g for v in pts], [v.Delta for v in pts], g0, len(pts), cx)
    v = Vec(sd.state, g0, N0, D, c, carried)
    v.route = dict(route="InterpolateWeak", order=len(pts), points=[frac_str(x.g) for x in pts], tw=sd.tw,
                   Delta_unknowns=unkD, seed_sha256=getattr(sd, "sha256", None),
                   symbolic_fixed=bool(symbolic_fixed), symbolic_unknowns=n_sym, odd=True, **notes)
    return v


def start_quality(rec, vec=None):
    """The measures of a start, from the record of a call with maxiter 0: E0 = |E|^2 at the start, which decides
    between candidates, and glue = glue_corr = the first gluing deviation |glue_dev[0]|. Returns a dict of Decimals or
    None."""
    out = dict(E0=None, glue=None, glue_corr=None, sin_pi_gamma=None)
    d = rec.get("diagnostics") or {}
    if rec.get("iterations") == 0 and d.get("E_norm2") is not None:
        out["E0"] = abs(Decimal(d["E_norm2"]))
    if rec.get("glue_dev"):
        out["glue"] = abs(Decimal(rec["glue_dev"][0]))
        out["glue_corr"] = out["glue"]
    return out


def choose_route(g0, N0, pool_vecs, inter_order, pert_max):
    """The route of a start at (g0, N0) by the size of the pool at N0, and the vectors that it uses (module
    docstring): (name, vectors). best_start overrides it for a thin pool."""
    same = [v for v in pool_vecs if v.N0 == N0]
    g0 = Fraction(g0)
    if not same and g0 < pert_max:
        return "FromPert", same
    if len(same) < inter_order and g0 < pert_max:
        return "InterpolateWeak", same
    if same:
        return "InterpolateIn", same
    others = [v for v in pool_vecs if v.N0 < N0]
    if others:
        return "InterpolateIn-mixed", others
    return "FromPert-above-pert-max", []


def build_start(route, seed, pool_same, g0, N0, order, prec, variable="g2", tw_old=None, weak_fixed=False):
    """The starting vector of one route (a name returned by choose_route) from `order` points. weak_fixed: the option
    symbolic_fixed of interpolate_weak. With an OddSeed the extrapolation is in g, whatever `variable` says."""
    if getattr(seed, "odd", False):
        variable = "g"
    if route.startswith("FromPert"):
        v = from_pert(seed, g0, N0, prec, tw_old=tw_old)
        v.route["route"] = route
        return v
    if route == "InterpolateWeak":
        return interpolate_weak(seed, pool_same, g0, order, prec, N0=N0, tw_old=tw_old, symbolic_fixed=weak_fixed)
    grading = _relabel(seed, tw_old) if seed is not None else None
    v = interpolate_in(pool_same, g0, order, prec, variable=variable, grading=grading, N0=N0)
    v.route["route"] = route
    return v


THIN_ROUTES = ("weak", "in", "probe")


def _thin_start(seed, same, g0, N0, prec, inter_order, rule_route, thin_route, probe, variable, tw_old, log,
                weak_fixed):
    """The start from a thin pool (fewer than inter_order points at N0): with thin_route "probe" both InterpolateWeak
    and InterpolateIn are built from all points, probe(vec, thin=True) measures |E|^2 at each and the smaller one is
    taken (ties, and no measurement, give InterpolateWeak); with "weak" or "in" that candidate alone. Returns (Vec,
    meta); meta["thin_route"] records both values and the choice."""
    names = {"weak": "InterpolateWeak", "in": "InterpolateIn"}
    order = len(same)
    head = "THIN POOL g %s N0 %d: same-N0 pool %d < inter-order %d [LC-R38]" % (frac_str(g0), N0, order, inter_order)
    if thin_route in ("weak", "in"):
        v = build_start(names[thin_route], seed, same, g0, N0, order, prec, variable=variable, tw_old=tw_old,
                        weak_fixed=weak_fixed)
        meta = dict(v.route)
        meta["scan"] = None
        meta["start_E0"] = None
        meta["thin_route"] = dict(mode=thin_route, chosen=names[thin_route], pool=order, rule_route=rule_route,
                                  E0_weak=None, E0_in=None, glue_corr_weak=None, glue_corr_in=None, probed=False,
                                  why="--thin-route %s: fixed choice, no probes" % thin_route)
        if log:
            log("%s: --thin-route %s: %s order %d, no probes (the pre-LC-R38 rule: %s)"
                % (head, thin_route, names[thin_route], order, rule_route))
        return v, meta
    cands = {}
    for k in ("weak", "in"):
        if k == "in" and probe is None:
            continue
        v = build_start(names[k], seed, same, g0, N0, order, prec, variable=variable, tw_old=tw_old,
                        weak_fixed=weak_fixed)
        q = probe(v, thin=True) if probe is not None else None
        cands[k] = (v, q)
        if log:
            log("  candidate %s order %s%s" % (names[k], v.route.get("order"),
                                                (" E0 %s |glue|/max(|sin pi gamma|,1e-3) %s"
                                                 % (_g(q, "E0"), _g(q, "glue_corr"))) if q else ""))
    e0 = dict((k, (cands[k][1] or {}).get("E0") if k in cands else None) for k in ("weak", "in"))
    if e0["weak"] is not None and e0["in"] is not None:
        if e0["in"] < e0["weak"]:
            pick, why = "in", "smaller E0"
        else:
            pick, why = "weak", ("smaller E0" if e0["weak"] < e0["in"] else "equal E0, ties to InterpolateWeak")
    elif e0["weak"] is not None or e0["in"] is not None:
        pick = "weak" if e0["weak"] is not None else "in"
        why = "only the %s probe gave an E0" % pick
    else:
        pick = "weak"
        why = "no probe (dry run)" if probe is None else "neither probe gave an E0: InterpolateWeak by default"
    v = cands[pick][0]
    meta = dict(v.route)
    meta["scan"] = ([dict(route=names[k], order=cands[k][0].route.get("order"), E0=_g(cands[k][1], "E0"),
                          glue=_g(cands[k][1], "glue"), glue_corr=_g(cands[k][1], "glue_corr"))
                     for k in ("weak", "in") if k in cands] if len(cands) > 1 else None)
    meta["start_E0"] = _g(cands[pick][1], "E0")
    meta["thin_route"] = dict(mode="probe", chosen=names[pick], pool=order, rule_route=rule_route,
                              E0_weak=_g(cands["weak"][1], "E0"),
                              E0_in=_g(cands["in"][1], "E0") if "in" in cands else None,
                              glue_corr_weak=_g(cands["weak"][1], "glue_corr"),
                              glue_corr_in=_g(cands["in"][1], "glue_corr") if "in" in cands else None,
                              probed=probe is not None, why=why)
    if log:
        log("%s: InterpolateWeak order %d E0 %s | InterpolateIn order %d E0 %s -> %s (%s; the pre-LC-R38 rule: %s)"
            % (head, order, meta["thin_route"]["E0_weak"], order, meta["thin_route"]["E0_in"], names[pick], why,
               rule_route))
    return v, meta


def best_start(seed, pool_vecs, g0, N0, prec, inter_order=6, pert_max=Fraction(1, 100), scan=None, probe=None,
               variable="g2", tw_old=None, log=None, weak_fixed=False, thin_route="probe"):
    """The starting vector at (g0, N0) (module docstring) as (Vec, meta), meta being the record of the route. scan: a
    list of orders; every order of the route is then built, measured with probe(vec) (a call with maxiter 0) and the
    smallest |E|^2 is taken, ties to the lower order. A thin pool goes to _thin_start and ignores scan."""
    if thin_route not in THIN_ROUTES:
        raise ValueError("best_start: thin_route %r not in %s" % (thin_route, THIN_ROUTES))
    route, same = choose_route(g0, N0, pool_vecs, inter_order, pert_max)
    if (seed is not None and route in ("InterpolateIn", "InterpolateWeak") and same
            and len(same) < inter_order):
        if scan and log:
            log("  --scan %s ignored: thin same-N0 pool %d < inter-order %d [LC-R38]"
                % (",".join(str(o) for o in scan), len(same), inter_order))
        return _thin_start(seed, same, g0, N0, prec, inter_order, route, thin_route, probe, variable, tw_old, log,
                           weak_fixed)
    orders = [inter_order]
    if scan and route in ("InterpolateIn", "InterpolateIn-mixed", "InterpolateWeak"):
        orders = sorted(set(int(o) for o in scan if 1 <= int(o) <= max(1, len(same))))
        orders = orders or [inter_order]
    cands = []
    for o in orders:
        v = build_start(route, seed, same, g0, N0, o, prec, variable=variable, tw_old=tw_old,
                        weak_fixed=weak_fixed)
        q = probe(v) if (probe is not None and len(orders) > 1) else None
        cands.append((v, o, q))
        if log:
            log("  candidate %s order %s%s" % (route, v.route.get("order"), (" E0 %s |glue|/max(|sin pi gamma|,1e-3) %s"
                                                                          % (_g(q, "E0"), _g(q, "glue_corr")))
                                               if q else ""))
    scored = [x for x in cands if x[2] is not None and x[2].get("E0") is not None]
    if scored:
        best = min(scored, key=lambda x: (x[2]["E0"], x[1]))
    else:
        best = cands[0]
    meta = dict(best[0].route)
    meta["scan"] = [dict(order=x[0].route.get("order"), E0=_g(x[2], "E0"), glue=_g(x[2], "glue"),
                         glue_corr=_g(x[2], "glue_corr")) for x in cands] if len(cands) > 1 else None
    meta["start_E0"] = _g(best[2], "E0")
    return best[0], meta


def _g(q, key):
    if not q or q.get(key) is None:
        return None
    return "%.4e" % q[key]
